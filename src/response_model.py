"""Response-model dependence of the CMS 2011A charged-EEC unfolding (docs/mod_unfolding_followups.md).

The nominal unfolding (unfold_mod.py) has one response: Pythia 6 Z2 + CMS GEANT4 (MOD SIM).
CMS calls the generator dependence of the response its largest uncertainty (2-10%,
arXiv:2402.13864), evaluated there by re-unfolding with responses from other generators.
MOD has no second simulated generator, so a **simplified detector model** is measured on the
SIM jets themselves (``jeteec.detmodel``: tracking efficiency vs pT and distance to the nearest
charged neighbour, joint pT/angle residuals, fakes) and applied to Pythia 8 jets.

Stages (each cached in data/interim/response_model/):
  1. measure   -- model ingredients from every SIM file (GEN vs reco charged particles),
                  then calibrate: efficiency and fake rate are scaled until the model's output,
                  measured with the same matching, reproduces the SIM tables;
  2. validate  -- the model applied to SIM-gen, compared with SIM-reco on the same jets
                  (charged EEC, pT > 1 GeV, per reco jet-pT bin and R_L region), and the same
                  without each ingredient, to show which one matters;
  3. responses -- pair-level responses exactly as unfold_mod.py, but with modelled reco:
       p6m : Pythia 6 SIM-gen + model (reco jet pT = the real SIM reco jet pT),
       p8m : Pythia 8 nominal + model, p8cr : Pythia 8 with colour reconnection off + model
             (reco jet pT = GEN pT x a ratio drawn from the SIM corr/gen jet-pT ratios);
  4. unfold    -- the data re-unfolded with each response (prior = its own truth), iterations
                  by the same stopping rule as unfold_mod.py. Systematic (generator dependence
                  with the detector model held fixed) = p8m - p6m. p6m - nominal measures how
                  well the simplified model stands in for GEANT4.

Usage (after unfold_mod.py, sim_particles.py and pythia_jets.py; see the docs page):
  python src/response_model.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 \
      SIM1000:2 SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s2[23]*.npz \
      --p8cr data/interim/pythia_jets/croff_s3[23]*.npz       # 16 + 16 runs of 50k events
"""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import pickle
import sys
from concurrent.futures import ProcessPoolExecutor

import awkward as ak
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

from jeteec import detmodel as dm  # noqa: E402
from jeteec import eec as eec_mod  # noqa: E402
from jeteec import matching  # noqa: E402
import unfold_mod as U  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
CACHE = REPO / "data" / "interim" / "response_model"
PT_MIN = U.PT_MIN
# model variants for the validation (what each ingredient does)
VAL_VARIANTS = {"full": {}, "not calibrated": {"calibrated": False},
                "no fakes": {"fakes": False}, "no smearing": {"smear": False},
                "eff(pT) only": {"flat_nn": True}}
JET_RATIO_GEN_EDGES = np.array([450.0, 550.0, 700.0, 1000.0, np.inf])  # pools of reco/gen jet pT


def _seed(name, salt):
    return int(hashlib.sha256(f"{name}:{salt}".encode()).hexdigest()[:12], 16)


def _parts(d, p):
    n = d[p + "_n"]
    return ak.zip({k: ak.unflatten(np.asarray(d[f"{p}_{k}"], float), n)
                   for k in ("pt", "eta", "phi", "charge")})


def _sim_path(f):
    from sim_particles import CACHE as SC
    return str(SC / (pathlib.Path(f).stem + ".npz"))


# ------------------------------------------------------------------------------ 1. measure
def measure_file(path):
    out = CACHE / ("measure_" + pathlib.Path(path).name.replace(".npz", ".pkl"))
    if out.exists():
        return str(out)
    d = np.load(path)
    gjb = U.jet_bin(d["gen_pt"], U.GEN_JET_EDGES)
    m = dm.measure(_parts(d, "g"), _parts(d, "r"), gjb, d["weight"], U.N_GEN_JET,
                   np.random.default_rng(_seed(pathlib.Path(path).name, "measure")))
    # reco/gen jet-pT ratio pools (for the Pythia 8 jets)
    m["jet_ratio"] = d["corr_pt"] / d["gen_pt"]
    m["jet_ratio_bin"] = _ratio_pool(d["gen_pt"])
    m["jet_ratio_w"] = d["weight"]
    m["orig_total_weight"] = float(d["orig_total_weight"])
    with open(out, "wb") as f:
        pickle.dump(m, f)
    return str(out)


def slice_scales(files, orig_weights):
    import energyflow as ef

    from analyze_mod_sim import slice_weight_scale
    info = ef.datasets.mod._get_dataset_info("CMS2011AJets")["total_weights"]
    sc = []
    for name, _ in files:
        ow = [w for (n, _), w in zip(files, orig_weights) if n == name]
        sc.append(slice_weight_scale(info[f"{name}_Jet300_pT375-infGeV"], ow))
    return sc


def build_model(files, workers):
    out = CACHE / "model.pkl"
    if out.exists():
        with open(out, "rb") as f:
            return pickle.load(f)
    with ProcessPoolExecutor(workers) as ex:
        ms = []
        for c in ex.map(measure_file, [_sim_path(f) for _, f in files]):
            with open(c, "rb") as fh:
                ms.append(pickle.load(fh))
    sc = slice_scales(files, [m["orig_total_weight"] for m in ms])
    merged = dm.merge(ms, sc)
    merged["jet_ratio"] = np.concatenate([m["jet_ratio"] for m in ms])
    merged["jet_ratio_bin"] = np.concatenate([m["jet_ratio_bin"] for m in ms])
    merged["jet_ratio_w"] = np.concatenate([m["jet_ratio_w"] * s for m, s in zip(ms, sc)])
    with open(out, "wb") as f:
        pickle.dump(merged, f)
    return merged


def make_model(merged, flat_nn=False, calibrated=True):
    """The model; by default with the calibrated efficiency and fake rate (calibration stage)."""
    cal = merged.get("calibration") if calibrated else None
    if flat_nn:
        with np.errstate(divide="ignore", invalid="ignore"):
            e = merged["eff_num"].sum((1, 2, 3)) / merged["eff_den"].sum((1, 2, 3))
        return dm.Model(merged, eff_override=np.broadcast_to(
            np.nan_to_num(e)[:, None, None, None], merged["eff_num"].shape).copy())
    if cal is None:
        return dm.Model(merged)
    return dm.Model(merged, eff_override=cal["eff"], fake_rate=cal["fake_rate"])


CALIB_STRIDE = 3          # every 3rd SIM jet is used for the calibration iterations
CALIB_KEYS = ("eff_num", "eff_den", "eff_cnt", "fake_n", "jet_sum")


def calib_file(args):
    """SIM-measured and model-measured tables on every CALIB_STRIDE-th jet of one SIM file."""
    path, merged, eff, fake_rate, it = args
    name = pathlib.Path(path).name
    d = np.load(path)
    sl = slice(0, None, CALIB_STRIDE)
    g, r = _parts(d, "g")[sl], _parts(d, "r")[sl]
    gjb = U.jet_bin(d["gen_pt"], U.GEN_JET_EDGES)[sl]
    w = d["weight"][sl]
    sim_cache = CACHE / ("calibS_" + name.replace(".npz", ".pkl"))
    if sim_cache.exists():
        with open(sim_cache, "rb") as f:
            mS = pickle.load(f)
    else:
        m = dm.measure(g, r, gjb, w, U.N_GEN_JET, np.random.default_rng(_seed(name, "calS")))
        mS = {k: m[k] for k in CALIB_KEYS}
        with open(sim_cache, "wb") as f:
            pickle.dump(mS, f)
    model = dm.Model(merged, eff_override=eff, fake_rate=fake_rate)
    rng = np.random.default_rng(_seed(name, f"cal{it}"))
    m = dm.measure(g, model.apply(g, gjb, rng), gjb, w, U.N_GEN_JET, rng)
    return mS, {k: m[k] for k in CALIB_KEYS}, float(d["orig_total_weight"])


def calibrate(files, merged, workers, n_iter=3):
    """Iterate :func:`jeteec.detmodel.calibrate_step` over all SIM files (cached result)."""
    out = CACHE / "calibration.pkl"
    if out.exists():
        with open(out, "rb") as f:
            return pickle.load(f)
    model = dm.Model(merged)
    hist = []
    paths = [_sim_path(f) for _, f in files]
    for it in range(n_iter + 1):
        with ProcessPoolExecutor(workers) as ex:
            res = list(ex.map(calib_file, [(p, merged, model.eff, model.fake_rate, it)
                                           for p in paths]))
        sc = slice_scales(files, [x[2] for x in res])
        mS = {k: sum(x[0][k] * (1.0 if k == "eff_cnt" else s) for x, s in zip(res, sc))
              for k in CALIB_KEYS}
        mM = {k: sum(x[1][k] * (1.0 if k == "eff_cnt" else s) for x, s in zip(res, sc))
              for k in CALIB_KEYS}
        hi = np.s_[9:, :3]                               # GEN pT > 16 GeV, dR_nn < 0.003
        row = {"iteration": it,
               "eff_all": (mS["eff_num"].sum() / mS["eff_den"].sum(),
                           mM["eff_num"].sum() / mM["eff_den"].sum()),
               "eff_close_high_pt": (mS["eff_num"][hi].sum() / mS["eff_den"][hi].sum(),
                                     mM["eff_num"][hi].sum() / mM["eff_den"][hi].sum()),
               "fakes_per_jet": (mS["fake_n"].sum() / mS["jet_sum"].sum(),
                                 mM["fake_n"].sum() / mM["jet_sum"].sum())}
        hist.append(row)
        print(f"      calibration iteration {it}: measured efficiency SIM / model "
              f"{row['eff_all'][0]:.3f} / {row['eff_all'][1]:.3f}; pT > 16, dR_nn < 0.003: "
              f"{row['eff_close_high_pt'][0]:.3f} / {row['eff_close_high_pt'][1]:.3f}; fakes per "
              f"jet {row['fakes_per_jet'][0]:.3f} / {row['fakes_per_jet'][1]:.3f}", flush=True)
        if it < n_iter:
            dm.calibrate_step(model, mS, mM)
    cal = {"eff": model.eff, "fake_rate": model.fake_rate, "history": hist}
    with open(out, "wb") as f:
        pickle.dump(cal, f)
    return cal


# ------------------------------------------------------------------------------ 2. validate
def validate_file(args):
    path, merged = args
    name = pathlib.Path(path).name
    out = CACHE / ("validate_" + name)
    if out.exists():
        return str(out)
    d = np.load(path)
    g, r = _parts(d, "g"), _parts(d, "r")
    gjb = U.jet_bin(d["gen_pt"], U.GEN_JET_EDGES)
    rjb = U.jet_bin(d["corr_pt"], U.RECO_JET_EDGES)
    w = d["weight"]
    res = {}

    def acc(parts):
        h = matching.per_jet_hist(dm.select(parts, PT_MIN), U.BINS)
        return np.array([w[rjb == k] @ h[rjb == k] for k in range(U.N_RECO_JET)])

    res["SIM-reco"] = acc(r)
    res["SIM-gen"] = acc(g)
    for vname, kw in VAL_VARIANTS.items():
        model = make_model(merged, flat_nn=kw.get("flat_nn", False),
                           calibrated=kw.get("calibrated", True))
        mr = model.apply(g, gjb, np.random.default_rng(_seed(name, "validate" + vname)),
                         fakes=kw.get("fakes", True), smear=kw.get("smear", True))
        res[vname] = acc(mr)
    res["orig_total_weight"] = float(d["orig_total_weight"])
    np.savez(out, **res)
    return str(out)


# ------------------------------------------------------------------------------ 3. responses
def _response(g, r, gjb, rjb, w, grp):
    """pair_response with the binning of unfold_mod.py, particles pT > 1 GeV."""
    g1, r1 = dm.select(g, PT_MIN), dm.select(r, PT_MIN)
    res = matching.pair_response(g1, r1, gjb, rjb, w, grp, U.N_GROUPS, U.BINS, U.N_GEN_JET,
                                 U.N_RECO_JET, U.MAX_DR)
    return res


def _chunks(n, size=5000):
    return [(lo, min(lo + size, n)) for lo in range(0, n, size)]


def response_sim_file(args):
    path, merged = args
    name = pathlib.Path(path).name
    out = CACHE / ("resp_p6m_" + name)
    if out.exists():
        return str(out)
    d = np.load(path)
    g = _parts(d, "g")
    gjb = U.jet_bin(d["gen_pt"], U.GEN_JET_EDGES)
    rjb = U.jet_bin(d["corr_pt"], U.RECO_JET_EDGES)
    model = make_model(merged)
    rng = np.random.default_rng(_seed(name, "resp"))
    acc: dict = {}
    for lo, hi in _chunks(len(gjb)):
        gs = g[lo:hi]
        mr = model.apply(gs, gjb[lo:hi], rng)
        res = _response(gs, mr, gjb[lo:hi], rjb[lo:hi], d["weight"][lo:hi], d["group"][lo:hi])
        for k, a in res.items():
            acc[k] = acc[k] + a if k in acc else a
    np.savez(out, orig_total_weight=float(d["orig_total_weight"]), **acc)
    return str(out)


def _ratio_pool(gen_pt):
    """Pool index of a GEN jet pT; below 450 GeV the 450-550 pool (-1 marks SIM jets < 450)."""
    return np.searchsorted(JET_RATIO_GEN_EDGES, gen_pt, side="right") - 1


def sample_jet_ratio(merged, gen_pt, rng):
    """reco/gen jet-pT ratio drawn from the SIM jets in the same GEN-pT pool (weighted).

    Pools: GEN pT 450-550, 550-700, 700-1000, >= 1000 GeV. Jets below 450 GeV use the
    450-550 pool: in the SIM files, GEN jets below 450 GeV are biased by the reco > 375 GeV
    cut (only upward fluctuations are present), so their own ratios cannot be used.
    """
    out = np.ones(len(gen_pt))
    b = np.maximum(_ratio_pool(gen_pt), 0)
    filled = [k for k in range(len(JET_RATIO_GEN_EDGES) - 1)
              if np.any(merged["jet_ratio_bin"] == k)]
    for k in np.unique(b):
        kk = min(filled, key=lambda x: abs(x - k))      # empty pool: nearest filled one
        sel = merged["jet_ratio_bin"] == kk
        cw = np.cumsum(merged["jet_ratio_w"][sel])
        idx = np.searchsorted(cw, rng.random(int((b == k).sum())) * cw[-1], side="right")
        out[b == k] = merged["jet_ratio"][sel][np.minimum(idx, len(cw) - 1)]
    return out


def response_p8_file(args):
    path, merged, label = args
    name = pathlib.Path(path).name
    out = CACHE / (f"resp_{label}_" + name)
    if out.exists():
        return str(out)
    d = np.load(path)
    rng = np.random.default_rng(_seed(name, "resp" + label))
    gen_pt = d["jet_pt"]
    reco_pt = gen_pt * sample_jet_ratio(merged, gen_pt, rng)
    gjb = U.jet_bin(gen_pt, U.GEN_JET_EDGES)
    rjb = U.jet_bin(reco_pt, U.RECO_JET_EDGES)
    grp = rng.integers(0, U.N_GROUPS, len(gen_pt))
    g = _parts({"g_n": d["n_ch"], "g_pt": d["pt"], "g_eta": d["eta"], "g_phi": d["phi"],
                "g_charge": d["charge"]}, "g")
    model = make_model(merged)
    acc: dict = {}
    keep = gjb >= 0          # GEN jets 300-375 enter the underflow bin; all are kept
    for lo, hi in _chunks(len(gjb)):
        gs = g[lo:hi]
        mr = model.apply(gs, gjb[lo:hi], rng)
        res = _response(gs, mr, gjb[lo:hi], rjb[lo:hi], d["jet_w"][lo:hi], grp[lo:hi])
        for k, a in res.items():
            acc[k] = acc[k] + a if k in acc else a
    acc["mean_gen_pt_num"] = np.array([np.sum((d["jet_w"] * gen_pt)[keep & (gjb == k)])
                                       for k in range(U.N_GEN_JET)])
    acc["mean_gen_pt_den"] = np.array([np.sum(d["jet_w"][keep & (gjb == k)])
                                       for k in range(U.N_GEN_JET)])
    np.savez(out, **acc)
    return str(out)


# ------------------------------------------------------------------------------ main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", nargs="+", required=True)
    ap.add_argument("--p8", nargs="+", required=True)
    ap.add_argument("--p8cr", nargs="*", default=[])
    ap.add_argument("--data-files", type=int, default=3)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--n-boot", type=int, default=100)
    ap.add_argument("--n-boot-resp", type=int, default=50)
    ap.add_argument("--n-iter-max", type=int, default=20)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--stage", choices=("all", "model", "validate", "responses", "combine"), default="all")
    args = ap.parse_args()
    if args.stage == "combine":
        combine()
        return 0
    from analyze_mod_sim import _sim_files
    CACHE.mkdir(parents=True, exist_ok=True)
    files = _sim_files(args.files)
    print("[1/4] measuring the detector model on SIM ...", flush=True)
    merged = build_model(files, args.workers)
    print("      calibrating (model measured like SIM must give the SIM tables) ...", flush=True)
    merged["calibration"] = calibrate(files, merged, args.workers)
    model = make_model(merged)
    summary: dict = {"files": args.files, "p8": args.p8, "p8cr": args.p8cr, "seed": args.seed}
    summary["model"] = describe_model(merged, model)
    if args.stage == "model":
        return 0
    print("[2/4] validating: model applied to SIM-gen vs SIM-reco ...", flush=True)
    with ProcessPoolExecutor(args.workers) as ex:
        vals = [dict(np.load(c)) for c in ex.map(validate_file,
                                                 [(_sim_path(f), merged) for _, f in files])]
    sc = slice_scales(files, [v["orig_total_weight"] for v in vals])
    summary["validation"] = validation_table(vals, sc)
    if args.stage == "validate":
        _dump(summary, "response_model_summary.json")
        return 0
    print("[3/4] responses: Pythia 6 + model, Pythia 8 + model ...", flush=True)
    with ProcessPoolExecutor(args.workers) as ex:
        p6 = list(ex.map(response_sim_file, [(_sim_path(f), merged) for _, f in files]))
        p8 = list(ex.map(response_p8_file, [(p, merged, "p8m") for p in args.p8]))
        p8cr = list(ex.map(response_p8_file, [(p, merged, "p8cr") for p in args.p8cr]))
    if args.stage == "responses":
        return 0
    print("[4/4] unfolding the data with each response ...", flush=True)
    unfold_all(args, files, p6, p8, p8cr, summary)
    _dump(summary, "response_model_summary.json")
    print("[+] combining with the nominal result ...", flush=True)
    combine()
    return 0


def describe_model(merged, model):
    with np.errstate(divide="ignore", invalid="ignore"):
        eff_pt = merged["eff_num"].sum((1, 2, 3)) / merged["eff_den"].sum((1, 2, 3))
        eff_pn = merged["eff_num"].sum((2, 3)) / merged["eff_den"].sum((2, 3))
    out = {"pt_edges": dm.PT_EDGES, "nn_edges": dm.NN_EDGES,
           "calibration": merged["calibration"]["history"],
           "eff_vs_pt": eff_pt, "fake_rate": model.fake_rate,
           "fake_near_fraction": float(np.average(merged["fake_rec"][:, 4] < dm.NEAR_DR,
                                                  weights=merged["fake_w"]))}
    print("      efficiency vs GEN pT (all dR_nn): " + " ".join(f"{x:.3f}" for x in eff_pt))
    print("      efficiency, dR_nn < 0.002 / > 0.05, per pT bin: " + " ".join(
        f"{a:.2f}/{b:.2f}" for a, b in zip(eff_pn[:, 1], eff_pn[:, -2])))
    with np.errstate(divide="ignore", invalid="ignore"):
        hi = (merged["eff_num"][9:, :3].sum((0, 1, 3)) / merged["eff_den"][9:, :3].sum((0, 1, 3)))
    out["eff_hi_pt_close_vs_density"] = hi
    print("      efficiency, GEN pT > 16 GeV and dR_nn < 0.003, vs number of neighbours within "
          f"{dm.DENS_DR} (bins {list(dm.DENS_EDGES[:-1])}): " + " ".join(f"{x:.2f}" for x in hi))
    print("      fakes (pT > 1 GeV) per jet, per GEN-jet bin: " + " ".join(
        f"{x:.2f}" for x in model.fake_rate) + f"; near another reco particle (dR < "
        f"{dm.NEAR_DR}): {out['fake_near_fraction']:.2f}")
    return out


def validation_table(vals, scales):
    keys = ["SIM-reco", "SIM-gen"] + list(VAL_VARIANTS)
    tot = {k: sum(v[k] * s for v, s in zip(vals, scales)) for k in keys}
    def shapes(x):          # NaN for an empty bin (single-file tests)
        x = x.reshape(U.N_RECO_JET, U.NR)
        return np.array([eec_mod.shape(x[k] / U.DLOG, U.BINS) if x[k].sum() > 0
                         else np.full(U.NR, np.nan) for k in range(4)])
    shp = {k: shapes(tot[k]) for k in keys}
    out = {}
    print("      model / SIM-reco, mean over bins per region (R_L < 0.01 | 0.01-0.1 | 0.1-0.5), "
          "reco pT bins 375-450 / 450-550 / 550-700 / 700-1000:")
    for k in ["SIM-gen"] + list(VAL_VARIANTS):
        with np.errstate(divide="ignore", invalid="ignore"):
            rm = U.region_means(shp[k] / shp["SIM-reco"])
        out[k] = rm
        print(f"        {k:14s} " + " | ".join(" ".join(f"{x:.3f}" for x in rm[:, j])
                                                for j in range(3)))
    out["shapes"] = shp
    return out


def _load_resp(paths, scales=None):
    scales = scales or [1.0] * len(paths)
    S: dict = {}
    for p, s in zip(paths, scales):
        d = np.load(p)
        for k in ("T", "M", "R", "Mg"):
            S[k] = S[k] + d[k] * s if k in S else d[k] * s
    return S


def unfold_all(args, files, p6, p8, p8cr, summary):
    rng = np.random.default_rng(args.seed)
    S, D = U.load(args.files, args.data_files, args.workers)
    sc = slice_scales(files, [float(np.load(p)["orig_total_weight"]) for p in p6])
    for v, paths, scales in (("p6m", p6, sc), ("p8m", p8, None), ("p8cr", p8cr, None)):
        if not paths:
            continue
        R = _load_resp(paths, scales)
        for k, a in R.items():
            S[f"{v}_{k}"] = a
    mpt = U.mean_gen_pt(S)
    d = U.data_hist(D, "ch1")
    db = U.data_boot(D, "ch1", args.n_boot, rng)
    res = {}
    variants = ["ch1", "p6m", "p8m"] + (["p8cr"] if p8cr else [])
    for v in variants:
        resp = U.Response(S, v)
        t_nom, t_all = resp.unfold(d, args.n_iter_max, return_all=True)
        boot_all = np.array([resp.unfold(x, args.n_iter_max, return_all=True)[1] for x in db])
        n_rule, rows = U.choose_iterations(t_all, boot_all, args.n_iter_max)
        o = {"n_rule": n_rule, "iter_rows": rows[:6]}
        for n in sorted({2, n_rule}):
            shp = U.gen_shapes(t_all[n - 1])
            bs = np.array([U.gen_shapes(b[n - 1]) for b in boot_all])
            hr = U.half_rises(shp, mpt)
            hb = np.array([U.half_rises(b, mpt) for b in bs])
            o[n] = {"shape": shp, "hr": hr, "hr_stat": hb.std(0, ddof=1),
                    "ratio": hr[3] / hr[0], "ratio_stat": float(np.std(hb[:, 3] / hb[:, 0], ddof=1))}
        # matched pair weight and fake fraction of the response (compare with the nominal)
        Tm = resp.T.reshape(U.N_GEN_JET, U.NR)
        Mg = S[f"{v}_Mg"].sum(0).reshape(U.N_GEN_JET, U.NR)
        sm = U.CENTRES < 0.01
        Rr = resp.R.reshape(U.N_RECO_JET, U.NR)
        Mr = resp.M.sum(1).reshape(U.N_RECO_JET, U.NR)
        o["matched_by_gen_bin"] = Mg.sum(1) / Tm.sum(1)
        o["matched_small_rl"] = Mg[:, sm].sum(1) / Tm[:, sm].sum(1)
        o["fake_by_reco_bin"] = 1 - Mr.sum(1) / Rr.sum(1)
        o["truth_shape"] = U.gen_shapes(resp.T)
        o["truth_hr"] = U.half_rises(o["truth_shape"], mpt)
        res[v] = o
        print(f"  [{v}] iterations by the rule: {n_rule}; matched gen pair weight per gen bin "
              + " ".join(f"{x:.3f}" for x in o["matched_by_gen_bin"]) + "; R_L < 0.01: "
              + " ".join(f"{x:.3f}" for x in o["matched_small_rl"]) + "; fake per reco bin "
              + " ".join(f"{x:.3f}" for x in o["fake_by_reco_bin"]))
        for n in sorted({2, n_rule}):
            x = o[n]
            print(f"        n={n}: half-rise " + " ".join(f"{a:.3f}±{b:.3f}" for a, b in
                                                    zip(x["hr"], x["hr_stat"]))
                  + f"; ratio {x['ratio']:.3f} ± {x['ratio_stat']:.3f}; truth half-rise "
                  + " ".join(f"{a:.3f}" for a in o["truth_hr"]))
    # response statistics of the Pythia 8 + model response (it is much smaller than the SIM)
    for v in [x for x in ("p8m", "p8cr") if x in res]:
        rb = []
        for _ in range(args.n_boot_resp):
            g = rng.choice(U.N_GROUPS, size=U.N_GROUPS)
            rb.append(U.gen_shapes(U.Response(S, v, g).unfold(d, 2)))
        rb = np.array(rb)
        hb = np.array([U.half_rises(x, mpt) for x in rb])
        res[v]["resp_stat_shape"] = rb.std(0, ddof=1)
        res[v]["resp_stat_hr"] = hb.std(0, ddof=1)
        res[v]["resp_stat_ratio"] = float(np.std(hb[:, 3] / hb[:, 0], ddof=1))
    # response only: the Pythia 8 responses with the Pythia 6 + model prior. At n = 2 the
    # result still depends on the prior (stress test of mod_unfolding_results.md), and the
    # raw Pythia 8 truth carries its statistical noise; the prior dependence is already a
    # separate systematic, so the response-model term uses a common prior.
    prior6 = U.Response(S, "p6m").T
    for v in [x for x in ("p8m", "p8cr") if x in res]:
        resp = U.Response(S, v)
        shp = U.gen_shapes(U.unfold.dagostini(d, resp.A, prior6, 2, fake_fraction=resp.fake))
        hr = U.half_rises(shp, mpt)
        rb = []
        for _ in range(args.n_boot_resp):
            g = rng.choice(U.N_GROUPS, size=U.N_GROUPS)
            r_ = U.Response(S, v, g)
            rb.append(U.gen_shapes(U.unfold.dagostini(d, r_.A, prior6, 2,
                                                      fake_fraction=r_.fake)))
        rb = np.array(rb)
        hb = np.array([U.half_rises(x, mpt) for x in rb])
        res[f"{v}_p6prior"] = {2: {"shape": shp, "hr": hr, "ratio": hr[3] / hr[0]},
                               "resp_stat_shape": rb.std(0, ddof=1),
                               "resp_stat_hr": hb.std(0, ddof=1),
                               "resp_stat_ratio": float(np.std(hb[:, 3] / hb[:, 0], ddof=1))}
    # differences (n = 2, the nominal choice)
    diffs = {}
    for a, b in (("p6m", "ch1"), ("p8m", "p6m"), ("p8cr", "p6m"), ("p8m", "ch1"),
                 ("p8m_p6prior", "p6m"), ("p8cr_p6prior", "p6m")):
        if a not in res:
            continue
        sa, sb = res[a][2]["shape"], res[b][2]["shape"]
        with np.errstate(divide="ignore", invalid="ignore"):
            reg = U.region_means(sa / sb - 1)
        diffs[f"{a} - {b}"] = {"regions": reg, "hr": res[a][2]["hr"] - res[b][2]["hr"],
                               "ratio": res[a][2]["ratio"] - res[b][2]["ratio"],
                               "shape_diff": sa - sb}
        print(f"  {a} vs {b} (n = 2): shape ratio - 1 per region and pT bin: " + " | ".join(
            " ".join(f"{x:+.3f}" for x in reg[:, j]) for j in range(3))
              + "; half-rise " + " ".join(f"{x:+.3f}" for x in diffs[f'{a} - {b}']['hr'])
              + f"; ratio {diffs[f'{a} - {b}']['ratio']:+.3f}")
    summary["unfold"] = res
    summary["diffs"] = diffs
    summary["mean_gen_pt"] = mpt
    np.savez(REPO / "results" / "tables" / "eec_mod2011_response_model.npz", edges=U.BINS,
             **{f"{v}_shape_n2": res[v][2]["shape"] for v in res},
             **{f"{v}_truth": res[v]["truth_shape"] for v in res if "truth_shape" in res[v]})


def _tojson(x):
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, dict):
        return {str(k): _tojson(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_tojson(v) for v in x]
    return x


def _dump(summary, name):
    p = REPO / "results" / "tables" / name
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w") as f:
        json.dump(_tojson(summary), f, indent=1)
    print(f"      -> {p.relative_to(REPO)}")



# ------------------------------------------------------------------------------ combination
def combine():
    """Add the response-model term to the nominal result (unfold_mod.py outputs) and plot.

    Term = envelope over the alternative generators of |unfolded(Pythia 8 variant + model) -
    unfolded(Pythia 6 + model)| at n = 2, per R_L bin for shapes and per pT bin for the
    half-rise; for the 700-1000 / 375-450 ratio the larger |shift|. It is added in quadrature
    to the systematic uncertainty of mod_unfolding_results.md.
    """
    tables = REPO / "results" / "tables"
    with open(tables / "response_model_summary.json") as f:
        rm = json.load(f)
    with open(tables / "mod_unfolding_summary.json") as f:
        nom = json.load(f)["ch1"]
    un = np.load(tables / "eec_mod2011_unfolded.npz")
    alt = np.load(tables / "eec_mod2011_response_model.npz")
    shp, tot = un["ch1_shape"], un["ch1_tot"]
    # the term: Pythia 8 responses with the common (Pythia 6 + model) prior, see unfold_all
    variants = [v for v in ("p8m_p6prior", "p8cr_p6prior") if f"{v}_shape_n2" in alt.files]
    # per R_L bin: the ratio (Pythia 8 variant + model) / (Pythia 6 + model) is smoothed with
    # the polynomial of the stress test (unfold_mod.smooth_ratio), weighted by the statistical
    # error of the Pythia 8 response (group resampling). The raw per-bin |difference| also
    # contains that noise (largest at R_L ~ 1e-3) and is kept only as an upper bound.
    raw = np.max([np.abs(alt[f"{v}_shape_n2"] - alt["p6m_shape_n2"]) for v in variants], 0)
    smooth = []
    for v in variants:
        a_, b_ = alt[f"{v}_shape_n2"], alt["p6m_shape_n2"]
        st = np.asarray(rm["unfold"][v]["resp_stat_shape"], float)
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.where(a_ > 0, st / a_, np.inf)
        smooth.append(np.array([np.abs(U.smooth_ratio(a_[k], b_[k], rel[k]) - 1) * shp[k]
                                for k in range(4)]))
    d_shape = np.max(smooth, 0)
    d_hr = np.max([np.abs(rm["diffs"][f"{v} - p6m"]["hr"]) for v in variants], 0)
    d_ratio = max(abs(rm["diffs"][f"{v} - p6m"]["ratio"]) for v in variants)
    hr, hr_stat = np.array(nom["hr"]), np.array(nom["hr_stat"])
    hr_syst_old = np.array(nom["hr_tot_syst"])
    hr_syst = np.sqrt(hr_syst_old**2 + d_hr**2)
    ratio, r_stat, r_syst_old = nom["hr_ratio"][:3]
    r_syst = float(np.hypot(r_syst_old, d_ratio))
    tot_new = np.sqrt(tot**2 + d_shape**2)
    py8 = U.pythia8_shapes([str(tables / f"eec_pythia_mod2011_ch1_s{s}.npz")
                            for s in (12345, 12346, 12347, 12348)])
    p8 = np.array([eec_mod.shape(x, U.BINS) for x in py8[0]])
    with np.errstate(divide="ignore", invalid="ignore"):
        vs_p8 = U.region_means(shp / p8)
        err_old = U.region_means(tot / p8)
        err_new = U.region_means(tot_new / p8)
        term_regions = U.region_means(d_shape / shp)
        term_regions_raw = U.region_means(raw / shp)
        err_raw = U.region_means(np.sqrt(tot**2 + raw**2) / p8)
    out = {"term_regions": term_regions, "term_regions_raw": term_regions_raw,
           "vs_pythia8_err_raw_term": err_raw, "term_hr": d_hr, "term_ratio": d_ratio,
           "hr": hr, "hr_stat": hr_stat, "hr_syst_old": hr_syst_old, "hr_syst": hr_syst,
           "ratio": (ratio, r_stat, r_syst_old, r_syst),
           "resp_stat_ratio": {v: rm["unfold"][v]["resp_stat_ratio"] for v in variants},
           "vs_pythia8": vs_p8, "vs_pythia8_err_old": err_old, "vs_pythia8_err": err_new}
    print("  response-model term, mean |shift|/shape per region (R_L < 0.01 | 0.01-0.1 | "
          "0.1-0.5), pT bins: " + " | ".join(" ".join(f"{x:.3f}" for x in term_regions[:, j])
                                             for j in range(3)))
    print("  (raw per-bin envelope, upper bound: " + " | ".join(
        " ".join(f"{x:.3f}" for x in term_regions_raw[:, j]) for j in range(3)) + ")")
    print("  half-rise [GeV]: " + "  ".join(
        f"{a:.2f} ± {b:.2f} ± {c:.2f} (was ± {e:.2f})"
        for a, b, c, e in zip(hr, hr_stat, hr_syst, hr_syst_old)))
    print(f"  ratio 700-1000 / 375-450: {ratio:.3f} ± {r_stat:.3f} (stat) ± {r_syst:.3f} (syst; "
          f"was ± {r_syst_old:.3f}); response-model term {d_ratio:.3f}, statistical noise of "
          "the Pythia 8 response " + ", ".join(f"{v} {x:.3f}" for v, x in
                                              out["resp_stat_ratio"].items()))
    print("  unfolded / Pythia 8, R_L < 0.01: " + "  ".join(
        f"{a:.2f} ± {b:.2f} (was ± {c:.2f}, {(a - 1) / b:.1f} sigma)"
        for a, b, c in zip(vs_p8[:, 0], err_new[:, 0], err_old[:, 0])))
    print("  (with the raw per-bin envelope instead: ± " + " ".join(
        f"{b:.2f}" for b in err_raw[:, 0]) + ")")
    _dump(out, "response_model_combined.json")
    _plot(rm, alt, un, out)
    return out


def _plot(rm, alt, un, comb):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from jeteec import plot as plot_mod
    plot_mod.use_style("CMS")
    c = U.CENTRES
    labs = ["375-450", "450-550", "550-700", "700-1000"]
    fig, axs = plt.subplots(1, 3, figsize=(21, 6.4))
    # (a) validation: model applied to SIM-gen / SIM-reco
    sh = {k: np.asarray(v, float) for k, v in rm["validation"]["shapes"].items()}
    ax = axs[0]
    for k in range(4):
        ax.plot(c, sh["full"][k] / sh["SIM-reco"][k], color=f"C{k}", label=f"model, {labs[k]} GeV")
        ax.plot(c, sh["not calibrated"][k] / sh["SIM-reco"][k], color=f"C{k}", ls=":", lw=1)
    ax.plot([], [], color="k", ls=":", lw=1, label="model, not calibrated")
    ax.axhline(1, color="0.5", lw=0.8)
    ax.set_xscale("log")
    ax.set_ylim(0.8, 1.25)
    ax.set_xlabel(r"$R_L$")
    ax.set_ylabel("(model on SIM-gen) / SIM-reco", fontsize=15)
    ax.set_title("(a) simplified detector vs GEANT4, same jets", fontsize=13)
    ax.legend(fontsize=9, loc="upper left")
    # (b) unfolded data with each response, relative to the nominal
    ax = axs[1]
    ref = un["ch1_shape"]
    for k, ls in ((0, "-"), (3, "--")):
        for v, col, lab in (("p6m", "C2", "Pythia 6 + model"),
                            ("p8m_p6prior", "C1", "Pythia 8 + model"),
                            ("p8cr_p6prior", "C4", "Pythia 8 CR off + model")):
            ax.plot(c, alt[f"{v}_shape_n2"][k] / ref[k], color=col, ls=ls,
                    label=f"{lab}, {labs[k]}")
        ax.fill_between(c, 1 - un["ch1_tot"][k] / ref[k], 1 + un["ch1_tot"][k] / ref[k],
                        color="k", alpha=0.08 if k == 0 else 0.0, lw=0)
    ax.axhline(1, color="0.5", lw=0.8)
    ax.set_xscale("log")
    ax.set_ylim(0.8, 1.25)
    ax.set_xlabel(r"$R_L$")
    ax.set_ylabel("unfolded data / nominal (GEANT4)", fontsize=15)
    ax.set_title("(b) data unfolded with other responses (n = 2, prior: Pythia 6 + model)",
                 fontsize=12)
    ax.legend(fontsize=8, ncol=2, loc="upper left")
    # (c) half-rise vs pT
    ax = axs[2]
    x = np.array([412.5, 500.0, 625.0, 850.0])
    hr = np.asarray(comb["hr"])
    e_old = np.hypot(comb["hr_stat"], comb["hr_syst_old"])
    e_new = np.hypot(comb["hr_stat"], comb["hr_syst"])
    ax.errorbar(x, hr, yerr=e_new, fmt="o", color="k", capsize=4, ms=7,
                label="data, nominal (stat + syst incl. response model)")
    ax.errorbar(x, hr, yerr=e_old, fmt="none", color="k", capsize=0, lw=3,
                label="without the response-model term")
    for i, (v, col, lab) in enumerate((("p6m", "C2", "Pythia 6 + model"),
                                       ("p8m_p6prior", "C1", "Pythia 8 + model"),
                                       ("p8cr_p6prior", "C4", "Pythia 8 CR off + model"))):
        ax.plot(x + 10 * (i + 1), rm["unfold"][v]["2"]["hr"], "s", mfc="none", color=col,
                label=f"data unfolded with {lab}")
    ax.set_xlabel("jet pT bin centre [GeV]")
    ax.set_ylabel(r"half-rise $R_L \langle p_T \rangle$ [GeV]", fontsize=15)
    ax.set_ylim(1.8, 3.6)
    ax.set_title("(c) half-rise, nominal and alternative responses", fontsize=13)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    outp = REPO / "results" / "figures" / "eec_mod2011_response_model.png"
    plot_mod.save(fig, str(outp))
    plt.close(fig)
    print(f"  figure -> {outp.relative_to(REPO)}")


if __name__ == "__main__":
    raise SystemExit(main())
