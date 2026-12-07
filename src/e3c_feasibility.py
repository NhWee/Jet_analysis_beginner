"""Feasibility of the E3C/E2C ratio on CMS 2011A MOD: do detector and response-model effects cancel?

Goal of the project: alpha_s from the ratio of the projected three-point to the two-point energy
correlator (arXiv:2402.13864). This script does **not** extract alpha_s (no theory prediction
yet). It answers one question: does the ratio cancel detector effects and the dependence of the
detector correction on the generator (response model), compared with the E2C alone?
Results and definitions: docs/e3c_feasibility.md.

Observable: charged particles, pT > 1 GeV, in anti-kT R = 0.5 jets (the selection of
unfold_mod.py). E2C and E3C per jet from :mod:`jeteec.e3c` (all ordered pairs/triples, contact
terms included, z normalised to the scalar pT sum of the selected particles; ``*_j`` variants use
the jet pT instead, by reweighting each jet with f^2 / f^3, f = sum pT / pT_jet). 50 log bins in
1e-3..1. Jet averages are cross-section weighted; the ratio is <E3C> / <E2C> per bin.

Samples (each cached in data/interim/e3c/):
  sim   -- the MOD SIM jets (Pythia 6 Z2 + GEANT4): GEN particles, reco PFCs after CHS, and
           GEN + simplified detector model (jeteec.detmodel, measured on these jets), binned in
           GEN-jet pT ("_g") and reco-jet pT ("_r");
  p8    -- Pythia 8 nominal and colour reconnection off (pythia_jets.py), GEN and GEN + model,
           binned in GEN-jet pT;
  had   -- Pythia 8 with all visible particles, hadronisation on and off (parton level);
  data  -- the CMS 2011A jets, reco, binned in reco-jet pT.
Statistical errors: Poisson(1) bootstrap, N_BOOT replicas, drawn per **event** (default; the two
jets of an event share the weight; MOD event key (fn, rn, lbn, evn), Pythia 8 ``jet_event``)
or per jet (``--bootstrap jet``, the first version of docs/e3c_feasibility.md). The same replica
is used for every level of one jet, so detector corrections of the same jets are paired.

Usage (inputs: docs/e3c_feasibility.md):
  python src/e3c_feasibility.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
      SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s22*.npz \
      --p8cr data/interim/pythia_jets/croff_s32*.npz \
      --had data/interim/pythia_jets/allp_had_s*.npz --nohad data/interim/pythia_jets/allp_nohad_s*.npz \
      --data-files 3 --workers 3
Output: results/tables/e3c_feasibility.json, results/figures/eec_e3c_*.png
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

from analyze_mod import PT_EDGES  # noqa: E402
from jeteec import detmodel as dm  # noqa: E402
from jeteec import e3c  # noqa: E402
import unfold_mod as U  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
CACHE = REPO / "data" / "interim" / "e3c"
RM_CACHE = REPO / "data" / "interim" / "response_model"
BINS = U.BINS
NR = len(BINS) - 1
CENTRES = np.sqrt(BINS[:-1] * BINS[1:])
DLOG = np.diff(np.log(BINS))
NPT = len(PT_EDGES) - 1
PT_LABELS = [f"{int(a)}-{int(b)}" for a, b in zip(PT_EDGES[:-1], PT_EDGES[1:])]
PT_MIN = 1.0
N_BOOT = 40
# R_L regions: free hadrons, transition, perturbative (the fit range of the slope)
REGIONS = (("R_L < 0.01", 1e-3, 0.01), ("0.01-0.05", 0.01, 0.05), ("0.05-0.4", 0.05, 0.4))
FIT_RANGE = (0.05, 0.4)


def _seed(name, salt):
    return int(hashlib.sha256(f"{name}:{salt}".encode()).hexdigest()[:12], 16)


def pt_bin(pt):
    b = np.searchsorted(PT_EDGES, pt, side="right") - 1
    return np.where((b >= 0) & (b < NPT), b, -1)


def _parts(n, pt, eta, phi, charge):
    return ak.zip({k: ak.unflatten(np.asarray(v, float), n) for k, v in
                   (("pt", pt), ("eta", eta), ("phi", phi), ("charge", charge))})


def level_hists(parts, chunk=20000):
    """(H2, H3, sum pT) per jet of the particles with pT > PT_MIN (float32 histograms)."""
    p = parts[parts.pt > PT_MIN]
    h2s, h3s = [], []
    for lo in range(0, len(p), chunk):
        _, h3, h2 = e3c.per_jet_histograms(p[lo:lo + chunk], BINS, with_e2c=True)
        h2s.append(h2.astype(np.float32)), h3s.append(h3.astype(np.float32))
    return (np.concatenate(h2s), np.concatenate(h3s),
            ak.to_numpy(ak.sum(p.pt, axis=1)).astype(float))


def event_index(key):
    """Integer event index per jet from an event key (n,) or (n, k): jets of one event share it."""
    key = np.asarray(key)
    if key.ndim == 1:
        key = key[:, None]
    return np.unique(key, axis=0, return_inverse=True)[1].ravel()


def accumulate(levels, w, seed, n_boot=None, chunk=20000, event=None):
    """Bootstrap sums per level: S2, S3 (B, NPT, NR) and the jet-pT-normalised S2j, S3j, W (B, NPT).

    ``levels``: name -> (H2, H3, sum pT, pT bin per jet, jet pT for the "_j" normaliser).
    Replica 0 is nominal; 1..n_boot are Poisson(1) replicas, shared by all levels.
    ``event``: event index per jet (:func:`event_index`). Given, the Poisson weight is drawn
    per *event* and shared by its jets (event-level bootstrap: the two jets of an event are
    correlated); ``None`` draws one per jet (jet-level bootstrap, the earlier default).
    """
    n_boot = N_BOOT if n_boot is None else n_boot     # module value, set by --n-boot
    rng = np.random.default_rng(seed)
    if event is not None:
        event = np.asarray(event)
        ev_rep = rng.poisson(1.0, size=(n_boot, int(event.max()) + 1 if len(event) else 0))
    nb = n_boot + 1
    out = {name: {k: np.zeros((nb, NPT, NR)) for k in ("S2", "S3", "S2j", "S3j")}
           for name in levels}
    for name in levels:
        out[name]["W"] = np.zeros((nb, NPT))
        out[name]["WPT"] = np.zeros((nb, NPT))
    n = len(w)
    for lo in range(0, n, chunk):
        hi = min(lo + chunk, n)
        draw = (ev_rep[:, event[lo:hi]] if event is not None
                else rng.poisson(1.0, size=(n_boot, hi - lo)))
        rep = np.vstack([np.ones(hi - lo), draw]) * w[lo:hi]
        for name, (h2, h3, spt, jb, jpt) in levels.items():
            jbs = jb[lo:hi]
            with np.errstate(divide="ignore", invalid="ignore"):
                f = np.where(jpt[lo:hi] > 0, spt[lo:hi] / jpt[lo:hi], 0.0)
            for k in range(NPT):
                m = jbs == k
                if not m.any():
                    continue
                r = rep[:, m]
                a2, a3 = h2[lo:hi][m].astype(float), h3[lo:hi][m].astype(float)
                o = out[name]
                o["S2"][:, k] += r @ a2
                o["S3"][:, k] += r @ a3
                o["S2j"][:, k] += (r * f[m] ** 2) @ a2
                o["S3j"][:, k] += (r * f[m] ** 3) @ a3
                o["W"][:, k] += r.sum(1)
                o["WPT"][:, k] += r @ jpt[lo:hi][m]
    return out


def _save(path, acc, **extra):
    flat = {f"{lv}__{k}": v for lv, d in acc.items() for k, v in d.items()}
    np.savez(path, **flat, **extra)


def _load(path):
    d = np.load(path)
    acc: dict = {}
    for key in d.files:
        if "__" in key:
            lv, k = key.split("__")
            acc.setdefault(lv, {})[k] = d[key]
    extra = {k: d[k] for k in d.files if "__" not in k}
    return acc, extra


def load_model():
    """The calibrated simplified detector model of response_model.py (stage "model")."""
    m, c = RM_CACHE / "model.pkl", RM_CACHE / "calibration.pkl"
    if not (m.exists() and c.exists()):
        raise SystemExit("run `python src/response_model.py ... --stage model` first")
    with open(m, "rb") as f:
        merged = pickle.load(f)
    with open(c, "rb") as f:
        cal = pickle.load(f)
    merged["calibration"] = cal
    return merged, dm.Model(merged, eff_override=cal["eff"], fake_rate=cal["fake_rate"])


def _apply_model(model, g, gjb, rng, chunk=5000):
    out = []
    for lo in range(0, len(g), chunk):
        out.append(model.apply(g[lo:lo + chunk], gjb[lo:lo + chunk], rng))
    return ak.concatenate(out) if out else g[:0]


# ------------------------------------------------------------------------------ per sample
def _cache(mode, prefix, name):
    d = CACHE / (f"{mode}boot" if N_BOOT == 40 else f"{mode}boot{N_BOOT}")
    d.mkdir(parents=True, exist_ok=True)
    return d / f"{prefix}_{name}"


def sim_file(args):
    path, mode = args
    name = pathlib.Path(path).name
    out = _cache(mode, "sim", name)
    if out.exists():
        return str(out)
    _, model = load_model()
    d = np.load(path)
    g = _parts(d["g_n"], d["g_pt"], d["g_eta"], d["g_phi"], d["g_charge"])
    r = _parts(d["r_n"], d["r_pt"], d["r_eta"], d["r_phi"], d["r_charge"])
    gjb_model = U.jet_bin(d["gen_pt"], U.GEN_JET_EDGES)
    mr = _apply_model(model, g, gjb_model, np.random.default_rng(_seed(name, "e3c-model")))
    hg, hr, hm = level_hists(g), level_hists(r), level_hists(mr)
    bg, br = pt_bin(d["gen_pt"]), pt_bin(d["corr_pt"])
    levels = {"gen_g": (*hg, bg, d["gen_pt"]), "gen_r": (*hg, br, d["gen_pt"]),
              "reco_r": (*hr, br, d["corr_pt"]), "reco_g": (*hr, bg, d["corr_pt"]),
              "model_g": (*hm, bg, d["corr_pt"]), "model_r": (*hm, br, d["corr_pt"])}
    ev = event_index(d["event_key"]) if mode == "event" else None
    acc = accumulate(levels, d["weight"], _seed(name, "e3c-boot"), event=ev)
    _save(out, acc, orig_total_weight=float(d["orig_total_weight"]))
    return str(out)


def p8_file(args):
    path, with_model, mode = args
    name = pathlib.Path(path).name
    out = _cache(mode, "p8", name)
    if out.exists():
        return str(out)
    d = np.load(path)
    g = _parts(d["n_ch"], d["pt"], d["eta"], d["phi"], d["charge"])
    jpt = d["jet_pt"]
    levels = {}
    hg = level_hists(g)
    levels["gen_g"] = (*hg, pt_bin(jpt), jpt)
    if with_model:
        import response_model as RM
        merged, model = load_model()
        rng = np.random.default_rng(_seed(name, "e3c-model"))
        reco_pt = jpt * RM.sample_jet_ratio(merged, jpt, rng)
        mr = _apply_model(model, g, U.jet_bin(jpt, U.GEN_JET_EDGES), rng)
        levels["model_g"] = (*level_hists(mr), pt_bin(jpt), reco_pt)
        # quark / gluon jets (hard-parton tag of pythia_jets.py), for the pT dependence
        a = np.abs(d["flavour"])
        for lab, sel in (("gen_quark", (a >= 1) & (a <= 6)), ("gen_gluon", a == 21)):
            levels[lab] = (*hg, np.where(sel, pt_bin(jpt), -1), jpt)
    else:                                   # all-particle runs: charged subset as well
        ch = g[g.charge != 0]
        levels["ch_g"] = (*level_hists(ch), pt_bin(jpt), jpt)
    ev = event_index(d["jet_event"]) if mode == "event" else None
    acc = accumulate(levels, d["jet_w"], _seed(name, "e3c-boot"), event=ev)
    _save(out, acc)
    return str(out)


def data_file(args):
    path, mode = args
    name = pathlib.Path(path).name
    out = _cache(mode, "data", name)
    if out.exists():
        return str(out)
    d = np.load(path)
    r = _parts(d["r_n"], d["r_pt"], d["r_eta"], d["r_phi"], d["r_charge"])
    levels = {"reco_r": (*level_hists(r), pt_bin(d["corr_pt"]), d["corr_pt"])}
    ev = event_index(d["event_key"]) if mode == "event" else None
    acc = accumulate(levels, d["weight"], _seed(name, "e3c-boot"), event=ev)
    _save(out, acc)
    return str(out)


def merge(paths, scales=None):
    scales = scales or [1.0] * len(paths)
    tot: dict = {}
    for p, s in zip(paths, scales):
        acc, _ = _load(p)
        for lv, dd in acc.items():
            t = tot.setdefault(lv, {})
            for k, v in dd.items():
                t[k] = t[k] + v * s if k in t else v * s
    return tot


# ------------------------------------------------------------------------------ observables
def ratio(a, norm=""):
    """E3C/E2C per bin, (B, NPT, NR); norm "" (sum pT) or "j" (jet pT)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return a["S3" + norm] / a["S2" + norm]


def e2c_shape(a, key="S2"):
    """Unit-area shape in d log R_L over 1e-3..1 (B, NPT, NR)."""
    v = a[key] / DLOG
    area = (v * DLOG).sum(-1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        return v / area


def region_mask(lo, hi):
    return (CENTRES > lo) & (CENTRES < hi)


def region_stats(x):
    """Region means over bins of x (B, NPT, NR): (value, bootstrap error) each (NPT, n_regions)."""
    v = np.stack([np.nanmean(x[..., region_mask(lo, hi)], -1) for _, lo, hi in REGIONS], -1)
    return v[0], np.nanstd(v[1:], 0, ddof=1)


def region_abs(x):
    """Region mean over bins of |x| (nominal) and the mean per-bin bootstrap error, (NPT, n_reg)."""
    a = np.stack([np.nanmean(np.abs(x[0][..., region_mask(lo, hi)]), -1) for _, lo, hi in REGIONS],
                 -1)
    s = np.nanstd(x[1:], 0, ddof=1)
    e = np.stack([np.nanmean(s[..., region_mask(lo, hi)], -1) for _, lo, hi in REGIONS], -1)
    return a, e


def slope(r, rng=FIT_RANGE):
    """d(ratio) / d ln R_L fitted over ``rng``, per replica and pT bin -> (B, NPT).

    The slope of arXiv:2402.13864 ("Delta(E3C/E2C) / Delta log x_L"; at LL the ratio is
    approximately linear in alpha_s ln x_L). Weighted least squares with per-bin weights
    1/sigma^2 of the ratio (bootstrap), the same weights for every replica.
    """
    m = region_mask(*rng)
    x = np.log(CENTRES[m])
    y = r[..., m]
    sig = np.nanstd(y[1:], 0, ddof=1)                      # (NPT, nbins)
    out = np.zeros(r.shape[:2])
    for k in range(r.shape[1]):
        wt = 1 / np.where(sig[k] > 0, sig[k], np.inf) ** 2
        X = np.vstack([np.ones_like(x), x]).T
        A = X.T @ (X * wt[:, None])
        for b in range(r.shape[0]):
            out[b, k] = np.linalg.solve(A, X.T @ (wt * y[b, k]))[1]
    return out


def val_err(x):
    """(nominal, bootstrap sd) of an array with a leading replica axis."""
    return x[0], np.nanstd(x[1:], 0, ddof=1)


# ------------------------------------------------------------------------------ main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", nargs="+", default=[])
    ap.add_argument("--p8", nargs="+", default=[])
    ap.add_argument("--p8cr", nargs="*", default=[])
    ap.add_argument("--had", nargs="*", default=[])
    ap.add_argument("--nohad", nargs="*", default=[])
    ap.add_argument("--data-files", type=int, default=3)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--bootstrap", choices=("event", "jet"), default="event",
                    help="resample events (default) or jets; outputs of 'jet' get a _jetboot suffix")
    ap.add_argument("--n-boot", type=int, default=N_BOOT,
                    help="bootstrap replicas (default 40); other values get their own outputs")
    ap.add_argument("--compare-bootstraps", action="store_true",
                    help="only compare the event- and jet-bootstrap outputs (run both first)")
    args = ap.parse_args()
    globals()["N_BOOT"] = args.n_boot   # workers inherit it (fork start method, checked below)
    import multiprocessing
    if N_BOOT != 40 and multiprocessing.get_start_method() != "fork":
        raise SystemExit("--n-boot other than 40 needs the fork start method")
    tag = "" if N_BOOT == 40 else f"_b{N_BOOT}"
    if args.compare_bootstraps:
        compare_bootstraps(tag)
        return 0
    from analyze_mod_sim import _sim_files
    from response_model import _sim_path, slice_scales
    from sim_particles import CACHE as SC

    CACHE.mkdir(parents=True, exist_ok=True)
    files = _sim_files(args.files)
    data = [str(SC / (p.stem + ".npz")) for p in U._data_files(args.data_files)]
    print("[1/3] per-jet E2C/E3C, all samples ...", flush=True)
    with ProcessPoolExecutor(args.workers) as ex:
        m = args.bootstrap
        sim_c = list(ex.map(sim_file, [(_sim_path(f), m) for _, f in files]))
        p8_c = list(ex.map(p8_file, [(p, True, m) for p in args.p8]))
        cr_c = list(ex.map(p8_file, [(p, True, m) for p in args.p8cr]))
        had_c = list(ex.map(p8_file, [(p, False, m) for p in args.had]))
        noh_c = list(ex.map(p8_file, [(p, False, m) for p in args.nohad]))
        dat_c = list(ex.map(data_file, [(p, m) for p in data]))
    sc = slice_scales(files, [float(np.load(c)["orig_total_weight"]) for c in sim_c])
    A = {"sim": merge(sim_c, sc), "p8": merge(p8_c)}
    if cr_c:
        A["p8cr"] = merge(cr_c)
    if had_c:
        A["had"] = merge(had_c)
    if noh_c:
        A["nohad"] = merge(noh_c)
    A["data"] = merge(dat_c)
    print("[2/3] analysis ...", flush=True)
    summary = analyse(A)
    summary["inputs"] = {"files": args.files, "p8": args.p8, "p8cr": args.p8cr,
                         "had": args.had, "nohad": args.nohad, "data_files": args.data_files}
    sfx = ("" if args.bootstrap == "event" else "_jetboot") + tag
    summary["bootstrap"] = args.bootstrap
    _dump(summary, f"e3c_feasibility{sfx}.json")
    np.savez(REPO / "results" / "tables" / f"e3c_feasibility{sfx}.npz", edges=BINS,
             **{f"{s}__{lv}__{k}": v[0] for s, a in A.items() for lv, dd in a.items()
                for k, v in dd.items() if k.startswith("S") or k == "W"})
    print("[3/3] figures ...", flush=True)
    if args.bootstrap == "event" and not tag:   # figures: event bootstrap, 40 replicas
        plots(A, summary)
    return 0


def compare_bootstraps(tag=""):
    """Event- vs jet-bootstrap errors of the main quantities (from the two JSON outputs)."""
    t = REPO / "results" / "tables"
    ev = json.loads((t / f"e3c_feasibility{tag}.json").read_text())
    jt = json.loads((t / f"e3c_feasibility_jetboot{tag}.json").read_text())

    def get(d, path):
        for k in path:
            d = d[k]
        return np.asarray(d, float)

    items = []
    for g in ev["generator"]:
        items += [(f"generator {g}: ratio, region 0.05-0.4", ("generator", g, "regions_err"), 2),
                  (f"generator {g}: slope", ("generator", g, "slope_err"), None)]
    items += [("Pythia 8 quark jets: slope", ("flavour", "quark", "slope", 1), None),
              ("Pythia 8 gluon jets: slope", ("flavour", "gluon", "slope", 1), None),
              ("hadronisation: ratio had/parton, 0.05-0.4", ("hadronisation", "err"), 2),
              ("hadronisation: slope, hadron level", ("hadronisation", "slope_had", 1), None),
              ("hadronisation: slope, parton level", ("hadronisation", "slope_parton", 1), None),
              ("detector (reco bins): ratio, 0.05-0.4",
               ("detector", "reco-jet pT bins", "E3C/E2C", "regions_err"), 2),
              ("detector (reco bins): slope shift",
               ("detector", "reco-jet pT bins", "slope_shift", 1), None)]
    for lab in ("Pythia 8", "Pythia 8 CR off"):
        items += [(f"response model {lab}: E2C shape, 0.05-0.4",
                   ("response_model", "E2C shape", lab, "regions_err"), 2),
                  (f"response model {lab}: E3C/E2C, 0.05-0.4",
                   ("response_model", "E3C/E2C", lab, "regions_err"), 2),
                  (f"response model {lab}: slope correction",
                   ("response_model", "E3C/E2C", lab, "slope_correction", 1), None)]
    items += [("response model Pythia 6: slope correction",
               ("response_model", "E3C/E2C", "Pythia 6 slope correction", 1), None),
              ("data / SIM-reco: ratio, 0.05-0.4", ("data", "vs_sim_reco_err"), 2),
              ("data: slope (detector level)", ("data", "slope", 1), None),
              ("SIM-reco: slope", ("data", "slope_sim_reco", 1), None),
              ("data: slope, bin-by-bin corrected", ("data", "bbb_slope", 1), None)]
    out = {}
    print("  error(event bootstrap) / error(jet bootstrap), pT bins " + " / ".join(PT_LABELS))
    for lab, path, reg in items:
        e, j = get(ev, path), get(jt, path)
        if reg is not None:
            e, j = e[:, reg], j[:, reg]
        r = e / j
        out[lab] = {"event": e, "jet": j, "ratio": r}
        print(f"    {lab:58s} " + " ".join(f"{x:.2f}" for x in r)
              + "   (event: " + " ".join(f"{x:.2g}" for x in e) + ")")
    lr = np.log(np.concatenate([v["ratio"] for v in out.values()]))
    summ = {"geometric_mean": float(np.exp(lr.mean())),
            "geometric_mean_err": float(np.exp(lr.mean()) * lr.std(ddof=1) / np.sqrt(len(lr))),
            "spread_of_ln_ratio": float(lr.std(ddof=1)), "n": len(lr),
            "expected_spread_from_n_boot": float(np.sqrt(2 / (2 * (N_BOOT - 1))))}
    print(f"  all {summ['n']} entries: geometric mean of the error ratio {summ['geometric_mean']:.3f}"
          f" ± {summ['geometric_mean_err']:.3f}; spread of ln(ratio) {summ['spread_of_ln_ratio']:.3f}"
          f" (expected from {N_BOOT} replicas alone: {summ['expected_spread_from_n_boot']:.3f})")
    out["summary"] = summ
    out["run_to_run"] = run_to_run_check()
    _dump(out, f"e3c_bootstrap_comparison{tag}.json")
    return out


def run_to_run_check():
    """Are the bootstrap errors right? Spread of independent Pythia 8 runs vs their errors.

    Each nominal (and CR-off) run is an independent sample with its own event-bootstrap error.
    chi2 / ndf of the per-run slopes and region-0.05-0.4 ratios around their weighted mean
    should be about 1 if the errors are right.
    """
    out = {}
    d = CACHE / (f"eventboot" if N_BOOT == 40 else f"eventboot{N_BOOT}")
    for lab, pat in (("Pythia 8 nominal", "p8_nominal_s*.npz"), ("Pythia 8 CR off", "p8_croff_s*.npz")):
        files = sorted(d.glob(pat))
        if len(files) < 2:
            continue
        sl, rv = [], []
        for f in files:
            a = merge([f])["gen_g"]
            sl.append(val_err(slope(ratio(a))))
            rv.append(region_stats(ratio(a)))
        res = {}
        for q, vals in (("slope", [(v, e) for v, e in sl]),
                        ("ratio 0.05-0.4", [(v[:, 2], e[:, 2]) for v, e in rv])):
            v = np.array([x[0] for x in vals])
            e = np.array([x[1] for x in vals])
            w = 1 / e**2
            m = (w * v).sum(0) / w.sum(0)
            chi2 = (((v - m) / e) ** 2).sum(0)
            res[q] = {"chi2": chi2, "ndf": len(files) - 1, "chi2_ndf": chi2 / (len(files) - 1)}
        tot = sum(res[q]["chi2"].sum() for q in res)
        ndf = sum(res[q]["ndf"] * NPT for q in res)
        res["total_chi2_ndf"] = (float(tot), int(ndf))
        out[lab] = res
        print(f"  run-to-run ({len(files)} independent runs, {lab}): chi2/ndf per pT bin, slope "
              + " ".join(f"{x:.2f}" for x in res["slope"]["chi2_ndf"]) + "; ratio 0.05-0.4 "
              + " ".join(f"{x:.2f}" for x in res["ratio 0.05-0.4"]["chi2_ndf"])
              + f"; total {tot:.1f} / {ndf}")
    return out


def _fmt_rows(v, e, nd=3, pct=False):
    if pct:
        return " | ".join(" ".join(f"{100 * a:+.1f}±{100 * b:.1f}%" for a, b in zip(v[:, j], e[:, j]))
                          for j in range(v.shape[1]))
    return " | ".join(" ".join(f"{a:.{nd}f}±{b:.{nd}f}" for a, b in zip(v[:, j], e[:, j]))
                      for j in range(v.shape[1]))


def analyse(A):
    S: dict = {"regions": [r[0] for r in REGIONS], "pt_bins": PT_LABELS, "fit_range": FIT_RANGE}
    sim, p8 = A["sim"], A["p8"]

    # ---- 3. generator level: ratio, slope, pT dependence
    gen = {"Pythia 6 (SIM gen)": sim["gen_g"], "Pythia 8": p8["gen_g"]}
    if "p8cr" in A:
        gen["Pythia 8 CR off"] = A["p8cr"]["gen_g"]
    S["generator"] = {}
    print("  generator level, E3C/E2C (charged, pT > 1 GeV), region means "
          + " | ".join(r[0] for r in REGIONS) + ", pT bins " + " / ".join(PT_LABELS))
    for lab, a in gen.items():
        r = ratio(a)
        v, e = region_stats(r)
        sl, sle = val_err(slope(r))
        mpt = a["WPT"][0] / a["W"][0]
        S["generator"][lab] = {"ratio": r[0], "ratio_err": np.nanstd(r[1:], 0, ddof=1),
                               "regions": v, "regions_err": e, "slope": sl, "slope_err": sle,
                               "mean_pt": mpt}
        print(f"    {lab:20s} ratio {_fmt_rows(v, e)}")
        print(f"    {'':20s} slope d(E3C/E2C)/d ln R_L in {FIT_RANGE}: "
              + " ".join(f"{a_:.4f}±{b_:.4f}" for a_, b_ in zip(sl, sle))
              + "; <pT> " + " ".join(f"{x:.0f}" for x in mpt))
    # quark / gluon jets separately (Pythia 8): is the fall of the slope with pT the coupling
    # or the changing quark/gluon mix?
    S["flavour"] = {}
    for fl in ("quark", "gluon"):
        a = p8[f"gen_{fl}"]
        sl = val_err(slope(ratio(a)))
        S["flavour"][fl] = {"slope": sl, "fraction": a["W"][0] / p8["gen_g"]["W"][0]}
        print(f"    Pythia 8 {fl} jets: slope " + " ".join(f"{x:.4f}±{y:.4f}" for x, y in zip(*sl))
              + "; jet fraction " + " ".join(f"{x:.3f}" for x in S["flavour"][fl]["fraction"]))
    # hadronisation on/off (all particles) and charged vs all
    if "had" in A and "nohad" in A:
        rh, rp = ratio(A["had"]["gen_g"]), ratio(A["nohad"]["gen_g"])
        rc = ratio(A["had"]["ch_g"])
        sh_h, sh_p = e2c_shape(A["had"]["gen_g"]), e2c_shape(A["nohad"]["gen_g"])
        # independent samples: replica b of one combined with replica b of the other is an
        # independent draw of both, so the spread of the quotient is its error
        q = rh / rp - 1
        qe = e2c_shape(A["had"]["gen_g"]) / e2c_shape(A["nohad"]["gen_g"]) - 1
        v, e = region_stats(q)
        v2, e2 = region_stats(qe)
        slh, slp = val_err(slope(rh)), val_err(slope(rp))
        S["hadronisation"] = {"ratio_had_over_parton_minus1": v, "err": e,
                              "e2c_shape_had_over_parton_minus1": v2, "e2c_err": e2,
                              "slope_had": slh, "slope_parton": slp,
                              "ratio_had": rh[0], "ratio_parton": rp[0],
                              "ratio_had_err": np.nanstd(rh[1:], 0, ddof=1),
                              "ratio_parton_err": np.nanstd(rp[1:], 0, ddof=1),
                              "ratio_charged": rc[0], "slope_charged": val_err(slope(rc)),
                              "e2c_had": sh_h[0], "e2c_parton": sh_p[0]}
        print("  hadronisation (Pythia 8, all particles pT > 1 GeV): hadron/parton - 1, "
              "E3C/E2C: " + _fmt_rows(v, e, pct=True))
        print("                                                     E2C shape: "
              + _fmt_rows(v2, e2, pct=True))
        print("    slope hadron " + " ".join(f"{a:.4f}±{b:.4f}" for a, b in zip(*slh))
              + "; parton " + " ".join(f"{a:.4f}±{b:.4f}" for a, b in zip(*slp)))

    # ---- 4. detector correction on the same SIM jets (GEANT4)
    S["detector"] = {}
    print("  detector correction, MOD SIM same jets: reco/gen - 1, region means")
    for binning, gl, rl in (("reco-jet pT bins", "gen_r", "reco_r"),
                            ("GEN-jet pT bins", "gen_g", "reco_g")):
        out = {}
        for obs, f in (("E2C shape", lambda a: e2c_shape(a)),
                       ("E3C shape", lambda a: e2c_shape(a, "S3")),
                       ("E3C/E2C", lambda a: ratio(a)),
                       ("E3C/E2C, jet-pT normaliser", lambda a: ratio(a, "j"))):
            c = f(sim[rl]) / f(sim[gl]) - 1
            v, e = region_stats(c)
            ab, abe = region_abs(c)
            out[obs] = {"per_bin": c[0], "per_bin_err": np.nanstd(c[1:], 0, ddof=1),
                        "regions": v, "regions_err": e, "abs": ab, "abs_noise": abe}
            print(f"    [{binning}] {obs:28s} {_fmt_rows(v, e, pct=True)}")
        sg, sr = slope(ratio(sim[gl])), slope(ratio(sim[rl]))
        out["slope_shift"] = val_err(sr - sg)
        print(f"    [{binning}] slope reco - gen: " + " ".join(
            f"{a:+.4f}±{b:.4f}" for a, b in zip(*out['slope_shift'])))
        S["detector"][binning] = out

    # ---- 4b. the simplified model on Pythia 6 against GEANT4 (same jets, GEN-jet pT bins)
    S["model_vs_geant"] = {}
    for obs, f in (("E2C shape", lambda a: e2c_shape(a)), ("E3C/E2C", lambda a: ratio(a))):
        c = f(sim["model_g"]) / f(sim["reco_g"]) - 1
        v, e = region_stats(c)
        S["model_vs_geant"][obs] = {"regions": v, "regions_err": e, "per_bin": c[0]}
        print(f"  model / GEANT4 - 1 on SIM (GEN bins), {obs:10s} {_fmt_rows(v, e, pct=True)}")

    # ---- 5. response-model dependence: correction factor with the model held fixed
    S["response_model"] = {}
    alts = {"Pythia 8": p8}
    if "p8cr" in A:
        alts["Pythia 8 CR off"] = A["p8cr"]
    print("  response-model dependence: C(generator)/C(Pythia 6) - 1, C = (gen + model)/gen, "
          "GEN-jet pT bins")
    for obs, f in (("E2C shape", lambda a: e2c_shape(a)),
                   ("E3C shape", lambda a: e2c_shape(a, "S3")),
                   ("E3C/E2C", lambda a: ratio(a)),
                   ("E3C/E2C, jet-pT normaliser", lambda a: ratio(a, "j"))):
        c6 = f(sim["model_g"]) / f(sim["gen_g"])
        S["response_model"].setdefault(obs, {})
        v6, e6 = region_stats(c6 - 1)
        S["response_model"][obs]["Pythia 6 correction"] = {"regions": v6, "regions_err": e6,
                                                           "per_bin": c6[0] - 1}
        print(f"    {obs:28s} Pythia 6 + model, C - 1: {_fmt_rows(v6, e6, pct=True)}")
        for lab, a in alts.items():
            cx = f(a["model_g"]) / f(a["gen_g"])
            d = cx / c6 - 1               # independent samples: replica b of each, independent
            v, e = region_stats(d)
            ab, abe = region_abs(d)
            sx = val_err(slope(f(a["model_g"])) - slope(f(a["gen_g"]))) if "E3C/E2C" in obs \
                else None
            S["response_model"][obs][lab] = {"regions": v, "regions_err": e, "abs": ab,
                                             "abs_noise": abe, "per_bin": d[0],
                                             "per_bin_err": np.nanstd(d[1:], 0, ddof=1),
                                             "slope_correction": sx}
            print(f"    {obs:28s} {lab:16s} {_fmt_rows(v, e, pct=True)}")
            print(f"    {'':28s} {'':16s} mean |shift| per bin " + " | ".join(
                " ".join(f"{100 * x:.1f}" for x in ab[:, j]) for j in range(3))
                  + "% (per-bin noise " + " | ".join(
                " ".join(f"{100 * x:.1f}" for x in abe[:, j]) for j in range(3)) + "%)")
        if "E3C/E2C" in obs:
            s6 = val_err(slope(f(sim["model_g"])) - slope(f(sim["gen_g"])))
            S["response_model"][obs]["Pythia 6 slope correction"] = s6
            print(f"    {'':28s} slope correction (model - gen): Pythia 6 " + " ".join(
                f"{a:+.4f}±{b:.4f}" for a, b in zip(*s6)) + "; " + "; ".join(
                f"{lab} " + " ".join(f"{a:+.4f}±{b:.4f}" for a, b in
                                     zip(*S['response_model'][obs][lab]['slope_correction']))
                for lab in alts))

    # ---- 6. data vs Pythia 6 SIM-reco, and a bin-by-bin corrected ratio
    dat = A["data"]["reco_r"]
    rd, rs = ratio(dat), ratio(sim["reco_r"])
    q = rd / rs - 1
    v, e = region_stats(q)
    qe = e2c_shape(dat) / e2c_shape(sim["reco_r"]) - 1
    v2, e2 = region_stats(qe)
    corr = rd * (ratio(sim["gen_g"]) / ratio(sim["reco_r"]))     # bin-by-bin, gen-bin target
    S["data"] = {"ratio": rd[0], "ratio_err": np.nanstd(rd[1:], 0, ddof=1),
                 "vs_sim_reco": v, "vs_sim_reco_err": e, "e2c_vs_sim_reco": v2,
                 "e2c_vs_sim_reco_err": e2, "slope": val_err(slope(rd)),
                 "slope_sim_reco": val_err(slope(rs)),
                 "bbb_corrected": corr[0], "bbb_corrected_err": np.nanstd(corr[1:], 0, ddof=1),
                 "bbb_slope": val_err(slope(corr)),
                 "n_jets_weight": dat["W"][0], "mean_pt": dat["WPT"][0] / dat["W"][0]}
    for lab, a in gen.items():
        z = corr / ratio(a)[0] - 1
        S["data"][f"bbb_vs_{lab}"] = region_stats(z)
    print("  data / Pythia 6 SIM-reco - 1, E3C/E2C: " + _fmt_rows(v, e, pct=True))
    print("                                 E2C shape: " + _fmt_rows(v2, e2, pct=True))
    print("  data slope " + " ".join(f"{a:.4f}±{b:.4f}" for a, b in zip(*S['data']['slope']))
          + "; SIM-reco " + " ".join(f"{a:.4f}±{b:.4f}" for a, b in zip(*S['data']['slope_sim_reco']))
          + "; bin-by-bin corrected " + " ".join(f"{a:.4f}±{b:.4f}" for a, b in
                                                   zip(*S['data']['bbb_slope'])))
    for lab in gen:
        vv, ee = S["data"][f"bbb_vs_{lab}"]
        print(f"  corrected data / {lab} - 1: " + _fmt_rows(vv, ee, pct=True))
    return S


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


def plots(A, S):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from jeteec import plot as plot_mod
    plot_mod.use_style("CMS")
    c = CENTRES
    cols = ["C0", "C1", "C2", "C3"]

    # ---------------- figure 1: generator level
    fig, axs = plt.subplots(1, 3, figsize=(21, 6.4))
    ax = axs[0]
    for k in range(NPT):
        g6 = S["generator"]["Pythia 6 (SIM gen)"]
        g8 = S["generator"]["Pythia 8"]
        ax.plot(c, g6["ratio"][k], color=cols[k], label=f"Pythia 6, {PT_LABELS[k]} GeV")
        ax.errorbar(c, g8["ratio"][k], yerr=g8["ratio_err"][k], fmt="o", ms=3, color=cols[k],
                    mfc="none", lw=0.8)
    ax.plot([], [], "o", mfc="none", color="k", label="Pythia 8 (points)")
    ax.axvspan(*FIT_RANGE, color="0.9", zorder=0)
    ax.set_xscale("log")
    ax.set_ylim(0.6, 1.8)
    ax.set_xlabel(r"$R_L$")
    ax.set_ylabel("E3C / E2C (charged, $p_T$ > 1 GeV)", fontsize=15)
    ax.set_title("(a) generator level, per jet-pT bin", fontsize=13)
    ax.legend(fontsize=9, loc="upper left")
    ax = axs[1]
    x = np.array([np.mean(PT_EDGES[i:i + 2]) for i in range(NPT)])
    for i, (lab, g) in enumerate(S["generator"].items()):
        ax.errorbar(g["mean_pt"] + 8 * i, g["slope"], yerr=g["slope_err"], fmt="os^"[i],
                    color=f"C{i}", capsize=3, label=lab)
    if "hadronisation" in S:
        h = S["hadronisation"]
        ax.errorbar(x + 24, h["slope_parton"][0], yerr=h["slope_parton"][1], fmt="D",
                    mfc="none", color="C4", capsize=3, label="Pythia 8, parton level (all)")
        ax.errorbar(x + 32, h["slope_had"][0], yerr=h["slope_had"][1], fmt="D", color="C4",
                    capsize=3, label="Pythia 8, hadron level (all)")
    ax.set_xlabel("jet pT [GeV]")
    ax.set_ylabel(r"slope d(E3C/E2C) / d ln $R_L$, " + f"{FIT_RANGE[0]}-{FIT_RANGE[1]}",
                  fontsize=14)
    ax.set_title("(b) slope in the perturbative region", fontsize=13)
    ax.legend(fontsize=9)
    ax = axs[2]
    if "hadronisation" in S:
        h = S["hadronisation"]
        for k in (0, 3):
            ax.plot(c, h["ratio_had"][k] / h["ratio_parton"][k], color=cols[k],
                    label=f"E3C/E2C, {PT_LABELS[k]} GeV")
            ax.plot(c, h["e2c_had"][k] / h["e2c_parton"][k], color=cols[k], ls=":",
                    label=f"E2C shape, {PT_LABELS[k]} GeV")
        ax.axhline(1, color="0.5", lw=0.8)
        ax.axvspan(*FIT_RANGE, color="0.9", zorder=0)
    ax.set_xscale("log")
    ax.set_ylim(0.5, 1.5)
    ax.set_xlabel(r"$R_L$")
    ax.set_ylabel("hadron level / parton level", fontsize=15)
    ax.set_title("(c) Pythia 8, all particles pT > 1 GeV: hadronisation", fontsize=13)
    ax.legend(fontsize=9, loc="upper left")
    fig.tight_layout()
    p = REPO / "results" / "figures" / "eec_e3c_generator.png"
    plot_mod.save(fig, str(p))
    plt.close(fig)
    print(f"      -> {p.relative_to(REPO)}")

    # ---------------- figure 2: detector and response model
    fig, axs = plt.subplots(1, 3, figsize=(21, 6.4))
    ax = axs[0]
    det = S["detector"]["reco-jet pT bins"]
    for k in (0, 3):
        ax.plot(c, 1 + det["E2C shape"]["per_bin"][k], color=cols[k], ls=":",
                label=f"E2C shape, {PT_LABELS[k]} GeV")
        ax.errorbar(c, 1 + det["E3C/E2C"]["per_bin"][k], yerr=det["E3C/E2C"]["per_bin_err"][k],
                    color=cols[k], lw=1.2, label=f"E3C/E2C, {PT_LABELS[k]} GeV")
    ax.axhline(1, color="0.5", lw=0.8)
    ax.axvspan(*FIT_RANGE, color="0.9", zorder=0)
    ax.set_xscale("log")
    ax.set_ylim(0.3, 1.6)
    ax.set_xlabel(r"$R_L$")
    ax.set_ylabel("SIM-reco / SIM-gen (same jets)", fontsize=15)
    ax.set_title("(a) detector effect, Pythia 6 + GEANT4", fontsize=13)
    ax.legend(fontsize=9, loc="lower right")
    ax = axs[1]
    rm = S["response_model"]
    for k in (0, 3):
        for obs, ls in (("E2C shape", ":"), ("E3C/E2C", "-")):
            d = rm[obs]["Pythia 8"]
            if ls == "-":
                ax.errorbar(c, 1 + d["per_bin"][k], yerr=d["per_bin_err"][k], color=cols[k],
                            lw=1.2, label=f"{obs}, {PT_LABELS[k]} GeV")
            else:
                ax.plot(c, 1 + d["per_bin"][k], color=cols[k], ls=ls,
                        label=f"{obs}, {PT_LABELS[k]} GeV")
    ax.axhline(1, color="0.5", lw=0.8)
    ax.axvspan(*FIT_RANGE, color="0.9", zorder=0)
    ax.set_xscale("log")
    ax.set_ylim(0.85, 1.15)
    ax.set_xlabel(r"$R_L$")
    ax.set_ylabel("C(Pythia 8) / C(Pythia 6), C = (gen + model) / gen", fontsize=13)
    ax.set_title("(b) generator dependence of the correction (model fixed)", fontsize=12)
    ax.legend(fontsize=9, loc="upper left")
    ax = axs[2]
    dd = S["data"]
    for k in range(NPT):
        ax.errorbar(c, dd["ratio"][k], yerr=dd["ratio_err"][k], fmt="o", ms=3, color=cols[k],
                    label=f"data, {PT_LABELS[k]} GeV")
        ax.plot(c, ratio(A["sim"]["reco_r"])[0][k], color=cols[k], lw=1)
    ax.plot([], [], color="k", lw=1, label="Pythia 6 SIM-reco")
    ax.axvspan(*FIT_RANGE, color="0.9", zorder=0)
    ax.set_xscale("log")
    ax.set_ylim(0.6, 1.8)
    ax.set_xlabel(r"$R_L$")
    ax.set_ylabel("E3C / E2C, detector level", fontsize=15)
    ax.set_title("(c) CMS 2011A data vs Pythia 6 + GEANT4", fontsize=13)
    ax.legend(fontsize=9, loc="upper left")
    fig.tight_layout()
    p = REPO / "results" / "figures" / "eec_e3c_detector.png"
    plot_mod.save(fig, str(p))
    plt.close(fig)
    print(f"      -> {p.relative_to(REPO)}")


if __name__ == "__main__":
    raise SystemExit(main())
