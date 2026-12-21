"""2D unfolding of the charged E2C and E3C (jet pT x R_L) and closure of the E3C/E2C slope.

docs/e3c_feasibility.md found that a bin-by-bin correction suffices for the *values* of the
E3C/E2C ratio, but that the detector tilts its *slope* d(E3C/E2C)/d ln R_L by 11-25%. This
script unfolds E2C and E3C separately with D'Agostini (the method of unfold_mod.py), forms the
ratio from the unfolded distributions, and tests whether the slope closes.

Observable: charged particles pT > 1 GeV (reco: PFCs after CHS), z normalised to the scalar pT
sum of those particles, contact terms included (:mod:`jeteec.e3c`). 50 log R_L bins in
1e-3..1; reco jet bins = the four analysis bins + overflow, gen jet bins = underflow + four +
overflow (unfold_mod.py). The ratio in a gen jet bin is unfolded E3C / unfolded E2C: both are
sums over the same jets, so the number of jets cancels.

Responses (each with 20 random sub-samples per jet, for closure and response statistics):
  geant -- MOD SIM: GEN vs GEANT4 reco (the nominal response);
  p6m   -- MOD SIM: GEN vs GEN + simplified detector model (jeteec.detmodel);
  p8m   -- Pythia 8 nominal + model;  p8cr -- Pythia 8 colour reconnection off + model.
E2C: jeteec.matching.pair_response. E3C: jeteec.e3c.triplet_response (same matching).

Tests:
  1. split closure: response from 10 of the 20 SIM sub-samples, pseudo-data = reco of the other
     10, compared with their truth (30 random splits), for n = 1..6 iterations;
  2. stress / model closure: pseudo-data from one generator + model unfolded with the response
     of another (truths differ in slope by 7-12%): p8m and p8cr data with the p6m response, and
     p6m data with the p8m response;
  3. the data: iterations by the stopping rule of unfold_mod.py, statistical errors from an
     event-level bootstrap of the data and from resampling the response sub-samples, the
     response-model shift (data unfolded with p8m / p8cr instead of p6m, common p6m prior), and
     a comparison with the bin-by-bin result of e3c_feasibility.py.

Usage (inputs as in docs/e3c_feasibility.md; per-file results cached in data/interim/unfold_e3c/):
  python src/unfold_e3c.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
      SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s22*.npz \
      --p8cr data/interim/pythia_jets/croff_s32*.npz --data-files 3 --workers 3
Output: results/tables/unfold_e3c.json, results/figures/eec_e3c_unfolded.png
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import unfold_mod as U  # noqa: E402
from jeteec import e3c, matching  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
CACHE = REPO / "data" / "interim" / "unfold_e3c"
NR = U.NR
CENTRES = U.CENTRES
PT_LABELS = E.PT_LABELS
FIT_RANGE = E.FIT_RANGE
REGIONS = E.REGIONS
N_ITER_MAX = 8
N_SPLITS = 30
N_BOOT_DATA = 100
N_BOOT_RESP = 50
SEED = 2026


# ------------------------------------------------------------------------------ responses
def _responses(g, r, gjb, rjb, w, grp, prefix):
    g1, r1 = g[g.pt > U.PT_MIN], r[r.pt > U.PT_MIN]
    out = {}
    for obs, f in (("e2", matching.pair_response), ("e3", e3c.triplet_response)):
        res = f(g1, r1, gjb, rjb, w, grp, U.N_GROUPS, U.BINS, U.N_GEN_JET, U.N_RECO_JET,
                U.MAX_DR)
        for k, a in res.items():
            out[f"{obs}_{prefix}_{k}"] = a
    return out


def _add(acc, res):
    for k, a in res.items():
        acc[k] = acc[k] + a if k in acc else a


def sim_file(path, chunk=5000):
    name = pathlib.Path(path).name
    out = CACHE / f"sim_{name}"
    if out.exists():
        return str(out)
    CACHE.mkdir(parents=True, exist_ok=True)
    _, model = E.load_model()
    d = np.load(path)
    g = E._parts(d["g_n"], d["g_pt"], d["g_eta"], d["g_phi"], d["g_charge"])
    r = E._parts(d["r_n"], d["r_pt"], d["r_eta"], d["r_phi"], d["r_charge"])
    gjb = U.jet_bin(d["gen_pt"], U.GEN_JET_EDGES)
    rjb = U.jet_bin(d["corr_pt"], U.RECO_JET_EDGES)
    # the same modelled reco as e3c_feasibility.py (same seed, same chunking)
    mr = E._apply_model(model, g, gjb, np.random.default_rng(E._seed(name, "e3c-model")))
    acc: dict = {}
    for lo in range(0, len(gjb), chunk):
        s = slice(lo, lo + chunk)
        for prefix, reco in (("geant", r), ("p6m", mr)):
            _add(acc, _responses(g[s], reco[s], gjb[s], rjb[s], d["weight"][s], d["group"][s],
                                 prefix))
    np.savez(out, orig_total_weight=float(d["orig_total_weight"]), **acc)
    return str(out)


def p8_file(args, chunk=5000):
    path, label = args
    name = pathlib.Path(path).name
    out = CACHE / f"{label}_{name}"
    if out.exists():
        return str(out)
    CACHE.mkdir(parents=True, exist_ok=True)
    import response_model as RM
    merged, model = E.load_model()
    d = np.load(path)
    g = E._parts(d["n_ch"], d["pt"], d["eta"], d["phi"], d["charge"])
    jpt = d["jet_pt"]
    rng = np.random.default_rng(E._seed(name, "e3c-model"))       # as in e3c_feasibility.py
    reco_pt = jpt * RM.sample_jet_ratio(merged, jpt, rng)
    gjb = U.jet_bin(jpt, U.GEN_JET_EDGES)
    mr = E._apply_model(model, g, gjb, rng)
    rjb = U.jet_bin(reco_pt, U.RECO_JET_EDGES)
    grp = np.random.default_rng(E._seed(name, "unfold-e3c-groups")).integers(0, U.N_GROUPS, len(jpt))
    acc: dict = {}
    for lo in range(0, len(jpt), chunk):
        s = slice(lo, lo + chunk)
        _add(acc, _responses(g[s], mr[s], gjb[s], rjb[s], d["jet_w"][s], grp[s], label))
    np.savez(out, **acc)
    return str(out)


def data_file(path):
    """Per-jet reco E2C/E3C histograms of one data file (charged PFCs after CHS, pT > 1 GeV)."""
    name = pathlib.Path(path).name
    out = CACHE / f"data_{name}"
    if out.exists():
        return str(out)
    CACHE.mkdir(parents=True, exist_ok=True)
    d = np.load(path)
    r = E._parts(d["r_n"], d["r_pt"], d["r_eta"], d["r_phi"], d["r_charge"])
    h2, h3, _ = E.level_hists(r)
    np.savez(out, H2=h2, H3=h3, corr_pt=d["corr_pt"], weight=d["weight"],
             event=E.event_index(d["event_key"]))
    return str(out)


# ------------------------------------------------------------------------------ helpers
def gen_view(t):
    """Flat gen histogram -> (4, NR), the reported gen jet bins (375-450 ... 700-1000)."""
    return np.asarray(t, float).reshape(U.N_GEN_JET, NR)[list(U.GEN_REPORT)]


def reco_view(r):
    return np.asarray(r, float).reshape(U.N_RECO_JET, NR)[:4]


def ratio_of(t3, t2, view=gen_view):
    with np.errstate(divide="ignore", invalid="ignore"):
        return view(t3) / view(t2)


def e2c_shape(t2, view=gen_view):
    v = view(t2) / U.DLOG
    return v / (v * U.DLOG).sum(-1, keepdims=True)


def region_means(x):
    """(..., 4, NR) -> (..., 4, n_regions) mean over bins with centre in each region."""
    return np.stack([np.nanmean(x[..., (CENTRES > lo) & (CENTRES < hi)], -1)
                     for _, lo, hi in REGIONS], -1)


def slope_fit(r, sig):
    """d(ratio)/d ln R_L over FIT_RANGE, weights 1/sig^2 per bin. r: (..., 4, NR)."""
    m = (CENTRES > FIT_RANGE[0]) & (CENTRES < FIT_RANGE[1])
    x = np.log(CENTRES[m])
    X = np.vstack([np.ones_like(x), x]).T
    r = np.asarray(r)
    out = np.zeros(r.shape[:-1])
    for k in range(r.shape[-2]):
        wt = 1 / sig[k, m] ** 2
        A = np.linalg.solve(X.T @ (X * wt[:, None]), (X * wt[:, None]).T)   # (2, nbins)
        out[..., k] = (r[..., k, :][..., m] @ A.T)[..., 1]
    return out


class Pair:
    """E2C and E3C responses of one variant (optionally a subset of sub-samples)."""

    def __init__(self, S, v, groups=None):
        self.r2 = U.Response(S, f"e2_{v}", groups)
        self.r3 = U.Response(S, f"e3_{v}", groups)

    def unfold(self, d2, d3, n, prior2=None, prior3=None, return_all=False):
        a = self.r2.unfold(d2, n, prior=prior2, return_all=return_all)
        b = self.r3.unfold(d3, n, prior=prior3, return_all=return_all)
        if return_all:
            return a[1], b[1]                  # (n, n_gen) each, iterations 1..n
        return a, b


# ------------------------------------------------------------------------------ main
def load(args):
    """Responses (cached per file), merged with the SIM slice weights, and the data histograms.

    Returns (SIM files, SIM slice scales, merged responses S, data D, response variants).
    """
    from analyze_mod_sim import _sim_files
    from response_model import _sim_path, slice_scales
    from sim_particles import CACHE as SC

    files = _sim_files(args.files)
    with ProcessPoolExecutor(args.workers) as ex:
        sim_c = list(ex.map(sim_file, [_sim_path(f) for _, f in files]))
        p8_c = list(ex.map(p8_file, [(p, "p8m") for p in args.p8]))
        cr_c = list(ex.map(p8_file, [(p, "p8cr") for p in args.p8cr]))
        dat_c = list(ex.map(data_file, [str(SC / (p.stem + ".npz"))
                                        for p in U._data_files(args.data_files)]))
    sc = slice_scales(files, [float(np.load(c)["orig_total_weight"]) for c in sim_c])
    S: dict = {}
    for c, s in zip(sim_c, sc):
        _add(S, {k: v * s for k, v in np.load(c).items() if k != "orig_total_weight"})
    for c in p8_c + cr_c:
        _add(S, dict(np.load(c)))
    D = {k: np.concatenate([np.load(c)[k] for c in dat_c]) for k in
         ("H2", "H3", "corr_pt", "weight")}
    ev, off = [], 0
    for c in dat_c:                        # event index unique over files
        e = np.load(c)["event"]
        ev.append(e + off)
        off += int(e.max()) + 1
    D["event"] = np.concatenate(ev)
    D["H_2"], D["H_3"] = D.pop("H2"), D.pop("H3")        # names read by unfold_mod.data_hist
    variants = ["geant", "p6m", "p8m"] + (["p8cr"] if cr_c else [])
    return files, sc, S, D, variants


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", nargs="+", required=True)
    ap.add_argument("--p8", nargs="+", required=True)
    ap.add_argument("--p8cr", nargs="*", default=[])
    ap.add_argument("--data-files", type=int, default=3)
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    print("[1/4] responses (E2C pairs, E3C triplets) and data histograms ...", flush=True)
    files, sc, S, D, variants = load(args)
    summary = {"inputs": vars(args), "fit_range": FIT_RANGE, "pt_bins": PT_LABELS,
               "regions": [r[0] for r in REGIONS]}
    rng = np.random.default_rng(SEED)

    print("[2/4] data: unfolding, iterations, bootstrap ...", flush=True)
    d2, d3 = U.data_hist(D, "2"), U.data_hist(D, "3")
    db2, db3 = event_boot(D, N_BOOT_DATA, rng)
    nom = Pair(S, "geant")
    t2_all, t3_all = nom.unfold(d2, d3, N_ITER_MAX, return_all=True)
    b_all = [nom.unfold(a, b, N_ITER_MAX, return_all=True) for a, b in zip(db2, db3)]
    b2_all = np.array([x[0] for x in b_all])
    b3_all = np.array([x[1] for x in b_all])
    n2, rows2 = U.choose_iterations(t2_all, b2_all, N_ITER_MAX)
    n3, rows3 = U.choose_iterations(t3_all, b3_all, N_ITER_MAX)
    n_nom = max(n2, n3)
    print(f"      stopping rule: n = {n2} (E2C), {n3} (E3C); nominal n = {n_nom} for both")
    rat = np.array([ratio_of(t3_all[n - 1], t2_all[n - 1]) for n in range(1, N_ITER_MAX + 1)])
    rat_b = np.array([[ratio_of(b3[n - 1], b2[n - 1]) for n in range(1, N_ITER_MAX + 1)]
                      for b2, b3 in zip(b2_all, b3_all)])          # (B, n, 4, NR)
    sig = np.nanstd(rat_b[:, n_nom - 1], 0, ddof=1)               # fit weights (data stat)
    sl_n = slope_fit(rat, sig)                                     # (n, 4)
    sl_b = slope_fit(rat_b, sig)                                   # (B, n, 4)
    data = {"n_rule_e2c": n2, "n_rule_e3c": n3, "n_nominal": n_nom,
            "iter_rows_e2c": rows2[:6], "iter_rows_e3c": rows3[:6],
            "ratio": rat[n_nom - 1], "ratio_stat": sig,
            "slope_vs_n": sl_n, "slope_stat_vs_n": np.nanstd(sl_b, 0, ddof=1),
            "regions": region_means(rat[n_nom - 1]),
            "regions_stat": np.nanstd(region_means(rat_b[:, n_nom - 1]), 0, ddof=1)}
    # response statistics: resample the 20 sub-samples of the nominal response
    rs = []
    for _ in range(N_BOOT_RESP):
        g = rng.choice(U.N_GROUPS, size=U.N_GROUPS)
        a, b = Pair(S, "geant", g).unfold(d2, d3, n_nom)
        rs.append(ratio_of(b, a))
    rs = np.array(rs)
    data["ratio_resp_stat"] = np.nanstd(rs, 0, ddof=1)
    data["slope_resp_stat"] = np.nanstd(slope_fit(rs, sig), 0, ddof=1)
    data["regions_resp_stat"] = np.nanstd(region_means(rs), 0, ddof=1)
    # bin-by-bin with the same response (gen-bin truth over reco-bin reco, k <-> k)
    T2, T3 = S["e2_geant_T"].sum(0), S["e3_geant_T"].sum(0)
    R2, R3 = S["e2_geant_R"].sum(0), S["e3_geant_R"].sum(0)
    bbb = ratio_of(d3, d2, reco_view) * ratio_of(T3, T2) / ratio_of(R3, R2, reco_view)
    data["bbb_ratio"] = bbb
    data["bbb_slope"] = slope_fit(bbb, sig)
    data["bbb_regions"] = region_means(bbb)
    # response-model shift: p8m / p8cr responses vs p6m, common prior (p6m truth)
    prior2, prior3 = S["e2_p6m_T"].sum(0), S["e3_p6m_T"].sum(0)
    unf = {}
    for v in variants:
        a, b = Pair(S, v).unfold(d2, d3, n_nom, prior2=None if v == "geant" else prior2,
                                 prior3=None if v == "geant" else prior3)
        unf[v] = ratio_of(b, a)
    data["unfolded_with"] = {v: {"ratio": unf[v], "slope": slope_fit(unf[v], sig),
                                 "regions": region_means(unf[v])} for v in variants}
    rm_shift = {v: {"slope": slope_fit(unf[v], sig) - slope_fit(unf["p6m"], sig),
                    "regions": region_means(unf[v] / unf["p6m"] - 1)}
                for v in variants if v.startswith("p8")}
    data["response_model_shift"] = rm_shift
    summary["data"] = data
    _print_data(data, n_nom, variants)

    print("[3/4] closure tests ...", flush=True)
    summary["split_closure"] = split_closure(S, sig, rng)
    summary["stress"] = stress_closure(S, sig, variants)
    summary["truth"] = {v: {"ratio": ratio_of(S[f"e3_{v}_T"].sum(0), S[f"e2_{v}_T"].sum(0)),
                            "slope": slope_fit(ratio_of(S[f"e3_{v}_T"].sum(0),
                                                        S[f"e2_{v}_T"].sum(0)), sig)}
                        for v in variants}
    _dump(summary, "unfold_e3c.json")
    print("[4/4] figure ...", flush=True)
    plot(summary, n_nom)
    return 0


def event_boot(D, n_boot, rng, chunk=20000):
    """Poisson(1) per *event* replicas of the reco E2C and E3C data histograms."""
    rjb = U.jet_bin(D["corr_pt"], U.RECO_JET_EDGES)
    pw = rng.poisson(1.0, size=(n_boot, int(D["event"].max()) + 1))
    out = {k: np.zeros((n_boot, U.N_RECO_JET, NR)) for k in ("H_2", "H_3")}
    for lo in range(0, len(rjb), chunk):
        hi = min(lo + chunk, len(rjb))
        p = pw[:, D["event"][lo:hi]] * D["weight"][lo:hi]
        for k in range(U.N_RECO_JET):
            s = rjb[lo:hi] == k
            if s.any():
                for key in ("H_2", "H_3"):
                    out[key][:, k] += p[:, s] @ np.asarray(D[key][lo:hi][s], float)
    return out["H_2"].reshape(n_boot, -1), out["H_3"].reshape(n_boot, -1)


def split_closure(S, sig, rng):
    """Response from 10 sub-samples, pseudo-data and truth from the other 10 (N_SPLITS splits)."""
    out = {}
    for v in ("geant", "p6m"):
        bias_r, bias_s, bias_e2 = [], [], []
        for _ in range(N_SPLITS):
            perm = rng.permutation(U.N_GROUPS)
            a, b = perm[:U.N_GROUPS // 2], perm[U.N_GROUPS // 2:]
            resp = Pair(S, v, a)
            d2, d3 = S[f"e2_{v}_R"][b].sum(0), S[f"e3_{v}_R"][b].sum(0)
            tr2, tr3 = S[f"e2_{v}_T"][b].sum(0), S[f"e3_{v}_T"][b].sum(0)
            truth = ratio_of(tr3, tr2)
            u2, u3 = resp.unfold(d2, d3, N_ITER_MAX, return_all=True)
            ur = np.array([ratio_of(u3[n], u2[n]) for n in range(N_ITER_MAX)])
            bias_r.append(region_means(ur / truth - 1))
            bias_s.append(slope_fit(ur, sig) - slope_fit(truth, sig))
            bias_e2.append(region_means(np.array([e2c_shape(u2[n]) for n in range(N_ITER_MAX)])
                                        / e2c_shape(tr2) - 1))
        br, bs, be = np.array(bias_r), np.array(bias_s), np.array(bias_e2)   # (splits, n, ...)
        out[v] = {"ratio_bias": br.mean(0), "ratio_bias_err": br.std(0, ddof=1) / np.sqrt(N_SPLITS),
                  "ratio_bias_spread": br.std(0, ddof=1),
                  "slope_bias": bs.mean(0), "slope_bias_err": bs.std(0, ddof=1) / np.sqrt(N_SPLITS),
                  "slope_bias_spread": bs.std(0, ddof=1),
                  "e2c_bias": be.mean(0), "e2c_bias_err": be.std(0, ddof=1) / np.sqrt(N_SPLITS)}
        for n in (1, 2, 3, 4):
            print(f"  split closure [{v}] n={n}: ratio 0.05-0.4 bias "
                  + " ".join(f"{100 * x:+.2f}±{100 * e:.2f}%" for x, e in
                             zip(out[v]['ratio_bias'][n - 1][:, 2], out[v]['ratio_bias_err'][n - 1][:, 2]))
                  + "; slope bias " + " ".join(f"{x:+.4f}±{e:.4f}" for x, e in
                                               zip(out[v]['slope_bias'][n - 1], out[v]['slope_bias_err'][n - 1])))
    return out


def stress_closure(S, sig, variants):
    """Pseudo-data of one generator + model unfolded with the response of another."""
    out = {}
    cases = [("p6m", "p8m"), ("p6m", "p8cr"), ("p8m", "p6m")]
    for resp_v, data_v in cases:
        if data_v not in variants:
            continue
        resp = Pair(S, resp_v)
        d2, d3 = S[f"e2_{data_v}_R"].sum(0), S[f"e3_{data_v}_R"].sum(0)
        tr = ratio_of(S[f"e3_{data_v}_T"].sum(0), S[f"e2_{data_v}_T"].sum(0))
        pr = ratio_of(S[f"e3_{resp_v}_T"].sum(0), S[f"e2_{resp_v}_T"].sum(0))
        u2, u3 = resp.unfold(d2, d3, N_ITER_MAX, return_all=True)
        ur = np.array([ratio_of(u3[n], u2[n]) for n in range(N_ITER_MAX)])
        # statistical noise of the response (sub-sample resampling), n = 1..4
        rng = np.random.default_rng(E._seed(resp_v + data_v, "stress"))
        rb = []
        for _ in range(30):
            g = rng.choice(U.N_GROUPS, size=U.N_GROUPS)
            a2, a3 = Pair(S, resp_v, g).unfold(d2, d3, N_ITER_MAX, return_all=True)
            rb.append([ratio_of(a3[n], a2[n]) for n in range(N_ITER_MAX)])
        rb = np.array(rb)
        key = f"{data_v} data, {resp_v} response"
        out[key] = {"ratio_bias": region_means(ur / tr - 1),
                    "ratio_bias_resp_stat": np.nanstd(region_means(rb / tr - 1), 0, ddof=1),
                    "slope_bias": slope_fit(ur, sig) - slope_fit(tr, sig),
                    "slope_bias_resp_stat": np.nanstd(slope_fit(rb, sig), 0, ddof=1),
                    "truth_slope": slope_fit(tr, sig), "prior_slope": slope_fit(pr, sig),
                    "reco_level_slope_shift": slope_fit(
                        ratio_of(d3, d2, reco_view), sig) - slope_fit(tr, sig)}
        o = out[key]
        print(f"  stress [{key}]: truth slope " + " ".join(f"{x:.4f}" for x in o["truth_slope"])
              + " (prior " + " ".join(f"{x:.4f}" for x in o["prior_slope"]) + ")")
        for n in (1, 2, 3, 4):
            print(f"      n={n}: ratio 0.05-0.4 bias " + " ".join(
                f"{100 * x:+.2f}%" for x in o["ratio_bias"][n - 1][:, 2])
                  + "; slope bias " + " ".join(f"{x:+.4f}±{e:.4f}" for x, e in
                                               zip(o["slope_bias"][n - 1], o["slope_bias_resp_stat"][n - 1])))
    return out


def _print_data(data, n, variants):
    print(f"  data, unfolded (n = {n}): E3C/E2C region means "
          + " | ".join(r[0] for r in REGIONS))
    v, e = data["regions"], data["regions_stat"]
    print("      " + " | ".join(" ".join(f"{a:.3f}±{b:.3f}" for a, b in zip(v[:, j], e[:, j]))
                                for j in range(3)))
    print("  slope vs iterations (data stat):")
    for k in range(min(6, len(data["slope_vs_n"]))):
        print(f"      n={k + 1}: " + " ".join(f"{a:.4f}±{b:.4f}" for a, b in
                                             zip(data["slope_vs_n"][k], data["slope_stat_vs_n"][k])))
    print("  slope, response statistics: " + " ".join(f"{x:.4f}" for x in data["slope_resp_stat"]))
    print("  bin-by-bin (same response): slope " + " ".join(f"{x:.4f}" for x in data["bbb_slope"]))
    for v in variants:
        print(f"  unfolded with {v:6s}: slope " + " ".join(
            f"{x:.4f}" for x in data["unfolded_with"][v]["slope"]))
    for v, d in data["response_model_shift"].items():
        print(f"  response-model shift {v} - p6m: slope " + " ".join(f"{x:+.4f}" for x in d["slope"])
              + "; ratio 0.05-0.4 " + " ".join(f"{100 * x:+.2f}%" for x in d["regions"][:, 2]))


def _dump(summary, name):
    p = REPO / "results" / "tables" / name
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(E._tojson(summary), indent=1))
    print(f"      -> {p.relative_to(REPO)}")


def plot(S, n):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from jeteec import plot as plot_mod
    plot_mod.use_style("CMS")
    c = CENTRES
    cols = ["C0", "C1", "C2", "C3"]
    d = S["data"]
    fig, axs = plt.subplots(1, 3, figsize=(21, 6.4))
    ax = axs[0]
    for k in range(4):
        e = np.hypot(d["ratio_stat"][k], d["ratio_resp_stat"][k])
        ax.errorbar(c, d["ratio"][k], yerr=e, fmt="o", ms=3, color=cols[k],
                    label=f"data unfolded, {PT_LABELS[k]} GeV")
        ax.plot(c, S["truth"]["geant"]["ratio"][k], color=cols[k], lw=1)
    ax.plot([], [], color="k", lw=1, label="Pythia 6 (SIM gen)")
    ax.axvspan(*FIT_RANGE, color="0.9", zorder=0)
    ax.set_xscale("log")
    ax.set_ylim(0.6, 1.8)
    ax.set_xlabel(r"$R_L$")
    ax.set_ylabel("E3C / E2C, particle level (charged)", fontsize=15)
    ax.set_title(f"(a) 2D unfolded (n = {n}), stat + response stat", fontsize=13)
    ax.legend(fontsize=9, loc="upper left")
    ax = axs[1]
    sc = S["split_closure"]["geant"]
    nn = np.arange(1, N_ITER_MAX + 1)
    for k in range(4):
        ax.errorbar(nn + 0.06 * (k - 1.5), sc["slope_bias"][:, k], yerr=sc["slope_bias_spread"][:, k],
                    fmt="o", color=cols[k], capsize=3, label=f"SIM split, {PT_LABELS[k]} GeV")
    for key, mk in (("p8m data, p6m response", "s"), ("p6m data, p8m response", "^")):
        if key in S["stress"]:
            for k in range(4):
                ax.plot(nn + 0.06 * (k - 1.5), S["stress"][key]["slope_bias"][:, k], mk, mfc="none",
                        color=cols[k])
            ax.plot([], [], mk, mfc="none", color="k", label=key.replace("data", "pseudo-data"))
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xlabel("D'Agostini iterations")
    ax.set_ylabel("slope bias: unfolded - truth", fontsize=15)
    ax.set_ylim(-0.03, 0.03)
    ax.set_title("(b) closure of d(E3C/E2C)/d ln R_L, " + f"{FIT_RANGE[0]}-{FIT_RANGE[1]}",
                 fontsize=13)
    ax.legend(fontsize=8, loc="lower right")
    ax = axs[2]
    x = np.array([405, 489, 603, 783])
    tot = np.hypot(d["slope_stat_vs_n"][n - 1], d["slope_resp_stat"])
    ax.errorbar(x, d["slope_vs_n"][n - 1], yerr=tot, fmt="o", color="k", capsize=4,
                label=f"data, 2D unfolded (n = {n})")
    ax.plot(x + 8, d["bbb_slope"], "D", mfc="none", color="k", label="data, bin-by-bin")
    for i, (v, lab) in enumerate((("geant", "Pythia 6 (SIM gen)"), ("p8m", "Pythia 8"),
                                  ("p8cr", "Pythia 8 CR off"))):
        if v in S["truth"]:
            ax.plot(x - 8 * (i + 1), S["truth"][v]["slope"], "s", color=f"C{i}", label=lab)
    ax.set_xlabel("jet pT [GeV]")
    ax.set_ylabel(r"slope d(E3C/E2C) / d ln $R_L$", fontsize=15)
    ax.set_title("(c) slope vs jet pT, particle level", fontsize=13)
    ax.legend(fontsize=9)
    fig.tight_layout()
    p = REPO / "results" / "figures" / "eec_e3c_unfolded.png"
    plot_mod.save(fig, str(p))
    plt.close(fig)
    print(f"      -> {p.relative_to(REPO)}")


if __name__ == "__main__":
    raise SystemExit(main())
