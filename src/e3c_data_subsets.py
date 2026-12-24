"""Is the 18-file E3C/E2C result consistent with the 3-file one? Paired subsets of the data.

docs/e3c_feasibility.md §6-§6b used the first 3 of the 18 CMS 2011A MOD data files. With all 18
the data statistics grow by about 6. Because files 0-2 are a subset of the full sample, the two
results are correlated, and their difference must be judged with that correlation. This script
unfolds three data sets with the **same** response, the same number of iterations and the same
slope-fit weights:

  A = files 0-2 (the earlier sample), B = files 3-17 (independent of A), F = all 18 files,

and uses one event-level Poisson bootstrap over all events, shared by the subsets (an event of
file 0 has the same replica weight in A and in F). The error of F - A is then the bootstrap
spread of the difference itself, which contains the correlation; A - B is independent.

Unfolding: 2D D'Agostini with the GEANT4 response, as unfold_e3c.py, with one fixed number of
iterations for every subset: n = 3, the stopping rule's choice for the 18-file data (it chooses
n = 2 for the 3-file data; the slopes of n = 2 and 3 differ by <= 0.0004 there except
700-1000 GeV, +0.0021). Slope d(E3C/E2C)/d ln R_L over R_L 0.05-0.4, with the
fit weights of the full sample (unfold_e3c.slope_fit). Also the detector-level slope (reco jet
bins, reco ratio) of each subset with the same weights' analogue (bootstrap of F at reco level).

Usage (after unfold_e3c.py --data-files 18; responses and data histograms are cached):
  python src/e3c_data_subsets.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
      SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s22*.npz \
      --p8cr data/interim/pythia_jets/croff_s32*.npz --workers 3
Output: results/tables/e3c_data_subsets.json
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import unfold_e3c as X  # noqa: E402
import unfold_mod as U  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
N_FILES = 18
SUBSETS = {"A (files 0-2)": range(0, 3), "B (files 3-17)": range(3, 18),
           "F (files 0-17)": range(0, 18)}
N_BOOT = 100
N_ITER = 3


def subset_hists(D, file_idx, keep, pw=None, chunk=20000):
    """Reco E2C/E3C histograms (flat) of the jets whose file index is in ``keep``.

    ``pw``: per-event replica weights (n_boot, n_events) shared by all subsets, or None for the
    nominal histograms. Returns (H2, H3), each (n_reco,) or (n_boot, n_reco).
    """
    sel = np.isin(file_idx, list(keep))
    rjb = U.jet_bin(D["corr_pt"], U.RECO_JET_EDGES)
    nb = 1 if pw is None else pw.shape[0]
    out = {k: np.zeros((nb, U.N_RECO_JET, U.NR)) for k in ("H_2", "H_3")}
    for lo in range(0, len(rjb), chunk):
        hi = min(lo + chunk, len(rjb))
        w = D["weight"][lo:hi] * sel[lo:hi]
        p = (w[None, :] if pw is None else pw[:, D["event"][lo:hi]] * w)
        for k in range(U.N_RECO_JET):
            s = rjb[lo:hi] == k
            if s.any():
                for key in out:
                    out[key][:, k] += p[:, s] @ np.asarray(D[key][lo:hi][s], float)
    h2, h3 = (out[k].reshape(nb, -1) for k in ("H_2", "H_3"))
    return (h2[0], h3[0]) if pw is None else (h2, h3)


def paired_difference(a, b):
    """(nominal difference, bootstrap error of the difference): a, b have replica axis 0 = nominal
    and replicas 1..N drawn with shared weights."""
    d = a - b
    return d[0], np.nanstd(d[1:], 0, ddof=1)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", nargs="+", required=True)
    ap.add_argument("--p8", nargs="+", required=True)
    ap.add_argument("--p8cr", nargs="*", default=[])
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    args.data_files = N_FILES
    print("[1/3] responses and data histograms (cached) ...", flush=True)
    _, _, S, D, _ = X.load(args)
    # file index per jet, from the per-file caches in the order X.load concatenates them
    from sim_particles import CACHE as SC
    sizes = [len(np.load(X.CACHE / f"data_{SC.joinpath(p.stem + '.npz').name}")["corr_pt"])
             for p in U._data_files(N_FILES)]
    file_idx = np.repeat(np.arange(N_FILES), sizes)
    assert len(file_idx) == len(D["corr_pt"])

    print("[2/3] shared event bootstrap, unfolding each subset ...", flush=True)
    rng = np.random.default_rng(X.SEED)
    pw = rng.poisson(1.0, size=(N_BOOT, int(D["event"].max()) + 1))
    nom = X.Pair(S, "geant")
    res = {}
    for name, keep in SUBSETS.items():
        h2, h3 = subset_hists(D, file_idx, keep)
        b2, b3 = subset_hists(D, file_idx, keep, pw)
        t2, t3 = nom.unfold(h2, h3, N_ITER)
        rat = [X.ratio_of(t3, t2)]
        for a, b in zip(b2, b3):
            u2, u3 = nom.unfold(a, b, N_ITER)
            rat.append(X.ratio_of(u3, u2))
        reco = [X.ratio_of(h3, h2, X.reco_view)] + [X.ratio_of(b, a, X.reco_view)
                                                     for a, b in zip(b2, b3)]
        sel = np.isin(file_idx, list(keep))
        res[name] = {"ratio": np.array(rat), "reco": np.array(reco),
                     "n_jets": int(sel.sum()),
                     "n_jets_per_bin": np.bincount(
                         U.jet_bin(D["corr_pt"][sel], U.RECO_JET_EDGES)[
                             U.jet_bin(D["corr_pt"][sel], U.RECO_JET_EDGES) >= 0],
                         minlength=U.N_RECO_JET)[:4]}
        print(f"  {name}: {res[name]['n_jets']} jets", flush=True)
    F = "F (files 0-17)"
    sig = np.nanstd(res[F]["ratio"][1:], 0, ddof=1)          # common fit weights (full sample)
    sig_reco = np.nanstd(res[F]["reco"][1:], 0, ddof=1)
    out = {"n_iter": N_ITER, "n_boot": N_BOOT, "subsets": {}}
    for name, r in res.items():
        sl = X.slope_fit(r["ratio"], sig)
        slr = X.slope_fit(r["reco"], sig_reco)
        reg = X.region_means(r["ratio"])[:, :, 2]
        r.update(slope=sl, slope_reco=slr, pert=reg)
        out["subsets"][name] = {
            "n_jets": r["n_jets"], "n_jets_per_bin": r["n_jets_per_bin"],
            "slope": sl[0], "slope_stat": np.nanstd(sl[1:], 0, ddof=1),
            "slope_reco": slr[0], "slope_reco_stat": np.nanstd(slr[1:], 0, ddof=1),
            "ratio_0.05-0.4": reg[0], "ratio_0.05-0.4_stat": np.nanstd(reg[1:], 0, ddof=1)}
    A, B = "A (files 0-2)", "B (files 3-17)"
    diffs = {}
    for lab, (p, q) in {"F - A": (F, A), "A - B": (A, B)}.items():
        for obs in ("slope", "slope_reco", "pert"):
            d, e = paired_difference(res[p][obs], res[q][obs])
            diffs.setdefault(lab, {})[obs] = {"diff": d, "err": e, "pull": d / e}
    # chi2 over the 4 pT bins of the unfolded slope difference (bootstrap covariance)
    for lab, (p, q) in {"F - A": (F, A), "A - B": (A, B)}.items():
        dd = res[p]["slope"] - res[q]["slope"]
        cov = np.cov(dd[1:].T)
        diffs[lab]["slope_chi2"] = float(dd[0] @ np.linalg.solve(cov, dd[0]))
    out["differences"] = diffs

    print("[3/3] results")
    for name, s in out["subsets"].items():
        print(f"  {name:16s} unfolded slope " + " ".join(
            f"{a:.4f}±{e:.4f}" for a, e in zip(s["slope"], s["slope_stat"]))
              + " | detector level " + " ".join(
            f"{a:.4f}±{e:.4f}" for a, e in zip(s["slope_reco"], s["slope_reco_stat"])))
    for lab, dd in diffs.items():
        for obs in ("slope", "slope_reco"):
            x = dd[obs]
            print(f"  {lab} {obs:10s} " + " ".join(
                f"{a:+.4f}±{e:.4f} ({p:+.1f}σ)" for a, e, p in zip(x["diff"], x["err"], x["pull"])))
        print(f"  {lab} unfolded slope chi2 (4 bins, bootstrap covariance) = "
              f"{dd['slope_chi2']:.2f}")
    X._dump(out, "e3c_data_subsets.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
