"""Stage 1 of docs/alphas_extraction.md: the measured E3C/E2C ratio as a shape.

y_kj = r_kj / mean_j(r_kj), with r the unfolded ratio of jet-pT bin k (e3c_feasibility.md, 6c), and the plain mean over
the bins of the fit range. Shape slope = slope of y in ln R_L with the fit weights of 6c (= slope / mean of r).
Every uncertainty of 6c is propagated again through this definition:
  * statistics: 400 event-bootstrap replicas (e3c_fit_range.data_covariance), all bins and pT bins together;
  * systematic rows: the shifted ratio is normalised to its own mean. Where 6c has two alternatives (JES up / down,
    Pythia 8 / CR off) the one with the larger |shift| of the shape slope is taken per pT bin, for all R_L bins of it;
  * response statistics: 50 resampled responses, a covariance matrix.
No alpha_s is computed here.

Usage (after e3c_inputs.py): python src/alphas_shape.py
Output: results/tables/e3c_shape_{N,U288}.csv (per bin), e3c_shape_{N,U288}.npz (covariances), e3c_shape.json
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import e3c_fit_range as R  # noqa: E402
import e3c_followups as F  # noqa: E402
import unfold_e3c as X  # noqa: E402

OUT = E.REPO / "results" / "tables"
SHAPE_RANGES = ("N", "U288")


def normalise(r, m):
    """(..., NR) ratio -> (..., n) shape over the bins m."""
    y = r[..., m]
    return y / y.mean(-1, keepdims=True)


def shape_slope(y, W, m):
    """Slope of a shape (..., 4, n) with the slope weights W (4, NR)."""
    return (y * W[:, m]).sum(-1)


def shape_result(u, reps, name):
    """All shape quantities of one range. ``u``: e3c_followups.Unfolded, ``reps``: (n, 4, NR) bootstrap ratios."""
    lo, hi = R.limits(name)
    m = F.bins_in(lo, hi)
    W = F.slope_matrix(u.sig, lo, hi)
    y = normalise(u.ratio, m)
    yb = normalise(reps, m)
    s = shape_slope(y, W, m)
    n = m.sum()
    shifts, slopes = {}, {}
    for k, alt in u.shifts.items():
        d = normalise(u.ratio + alt, m) - y                       # (n_alt, 4, n)
        q = shape_slope(d, W, m)
        pick = np.argmax(np.abs(q), axis=0)
        shifts[k] = d[pick, np.arange(4)]
        slopes[k] = q[pick, np.arange(4)]
    yr = normalise(u.resp, m)
    slopes[F.RESPONSE_STAT] = shape_slope(yr, W, m).std(0, ddof=1)
    C_stat = np.cov(yb.reshape(len(yb), -1).T)
    C_resp = np.cov(yr.reshape(len(yr), -1).T)
    return {"edges": (lo, hi), "mask": m, "W": W, "y": y, "slope": s, "stat": shape_slope(yb, W, m).std(0, ddof=1),
            "rows": slopes, "syst": F.quad(slopes), "shifts": shifts, "C_stat": C_stat, "C_resp": C_resp, "n": int(n)}


def main() -> int:
    u = F.unfold(True)
    reps = R.data_covariance(u.n_iter)
    summary = {"n_iter": u.n_iter, "pt_bins": E.PT_LABELS}
    for name in SHAPE_RANGES:
        lo, hi = R.limits(name)
        r = shape_result(u, reps, name)
        W, V = r["W"], F.value_matrix(lo, hi)
        raw, val = u.value(W), u.value(V)
        rr, rv = u.rows(W), u.rows(V)
        rs = np.nanstd(F.apply(W, reps), 0, ddof=1)
        summary[name] = {"edges": r["edges"], "slope_with_size": raw, "slope_with_size_stat_100": np.nanstd(u.replicas(W), 0, ddof=1),
                         "slope_with_size_stat": rs, "slope_with_size_syst": F.quad(rr), "rows_with_size": rr,
                         "mean": val, "mean_stat": np.nanstd(F.apply(V, reps), 0, ddof=1), "mean_syst": F.quad(rv),
                         "slope": r["slope"], "stat": r["stat"], "syst": r["syst"], "rows": r["rows"]}
        x, e = F.CENTRES[r["mask"]], R.EDGES
        ix = np.flatnonzero(r["mask"])
        se = np.sqrt(np.diag(r["C_stat"])).reshape(4, -1)
        re = np.sqrt(np.diag(r["C_resp"])).reshape(4, -1)
        keys = list(r["shifts"])
        with open(OUT / f"e3c_shape_{name}.csv", "w") as f:
            f.write("# CMS 2011A MOD, 7 TeV, anti-kT R=0.5, |eta|<1.9; charged particles pT>1 GeV, z = pT/sum(pT), contact terms "
                    "included. shape = (E3C/E2C) / mean over the bins of this file per jet-pT bin; signed shifts\n")
            f.write("jet_pt,RL_low,RL_high,shape,stat,response_stat," + ",".join(f'"{k}"' for k in keys) + ",total\n")
            for k in range(4):
                for j, i in enumerate(ix):
                    sh = [r["shifts"][q][k, j] for q in keys]
                    tot = np.sqrt(se[k, j] ** 2 + re[k, j] ** 2 + np.sum(np.square(sh)))
                    f.write(f"{E.PT_LABELS[k]},{e[i]:.5f},{e[i + 1]:.5f},{r['y'][k, j]:.5f},{se[k, j]:.5f},{re[k, j]:.5f},"
                            + ",".join(f"{q:+.5f}" for q in sh) + f",{tot:.5f}\n")
        np.savez(OUT / f"e3c_shape_{name}.npz", RL=x, edges=e[ix[0]:ix[-1] + 2], shape=r["y"], C_stat=r["C_stat"],
                 C_resp=r["C_resp"], shifts=np.array([r["shifts"][q] for q in keys]), shift_names=np.array(keys),
                 slope_weights=W[:, r["mask"]], n_boot=len(reps))
        report(name, summary[name])
    X._dump(summary, "e3c_shape.json")
    return 0


def report(name, s):
    f4 = R._f
    print(f"{name} {s['edges'][0]:.3f}-{s['edges'][1]:.3f}")
    print("  slope with size", f4(s["slope_with_size"]), "| stat", f4(s["slope_with_size_stat_100"]), "| syst", f4(s["slope_with_size_syst"]))
    print("  mean           ", f4(s["mean"]), "| stat", f4(s["mean_stat"]), "| syst", f4(s["mean_syst"]))
    print("  SHAPE slope    ", f4(s["slope"]), "| stat", f4(s["stat"]), "| syst", f4(s["syst"]))
    for lab, a, b in (("with size", s["slope_with_size"], s["slope_with_size_syst"]), ("shape", s["slope"], s["syst"])):
        print(f"  relative syst % {lab:9s}", f4(100 * b / a, 2))
    print("  relative rows in % of the slope: with size -> shape")
    for k in s["rows"]:
        print(f"    {k:38s}", f4(100 * s["rows_with_size"][k] / s["slope_with_size"], 2, True), "->",
              f4(100 * s["rows"][k] / s["slope"], 2, True))


if __name__ == "__main__":
    raise SystemExit(main())
