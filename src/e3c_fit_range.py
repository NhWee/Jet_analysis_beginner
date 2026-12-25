"""Does the E3C/E2C slope result depend on the R_L fit range? (docs/e3c_followups.md, part A)

The ranges in ``RANGES`` were fixed (and committed) before any slope outside the nominal range was
computed. For each range: data slope with statistics and all systematic rows, difference to Pythia 6
and Pythia 8, quality of the straight-line fit, curvature, and the effective Pythia 8 shower coupling
(a generator parameter, not alpha_s(m_Z)). Differences between ranges are formed inside every data
replica, systematic shift and template replica, so their errors contain the full correlation.

Usage (after e3c_inputs.py): python src/e3c_fit_range.py
Output: results/tables/e3c_fit_range.json, results/figures/eec_e3c_fit_range.png
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import e3c_followups as F  # noqa: E402
import unfold_e3c as X  # noqa: E402
import unfold_mod as U  # noqa: E402

EDGES = U.BINS
# name -> (first bin, last bin) of the 50 log bins, inclusive. Edges in docs/e3c_followups.md §A1.
RANGES = {"N": (28, 42), "U331": (28, 41), "U288": (28, 40), "U219": (28, 38), "U166": (28, 36),
          "L063": (30, 42), "L083": (32, 42), "L110": (34, 42), "B063": (30, 40), "B083": (32, 40)}
COV_REPLICAS = 400
COV_SEED = 4711


def limits(name):
    """(lo, hi) bin edges of a range."""
    a, b = RANGES[name]
    return float(EDGES[a]), float(EDGES[b + 1])


def data_covariance(n_iter):
    """Bootstrap covariance of the unfolded ratio per pT bin, (4, NR, NR): own, larger replica set."""
    path = F.CACHE / "ratio_covariance.npz"
    if not path.exists():
        D = F.load_data(True)
        S = F.load_responses(True)
        nom = X.Pair(S, "geant")
        reps = []
        for i in range(COV_REPLICAS // 50):
            for p, q in zip(*X.event_boot(D, 50, np.random.default_rng(COV_SEED + i))):
                a, b = nom.unfold(p, q, n_iter)
                reps.append(X.ratio_of(b, a))
        np.savez(path, reps=np.array(reps))
    return np.load(path)["reps"]


def line_chi2(r, reps, lo, hi):
    """chi2 of the generalised least-squares straight line in ln R_L, one pT bin.

    ``r`` (NR,), ``reps`` (n_rep, NR). The inverse of the sample covariance is corrected with the
    Hartlap factor (n - p - 2) / (n - 1). Returns (chi2, ndf, p).
    """
    m = F.bins_in(lo, hi)
    x, y = np.log(F.CENTRES[m]), r[m]
    C = np.cov(reps[:, m].T)
    n, p = len(reps), m.sum()
    P = np.linalg.inv(C) * (n - p - 2) / (n - 1)
    A = np.vstack([np.ones_like(x), x]).T
    c = np.linalg.solve(A.T @ P @ A, A.T @ P @ y)
    d = y - A @ c
    chi2 = float(d @ P @ d)
    return chi2, int(p - 2), float(stats.chi2.sf(chi2, p - 2))


def verdicts(res):
    """Criteria 1 and 2 of docs/e3c_followups.md §A1 for one range."""
    p6, p8 = np.asarray(res["pull_p6"]), np.asarray(res["pull_p8"])
    if np.any(np.abs(p6) > 2) or np.any(p8 >= 0):
        one = "fails"
    else:
        one = "holds" if np.sum(p8 <= -2) >= 2 else "weakened"
    two = "holds" if (np.all(np.asarray(res["rel_error"]) <= 0.05)
                      and res["coupling_combined"]["total"] / res["coupling_combined"]["a"] <= 0.04) \
        else "fails"
    return {"pythia6_agrees_pythia8_above": one, "precision": two}


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    u = F.unfold(True)
    al, tr = F.template_ratios(F.template_groups())
    p6 = E.ratio(F.sim_gen_sum("all"))                       # (1 + n_boot, 4, NR), GEN level
    p8 = tr[list(al).index(F.ALPHA0)]
    reps = data_covariance(u.n_iter)
    out, W, C = {}, {}, {}
    for name in RANGES:
        lo, hi = limits(name)
        w = W[name] = F.slope_matrix(u.sig, lo, hi)
        c = C[name] = F.Coupling(w, al, tr)
        s, rows = u.value(w), u.rows(w)
        stat, syst = np.nanstd(u.replicas(w), 0, ddof=1), F.quad(rows)
        err = np.hypot(stat, syst)
        q = F.curvature_matrix(u.sig, lo, hi)
        r = {"edges": (lo, hi), "slope": s, "stat": stat, "syst": syst, "rows": rows,
             "rel_error": err / s}
        for lab, t in (("p6", p6), ("p8", p8)):
            v = F.apply(w, t)
            r[f"slope_{lab}"], r[f"slope_{lab}_err"] = v[0], np.nanstd(v[1:], 0, ddof=1)
            r[f"diff_{lab}"] = s - v[0]
            r[f"pull_{lab}"] = (s - v[0]) / err                 # as §6c: data errors only
            r[f"pull_{lab}_with_mc_stat"] = (s - v[0]) / np.hypot(err, r[f"slope_{lab}_err"])
            r[f"curvature_{lab}"] = E.val_err(F.apply(q, t))
        r["curvature"] = (u.value(q), np.nanstd(u.replicas(q), 0, ddof=1), F.quad(u.rows(q)))
        r["line_chi2"] = [line_chi2(u.ratio[k], reps[:, k], lo, hi) for k in range(4)]
        cr = F.coupling_result(u, w, c)
        r["coupling"], r["coupling_combined"] = cr, F.combine(cr)
        r["sensitivity"] = (c.b * F.ALPHA0 / [f[0][0] for f in c.fits],
                            c.b_err * F.ALPHA0 / [f[0][0] for f in c.fits])
        r["verdict"] = verdicts(r)
        out[name] = r
    wn = out["N"]["coupling_combined"]["weights"]
    for name in RANGES:                                    # range minus nominal, correlated
        dW = W[name] - W["N"]
        rows = u.rows(dW)
        stat = np.nanstd(u.replicas(dW), 0, ddof=1)
        d = {"diff": u.value(dW), "stat": stat, "syst": F.quad(rows)}
        for lab, t in (("p6", p6), ("p8", p8)):
            d[f"diff_{lab}"] = E.val_err(F.apply(dW, t))
        cd = F.coupling_difference(u, W[name], C[name], W["N"], C["N"])
        d["coupling"], d["coupling_combined"] = cd, F.combine(cd, weights=wn)
        out[name]["minus_nominal"] = d
    X._dump({"ranges": out, "n_iter": u.n_iter, "alphas": al, "pt_bins": E.PT_LABELS},
            "e3c_fit_range.json")
    report(out)
    plot(out)
    return 0


def _f(v, n=4, sign=False):
    return " ".join(f"{x:{'+' if sign else ''}.{n}f}" for x in v)


def report(out):
    for name, r in out.items():
        lo, hi = r["edges"]
        cc, d = r["coupling_combined"], r["minus_nominal"]
        print(f"{name} [{lo:.3f}, {hi:.3f}]  {r['verdict']}")
        print(f"   slope {_f(r['slope'])} | stat {_f(r['stat'])} | syst {_f(r['syst'])} | rel % "
              + _f(100 * r["rel_error"], 1))
        print(f"   P6 {_f(r['slope_p6'])} diff {_f(r['diff_p6'], 4, True)} pull {_f(r['pull_p6'], 1, True)}"
              f" | P8 {_f(r['slope_p8'])} diff {_f(r['diff_p8'], 4, True)} pull {_f(r['pull_p8'], 1, True)}"
              f" (with MC stat {_f(r['pull_p8_with_mc_stat'], 1, True)})")
        cv = r["curvature"]
        print("   curvature data " + " ".join(f"{a:+.4f}±{b:.4f}±{c:.4f}" for a, b, c in zip(*cv))
              + " | P6 " + " ".join(f"{a:+.4f}±{b:.4f}" for a, b in zip(*r["curvature_p6"]))
              + " | P8 " + " ".join(f"{a:+.4f}±{b:.4f}" for a, b in zip(*r["curvature_p8"])))
        print("   line chi2/ndf " + " ".join(f"{a:.1f}/{b}" for a, b, _ in r["line_chi2"]))
        print(f"   a_eff {_f(r['coupling']['a'])} ± {_f(r['coupling']['total'])}; combined "
              f"{cc['a']:.4f} ± {cc['total']:.4f} ({100 * cc['total'] / cc['a']:.1f}%; data {cc['data']:.4f},"
              f" templ {cc['template']:.4f}, model {cc['template_model']:.4f}); d ln s/d ln a "
              + _f(r["sensitivity"][0], 2))
        print(f"   minus N: slope {_f(d['diff'], 4, True)} ± {_f(d['stat'])} ± {_f(d['syst'])}; P6 "
              f"{_f(d['diff_p6'][0], 4, True)}; P8 {_f(d['diff_p8'][0], 4, True)} ± {_f(d['diff_p8'][1])}; "
              f"a_eff {d['coupling_combined']['a']:+.4f} ± {d['coupling_combined']['total']:.4f}")


def plot(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(out)
    y = np.arange(len(names))[::-1]
    fig, axs = plt.subplots(1, 5, figsize=(20, 5.2), sharey=True, gridspec_kw={"wspace": 0.08})
    for k in range(4):
        ax = axs[k]
        for lab, col, txt, dy in (("p6", "#1b7f79", "Pythia 6 Z2", 0.12), ("p8", "#c2571a", "Pythia 8", -0.12)):
            d = np.array([out[n][f"diff_{lab}"][k] for n in names])
            e = np.array([np.hypot(out[n]["stat"][k], out[n]["syst"][k]) for n in names])
            em = np.array([np.hypot(a, out[n][f"slope_{lab}_err"][k]) for a, n in zip(e, names)])
            ax.errorbar(d, y + dy, xerr=em, fmt="none", color=col, lw=1, alpha=0.6)
            ax.errorbar(d, y + dy, xerr=e, fmt="o", color=col, ms=5, lw=2.2, label=f"data − {txt}")
        ax.axvline(0, color="0.4", lw=1)
        ax.set_title(f"jet pT {E.PT_LABELS[k]} GeV", fontsize=12)
        ax.set_xlabel("slope difference", fontsize=11)
        ax.axhline(y[0] - 0.5, color="0.8", lw=0.8)
    axs[0].set_yticks(y, [f"{n}  {out[n]['edges'][0]:.3f}–{out[n]['edges'][1]:.3f}" for n in names])
    ax = axs[4]
    a = [out[n]["coupling_combined"]["a"] for n in names]
    e = [out[n]["coupling_combined"]["total"] for n in names]
    ax.errorbar(a, y, xerr=e, fmt="o", color="k", ms=5, lw=2)
    ax.axvline(F.ALPHA0, color="#c2571a", ls="--", lw=1.2, label="Pythia 8 default 0.1365")
    ax.set_title("effective shower coupling, 4 bins", fontsize=12)
    ax.set_xlabel("TimeShower:alphaSvalue (not α_s(m_Z))", fontsize=11)
    h, t = axs[0].get_legend_handles_labels()
    h2, t2 = ax.get_legend_handles_labels()
    fig.legend(h + h2, t + t2, fontsize=11, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 0.0))
    ax.axhline(y[0] - 0.5, color="0.8", lw=0.8)
    p = E.REPO / "results" / "figures" / "eec_e3c_fit_range.png"
    fig.savefig(p, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"-> {p.relative_to(E.REPO)}")


if __name__ == "__main__":
    raise SystemExit(main())
