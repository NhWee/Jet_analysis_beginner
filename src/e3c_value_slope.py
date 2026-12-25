"""Do the value and the slope of E3C/E2C prefer the same Pythia 8 coupling? (docs/e3c_followups.md, B)

Two effective couplings are taken from the same unfolded data and the same templates: a_slope from the
slope over R_L 0.05-0.4 (docs/e3c_feasibility.md §9) and a_value from the mean ratio over the same bins.
Both get statistical, systematic and template errors, and their difference is formed inside every data
replica, systematic shift and template replica. The coupling is TimeShower:alphaSvalue of Pythia 8, a
generator parameter, not alpha_s(m_Z).

If the difference is significant, the candidates are tested one at a time:
  contact    data and templates without the coincident (i, i, j) terms (own response, own templates);
  jet pT     normalisation to the jet pT instead of sum pT (bin-by-bin correction, e3c_feasibility.py);
  range      the ranges of part A;
  q/g        quark-jet fraction of the templates changed by +-0.05, and the change that would be needed;
  hadronisation  hadron / parton level (all particles) and the string-parameter runs (``had_*``).
Pythia 6 (MOD SIM GEN) is compared with the data in value and slope together.

Usage (after e3c_inputs.py; the jet-pT part also needs the caches of e3c_feasibility.py):
  python src/e3c_value_slope.py
Output: results/tables/e3c_value_slope.json, results/figures/eec_e3c_value_slope.png
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import e3c_fit_range as R  # noqa: E402
import e3c_followups as F  # noqa: E402
import unfold_e3c as X  # noqa: E402
from e3c_qg_split import mix  # noqa: E402

LO, HI = R.limits("N")


def pair(u, al, tr, lo=LO, hi=HI, weights=None):
    """a_value, a_slope and their difference, per pT bin and combined."""
    Ws, Wv = F.slope_matrix(u.sig, lo, hi), F.value_matrix(lo, hi)
    Cs, Cv = F.Coupling(Ws, al, tr), F.Coupling(Wv, al, tr)
    s, v = F.coupling_result(u, Ws, Cs), F.coupling_result(u, Wv, Cv)
    d = F.coupling_difference(u, Wv, Cv, Ws, Cs)
    cs = F.combine(s)
    w = cs["weights"] if weights is None else weights
    out = {"slope": s, "value": v, "diff": d, "slope_comb": cs, "value_comb": F.combine(v),
           "diff_comb": F.combine(d, weights=w), "pull": d["a"] / d["total"],
           "data_slope": u.value(Ws), "data_value": u.value(Wv),
           "b_slope": (Cs.b, Cs.b_err), "b_value": (Cv.b, Cv.b_err),
           "value_line_chi2": [f[2] for f in Cv.fits], "slope_line_chi2": [f[2] for f in Cs.fits]}
    c = out["diff_comb"]
    out["pull_comb"] = c["a"] / c["total"]
    return out


def contact_split(u, un, al, tr, trn, p6, p6n):
    """Value and slope split into distinct triples and coincident (i, i, j) terms.

    For the whole ratio, the distinct triples and the contact terms: the data with errors, Pythia 6 and
    8, and the relative sensitivity to the coupling. The value without contact terms cannot be turned
    into a coupling, because the templates hardly depend on it.
    """
    i0 = list(al).index(F.ALPHA0)
    out = {}
    for lab, uu, t, t6 in (("all", u, tr, p6), ("distinct triples", un, trn, p6n),
                           ("contact terms", F.difference(u, un), tr - trn, p6 - p6n)):
        out[lab] = {}
        for k, W in (("value", F.value_matrix(LO, HI)), ("slope", F.slope_matrix(u.sig, LO, HI))):
            C = F.Coupling(W, al, t)
            q, err = uu.value(W), np.hypot(np.nanstd(uu.replicas(W), 0, ddof=1), F.quad(uu.rows(W)))
            r = {"data": q, "error": err, "templates": C.q[:, 0], "templates_err": C.err,
                 "dq_da": C.b, "dq_da_err": C.b_err,
                 "dlnq_dlna": C.b * F.ALPHA0 / C.q[i0, 0]}
            for g, x in (("p6", t6), ("p8", t[i0])):
                v = F.apply(W, x)
                r[g] = v[0]
                r[f"pull_{g}"] = (q - v[0]) / np.hypot(err, np.nanstd(v[1:], 0, ddof=1))
            out[lab][k] = r
    return out


def slope_only(u, al, tr, weights):
    """Effective coupling from the slope alone (used without contact terms)."""
    W = F.slope_matrix(u.sig, LO, HI)
    r = F.coupling_result(u, W, F.Coupling(W, al, tr))
    return {"slope": r, "slope_comb": F.combine(r, weights=weights)}


def joint(u, t, terr, Ws, Wv):
    """Data minus a generator in (value, slope) per pT bin: chi2 for 2 degrees of freedom.

    ``t`` (4, NR) generator ratio, ``terr`` its replicas. Covariance: data replicas, every systematic
    row as one source moving value and slope together, response statistics, generator statistics.
    """
    q = np.stack([u.value(Wv) - F.apply(Wv, t), u.value(Ws) - F.apply(Ws, t)], -1)
    out = []
    for k in range(4):
        C = np.zeros((2, 2))
        for rep in (u.boot, u.resp, terr):
            C += np.cov(np.stack([F.apply(Wv, rep)[:, k], F.apply(Ws, rep)[:, k]]))
        for alt in u.shifts.values():
            v = np.stack([F.apply(Wv, alt)[:, k], F.apply(Ws, alt)[:, k]], -1)       # (n_alt, 2)
            C += max((np.outer(x, x) for x in v), key=np.trace)
        chi2 = float(q[k] @ np.linalg.solve(C, q[k]))
        out.append({"value": q[k, 0], "slope": q[k, 1], "value_err": np.sqrt(C[0, 0]),
                    "slope_err": np.sqrt(C[1, 1]), "rho": C[0, 1] / np.sqrt(C[0, 0] * C[1, 1]),
                    "chi2": chi2, "p": float(stats.chi2.sf(chi2, 2))})
    return out


def qg_shift(u, groups, dx=0.05):
    """Templates with the quark-jet fraction changed by +-dx: shift of a_value and a_slope."""
    al = np.array(list(groups))
    q = [F.gen_sum(p, "quark") for p in groups.values()]
    g = [F.gen_sum(p, "gluon") for p in groups.values()]
    x = [a["W"] / (a["W"] + b["W"]) for a, b in zip(q, g)]
    Ws, Wv = F.slope_matrix(u.sig, LO, HI), F.value_matrix(LO, HI)
    a = {}
    for s in (0.0, dx, -dx):
        tr = np.array([E.ratio(mix(b, c, y + s)) for b, c, y in zip(q, g, x)])
        a[s] = (F.Coupling(Wv, al, tr).a_eff(u.value(Wv))[0], F.Coupling(Ws, al, tr).a_eff(u.value(Ws))[0])
    dv, ds = ((a[dx][i] - a[-dx][i]) / (2 * dx) for i in (0, 1))
    gap = a[0.0][0] - a[0.0][1]
    return {"quark_fraction": np.array([y[0] for y in x]), "a_tagged_mix": a[0.0],
            "da_value_dx": dv, "da_slope_dx": ds, "dx_needed": -gap / (dv - ds)}


def jet_pt_norm(u, groups):
    """a_value and a_slope with the jet-pT normaliser: data corrected bin by bin, main errors only."""
    from analyze_mod_sim import _sim_files
    from response_model import slice_scales
    c = E.CACHE / "eventboot"
    files = _sim_files(list(F.SIM_FILES))
    ps = [c / f"sim_{pathlib.Path(f).stem}.npz" for _, f in files]
    if not all(p.exists() for p in ps):
        return None
    sim = E.merge(ps, slice_scales(files, [float(np.load(p)["orig_total_weight"]) for p in ps]))
    dat = E.merge(sorted(c.glob("data_CMS*.npz")))["reco_r"]
    al, tr = F.template_ratios(groups, norm="j")
    Ws, Wv = F.slope_matrix(u.sig, LO, HI), F.value_matrix(LO, HI)
    Cs, Cv = F.Coupling(Ws, al, tr), F.Coupling(Wv, al, tr)
    corr = E.ratio(sim["gen_g"], "j")[0] / E.ratio(sim["reco_r"], "j")[0]
    r = E.ratio(dat, "j") * corr
    p6 = E.ratio(sim["model_g"], "j")[0] / E.ratio(sim["gen_g"], "j")[0]
    rm = []
    for pat in ("p8_nominal_s22*", "p8_croff_s32*"):
        m = E.merge(sorted(c.glob(pat + ".npz")))
        rm.append(r[0] * (p6 / (E.ratio(m["model_g"], "j")[0] / E.ratio(m["gen_g"], "j")[0]) - 1))
    # z = pT / pT_jet: a jet energy scale of 1 +- 0.03 divides the ratio by it (migration not included)
    jes = r[0] * (1 / 0.97 - 1)
    out = {}
    for lab, W, C in (("value", Wv, Cv), ("slope", Ws, Cs)):
        q = F.apply(W, r)
        a, et = C.a_eff(q[0])
        rows = {"jet energy scale (3%), normaliser only": F.apply(W, jes),
                "response model": np.max(np.abs([F.apply(W, x) for x in rm]), 0)}
        e = {k: np.abs(v / C.b) for k, v in rows.items()}
        st = np.nanstd(q[1:], 0, ddof=1) / np.abs(C.b)
        out[lab] = {"data": q[0], "a": a, "stat": st, "template": et, "rows": e,
                    "total": np.sqrt(st**2 + et**2 + sum(x**2 for x in e.values()))}
    return out


def hadronisation(u):
    """Hadron - parton shift (all particles) of value and slope, and the string-parameter runs."""
    Ws, Wv = F.slope_matrix(u.sig, LO, HI), F.value_matrix(LO, HI)
    out: dict = {}
    had = F.template_groups(("allp_*",), True, True)
    par = F.template_groups(("allp_*",), True, False)
    for a in sorted(set(had) & set(par)):
        h, p = E.ratio(F.gen_sum(had[a], "all")), E.ratio(F.gen_sum(par[a], "all"))
        out[f"hadron - parton, coupling {a}"] = {
            "value": E.val_err(F.apply(Wv, h) - F.apply(Wv, p)),
            "slope": E.val_err(F.apply(Ws, h) - F.apply(Ws, p))}
    nom = F.template_ratios(F.template_groups(("nominal_s22*",)))[1][0]
    var: dict = {}
    for p in sorted(F.CACHE.glob("gen_had_*.npz")):
        var.setdefault(p.stem[len("gen_had_"):].rsplit("_s", 1)[0], []).append(p)
    for k, ps in var.items():
        r = E.ratio(F.gen_sum(ps, "all"))
        out[f"variation {k}"] = {
            "settings": [str(s) for s in np.load(ps[0])["settings"]], "runs": len(ps),
            "value": E.val_err(F.apply(Wv, r) - F.apply(Wv, nom)),
            "slope": E.val_err(F.apply(Ws, r) - F.apply(Ws, nom))}
    return out


def main() -> int:
    argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    groups = F.template_groups()
    out = {}
    u = F.unfold(True)
    al, tr = F.template_ratios(groups)
    out["nominal"] = pair(u, al, tr)
    w = out["nominal"]["slope_comb"]["weights"]
    un = F.unfold(False)
    aln, trn = F.template_ratios(groups, "all_nc")
    p6, p6n = (E.ratio(F.sim_gen_sum(x)) for x in ("all", "all_nc"))
    out["contact split"] = contact_split(u, un, al, tr, trn, p6, p6n)
    out["slope without contact terms"] = slope_only(un, aln, trn, w)
    out["ranges"] = {n: pair(u, al, tr, *R.limits(n), weights=w) for n in R.RANGES if n != "N"}
    out["q/g"] = qg_shift(u, groups)
    out["jet pT normaliser"] = jet_pt_norm(u, groups)
    out["hadronisation"] = hadronisation(u)
    Ws, Wv = F.slope_matrix(u.sig, LO, HI), F.value_matrix(LO, HI)
    Wsn = F.slope_matrix(un.sig, LO, HI)
    croff = F.gen_sum(sorted(F.CACHE.glob("gen_croff_s32*.npz")), "all")
    out["joint"] = {}
    for lab, r, uu, ws in (
            ("Pythia 6", p6, u, Ws),
            ("Pythia 8 default", tr[list(al).index(F.ALPHA0)], u, Ws),
            ("Pythia 8 CR off", E.ratio(croff), u, Ws),
            ("Pythia 6, no contact terms", p6n, un, Wsn),
            ("Pythia 8 default, no contact terms", trn[list(aln).index(F.ALPHA0)], un, Wsn)):
        out["joint"][lab] = joint(uu, r[0], r[1:], ws, Wv)
    X._dump(out, "e3c_value_slope.json")
    report(out)
    plot(out)
    return 0


def report(out):
    def f(v, n=4, s=""):
        return " ".join(f"{x:{s}.{n}f}" for x in v)

    def show(lab, p):
        print(f"[{lab}]")
        for k in ("value", "slope", "diff"):
            r, c = p[k], p[k + "_comb"]
            print(f"  a_{k:5s} {f(r['a'], 4)} | stat {f(r['stat'])} syst {f(r['syst'])} templ "
                  f"{f(r['template'])} model {f(r['template_model'])} | total {f(r['total'])} | comb "
                  f"{c['a']:.4f} ± {c['total']:.4f} (signed {c['signed']:.4f}, same {c['same_sign']:.4f}, "
                  f"templ {c['template']:.4f}, model {c['template_model']:.4f})")
        print(f"  pulls {f(p['pull'], 1, '+')} | combined {p['pull_comb']:+.2f}; data value "
              f"{f(p['data_value'])} slope {f(p['data_slope'])}; dvalue/da {f(p['b_value'][0], 2)}, "
              f"dslope/da {f(p['b_slope'][0], 2)}; line chi2 {f(p['value_line_chi2'], 1)} | "
              f"{f(p['slope_line_chi2'], 1)}")
    show("nominal", out["nominal"])
    print("  rows of the difference: ")
    for k, v in out["nominal"]["diff"]["rows"].items():
        print(f"     {k:38s} {f(v, 4, '+')}   (value {f(out['nominal']['value']['rows'][k], 4, '+')})")
    for lab, d in out["contact split"].items():
        for k, r in d.items():
            print(f"[{lab}] {k}: data {f(r['data'])} ± {f(r['error'])} | P6 {f(r['p6'])} ({f(r['pull_p6'], 1, '+')}) "
                  f"P8 {f(r['p8'])} ({f(r['pull_p8'], 1, '+')}) | dq/da {f(r['dq_da'], 2, '+')} ± "
                  f"{f(r['dq_da_err'], 2)}, dlnq/dlna {f(r['dlnq_dlna'], 2, '+')}")
    r = out["slope without contact terms"]
    print(f"[no contact terms] a_slope {f(r['slope']['a'])} ± {f(r['slope']['total'])}; combined "
          f"{r['slope_comb']['a']:.4f} ± {r['slope_comb']['total']:.4f}")
    for n, p in out["ranges"].items():
        show(n, p)
    q = out["q/g"]
    print(f"[q/g] a with tagged mix: value {f(q['a_tagged_mix'][0])} slope {f(q['a_tagged_mix'][1])}; "
          f"da_value/dx {f(q['da_value_dx'], 3)}, da_slope/dx {f(q['da_slope_dx'], 3)}; dx needed "
          f"{f(q['dx_needed'], 3, '+')}")
    if out["jet pT normaliser"]:
        for k, r in out["jet pT normaliser"].items():
            print(f"[jet pT] a_{k}: {f(r['a'])} ± {f(r['total'])} (stat {f(r['stat'])}, templ "
                  f"{f(r['template'])}, " + ", ".join(f"{a} {f(b)}" for a, b in r["rows"].items())
                  + f"); data {f(r['data'])}")
    for k, r in out["hadronisation"].items():
        print(f"[{k}] " + "; ".join(f"d{o} " + " ".join(f"{a:+.4f}±{b:.4f}" for a, b in zip(*r[o]))
                                    for o in ("value", "slope")))
    for k, r in out["joint"].items():
        print(f"[data - {k}] " + " | ".join(
            f"dv {x['value']:+.4f}±{x['value_err']:.4f} ds {x['slope']:+.4f}±{x['slope_err']:.4f} "
            f"rho {x['rho']:+.2f} chi2 {x['chi2']:.1f}" for x in r))


def plot(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axs = plt.subplots(1, 3, figsize=(17, 5))
    x = np.arange(5)
    lab = E.PT_LABELS + ["4 bins"]
    ax, p = axs[0], out["nominal"]
    for k, col, dx, txt in (("value", "#5b4b9a", -0.1, "from the ratio value"),
                            ("slope", "#c2571a", 0.1, "from the slope")):
        a = np.append(p[k]["a"], p[k + "_comb"]["a"])
        e = np.append(p[k]["total"], p[k + "_comb"]["total"])
        ax.errorbar(x + dx, a, yerr=e, fmt="o" if k == "slope" else "s", color=col, capsize=3, label=txt)
    ax.axhline(F.ALPHA0, color="0.4", ls="--", lw=1, label="Pythia 8 default 0.1365")
    ax.axvline(3.5, color="0.8", lw=0.8)
    ax.set_xticks(x, lab)
    ax.set_xlabel("jet pT [GeV]")
    ax.set_ylabel("TimeShower:alphaSvalue (not α_s(m_Z))")
    ax.set_ylim(0.112, None)
    ax.set_title("(a) effective coupling", fontsize=12)
    ax.legend(fontsize=9)
    ax = axs[1]
    al = np.array(sorted(F.template_groups()))
    for part, col, mk in (("all", "k", "o"), ("distinct triples", "#1b7f79", "s"), ("contact terms", "#c2571a", "D")):
        r = out["contact split"][part]["value"]
        t, e, ref = (np.asarray(r["templates"])[:, 0], np.asarray(r["templates_err"])[:, 0], r["p8"][0])
        ax.errorbar(al, t / ref, yerr=e / ref, fmt=mk + "-", color=col, ms=5, lw=1.2, label=part)
        ax.errorbar([0.171 + 0.002 * "osD".index(mk)], [r["data"][0] / ref], yerr=[r["error"][0] / ref],
                    fmt=mk, color=col, mfc="white", ms=7, capsize=3)
    ax.axvline(0.168, color="0.8", lw=0.8)
    ax.text(0.1735, 0.005, "data", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=10)
    ax.set_xlabel("TimeShower:alphaSvalue")
    ax.set_ylabel("mean ratio / Pythia 8 default")
    ax.set_title("(b) value in 375–450 GeV, by type of triple", fontsize=12)
    ax.legend(fontsize=9)
    ax = axs[2]
    from matplotlib.patches import Ellipse
    ax.set_title("(c) generator − data, 375–450 GeV (o) … 700–1000 (D)", fontsize=12)
    for (g, col) in (("Pythia 6", "#1b7f79"), ("Pythia 8 default", "#c2571a")):
        for r, mk in zip(out["joint"][g], "osvD"):
            v, s = -r["value"], -r["slope"]
            ax.plot(v, s, mk, color=col, ms=6, label=g if mk == "o" else None)
            C = np.array([[r["value_err"]**2, r["rho"] * r["value_err"] * r["slope_err"]],
                          [r["rho"] * r["value_err"] * r["slope_err"], r["slope_err"]**2]])
            w, vec = np.linalg.eigh(C)
            ax.add_patch(Ellipse((v, s), *(2 * np.sqrt(w)), angle=np.degrees(np.arctan2(vec[1, 0], vec[0, 0])),
                                 fc="none", ec=col, lw=1, alpha=0.7))
    ax.plot(0, 0, "k*", ms=13, label="data")
    ax.axhline(0, color="0.8", lw=0.8)
    ax.axvline(0, color="0.8", lw=0.8)
    ax.set_xlabel("ratio value, R_L 0.05–0.4")
    ax.set_ylabel("slope")
    ax.legend(fontsize=9)
    fig.tight_layout()
    p = E.REPO / "results" / "figures" / "eec_e3c_value_slope.png"
    fig.savefig(p, dpi=130)
    plt.close(fig)
    print(f"-> {p.relative_to(E.REPO)}")


if __name__ == "__main__":
    raise SystemExit(main())
