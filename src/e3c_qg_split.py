"""Can the quark/gluon composition effect be seen in the data? (docs/e3c_followups.md, part C)

Splits of the jets with different quark fractions: |eta_jet| intervals and leading / second jet.

Stage ``generator`` (default) decides what is detectable, from generator-level jets only (Pythia 6: MOD
SIM GEN with ``hard_pid``; Pythia 8: hard-parton tag of pythia_jets.py). Per jet-pT bin, for two groups
A and B:
  quark fraction (of the tagged jets) and its difference;
  observable (E3C/E2C slope over R_L 0.05-0.4, half-rise R_L <pT> of the E2C) and its difference;
  the part from the composition: both groups built from the *same* quark- and gluon-jet correlators
  (all jets of the pT bin) with their own quark fractions;
  the rest: quark jets of A minus quark jets of B, and gluon jets likewise (flavour held fixed).

Stage ``data`` unfolds each |eta| group with its own response and compares.

``--more-p8`` uses 24 default and 24 CR-off Pythia 8 runs instead of 8 and 4 (docs/e3c_followups.md §C4).
Only the response-model row and the Pythia 8 prediction depend on them.

Usage (after e3c_inputs.py): python src/e3c_qg_split.py [--stage data] [--more-p8]
Output: results/tables/e3c_qg_split_<stage>[_morep8].json
"""

from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import e3c_followups as F  # noqa: E402
import e3c_inputs as I  # noqa: E402
import unfold_e3c as X  # noqa: E402
from halfrise_study import half_rise  # noqa: E402

KEYS = ("S2", "S3", "W", "WPT")
MORE_P8 = {"nominal": ("s22*", "s23*", "s24*"), "croff": ("s32*", "s33*", "s34*")}      # §C4


def more_runs(kind):
    """The 24 Pythia 8 runs of §C4 of one kind; refuses an incomplete set."""
    ps = [p for x in MORE_P8[kind] for p in sorted(F.PYTHIA.glob(f"{kind}_{x}.npz"))]
    if len(ps) != 24:
        raise SystemExit(f"--more-p8 needs 24 {kind} runs, found {len(ps)}")
    return ps


def add(*sums):
    return {k: sum(s[k] for s in sums) for k in KEYS}


def mix(q, g, xq):
    """E2C and E3C sums of a mixture with quark-jet fraction ``xq`` (replicas, pT bins).

    ``q`` and ``g`` are sums over quark and gluon jets; S / W is the mean correlator per jet.
    """
    out = {}
    for k in ("S2", "S3"):
        out[k] = (xq[..., None] * q[k] / q["W"][..., None]
                  + (1 - xq)[..., None] * g[k] / g["W"][..., None])
    return out


def half_rises(s2, mean_pt):
    return np.array([[half_rise(s2[b, k], mean_pt[b, k]) for k in range(s2.shape[1])]
                     for b in range(s2.shape[0])])


def compare(get, A, B, W):
    """Observables of groups A and B (lists of level suffixes) from ``get(level) -> sums``."""
    s = {(f, n): add(*(get(f"{f}_{x}") for x in g)) for f in ("all", "quark", "gluon")
         for n, g in (("A", A), ("B", B))}
    inc = {f: get(f) for f in ("quark", "gluon")}
    xq = {n: s["quark", n]["W"] / (s["quark", n]["W"] + s["gluon", n]["W"]) for n in "AB"}
    share = {n: s["all", n]["W"] for n in "AB"}
    slope = lambda d: F.apply(W, E.ratio(d))                           # noqa: E731
    mpt = {(f, n): v["WPT"] / v["W"] for (f, n), v in s.items()}
    mpt_all = add(inc["quark"], inc["gluon"])
    mpt_all = mpt_all["WPT"] / mpt_all["W"]
    hr = lambda d, m: half_rises(d["S2"], m)                           # noqa: E731
    ve = E.val_err
    m = {n: mix(inc["quark"], inc["gluon"], xq[n]) for n in "AB"}
    out = {"quark_fraction": {n: ve(xq[n]) for n in "AB"}, "d_quark_fraction": ve(xq["A"] - xq["B"]),
           "jet_share_A": ve(share["A"] / (share["A"] + share["B"]))}
    for name, f, fm in (
            ("slope", lambda fl, n: slope(s[fl, n]), lambda n: slope(m[n])),
            ("half_rise", lambda fl, n: hr(s[fl, n], mpt[fl, n]), lambda n: hr(m[n], mpt_all))):
        out[name] = {"A": ve(f("all", "A")), "B": ve(f("all", "B")),
                     "diff": ve(f("all", "A") - f("all", "B")),
                     "composition": ve(fm("A") - fm("B")),
                     "quark_fixed": ve(f("quark", "A") - f("quark", "B")),
                     "gluon_fixed": ve(f("gluon", "A") - f("gluon", "B"))}
    return out


GROUPS = {"|eta| 0-0.5 vs 1.5-1.9": (("eta0",), ("eta3",)),
          "|eta| 0-0.5 vs 1.0-1.9": (("eta0",), ("eta2", "eta3")),
          "|eta| 0-1.0 vs 1.0-1.9": (("eta0", "eta1"), ("eta2", "eta3")),
          "second vs leading jet": (("rank1",), ("rank0",))}


def generator(sig, more_p8=False):
    W = F.slope_matrix(sig, *X.FIT_RANGE)
    groups = F.template_groups(tuple(f"nominal_{x}" for x in MORE_P8["nominal"]) if more_p8 else ("nominal_s22*",))
    src = {"Pythia 6": F.sim_gen_sum, "Pythia 8": lambda lv: F.gen_sum(groups[F.ALPHA0], lv)}
    out = {}
    for gname, get in src.items():
        cache: dict = {}

        def g(lv, get=get, cache=cache):
            if lv not in cache:
                cache[lv] = get(lv)
            return cache[lv]
        out[gname] = {n: compare(g, A, B, W) for n, (A, B) in GROUPS.items()}
        out[gname]["by_eta"] = {
            i: E.val_err(g(f"quark_eta{i}")["W"] / (g(f"quark_eta{i}")["W"] + g(f"gluon_eta{i}")["W"]))
            for i in range(I.N_ETA)}
    return out


CATS = {"|eta| 0-0.5 vs 1.5-1.9": ((0,), (3,)), "|eta| 0-0.5 vs 1.0-1.9": ((0,), (2, 3)),
        "|eta| 0-1.0 vs 1.0-1.9": ((0, 1), (2, 3))}
# sources whose size could differ between the |eta| groups: "independent" applies them to one group only
ETA_DEPENDENT = ("tracking efficiency (3%)", "dense-core tracking (3%, dR < 0.01)",
                 "jet pT resolution (+10%)", "jet energy scale (±3%)")


def difference_rows(sa, sb, independent):
    """Systematic rows of A - B from per-source alternatives ``{source: (n_alt, 4)}``.

    Coherent: the same variation acts on both groups. ``independent``: the ``ETA_DEPENDENT`` sources
    act on A and B separately (quadrature of the two), nothing cancels.
    """
    def largest(q):
        return q[np.argmax(np.abs(q), axis=0), np.arange(q.shape[1])]
    out = {}
    for k in sa:
        if independent and k in ETA_DEPENDENT:
            out[k] = np.hypot(largest(sa[k]), largest(sb[k]))
        else:
            out[k] = largest(sa[k] - sb[k])
    return out


def data_groups(D=None, more_p8=False):
    """Unfold every |eta| group with its own response; the event weights are shared."""
    inc = F.unfold(True)
    out = {}
    for cats in sorted({c for v in CATS.values() for c in v} | {(1,), (2,)}):
        tag = f"contact_eta{''.join(map(str, cats))}" + ("_morep8" if more_p8 else "")
        p = F.CACHE / f"unfolded_{tag}.npz"
        if D is None and not p.exists():
            D = F.load_data(True)
        S = (F.load_responses(True, cats, more_runs("nominal"), more_runs("croff"))
             if more_p8 and not p.exists() else None)
        out[cats] = F.unfold(True, cats, n_iter=inc.n_iter, D=D, S=S, sig=inc.sig, tag=tag)
    return inc, out


def compare_data(ua, ub, W, mpt, independent):
    """{observable: (difference, stat, rows, total)} of two unfolded groups."""
    obs = {"slope": [(u.value(W), u.replicas(W), F.apply(W, u.resp),
                      {k: F.apply(W, a) for k, a in u.shifts.items()}) for u in (ua, ub)],
           "half_rise": [(m * u.extra["hr"], m * u.extra["hr_boot"], m * u.extra["hr_resp"],
                          {k: m * u.extra[f"hr_shift__{k}"] for k in u.shifts})
                         for u, m in zip((ua, ub), mpt)]}
    out = {}
    for o, (a, b) in obs.items():
        rows = difference_rows(a[3], b[3], independent)
        rows[F.RESPONSE_STAT] = np.hypot(*(np.nanstd(x[2], 0, ddof=1) for x in (a, b)))
        stat = np.nanstd(a[1] - b[1], 0, ddof=1)
        out[o] = {"A": a[0], "B": b[0], "a": a[0] - b[0], "stat": stat, "rows": rows, "syst": F.quad(rows),
                  "total": np.hypot(stat, F.quad(rows)), "template": np.zeros(4),
                  "template_model": np.zeros(4)}
    return out


def data_stage(gen, more_p8=False):
    inc, un = data_groups(more_p8=more_p8)
    W = F.slope_matrix(inc.sig, *X.FIT_RANGE)
    mean_pt = {}
    for c in un:
        s = add(*(F.sim_gen_sum(f"all_eta{i}") for i in c))
        mean_pt[c] = (s["WPT"] / s["W"])[0]
    out = {"groups": {str(c): {"slope": u.value(W), "stat": np.nanstd(u.replicas(W), 0, ddof=1),
                               "syst": F.quad(u.rows(W)), "half_rise": mean_pt[c] * u.extra["hr"],
                               "half_rise_stat": mean_pt[c] * np.nanstd(u.extra["hr_boot"], 0, ddof=1),
                               "mean_pt": mean_pt[c]} for c, u in un.items()}, "differences": {}}
    for n, (a, b) in CATS.items():
        r = {}
        for lab, ind in (("coherent", False), ("independent", True)):
            r[lab] = compare_data(un[a], un[b], W, (mean_pt[a], mean_pt[b]), ind)
        r["combined"] = {}
        for o in ("slope", "half_rise"):
            for lab in ("coherent", "independent"):
                d = r[lab][o]
                w = 1 / d["total"] ** 2
                cd = F.combine(d, weights=w)
                c = {"data": cd["a"], "stat": cd["stat"], "total": cd["total"], "weights": cd["weights"]}
                for g in ("Pythia 6", "Pythia 8"):
                    for k in ("diff", "composition", "quark_fixed", "gluon_fixed"):
                        v, e = gen[g][n][o][k]
                        c[f"{g} {k}"] = (float(cd["weights"] @ v), float(np.sqrt(np.sum((cd["weights"] * e) ** 2))))
                r["combined"][f"{o}, {lab}"] = c
        out["differences"][n] = r
    return out


def report_data(out):
    def f(v, n=4):
        return " ".join(f"{x:+.{n}f}" for x in v)
    for c, g in out["groups"].items():
        print(f"|eta| bins {c}: slope {f(g['slope'])} ± {f(g['stat'])} ± {f(g['syst'])}; half-rise "
              f"{f(g['half_rise'], 3)} ± {f(g['half_rise_stat'], 3)}; <pT> {f(g['mean_pt'], 0)}")
    for n, r in out["differences"].items():
        for o, nd in (("slope", 4), ("half_rise", 3)):
            for lab in ("coherent", "independent"):
                d, c = r[lab][o], r["combined"][f"{o}, {lab}"]
                print(f"[{n}] {o} ({lab}): {f(d['a'], nd)} ± stat {f(d['stat'], nd)} ± syst "
                      f"{f(d['syst'], nd)}; combined {c['data']:+.{nd}f} ± {c['total']:.{nd}f} "
                      f"({c['data'] / c['total']:+.1f} sigma) | " + ", ".join(
                          f"{k} {v[0]:+.{nd}f}±{v[1]:.{nd}f}" for k, v in c.items() if k.startswith("Pythia")))
        for k, v in r["coherent"]["slope"]["rows"].items():
            print(f"      {k:38s} {f(v)}")


def plot_data(out, gen, name):
    """Slope difference of every group pair: data against the composition effect of both generators."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, len(CATS), figsize=(16, 4.6), sharey=True)
    x = np.arange(5)
    for ax, n in zip(axs, ("|eta| 0-0.5 vs 1.0-1.9", "|eta| 0-1.0 vs 1.0-1.9", "|eta| 0-0.5 vs 1.5-1.9")):
        r = out["differences"][n]
        d, c = r["independent"]["slope"], r["combined"]["slope, independent"]
        ax.errorbar(x, np.append(d["a"], c["data"]), yerr=np.append(d["total"], c["total"]), fmt="o",
                    color="k", capsize=3, label="data (stat ⊕ syst)")
        for g, col, dx in (("Pythia 6", "#1b7f79", -0.18), ("Pythia 8", "#c2571a", 0.18)):
            v = np.append(gen[g][n]["slope"]["composition"][0], c[f"{g} composition"][0])
            ax.plot(x + dx, v, "_", color=col, ms=16, mew=3, label=f"{g}, quark-fraction effect only")
        ax.axhline(0, color="0.5", lw=1)
        ax.axvline(3.5, color="0.8", lw=0.8)
        ax.set_xticks(x, E.PT_LABELS + ["4 bins"])
        ax.set_xlabel("jet pT [GeV]")
        a, b = n.replace("|eta| ", "").split(" vs ")
        ax.set_title(f"|η| {a} minus {b}".replace("-", "–"), fontsize=12)
    axs[0].set_ylabel("difference of the E3C/E2C slope")
    h, t = axs[0].get_legend_handles_labels()
    fig.legend(h, t, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 0.02), fontsize=11)
    p = E.REPO / "results" / "figures" / name
    fig.savefig(p, dpi=130, bbox_inches="tight")
    plt.close(fig)
    print(f"-> {p.relative_to(E.REPO)}")


def report_generator(out):
    def f(v, n=4):
        return " ".join(f"{a:+.{n}f}±{e:.{n}f}" for a, e in zip(*v))
    for g, o in out.items():
        print(f"== {g}: quark fraction per |eta| interval")
        for i, v in o["by_eta"].items():
            print(f"   {I.ETA_EDGES[i]}-{I.ETA_EDGES[i + 1]}: {f(v, 3)}")
        for n, c in o.items():
            if n == "by_eta":
                continue
            print(f" {n}: d(quark fraction) {f(c['d_quark_fraction'], 3)}; weight share of A "
                  + " ".join(f"{x:.2f}" for x in c["jet_share_A"][0]))
            for ob in ("slope", "half_rise"):
                for k in ("diff", "composition", "quark_fixed", "gluon_fixed"):
                    print(f"   {ob:9s} {k:12s} {f(c[ob][k], 4 if ob == 'slope' else 3)}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=("generator", "data"), default="generator")
    ap.add_argument("--more-p8", action="store_true", help="24 + 24 Pythia 8 runs (§C4)")
    args = ap.parse_args()
    sfx = "_morep8" if args.more_p8 else ""
    # fit weights: bootstrap errors of the unfolded inclusive data
    out = generator(F.unfold(True).sig, args.more_p8)
    if args.stage == "generator":
        report_generator(out)
        X._dump(out, f"e3c_qg_split_generator{sfx}.json")
    else:
        res = data_stage(out, args.more_p8)
        report_data(res)
        X._dump(res, f"e3c_qg_split_data{sfx}.json")
        if args.more_p8:
            plot_data(res, out, "eec_e3c_qg_split.png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
