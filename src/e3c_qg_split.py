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

Usage (after e3c_inputs.py): python src/e3c_qg_split.py [--stage data]
Output: results/tables/e3c_qg_split_<stage>.json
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


def generator(sig):
    W = F.slope_matrix(sig, *X.FIT_RANGE)
    groups = F.template_groups(("nominal_s22*",))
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
    args = ap.parse_args()
    if args.stage == "generator":
        # fit weights: bootstrap errors of the unfolded inclusive data
        p = F.CACHE / "unfolded_contact_eta0123.npz"
        sig = F.Unfolded.load(p).sig if p.exists() else np.ones((4, F.NR))
        out = generator(sig)
        report_generator(out)
        X._dump(out, "e3c_qg_split_generator.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
