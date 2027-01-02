"""Stage 3 of docs/alphas_extraction.md: generator corrections from the parton level to the measured definition.

Runs (data/interim/pythia_jets, all stored with --all-particles, 50,000 events each):
  ax_par_a<c>_s*    Pythia 8, partons: HadronLevel:all = off, PartonLevel:MPI = off; TimeShower:alphaSvalue 0.<c>
  ax_hadnompi_*     Pythia 8, hadrons, MPI off
  ax_had_a<c>_s*    Pythia 8, hadrons, MPI on
  hw_par_s*, hw_had_s*   Herwig 7.3, the build without hadronisation, decays and MPI, and the default one
  ax_parnoisr_*, hw_parnoisr_*   the parton levels without initial-state radiation (attempt T3)
Levels of every run (contact terms always included; "all": pT > 0.2 GeV, the cut of the samples):
  all, all1 (> 1 GeV), ch (charged), ch1 (charged > 1 GeV), each with the jet-pT and the sum-pT normaliser.

  python src/alphas_correction.py --stage inputs --workers 2     # per-run sums
  python src/alphas_correction.py --stage gate                   # criterion of section 2.4, no data
  python src/alphas_correction.py --stage attempts               # other methods, section 3.2
  python src/alphas_correction.py --stage steps                  # step by step, coupling dependence
  python src/alphas_correction.py --stage figure                 # after gate and attempts
Output: results/figures/eec_e3c_alphas_gate.png, results/tables/alphas_correction_{gate,attempts,steps}.json
"""

from __future__ import annotations

import argparse
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import alphas_theory as A  # noqa: E402
import e3c_feasibility as E  # noqa: E402
import unfold_mod as U  # noqa: E402
from jeteec import fastresp  # noqa: E402

RUNS = E.REPO / "data" / "interim" / "pythia_jets"
CACHE = E.REPO / "data" / "interim" / "alphas_correction"
WT = np.array([0.26, 0.46, 0.19, 0.09])
N_BOOT = 100
GROUPS = {"P8 parton": "ax_par_a1365_s*", "P8 hadron, no MPI": "ax_hadnompi_a1365_s*", "P8 hadron": "ax_had_a1365_s*",
          "P8 parton x0.8": "ax_par_a1092_s*", "P8 hadron x0.8": "ax_had_a1092_s*",
          "P8 parton x1.2": "ax_par_a1638_s*", "P8 hadron x1.2": "ax_had_a1638_s*",
          "P8 parton no ISR": "ax_parnoisr_a1365_s*", "HW parton no ISR": "hw_parnoisr_s*",
          "HW parton": "hw_par_s*", "HW hadron": "hw_had_s*"}


def run_file(path):
    """Bootstrap sums of one run for all levels."""
    path = pathlib.Path(path)
    out = CACHE / path.name
    if out.exists():
        return path.name
    d = np.load(path)
    g = E._parts(d["n_ch"], d["pt"], d["eta"], d["phi"], d["charge"])
    jpt = d["jet_pt"]
    jb = E.pt_bin(jpt)
    parton = "par" in path.name
    lev = {"all": g, "all1": g[g.pt > U.PT_MIN]}
    if not parton:
        c = g[g.charge != 0]
        lev.update(ch=c, ch1=c[c.pt > U.PT_MIN])
    L = {}
    for k, p in lev.items():
        h2, h3d, h3c = fastresp.per_jet_histograms(p, U.BINS)
        L[k] = (h2, h3d + h3c, E.ak.to_numpy(E.ak.sum(p.pt, axis=1)).astype(float), jb, jpt)
    acc = E.accumulate(L, d["jet_w"], E._seed(path.name, "alphas-corr"), n_boot=N_BOOT, event=E.event_index(d["jet_event"]))
    CACHE.mkdir(parents=True, exist_ok=True)
    tmp = CACHE / ("tmp_" + path.name)
    np.savez(tmp, n_jets=np.bincount(jb[jb >= 0], minlength=4), **{f"{a}__{k}": v for a, x in acc.items() for k, v in x.items()})
    tmp.rename(out)
    return path.name


def files(group, first=None):
    return sorted(CACHE.glob(GROUPS[group] + ".npz"))[:first]


def ratio(group, level, norm="j", first=None):
    """E3C/E2C (1 + N_BOOT, 4, NR), replica 0 nominal. norm "j": jet pT, "": sum pT."""
    fs = files(group, first)
    if not fs:
        raise FileNotFoundError(group)
    s3 = sum(np.load(f)[f"{level}__S3{norm}"] for f in fs)
    s2 = sum(np.load(f)[f"{level}__S2{norm}"] for f in fs)
    with np.errstate(divide="ignore", invalid="ignore"):
        return s3 / s2


def shape(r, bins):
    y = r[..., bins]
    return y / y.mean(-1, keepdims=True)


def slope(y, bins):
    """Unweighted slope of a shape in ln R_L, any leading axes."""
    x = np.log(A.CENTRES[bins])
    x = x - x.mean()
    return (y * x).sum(-1) / (x**2).sum()


def ve(q):
    """(value, bootstrap error) from an array with replica 0 nominal."""
    return q[0], q[1:].std(0, ddof=1)


def gate():
    """Section 2.4: generator parton level against NLL at alpha_s = 0.118."""
    q = A.quark_fractions()[A.PDF_NOMINAL]
    out = {}
    for rng, b in A.BINS.items():
        t = np.array([A.Shape(k, q[k]).shape(0.118, b) for k in range(4)])
        ts = slope(t, b)
        out[rng] = {"nll": ts}
        print(f"{rng}: NLL slope {np.round(ts, 4)}")
        for g in ("P8 parton", "HW parton"):
            for lev in ("all", "all1"):
                y = shape(ratio(g, lev), b)
                s = slope(y, b)
                d = s / ts - 1
                v, e = ve(d)
                m, em = ve(d @ WT)
                r = {"runs": len(files(g)), "slope": ve(s), "d": (v, e), "mean": (m, em), "bin_dev": y[0] / t - 1}
                if lev == "all":
                    r["verdict"] = ("compatible" if abs(m) <= 0.085 else "not valid" if abs(m) - 1.96 * em > 0.17 else "error term")
                out[rng][f"{g} {lev}"] = r
                print(f"  {g:10s} {lev:4s} ({r['runs']} runs) slope {np.round(r['slope'][0], 4)} +- {np.round(r['slope'][1], 4)}; d {np.round(100 * v, 1)}"
                      f" +- {np.round(100 * e, 1)} %; mean {100 * m:+.1f} +- {100 * em:.1f} % {r.get('verdict', '')}")
                print("       largest bin deviation of the shape per pT bin:", np.round(100 * np.abs(r["bin_dev"]).max(1), 1), "%")
    E_dump(out, "alphas_correction_gate.json")


def E_dump(o, name):
    import unfold_e3c as X
    X._dump(o, name)


ATTEMPT_BINS = {"N": A.BINS["N"], "T2": np.arange(28, 38)}       # 0.048-0.380 and 0.048-0.191
LIMIT = {"N": 0.085, "T2": 0.088}                                # theory error of the mean slope in each range
SHOWER_COUPLING = {"P8": 0.1365, "HW": 0.102337}                 # installed defaults, see section 3.2


def cmw(a, nf=5):
    """MS-bar value of a coupling given in the CMW scheme: solves a = x (1 + K x / 2 pi)."""
    k = (3 * (67 / 18 - np.pi**2 / 6) - 5 * nf / 9) / (2 * np.pi)
    return (np.sqrt(1 + 4 * k * a) - 1) / (2 * k)


def attempts():
    """Section 3.2: T1-T4, generators against the NLL only."""
    q = A.quark_fractions()[A.PDF_NOMINAL]
    nll = lambda a, b: slope(np.array([A.Shape(k, q[k]).shape(a, b) for k in range(4)]), b)  # noqa: E731
    out = {}

    def test(name, gen, group, rng, a=0.118):
        b, lim = ATTEMPT_BINS[rng], LIMIT[rng]
        d = slope(shape(ratio(group, "all"), b), b) / nll(a, b) - 1
        (v, e), (m, em) = ve(d), ve(d @ WT)
        verdict = "compatible" if abs(m) <= lim else "not valid" if abs(m) - 1.96 * em > 2 * lim else "error term"
        out[f"{name} {gen}"] = {"alpha": a, "d": (v, e), "mean": (m, em), "verdict": verdict, "runs": len(files(group))}
        print(f"  {name:22s} {gen} a={a:.4f} ({len(files(group))} runs): d {np.round(100 * v, 1)} +- {np.round(100 * e, 1)}; "
              f"mean {100 * m:+.1f} +- {100 * em:.1f} %  {verdict}")

    for gen, a in SHOWER_COUPLING.items():
        test("T1", gen, f"{gen} parton", "N")
        test("T2", gen, f"{gen} parton", "T2")
        if files(f"{gen} parton no ISR"):
            test("T3 N", gen, f"{gen} parton no ISR", "N")
            test("T3 T2", gen, f"{gen} parton no ISR", "T2")
        test("T4 number itself", gen, f"{gen} parton", "N", a)
        test("T4 read as CMW", gen, f"{gen} parton", "N", cmw(a))
        # coupling the NLL would need, per pT bin (form test of T4)
        s = slope(shape(ratio(f"{gen} parton", "all"), A.BINS["N"]), A.BINS["N"])
        grid = np.linspace(0.08, 0.20, 61)
        t = np.array([nll(x, A.BINS["N"]) for x in grid])
        need = np.stack([np.interp(s[:, k], t[:, k], grid) for k in range(4)], 1)
        out[f"needed coupling {gen}"] = ve(need)
        print(f"  coupling needed by the NLL for {gen}: {np.round(need[0], 4)} +- {np.round(ve(need)[1], 4)}")
    E_dump(out, "alphas_correction_attempts.json")


STEPS = (("NLL-like: partons, jet pT", "parton", "all", "j"), ("hadronisation (no MPI)", "hadron, no MPI", "all", "j"),
         ("underlying event (MPI)", "hadron", "all", "j"), ("pT > 1 GeV", "hadron", "all1", "j"),
         ("charged only", "hadron", "ch1", "j"), ("normaliser sum pT", "hadron", "ch1", ""))


def steps():
    out = {}
    for rng, b in A.BINS.items():
        o = out[rng] = {}
        for gen in ("P8", "HW"):
            prev = None
            print(f"{rng} {gen}: shape slope after each step, and its change in %")
            for name, g, lev, nm in STEPS:
                if not files(f"{gen} {g}") if f"{gen} {g}" in GROUPS else True:
                    continue
                s = slope(shape(ratio(f"{gen} {g}", lev, nm), b), b)
                r = {"slope": ve(s)}
                txt = ""
                if prev is not None:
                    c = s / prev - 1
                    r["change"], r["change_mean"] = ve(c), ve(c @ WT)
                    txt = f"change {np.round(100 * r['change'][0], 1)} +- {np.round(100 * r['change'][1], 1)}; mean {100 * r['change_mean'][0]:+.1f} +- {100 * r['change_mean'][1]:.1f}"
                else:
                    first = s
                prev = s
                o[f"{gen} {name}"] = r
                print(f"   {name:28s} {np.round(r['slope'][0], 4)} +- {np.round(r['slope'][1], 4)}  {txt}")
            tot = prev / first - 1
            o[f"{gen} total"] = {"change": ve(tot), "change_mean": ve(tot @ WT)}
            print(f"   total: {np.round(100 * ve(tot)[0], 1)} +- {np.round(100 * ve(tot)[1], 1)}; mean {100 * ve(tot @ WT)[0]:+.1f} +- {100 * ve(tot @ WT)[1]:.1f}")
            # the 1 GeV threshold in the measured definition itself (charged, sum pT), same runs
            for nm, lab in (("", "sum pT"), ("j", "jet pT")):
                a, c = (slope(shape(ratio(f"{gen} hadron", l, nm), b), b) for l in ("ch", "ch1"))
                q = c / a - 1
                o[f"{gen} threshold charged {lab}"] = {"change": ve(q), "change_mean": ve(q @ WT), "slope_without": ve(a), "slope_with": ve(c)}
                print(f"   1 GeV threshold, charged, {lab}: {np.round(100 * ve(q)[0], 1)} +- {np.round(100 * ve(q)[1], 1)}; mean "
                      f"{100 * ve(q @ WT)[0]:+.1f} +- {100 * ve(q @ WT)[1]:.1f}  (slope {np.round(a[0], 4)} -> {np.round(c[0], 4)})")
        if all(files(f"P8 {lev} {x}") for lev in ("parton", "hadron") for x in ("x0.8", "x1.2")):
            # correction of the shape slope against the coupling, d ln C / d ln a, and the sensitivities of both levels
            sp, sh = {}, {}
            for f, lab in ((0.8, " x0.8"), (1.0, ""), (1.2, " x1.2")):
                sp[f] = slope(shape(ratio("P8 parton" + lab, "all"), b), b)
                sh[f] = slope(shape(ratio("P8 hadron" + lab, "ch1", ""), b), b)
            ln = np.log(1.2 / 0.8)
            for lab, q in (("parton", np.log(sp[1.2] / sp[0.8]) / ln), ("hadron", np.log(sh[1.2] / sh[0.8]) / ln),
                           ("correction", np.log(sh[1.2] / sp[1.2] / (sh[0.8] / sp[0.8])) / ln)):
                o[f"dln/dlna {lab}"] = (ve(q), ve(q @ WT))
                print(f"  d ln({lab} slope)/d ln a: {np.round(ve(q)[0], 2)} +- {np.round(ve(q)[1], 2)}; mean {ve(q @ WT)[0]:+.2f} +- {ve(q @ WT)[1]:.2f}")
    E_dump(out, "alphas_correction_steps.json")


def figure():
    """Generator parton level / NLL per R_L bin (range N), and d of every attempt."""
    import json

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    q = A.quark_fractions()[A.PDF_NOMINAL]
    b = A.BINS["N"]
    t = np.array([A.Shape(k, q[k]).shape(0.118, b) for k in range(4)])
    col = {"P8": "#1f77b4", "HW": "#d95f02"}
    name = {"P8": "Pythia 8", "HW": "Herwig 7"}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3), gridspec_kw={"width_ratios": (1, 1.15)}, layout="constrained")
    for i, g in enumerate(col):
        y = np.einsum("bkj,k->bj", shape(ratio(f"{g} parton", "all"), b) / t, WT)
        a1.errorbar(A.CENTRES[b] * (1 + 0.012 * (2 * i - 1)), *ve(y), fmt="os"[i], ms=5, color=col[g], label=name[g])
    a1.axhline(1, color="0.3", lw=1)
    a1.set_xscale("log")
    a1.set_xticks([0.05, 0.1, 0.2, 0.3], ["0.05", "0.1", "0.2", "0.3"])
    a1.minorticks_off()
    a1.set(xlabel="$R_L$", ylabel="shape: generator partons / NLL(0.118)", title="Mean over the four $p_T$ bins")
    a1.legend(frameon=False)
    res = json.loads((E.REPO / "results/tables/alphas_correction_attempts.json").read_text())
    rows = (("T1", "T1: as planned"), ("T2", "T2: $R_L$ < 0.191"), ("T3 N", "T3: no ISR"), ("T3 T2", "T3: no ISR, $R_L$ < 0.191"),
            ("T4 number itself", "T4: own coupling"), ("T4 read as CMW", "T4: own coupling (CMW)"))
    pos = np.arange(len(rows))[::-1]
    a2.axvspan(-8.5, 8.5, color="0.85", lw=0, label="compatible (theory error)")
    a2.axvline(17, color="0.3", ls="--", lw=1, label="limit 17%")
    for i, g in enumerate(col):
        m = np.array([res[f"{k} {g}"]["mean"] for k, _ in rows], float) * 100
        a2.errorbar(m[:, 0], pos + 0.12 * (1 - 2 * i), xerr=m[:, 1], fmt="os"[i], ms=5, color=col[g], label=name[g])
    a2.set_yticks(pos, [r for _, r in rows])
    a2.set(xlabel="shape slope, generator partons / NLL $-$ 1 [%]", title="Attempts", ylim=(-0.6, len(rows) - 0.4))
    fig.legend(*a2.get_legend_handles_labels(), frameon=False, loc="outside lower right", ncols=4, fontsize=9)
    fig.savefig(E.REPO / "results/figures/eec_e3c_alphas_gate.png", dpi=150)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", nargs="+", choices=("inputs", "gate", "attempts", "steps", "figure"), required=True)
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    if "inputs" in a.stage:
        todo = sorted(p for pat in GROUPS.values() for p in RUNS.glob(pat + ".npz") if not (CACHE / p.name).exists())
        with ProcessPoolExecutor(a.workers) as ex:
            for r in ex.map(run_file, todo):
                print("done", r, flush=True)
    if "gate" in a.stage:
        gate()
    if "attempts" in a.stage:
        attempts()
    if "steps" in a.stage:
        steps()
    if "figure" in a.stage:
        figure()


if __name__ == "__main__":
    main()
