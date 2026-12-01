"""Why does the charged-EEC half-rise R_L*<pT> fall with jet pT? Generator-level tests.

docs/mod_unfolding_results.md found the unfolded half-rise R_L*<pT> 13 +- 5% lower at 783 GeV
than at 409 GeV (both generators: about 8.5%). Two hypotheses are tested here, at generator
level, with Pythia 8 (``pythia_jets.py``) and Pythia 6 (MOD SIM-gen, ``sim_particles.py``):

(a) **Particle threshold.** A fixed pT > 1 GeV cut removes a larger momentum *fraction*
    z = pT/pT_jet in low-pT jets than in high-pT jets, so it is not a scale-invariant
    selection. Thresholds 0 / 0.5 / 1 / 2 GeV are compared with a threshold proportional to
    the jet pT, pT > pT_jet / 409 (= 1 GeV at the <pT> of the 375-450 GeV bin). If the ratio
    moves to 1 with the proportional threshold, the fixed threshold is the cause.
(b) **Quark/gluon mix.** Quark and gluon jets have different transition angles and the gluon
    fraction falls with pT. The EEC is computed separately for quark and gluon jets, and the
    mixture is recomputed with the quark/gluon jet fractions of the 375-450 bin in every bin.

The EEC is that of unfold_mod.py: pairs i < j of the selected charged particles, weight
2 z_i z_j with z normalised to the scalar sum over the selected particles, 50 log bins in
1e-3..1, unit-area shape, half-rise as in analyze_mod.py (``_half_rise``), times the mean jet
pT of the bin. Jets are binned in *generator* jet pT (Pythia 8 jet pT, SIM matched GEN-jet pT).
Statistical errors: Poisson(1) jet bootstrap with a fixed seed per input file.

Usage:
  python src/halfrise_study.py --pythia data/interim/pythia_jets/nominal_s2234[5-8].npz \
      --sim-files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 SIM1400:2 SIM1800:2
Output: results/tables/halfrise_study.json, results/figures/eec_halfrise_study.png
"""

from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import awkward as ak
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

from analyze_mod import PT_EDGES, _half_rise  # noqa: E402
from jeteec import eec as eec_mod  # noqa: E402
from jeteec import matching  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
BINS = np.logspace(-3, 0, 51)
NR = len(BINS) - 1
CENTRES = np.sqrt(BINS[:-1] * BINS[1:])
DLOG = np.diff(np.log(BINS))
NPT = len(PT_EDGES) - 1
REF_PT = 409.0          # GeV: the proportional threshold equals 1 GeV at this jet pT
# threshold rules: (name, fixed GeV, fraction of jet pT)
RULES = (("0", 0.0, 0.0), ("0.5", 0.5, 0.0), ("1", 1.0, 0.0), ("2", 2.0, 0.0),
         ("pT_jet/409", 0.0, 1.0 / REF_PT))
FLAV = ("quark", "gluon", "other")
N_BOOT = 40


def flavour_class(pid):
    """0 = quark (|id| 1..6), 1 = gluon (21), 2 = not associated / other."""
    a = np.abs(np.asarray(pid))
    return np.where((a >= 1) & (a <= 6), 0, np.where(a == 21, 1, 2))


def threshold_keep(pt, jet_pt_per_particle, fixed, frac):
    """Particle selection pT > max(fixed, frac * pT_jet)."""
    return np.asarray(pt) > np.maximum(fixed, frac * np.asarray(jet_pt_per_particle))


def pt_bin(pt):
    b = np.searchsorted(PT_EDGES, pt, side="right") - 1
    return np.where((b >= 0) & (b < NPT), b, -1)


def _seed(name):
    return int(hashlib.sha256(f"{name}:halfrise".encode()).hexdigest()[:12], 16)


def accumulate(jet_pt, w, flav, n, pt, eta, phi, name, n_boot=N_BOOT, chunk=20000):
    """Weighted sums per (replica, rule, pT bin, flavour): EEC histogram, jet weight, w*pT.

    Replica 0 is nominal, 1..n_boot are Poisson(1) jet bootstrap replicas (seed from ``name``).
    Returns dict with H (B, rules, NPT, 3, NR), W and WPT (B, rules, NPT, 3).
    """
    rng = np.random.default_rng(_seed(name))
    nb = n_boot + 1
    H = np.zeros((nb, len(RULES), NPT, 3, NR))
    W = np.zeros((nb, len(RULES), NPT, 3))
    WPT = np.zeros_like(W)
    jb = pt_bin(jet_pt)
    fc = flavour_class(flav)
    off = np.concatenate([[0], np.cumsum(n)])
    for lo in range(0, len(jet_pt), chunk):
        hi = min(lo + chunk, len(jet_pt))
        sel = np.arange(lo, hi)
        rep = np.vstack([np.ones(hi - lo), rng.poisson(1.0, size=(n_boot, hi - lo))]) * w[sel]
        a, b = off[lo], off[hi]
        cnt = n[sel]
        jpp = np.repeat(jet_pt[sel], cnt)
        for r, (_, fixed, frac) in enumerate(RULES):
            k = threshold_keep(pt[a:b], jpp, fixed, frac)
            jet_local = np.repeat(np.arange(hi - lo), cnt)
            c2 = np.bincount(jet_local[k], minlength=hi - lo)
            parts = ak.zip({f: ak.unflatten(np.asarray(x[a:b][k], float), c2)
                            for f, x in (("pt", pt), ("eta", eta), ("phi", phi))})
            h = matching.per_jet_hist(parts, BINS)
            ok = (jb[sel] >= 0) & (c2 >= 2)
            for kb in range(NPT):
                for f in range(3):
                    m = ok & (jb[sel] == kb) & (fc[sel] == f)
                    if not m.any():
                        continue
                    H[:, r, kb, f] += rep[:, m] @ h[m]
                    W[:, r, kb, f] += rep[:, m].sum(1)
                    WPT[:, r, kb, f] += rep[:, m] @ jet_pt[sel][m]
    return {"H": H, "W": W, "WPT": WPT}


def half_rise(hist, mean_pt):
    """Half-rise R_L * <pT> of one histogram (any normalisation; NaN if empty)."""
    if not np.any(hist > 0):
        return np.nan
    return _half_rise(CENTRES, eec_mod.shape(hist / DLOG, BINS)) * mean_pt


def mixture(H, W, x):
    """EEC of a quark/gluon mixture with jet fractions ``x`` (quark, gluon) from per-flavour sums.

    ``H[f]`` is the summed jet-weighted histogram of flavour f, ``W[f]`` its jet weight, so
    ``H[f] / W[f]`` is the mean per-jet EEC of that flavour.
    """
    return sum(x[f] * H[f] / W[f] for f in range(2) if W[f] > 0)


def analyse(acc):
    """Half-rises per rule and bin, quark/gluon split, fixed-mix counterfactual, with errors."""
    H, W, WPT = acc["H"], acc["W"], acc["WPT"]
    nb = H.shape[0]
    out = {}
    reps = {}
    for r, (rname, _, _) in enumerate(RULES):
        res = {k: np.zeros((nb, NPT)) for k in ("all", "quark", "gluon", "fixed_mix")}
        xq = np.zeros((nb, NPT))
        mpt = np.zeros((nb, NPT))
        for i in range(nb):
            for kb in range(NPT):
                Hk, Wk = H[i, r, kb], W[i, r, kb]
                m = WPT[i, r, kb].sum() / Wk.sum()
                mpt[i, kb] = m
                res["all"][i, kb] = half_rise(Hk.sum(0), m)
                for f, nm in ((0, "quark"), (1, "gluon")):
                    res[nm][i, kb] = half_rise(Hk[f], WPT[i, r, kb, f] / Wk[f])
                xq[i, kb] = Wk[0] / Wk[:2].sum()
            x0 = (xq[i, 0], 1 - xq[i, 0])
            for kb in range(NPT):
                Hk, Wk = H[i, r, kb], W[i, r, kb]
                # quark/gluon fractions frozen at the 375-450 GeV value; "other" jets dropped
                res["fixed_mix"][i, kb] = half_rise(mixture(Hk, Wk, x0), mpt[i, kb])
        o = {"mean_pt": mpt[0], "quark_fraction": xq[0], "quark_fraction_err": xq[1:].std(0, ddof=1)}
        for k, v in res.items():
            o[k] = v[0]
            o[k + "_err"] = v[1:].std(0, ddof=1)
            rat = v[:, 3] / v[:, 0]
            o[k + "_ratio"] = (float(rat[0]), float(rat[1:].std(ddof=1)))
            reps[(rname, k)] = rat
        out[rname] = o
    # paired (same bootstrap replica) differences of the 700-1000 / 375-450 ratio: the rules
    # and the q/g counterfactual use the same jets, so most of the noise cancels
    for rname in out:
        for k in ("all", "fixed_mix"):
            d = reps[(rname, k)] - reps[("1", "all")]
            out[rname][k + "_ratio_minus_nominal"] = (float(d[0]), float(d[1:].std(ddof=1)))
    return out


def _pythia_one(path):
    d = np.load(path)
    return accumulate(d["jet_pt"], d["jet_w"], d["flavour"], d["n_ch"], d["pt"], d["eta"],
                      d["phi"], pathlib.Path(path).name)


def _sim_one(path):
    d = np.load(path)
    return accumulate(d["gen_pt"], d["weight"], d["hard_pid"], d["g_n"], d["g_pt"], d["g_eta"],
                      d["g_phi"], pathlib.Path(path).name), float(d["orig_total_weight"])


def _sum(accs, scales=None):
    scales = scales or [1.0] * len(accs)
    return {k: sum(a[k] * s for a, s in zip(accs, scales)) for k in accs[0]}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pythia", nargs="+", required=True, help="pythia_jets.py outputs")
    ap.add_argument("--sim-files", nargs="*", default=[], help="SIM slices NAME:N (optional)")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    results = {}
    with ProcessPoolExecutor(args.workers) as ex:
        p8 = list(ex.map(_pythia_one, args.pythia))
        # Pythia 8 files: equal-size runs, each with weights of mean 1 -> plain sum
        results["Pythia 8.318"] = analyse(_sum(p8))
        if args.sim_files:
            import energyflow as ef

            from analyze_mod_sim import SIM_SLICES, _sim_files, slice_weight_scale
            from sim_particles import CACHE
            info = ef.datasets.mod._get_dataset_info("CMS2011AJets")["total_weights"]
            files = _sim_files(args.sim_files)
            paths = [str(CACHE / (f.stem + ".npz")) for _, f in files]
            sim = list(ex.map(_sim_one, paths))
            scales = []
            for (name, _), _x in zip(files, sim):
                ow = [s[1] for (nm, _), s in zip(files, sim) if nm == name]
                scales.append(slice_weight_scale(info[f"{name}_Jet300_pT375-infGeV"], ow))
            assert all(n in SIM_SLICES for n, _ in files)
            results["Pythia 6 Z2 (SIM gen)"] = analyse(_sum([s[0] for s in sim], scales))
    for gen, res in results.items():
        print(f"== {gen}")
        print("   quark-jet fraction per bin: " + " ".join(
            f"{x:.3f}" for x in res["1"]["quark_fraction"]))
        print("   rule          half-rise R_L*<pT> [GeV] per bin (all jets)        ratio 700-1000/375-450:"
              " all | quark | gluon | q/g mix fixed || minus (all, pT > 1), paired: all | q/g fixed")
        for rname, o in res.items():
            print(f"   {rname:12s} " + " ".join(f"{a:.3f}±{e:.3f}" for a, e in zip(o["all"], o["all_err"]))
                  + "   " + " | ".join(f"{o[k + '_ratio'][0]:.3f}±{o[k + '_ratio'][1]:.3f}"
                                       for k in ("all", "quark", "gluon", "fixed_mix"))
                  + " || " + " | ".join(f"{o[k + '_ratio_minus_nominal'][0]:+.3f}±"
                                        f"{o[k + '_ratio_minus_nominal'][1]:.3f}"
                                        for k in ("all", "fixed_mix")))
    tables = REPO / "results" / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    with open(tables / "halfrise_study.json", "w") as f:
        json.dump(_tojson({"rules": [r[0] for r in RULES], "ref_pt": REF_PT, "n_boot": N_BOOT,
                           "pythia": args.pythia, "sim_files": args.sim_files,
                           "results": results}), f, indent=1)
    _plot(results)
    return 0


def replot():
    """Redraw the figure from results/tables/halfrise_study.json (no recomputation)."""
    with open(REPO / "results" / "tables" / "halfrise_study.json") as f:
        res = json.load(f)["results"]
    _plot({g: {r: {k: np.asarray(v) for k, v in o.items()} for r, o in rr.items()}
           for g, rr in res.items()})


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


def _plot(results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from jeteec import plot as plot_mod
    plot_mod.use_style("CMS")
    fig, axs = plt.subplots(1, 3, figsize=(20, 6.2))
    gens = list(results)
    for ax, gen in zip(axs, gens):
        res = results[gen]
        for i, (rname, _, _) in enumerate(RULES):
            o = res[rname]
            y = o["all"] / o["all"][0]
            e = o["all_err"] / o["all"][0]
            ax.errorbar(o["mean_pt"] + 3 * i, y, yerr=e, fmt="o-", ms=4, capsize=2,
                        label=f"pT > {rname} GeV" if rname[0].isdigit() else f"pT > {rname}")
        o = res["1"]
        for k, ls, lab in (("quark", "--", "pT > 1, quark jets"), ("gluon", ":", "pT > 1, gluon jets"),
                           ("fixed_mix", "-.", "pT > 1, q/g mix of 375-450 fixed")):
            ax.plot(o["mean_pt"], o[k] / o[k][0], ls=ls, color="k", lw=1.6, label=lab)
        ax.axhline(1, color="0.6", lw=0.8)
        ax.set_xlabel(r"$\langle p_T^{jet} \rangle$ [GeV]")
        ax.set_title(gen, fontsize=13)
        ax.set_ylim(0.8, 1.15)
        ax.set_ylabel("half-rise / its 375-450 value", fontsize=15)
    axs[0].legend(fontsize=9, ncol=2, loc="lower left")
    ax = axs[2]
    for gen, mk in zip(gens, ("o", "s")):
        o = results[gen]["1"]
        for k, c in (("quark", "C0"), ("gluon", "C3"), ("all", "k")):
            ax.errorbar(o["mean_pt"], o[k], yerr=o[k + "_err"], fmt=mk + ("-" if mk == "o" else "--"),
                        color=c, ms=5, capsize=2, label=f"{gen.split(' (')[0]}, {k}")
    ax.set_xlabel(r"$\langle p_T^{jet} \rangle$ [GeV]")
    ax.set_ylabel(r"half-rise $R_L \langle p_T \rangle$ [GeV]", fontsize=15)
    ax.set_title("charged, pT > 1 GeV: quark vs gluon jets", fontsize=13)
    ax.set_ylim(1.5, 6.5)
    ax.legend(fontsize=9, ncol=2, loc="upper left")
    fig.tight_layout()
    out = REPO / "results" / "figures" / "eec_halfrise_study.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    plot_mod.save(fig, str(out))
    plt.close(fig)
    print(f"figure -> {out.relative_to(REPO)}")


if __name__ == "__main__":
    raise SystemExit(main())
