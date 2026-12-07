"""Detector-level charged EEC in the selection of arXiv:2201.07800, and what its conventions change.

arXiv:2201.07800 (Komiske, Moult, Thaler, Zhu; same CMS 2011A MOD data) shows the charged-hadron
EEC of anti-kT R = 0.5 jets with pT in [500, 550] GeV and |eta| < 1.9, from charged PFCs after
CHS with PFC pT > 1 GeV, not unfolded. Its definition (their Eq. (2), from the arXiv TeX) weights
pairs by E_i E_j / E_jet^N with "the standard longitudinally-boost-invariant transverse momentum
pT as the energy coordinate and dR = sqrt(dy^2 + dphi^2) in the rapidity-azimuth plane".
The figure's y axis is "Normalized EEC" (label text of figs/EEC_cha.pdf); the normalisation is
not specified further.

No numerical values of that paper are public (checked: arXiv source, INSPIRE, HEPData, the
cited code repository, Zenodo; see docs/mod_unfolding_followups.md). This script therefore makes the
same selection here and reports what can be compared with statements *written in the text*:
  * the transition sits at R_L ~ Lambda_QCD / pT ~ 1e-2;
  * below it, R_L dSigma/dR_L ~ R_L^2 (free hadrons), i.e. slope 2 per log R_L;
  * above R_L ~ 0.5 the jet boundary.
It also quantifies the convention differences between this repository and the paper:
  (1) angle: pseudorapidity (this repository) vs rapidity (paper);
  (2) weight normaliser: scalar sum of the selected charged pT (this repository) vs jet pT^2
      (paper; corrected jet pT is used, the paper does not say which);
  (3) jet selection on corrected vs uncorrected jet pT.
Shapes are unit area in d log R_L over 1e-3..1 (``jeteec.eec.shape``), 50 log bins.

Usage: python src/compare_2201_07800.py --data-files 3
Output: results/tables/compare_2201_07800.json, results/figures/eec_mod2011_2201_07800.png
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys

import awkward as ak
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

from analyze_mod import SELECTION  # noqa: E402
from jeteec import eec as eec_mod  # noqa: E402
from jeteec import matching  # noqa: E402
import unfold_mod as U  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
BINS = U.BINS
CENTRES, DLOG = U.CENTRES, U.DLOG
PT_RANGE = (500.0, 550.0)


def charged_particles(pfcs, use_rapidity):
    """Charged CHS PFCs with pT > 1 GeV per jet; angle variable y or eta in the 'eta' field."""
    p = U.mod_to_particles(pfcs, charged_only=True, pt_min=U.PT_MIN)
    if not use_rapidity:
        return p
    from energyflow.utils import pids2chrgs
    counts = np.array([len(x) for x in pfcs])
    flat = np.concatenate([np.asarray(x, float) for x in pfcs])
    q = np.asarray(pids2chrgs(flat[:, 4]), float)
    keep = (q != 0) & ~((q != 0) & (flat[:, 5] > 0)) & (flat[:, 0] >= U.PT_MIN)
    jet = np.repeat(np.arange(len(counts)), counts)
    c = np.bincount(jet[keep], minlength=len(counts))
    return ak.with_field(p, ak.unflatten(flat[keep, 1], c), "eta")


def jet_pt_weighted_hist(parts, jet_pt, edges):
    """Per-jet EEC with weight 2 pT_i pT_j / pT_jet^2 (pairs i < j): the paper's normaliser."""
    nb = len(edges) - 1
    jet, i, j, R, w, (pt, _, _, _) = matching._pairs(parts)
    w = 2 * pt[i] * pt[j] / np.asarray(jet_pt, float)[jet] ** 2
    b = matching.rl_bin(R, edges)
    ok = b >= 0
    return np.bincount(jet[ok] * nb + b[ok], weights=w[ok],
                       minlength=len(parts) * nb).reshape(len(parts), nb)


def small_angle_slope(shape, lo=1.2e-3, hi=4e-3):
    """Slope d ln(shape) / d ln R_L fitted over lo < R_L < hi (2 for uniformly spread hadrons)."""
    m = (CENTRES > lo) & (CENTRES < hi) & (shape > 0)
    return float(np.polyfit(np.log(CENTRES[m]), np.log(shape[m]), 1)[0])


def peak(shape):
    return float(CENTRES[np.argmax(shape)])


def main() -> int:
    import energyflow as ef

    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-files", type=int, default=3)
    args = ap.parse_args()
    files = U._data_files(args.data_files)
    sums: dict = {}
    nj: dict = {}
    wsum: dict = {}
    for f in files:
        ds = ef.mod.MODDataset(str(f), SELECTION, store_gens=False)
        corr = np.asarray(ds.corr_jet_pts, float)
        raw = np.asarray(ds.jet_pts, float)
        w = np.asarray(ds.weights, float)
        pf = list(ds.pfcs)
        for sel_name, ptv in (("corrected", corr), ("uncorrected", raw)):
            s = np.nonzero((ptv >= PT_RANGE[0]) & (ptv < PT_RANGE[1]))[0]
            pfs = [pf[i] for i in s]
            nj[sel_name] = nj.get(sel_name, 0) + len(s)
            wsum[sel_name] = wsum.get(sel_name, 0) + w[s].sum()
            p_eta = charged_particles(pfs, use_rapidity=False)
            p_y = charged_particles(pfs, use_rapidity=True)
            hs = {"eta, sum pT (this repository)": matching.per_jet_hist(p_eta, BINS),
                  "y, sum pT": matching.per_jet_hist(p_y, BINS),
                  "y, jet pT^2 (paper)": jet_pt_weighted_hist(p_y, corr[s], BINS)}
            for k, h in hs.items():
                key = f"{sel_name} | {k}"
                sums[key] = sums.get(key, 0) + w[s] @ h
    ref = "corrected | eta, sum pT (this repository)"
    out = {"n_jets": nj, "variants": {}}
    print(f"jets with pT in [500, 550) GeV: corrected pT {nj['corrected']}, "
          f"uncorrected pT {nj['uncorrected']} (3 data files)")
    print("variant, peak R_L [range within 5% of the maximum], half-rise R_L, small-angle slope, "
          "ratio to reference R_L<0.01 | 0.01-0.1 | 0.1-0.5 | binned weight per jet")
    shapes = {}
    for k, v in sums.items():
        shp = eec_mod.shape(v / DLOG, BINS)
        shapes[k] = shp
    for k, shp in shapes.items():
        with np.errstate(divide="ignore", invalid="ignore"):
            reg = U.region_means((shp / shapes[ref])[None, :])[0]
        area = float(np.sum(sums[k]) / wsum[k.split(" |")[0]])   # mean binned weight per jet
        top = CENTRES[(shp >= 0.95 * shp.max()) & (CENTRES < 0.3)]
        o = {"peak": peak(shp), "peak_95_range": [float(top.min()), float(top.max())],
             "slope": small_angle_slope(shp), "regions": reg, "binned_weight_per_jet": area,
             "half_rise": float(U._half_rise(CENTRES, shp))}
        out["variants"][k] = o
        print(f"{k:50s} {o['peak']:.4f} [{top.min():.4f}-{top.max():.4f}]  half-rise "
              f"{o['half_rise']:.5f}  slope {o['slope']:.2f}  "
              + " | ".join(f"{x:.4f}" for x in reg) + f" | {area:.3f}")
    out["shapes"] = shapes
    tables = REPO / "results" / "tables"
    with open(tables / "compare_2201_07800.json", "w") as f:
        json.dump(U._tojson(out), f, indent=1)
    _plot(shapes, ref)
    return 0


def _plot(shapes, ref):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from jeteec import plot as plot_mod
    plot_mod.use_style("CMS")
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(9, 8.5), sharex=True,
                                  gridspec_kw={"height_ratios": [2.4, 1]})
    for i, (k, s) in enumerate(shapes.items()):
        ls = "-" if k.startswith("corrected") else "--"
        ax.plot(CENTRES, s, ls=ls, color=f"C{i % 3}", label=k)
        axr.plot(CENTRES, s / shapes[ref], ls=ls, color=f"C{i % 3}")
    for a in (ax, axr):
        a.axvline(1e-2, color="0.6", lw=0.8, ls=":")
    x = np.array([1.2e-3, 4e-3])
    ax.plot(x, shapes[ref][CENTRES > 1.2e-3][0] * (x / x[0]) ** 2, color="k", lw=2.5, alpha=0.4,
            label=r"$\propto R_L^2$ (text of arXiv:2201.07800)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1)
    ax.set_ylabel("charged EEC, unit area", fontsize=15)
    ax.legend(fontsize=8, loc="lower center")
    ax.set_title(r"CMS 2011A, detector level, $p_T^{jet} \in [500, 550]$ GeV" "\n"
                 r"charged PFCs $p_T > 1$ GeV, CHS (selection of arXiv:2201.07800)", fontsize=12)
    axr.set_ylim(0.8, 1.5)
    axr.set_xlabel(r"$R_L$")
    axr.set_ylabel("ratio to this\nrepository", fontsize=13)
    fig.tight_layout()
    out = REPO / "results" / "figures" / "eec_mod2011_2201_07800.png"
    plot_mod.save(fig, str(out))
    plt.close(fig)
    print(f"figure -> {out.relative_to(REPO)}")


if __name__ == "__main__":
    raise SystemExit(main())
