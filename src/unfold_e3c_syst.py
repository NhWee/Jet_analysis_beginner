"""Systematic uncertainties of the 2D-unfolded E3C/E2C ratio and its slope (unfold_e3c.py).

The sources and their sizes follow the E2C unfolding (unfold_mod.py, docs/mod_unfolding_results.md),
applied to E2C and E3C together so that their correlation in the ratio is kept:

  tracking efficiency   3% of reco tracks (pT > 1 GeV) removed at random, responses rebuilt
                        (3% as in CMS arXiv:2402.13864);
  dense-core tracking   3% of the reco tracks that have another reco track within dR < 0.01
                        removed, responses rebuilt. CMS quotes its 3% for mismodelling "in the
                        dense core of the jets"; a random loss does not move close pairs
                        selectively, this variant does;
  jet pT resolution     reco jet pT pulled away from the GEN jet pT by 10% (unfold_mod.JER_WIDEN);
  jet energy scale      data jet pT x (1 +- 3%), the larger shift kept;
  prior                 the Pythia 8 + model truth as prior instead of Pythia 6;
  response model        envelope of the data unfolded with the Pythia 8 / CR-off + model
                        responses relative to Pythia 6 + model, common prior (unfold_e3c.py);
  response statistics   resampling of the 20 response sub-samples;
  iterations            n -> n + 1;
  jets lost below 375   GEN 450-550 jets reconstructed one bin lower vs in their own bin, times
                        their share (unfold_mod.py proxy), first pT bin only.
The stress-test bias of unfold_e3c.py is not added: with the detector model held fixed it measures
the generator dependence of the response, which the response-model term already is.

Every shift is applied to the nominal unfolded ratio (GEANT4 response, n of unfold_e3c.py), and
propagated to the slope d(E3C/E2C)/d ln R_L over R_L 0.05-0.4 with the same fit weights. The
E2C unit-area shape gets the same treatment, for comparison.

Usage (after unfold_e3c.py; the extra SIM responses are cached in data/interim/unfold_e3c/):
  python src/unfold_e3c_syst.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
      SIM1400:2 SIM1800:2 --p8 data/interim/pythia_jets/nominal_s22*.npz \
      --p8cr data/interim/pythia_jets/croff_s32*.npz --data-files 3 --workers 4
Output: results/tables/unfold_e3c_syst.json, results/figures/eec_e3c_unfolded_syst.png
"""

from __future__ import annotations

import argparse
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import awkward as ak
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import unfold_e3c as X  # noqa: E402
import unfold_mod as U  # noqa: E402
from jeteec import detmodel as dm  # noqa: E402
from jeteec import e3c  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
TRACK_DROP = U.TRACK_DROP        # 0.03
DENSE_DR = 0.01
NR = U.NR


def drop_tracks(parts, frac, rng, dense_dr=None):
    """Remove a fraction of particles at random; with ``dense_dr`` only among particles that have
    another particle of the jet within that distance."""
    n = ak.to_numpy(ak.num(parts))
    elig = np.ones(int(n.sum()), bool)
    if dense_dr is not None:
        elig = dm.nearest_neighbour_dr(parts) < dense_dr
    keep = ~(elig & (rng.random(len(elig)) < frac))
    jet = np.repeat(np.arange(len(n)), n)
    cnt = np.bincount(jet[keep], minlength=len(n))
    return ak.zip({k: ak.unflatten(ak.to_numpy(ak.flatten(parts[k])).astype(float)[keep], cnt)
                   for k in ("pt", "eta", "phi", "charge")})


def syst_file(path, chunk=5000):
    """Responses with tracking and JER variations, and GEN histograms split by reco jet bin."""
    name = pathlib.Path(path).name
    out = X.CACHE / f"syst_{name}"
    if out.exists():
        return str(out)
    d = np.load(path)
    g = E._parts(d["g_n"], d["g_pt"], d["g_eta"], d["g_phi"], d["g_charge"])
    r = E._parts(d["r_n"], d["r_pt"], d["r_eta"], d["r_phi"], d["r_charge"])
    r = r[r.pt > U.PT_MIN]
    r_trk = drop_tracks(r, TRACK_DROP, np.random.default_rng(E._seed(name, "e3c-trk")))
    r_dense = drop_tracks(r, TRACK_DROP, np.random.default_rng(E._seed(name, "e3c-dense")),
                          dense_dr=DENSE_DR)
    gpt, cpt = d["gen_pt"], d["corr_pt"]
    gjb = U.jet_bin(gpt, U.GEN_JET_EDGES)
    rjb = U.jet_bin(cpt, U.RECO_JET_EDGES)
    rjb_jer = U.jet_bin(gpt + U.JER_WIDEN * (cpt - gpt), U.RECO_JET_EDGES)
    w, grp = d["weight"], d["group"]
    acc: dict = {}
    for lo in range(0, len(gjb), chunk):
        s = slice(lo, lo + chunk)
        X._add(acc, X._responses(g[s], r_trk[s], gjb[s], rjb[s], w[s], grp[s], "trk"))
        X._add(acc, X._responses(g[s], r_dense[s], gjb[s], rjb[s], w[s], grp[s], "dense"))
        X._add(acc, X._responses(g[s], r[s], gjb[s], rjb_jer[s], w[s], grp[s], "jer"))
    # GEN E2C / E3C by (reco jet bin, gen jet bin): for the jets-lost-below-375 proxy
    g1 = g[g.pt > U.PT_MIN]
    _, h3, h2 = e3c.per_jet_histograms(g1, U.BINS, with_e2c=True)
    ok = (gjb >= 0) & (rjb >= 0)
    for obs, h in (("e2", h2), ("e3", h3)):
        idx = ((rjb[ok] * U.N_GEN_JET + gjb[ok]) * NR)[:, None] + np.arange(NR)[None, :]
        acc[f"{obs}_T_by_reco"] = np.bincount(
            idx.ravel(), weights=(h[ok] * w[ok, None]).ravel(),
            minlength=U.N_RECO_JET * U.N_GEN_JET * NR).reshape(U.N_RECO_JET, U.N_GEN_JET * NR)
    np.savez(out, orig_total_weight=float(d["orig_total_weight"]), **acc)
    return str(out)


def reweighted_prior(S, obs):
    """Pythia 6 (GEANT response) truth reweighted per gen jet bin to the Pythia 8 R_L shape.

    As the stress-test prior of unfold_mod.py: the ratio of unit-area shapes is smoothed with
    the degree-4 polynomial of unfold_mod.smooth_ratio (unweighted here), each gen jet bin keeps
    its Pythia 6 total, and the under/overflow bins take the factor of the nearest reported bin.
    """
    T6 = S[f"{obs}_geant_T"].sum(0).reshape(U.N_GEN_JET, NR)
    T8 = S[f"{obs}_p8m_T"].sum(0).reshape(U.N_GEN_JET, NR)
    f = np.ones((U.N_GEN_JET, NR))
    for k in U.GEN_REPORT:
        a, b = T8[k] / T8[k].sum(), T6[k] / T6[k].sum()
        f[k] = U.smooth_ratio(a, b, np.ones(NR))
    f[0], f[-1] = f[1], f[-2]
    out = T6 * f
    out *= (T6.sum(1) / np.where(out.sum(1) > 0, out.sum(1), 1))[:, None]
    return out.ravel()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", nargs="+", required=True)
    ap.add_argument("--p8", nargs="+", required=True)
    ap.add_argument("--p8cr", nargs="*", default=[])
    ap.add_argument("--data-files", type=int, default=3)
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    from response_model import _sim_path

    print("[1/3] nominal responses (cached) and the variations ...", flush=True)
    files, sc, S, D, variants = X.load(args)
    with ProcessPoolExecutor(args.workers) as ex:
        sys_c = list(ex.map(syst_file, [_sim_path(f) for _, f in files]))
    for c, s in zip(sys_c, sc):
        X._add(S, {k: v * s for k, v in np.load(c).items() if k != "orig_total_weight"})

    print("[2/3] nominal result and shifts ...", flush=True)
    rng = np.random.default_rng(X.SEED)
    d2, d3 = U.data_hist(D, "2"), U.data_hist(D, "3")
    db2, db3 = X.event_boot(D, X.N_BOOT_DATA, rng)      # same replicas as unfold_e3c.py
    nom = X.Pair(S, "geant")
    t2_all, t3_all = nom.unfold(d2, d3, X.N_ITER_MAX, return_all=True)
    b_all = [nom.unfold(a, b, X.N_ITER_MAX, return_all=True) for a, b in zip(db2, db3)]
    b2_all = np.array([x[0] for x in b_all])
    b3_all = np.array([x[1] for x in b_all])
    n = max(U.choose_iterations(t2_all, b2_all, X.N_ITER_MAX)[0],
            U.choose_iterations(t3_all, b3_all, X.N_ITER_MAX)[0])
    t2, t3 = t2_all[n - 1], t3_all[n - 1]
    rat = X.ratio_of(t3, t2)
    rat_b = np.array([X.ratio_of(b3[n - 1], b2[n - 1]) for b2, b3 in zip(b2_all, b3_all)])
    sig = np.nanstd(rat_b, 0, ddof=1)
    shp = X.e2c_shape(t2)
    sl = X.slope_fit(rat, sig)
    stat_sl = np.nanstd(X.slope_fit(rat_b, sig), 0, ddof=1)
    stat_reg = np.nanstd(X.region_means(rat_b), 0, ddof=1)
    T2, T3 = nom.r2.T, nom.r3.T

    def unf(resp_v=None, d=(d2, d3), prior=(T2, T3), nn=n):
        p = nom if resp_v is None else X.Pair(S, resp_v)
        a, b = p.unfold(d[0], d[1], nn, prior2=prior[0], prior3=prior[1])
        return a, b

    shifts = {}          # name -> (ratio shift (4, NR), E2C shape shift (4, NR))

    def add(name, a, b):
        shifts[name] = (X.ratio_of(b, a) - rat, X.e2c_shape(a) - shp)

    add("tracking efficiency (3%)", *unf("trk"))
    add("dense-core tracking (3%, dR < 0.01)", *unf("dense"))
    add("jet pT resolution (+10%)", *unf("jer"))
    up = unf(d=(U.data_hist(D, "2", pt_scale=1.03), U.data_hist(D, "3", pt_scale=1.03)))
    dn = unf(d=(U.data_hist(D, "2", pt_scale=0.97), U.data_hist(D, "3", pt_scale=0.97)))
    r_up, r_dn = X.ratio_of(up[1], up[0]) - rat, X.ratio_of(dn[1], dn[0]) - rat
    e_up, e_dn = X.e2c_shape(up[0]) - shp, X.e2c_shape(dn[0]) - shp
    shifts["jet energy scale (±3%)"] = (np.where(np.abs(r_up) > np.abs(r_dn), r_up, r_dn),
                                        np.where(np.abs(e_up) > np.abs(e_dn), e_up, e_dn))
    jes_slopes = (X.slope_fit(rat + r_up, sig) - sl, X.slope_fit(rat + r_dn, sig) - sl)
    # prior: as unfold_mod.py, the Pythia 6 truth reweighted per gen jet bin to the Pythia 8
    # R_L shape (smoothed, unweighted degree-4 fit), keeping the Pythia 6 jet-pT spectrum
    add("prior (Pythia 6 -> 8 R_L shape)", *unf(prior=(reweighted_prior(S, "e2"),
                                                     reweighted_prior(S, "e3"))))
    # reference only (not in the total): the raw Pythia 8 truth, whose jet-pT spectrum includes
    # all GEN jets 300-375 GeV in the underflow bin (generation cut 300 GeV), unlike SIM
    raw8 = unf(prior=(S["e2_p8m_T"].sum(0), S["e3_p8m_T"].sum(0)))
    raw8_shift = (X.ratio_of(raw8[1], raw8[0]) - rat, X.e2c_shape(raw8[0]) - shp)
    # response model: envelope over p8m / p8cr relative to p6m, common p6m prior
    pr6 = (S["e2_p6m_T"].sum(0), S["e3_p6m_T"].sum(0))
    a6, b6 = unf("p6m", prior=pr6)
    rm_r, rm_e = [], []
    for v in [x for x in variants if x.startswith("p8")]:
        a, b = unf(v, prior=pr6)
        rm_r.append(X.ratio_of(b, a) - X.ratio_of(b6, a6))
        rm_e.append(X.e2c_shape(a) - X.e2c_shape(a6))
    rm_r, rm_e = np.array(rm_r), np.array(rm_e)
    pick = np.argmax(np.abs(X.slope_fit(rat + rm_r, sig) - sl), axis=0)     # per pT bin
    shifts["response model (Pythia 8 / CR off)"] = (
        np.array([rm_r[pick[k], k] for k in range(4)]),
        np.max(np.abs(rm_e), 0) * np.sign(rm_e[0]))
    add("iterations (n -> n+1)", t2_all[n], t3_all[n])
    # jets lost below 375 GeV (first bin): proxy of unfold_mod.py, for E2C and E3C together
    Tb2 = S["e2_T_by_reco"].reshape(U.N_RECO_JET, U.N_GEN_JET, NR)
    Tb3 = S["e3_T_by_reco"].reshape(U.N_RECO_JET, U.N_GEN_JET, NR)
    share = Tb2[0, 2].sum() / Tb2[:, 2].sum()
    with np.errstate(divide="ignore", invalid="ignore"):
        ra, rb_ = Tb3[0, 2] / Tb2[0, 2], Tb3[1, 2] / Tb2[1, 2]
        ea = Tb2[0, 2] / Tb2[0, 2].sum()                  # E2C unit-area, for comparison
        eb = Tb2[1, 2] / Tb2[1, 2].sum()
    loss_r, loss_e = np.zeros_like(rat), np.zeros_like(shp)
    loss_r[0] = np.nan_to_num(share * (ra / rb_ - 1)) * rat[0]
    loss_e[0] = np.nan_to_num(share * (ea / eb - 1)) * shp[0]
    shifts["jets lost below 375 GeV (bin 1)"] = (loss_r, loss_e)
    # response statistics
    rs_r, rs_e = [], []
    for _ in range(X.N_BOOT_RESP):
        g = rng.choice(U.N_GROUPS, size=U.N_GROUPS)
        a, b = X.Pair(S, "geant", g).unfold(d2, d3, n)
        rs_r.append(X.ratio_of(b, a))
        rs_e.append(X.e2c_shape(a))
    rs_r, rs_e = np.array(rs_r), np.array(rs_e)

    # ---- propagate to the slope, the region values and the slope fall with pT
    rows = {}
    fall = sl[3] / sl[0]
    ref_rows = {"prior = raw Pythia 8 truth incl. its jet-pT spectrum (reference, not in total)":
                raw8_shift}
    for name, (dr, de) in shifts.items():
        dsl = X.slope_fit(rat + dr, sig) - sl
        if name.startswith("jet energy scale"):
            dsl = np.where(np.abs(jes_slopes[0]) > np.abs(jes_slopes[1]), *jes_slopes)
        rows[name] = {"slope": dsl, "ratio_0.05-0.4": X.region_means(dr / rat)[:, 2],
                      "e2c_0.05-0.4": X.region_means(de / shp)[:, 2],
                      "fall": (sl[3] + dsl[3]) / (sl[0] + dsl[0]) - fall}
    ref = {}
    for name, (dr, de) in ref_rows.items():
        dsl = X.slope_fit(rat + dr, sig) - sl
        ref[name] = {"slope": dsl, "ratio_0.05-0.4": X.region_means(dr / rat)[:, 2],
                     "e2c_0.05-0.4": X.region_means(de / shp)[:, 2],
                     "fall": (sl[3] + dsl[3]) / (sl[0] + dsl[0]) - fall}
    sl_rs = X.slope_fit(rs_r, sig)
    rows["response statistics"] = {
        "slope": np.nanstd(sl_rs, 0, ddof=1),
        "ratio_0.05-0.4": np.nanstd(X.region_means(rs_r / rat), 0, ddof=1)[:, 2],
        "e2c_0.05-0.4": np.nanstd(X.region_means(rs_e / shp), 0, ddof=1)[:, 2],
        "fall": float(np.nanstd(sl_rs[:, 3] / sl_rs[:, 0], ddof=1))}
    tot = {k: np.sqrt(sum(np.square(r[k]) for r in rows.values()))
           for k in ("slope", "ratio_0.05-0.4", "e2c_0.05-0.4")}
    tot["fall"] = float(np.sqrt(sum(np.square(r["fall"]) for r in rows.values())))
    sl_b = X.slope_fit(rat_b, sig)
    stat_fall = float(np.nanstd(sl_b[:, 3] / sl_b[:, 0], ddof=1))
    truth = {v: X.slope_fit(X.ratio_of(S[f"e3_{v}_T"].sum(0), S[f"e2_{v}_T"].sum(0)), sig)
             for v in ("geant", "p8m", "p8cr")}

    # ---- print
    print(f"  nominal (GEANT4 response, n = {n}): slope " + " ".join(f"{x:.4f}" for x in sl)
          + "; statistical " + " ".join(f"{x:.4f}" for x in stat_sl))
    print("  systematic shifts of the slope | ratio 0.05-0.4 [%] | E2C shape 0.05-0.4 [%] | fall:")
    for name, r in rows.items():
        print(f"    {name:38s} " + " ".join(f"{x:+.4f}" for x in r["slope"]) + " | "
              + " ".join(f"{100 * x:+.2f}" for x in r["ratio_0.05-0.4"]) + " | "
              + " ".join(f"{100 * x:+.2f}" for x in r["e2c_0.05-0.4"]) + f" | {r['fall']:+.4f}")
    print(f"    {'total (quadrature)':38s} " + " ".join(f"{x:.4f}" for x in tot["slope"]) + " | "
          + " ".join(f"{100 * x:.2f}" for x in tot["ratio_0.05-0.4"]) + " | "
          + " ".join(f"{100 * x:.2f}" for x in tot["e2c_0.05-0.4"]) + f" | {tot['fall']:.4f}")
    for name, r in ref.items():
        print(f"    [{name}] " + " ".join(f"{x:+.4f}" for x in r["slope"]) + " | "
              + " ".join(f"{100 * x:+.2f}" for x in r["ratio_0.05-0.4"]) + " | "
              + " ".join(f"{100 * x:+.2f}" for x in r["e2c_0.05-0.4"]) + f" | {r['fall']:+.4f}")
    err = np.hypot(stat_sl, tot["slope"])
    for v, lab in (("geant", "Pythia 6"), ("p8m", "Pythia 8"), ("p8cr", "Pythia 8 CR off")):
        print(f"  data - {lab:16s} slope: " + " ".join(
            f"{a - b:+.4f} ({(a - b) / e:+.1f}σ)" for a, b, e in zip(sl, truth[v], err)))
    tfall = {v: truth[v][3] / truth[v][0] for v in truth}
    print(f"  slope(700-1000) / slope(375-450): data {fall:.3f} ± {stat_fall:.3f} (stat) ± "
          f"{tot['fall']:.3f} (syst); Pythia 6 {tfall['geant']:.3f}, Pythia 8 {tfall['p8m']:.3f}, "
          f"CR off {tfall['p8cr']:.3f}")
    summary = {"n_iter": n, "slope": sl, "slope_stat": stat_sl, "ratio": rat, "ratio_stat": sig,
               "regions": X.region_means(rat), "regions_stat": stat_reg, "rows": rows,
               "reference_rows": ref,
               "total": tot, "truth_slope": truth, "fall": (fall, stat_fall, tot["fall"]),
               "truth_fall": tfall,
               "ratio_syst_per_bin": np.sqrt(sum(np.square(dr) for dr, _ in shifts.values())
                                             + np.nanvar(rs_r, 0, ddof=1))}
    X._dump(summary, "unfold_e3c_syst.json")
    print("[3/3] figure ...", flush=True)
    plot(summary, rows)
    return 0


def plot(S, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from jeteec import plot as plot_mod
    plot_mod.use_style("CMS")
    x = np.array([405, 489, 603, 783])
    fig, axs = plt.subplots(1, 2, figsize=(15, 6.4))
    ax = axs[0]
    names = list(rows)
    w = 6
    for i, nm in enumerate(names):
        ax.bar(x + (i - len(names) / 2) * w, np.abs(rows[nm]["slope"]), width=w,
               label=nm, color=plt.cm.tab10(i % 10))
    ax.plot(x, S["total"]["slope"], "k_", ms=30, mew=2, label="total systematic")
    ax.plot(x, S["slope_stat"], "kx", ms=10, label="statistical")
    ax.set_xlabel("jet pT [GeV]")
    ax.set_ylabel("|shift| of d(E3C/E2C) / d ln $R_L$", fontsize=15)
    ax.set_title("(a) slope uncertainties, 2D unfolded data", fontsize=13)
    ax.set_ylim(0, 0.0125)
    ax.legend(fontsize=7.5, loc="upper left", ncol=2)
    ax = axs[1]
    e = np.hypot(S["slope_stat"], S["total"]["slope"])
    ax.errorbar(x, S["slope"], yerr=e, fmt="o", color="k", capsize=4,
                label="data, unfolded (stat + syst)")
    ax.errorbar(x, S["slope"], yerr=S["slope_stat"], fmt="none", color="k", lw=3)
    for i, (v, lab) in enumerate((("geant", "Pythia 6 (SIM gen)"), ("p8m", "Pythia 8"),
                                  ("p8cr", "Pythia 8 CR off"))):
        ax.plot(x - 8 * (i + 1), S["truth_slope"][v], "s", color=f"C{i}", label=lab)
    ax.set_xlabel("jet pT [GeV]")
    ax.set_ylabel(r"slope d(E3C/E2C) / d ln $R_L$, 0.05-0.4", fontsize=15)
    ax.set_title("(b) charged-particle E3C/E2C slope, particle level", fontsize=13)
    ax.legend(fontsize=9)
    fig.tight_layout()
    p = REPO / "results" / "figures" / "eec_e3c_unfolded_syst.png"
    plot_mod.save(fig, str(p))
    plt.close(fig)
    print(f"      -> {p.relative_to(REPO)}")


if __name__ == "__main__":
    raise SystemExit(main())
