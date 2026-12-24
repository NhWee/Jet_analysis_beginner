"""alpha_s sensitivity of the E3C/E2C slope without theory: Pythia 8 templates.

docs/e3c_feasibility.md measured the unfolded slope d(E3C/E2C)/d ln R_L (charged particles
pT > 1 GeV, sum-pT normaliser, contact terms included, R_L 0.05-0.4) in four jet-pT bins. This
script asks how strongly that slope reacts to the coupling of the generator's final-state shower,
and which value of that coupling the data prefer.

**What is varied.** ``TimeShower:alphaSvalue`` of Pythia 8.318: "the alpha_strong value at scale
M_Z^2" of the timelike (final-state) shower, default 0.1365 (xmldoc/TimelikeShowers.xml; set by the
Monash 2013 e+e- tune, tunes/Monash2013-ee.cmnd, with one-loop running and no CMW rescaling).
Everything else is the mod2011 preset of pythia_jets.py (Monash 2013, Tune:pp 14). The
initial-state shower (SpaceShower:alphaSvalue 0.1365), MPI and the hard process keep their values.

**What comes out is a generator parameter, not alpha_s(m_Z).** The fitted "effective coupling" is
the value of TimeShower:alphaSvalue for which Pythia 8 (Monash 2013) reproduces the unfolded slope.
It absorbs the shower's ordering variable, its one-loop running and scale choice, the
hadronisation tune (fixed while alpha_s moves, so the nonperturbative part moves with it) and the
generator's quark/gluon mix. It must not be compared with the alpha_s(m_Z) of CMS
arXiv:2402.13864, which comes from an NLO + NNLL calculation.

Templates (pythia_jets.py, 50k events per run, mod2011 preset):
  charged    -- charged particles pT > 1 GeV at hadron level, the observable of the data;
                also split into quark and gluon jets (hard-parton tag);
  all_had    -- all visible particles pT > 1 GeV, hadron level (``--all-particles``);
  all_nohad  -- the same with ``HadronLevel:all = off`` (partons after the shower, incl. MPI).
Each run is grouped by its alpha_s value, read from the run's stored settings.

Slope estimator: the same as for the data. The weighted linear fit of unfold_e3c.py over
R_L 0.05-0.4 with the per-bin weights of the **unfolded data** (results/tables/unfold_e3c.json,
``data.ratio_stat``), so that template and data slopes are the same function of the ratio.
Errors: Poisson event bootstrap (40 replicas) per run, as e3c_feasibility.py.

Sensitivity and inversion, per jet-pT bin:
  slope(a) = s0 + b (a - a0) (weighted linear fit over the alpha_s points; a quadratic term is
  fitted as a linearity check), a0 = 0.1365;
  effective coupling a_eff = a0 + (s_data - s0) / b, with
    data statistical and systematic errors / |b|  and
    template error sqrt(var s0 + (a_eff - a0)^2 var b + 2 (a_eff - a0) cov) / |b|, and a template
  model error |a_eff(quadratic fit) - a_eff(linear)|.
  A combined value is the mean of the per-bin values with fixed weights 1/total^2. Its error is
  sqrt(w C w) with the data covariance of unfold_e3c_syst.py (each systematic fully correlated
  across the bins, once with its sign and once with the same sign; the larger is quoted;
  statistics and response statistics uncorrelated), plus Monte Carlo replicas of the templates.

Usage (runs: docs/e3c_feasibility.md §9; after unfold_e3c.py and unfold_e3c_syst.py):
  python src/alphas_template.py --runs data/interim/pythia_jets/nominal_s22*.npz \
      data/interim/pythia_jets/as*_s6*.npz data/interim/pythia_jets/allp_*as*_s6*.npz --workers 3
Output: results/tables/alphas_template.json, results/figures/eec_e3c_alphas_template.png
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
CACHE = REPO / "data" / "interim" / "alphas_template"
TABLES = REPO / "results" / "tables"
ALPHA0 = 0.1365            # TimeShower:alphaSvalue default, Pythia 8.318 (TimelikeShowers.xml)
KEY = "TimeShower:alphaSvalue"
N_MC = 4000


# ------------------------------------------------------------------------------ pure helpers
def parse_settings(settings):
    """(alpha_s of the final-state shower, hadronisation on?) from a run's ``--set`` strings.

    Settings are "Key = value" or "Key=value", any case and spacing (Pythia's own rule); a run
    without the key has the default ALPHA0.
    """
    alpha, had = ALPHA0, True
    for s in settings:
        if "=" not in s:
            continue
        k, v = (x.strip() for x in str(s).split("=", 1))
        if k.lower() == KEY.lower():
            alpha = float(v)
        elif k.lower() == "hadronlevel:all":
            had = v.lower() not in ("off", "false", "0", "no")
    return alpha, had


def linear_fit(x, y, sig, x0=ALPHA0, quadratic=False):
    """Weighted least squares y = c0 + c1 (x - x0) [+ c2 (x - x0)^2].

    Returns (coefficients, covariance, chi2, ndf). With sig the 1-sigma errors of y.
    """
    x, y, sig = (np.asarray(a, float) for a in (x, y, sig))
    d = x - x0
    cols = [np.ones_like(d), d] + ([d**2] if quadratic else [])
    X = np.vstack(cols).T
    w = 1 / sig**2
    cov = np.linalg.inv(X.T @ (X * w[:, None]))
    c = cov @ (X.T @ (w * y))
    chi2 = float(np.sum(w * (y - X @ c) ** 2))
    return c, cov, chi2, len(x) - X.shape[1]


def invert(s_data, c, cov, x0=ALPHA0):
    """Effective coupling a_eff = x0 + (s_data - s0) / b and its template error.

    ``c`` = (s0, b) and ``cov`` their 2x2 covariance from :func:`linear_fit`. The template error
    is the linear propagation through s0 and b: d a / d s0 = -1/b, d a / d b = -(a - x0)/b.
    """
    s0, b = float(c[0]), float(c[1])
    a = x0 + (s_data - s0) / b
    g = np.array([-1 / b, -(a - x0) / b])
    return a, float(np.sqrt(g @ np.asarray(cov)[:2, :2] @ g))


def invert_quadratic(s_data, c, x0=ALPHA0):
    """Root of c0 + c1 d + c2 d^2 = s_data closest to x0 (d = a - x0), returned as a."""
    c0, c1, c2 = (float(x) for x in c)
    if c2 == 0:
        return x0 + (s_data - c0) / c1
    r = np.roots([c2, c1, c0 - s_data])
    r = r[np.isreal(r)].real
    return float(x0 + r[np.argmin(np.abs(r))])


def weighted_combination(a, err, cov):
    """Mean of per-bin values ``a`` with fixed weights 1/err^2, and its error sqrt(w C w).

    The weights do not use the off-diagonal part of ``cov``: a generalised least-squares fit with
    strongly correlated, sign-changing systematics can cancel them and extrapolate outside the
    measurements, which a fixed-weight mean cannot. Returns (mean, error, weights).
    """
    a, err = np.asarray(a, float), np.asarray(err, float)
    w = 1 / err**2
    w = w / w.sum()
    return float(w @ a), float(np.sqrt(w @ np.asarray(cov) @ w)), w


# ------------------------------------------------------------------------------ per run
def run_file(path):
    """Bootstrap E2C/E3C sums of one Pythia 8 run (cached) -> (cache path, kind, alpha_s)."""
    path = pathlib.Path(path)
    d = np.load(path)
    alpha, had = parse_settings(d["settings"])
    allp = bool(d["all_particles"])
    kind = ("all_had" if had else "all_nohad") if allp else "charged"
    out = CACHE / f"{'boot' if E.N_BOOT == 40 else f'boot{E.N_BOOT}'}_{path.name}"
    if out.exists():
        return str(out), kind, alpha
    out.parent.mkdir(parents=True, exist_ok=True)
    g = E._parts(d["n_ch"], d["pt"], d["eta"], d["phi"], d["charge"])
    jpt = d["jet_pt"]
    jb = E.pt_bin(jpt)
    if allp:
        levels = {"all": (*E.level_hists(g), jb, jpt)}
        if had:          # at parton level "charged" would select quarks only: meaningless
            levels["ch"] = (*E.level_hists(g[g.charge != 0]), jb, jpt)
    else:
        hg = E.level_hists(g)
        a = np.abs(d["flavour"])
        levels = {"ch": (*hg, jb, jpt),
                  "quark": (*hg, np.where((a >= 1) & (a <= 6), jb, -1), jpt),
                  "gluon": (*hg, np.where(a == 21, jb, -1), jpt)}
    acc = E.accumulate(levels, d["jet_w"], E._seed(path.name, "alphas-boot"),
                       event=E.event_index(d["jet_event"]))
    E._save(out, acc)
    return str(out), kind, alpha


def slope_fit(r, sig):
    """unfold_e3c.slope_fit (data fit weights) on (B, 4, NR) ratios."""
    import unfold_e3c as X
    return X.slope_fit(r, sig)


# ------------------------------------------------------------------------------ data inputs
def data_inputs():
    """Unfolded data slope, its statistical error, systematic rows and fit weights."""
    u = json.loads((TABLES / "unfold_e3c.json").read_text())
    s = json.loads((TABLES / "unfold_e3c_syst.json").read_text())
    sig = np.asarray(u["data"]["ratio_stat"], float)
    rows = {k: np.asarray(v["slope"], float) for k, v in s["rows"].items()}
    return {"slope": np.asarray(s["slope"], float), "stat": np.asarray(s["slope_stat"], float),
            "syst": np.asarray(s["total"]["slope"], float), "rows": rows, "sig": sig,
            "inputs": u["inputs"]}


def data_covariance(D, signed=True):
    """4x4 covariance of the data slope: statistics and response statistics diagonal, every
    other systematic row fully correlated across the bins, with its sign (``signed``) or with
    the same sign in every bin (``signed=False``). Neither is known to be right: the response
    model row takes the larger of two variants per bin, and the JES row the larger of +-3%."""
    cov = np.diag(D["stat"] ** 2)
    for name, r in D["rows"].items():
        if name == "response statistics":
            cov += np.diag(r**2)
        else:
            v = r if signed else np.abs(r)
            cov += np.outer(v, v)
    return cov


# ------------------------------------------------------------------------------ main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", nargs="+", required=True)
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    D = data_inputs()
    sig = D["sig"]
    print(f"[1/3] {len(args.runs)} Pythia 8 runs -> bootstrap E2C/E3C sums ...", flush=True)
    with ProcessPoolExecutor(args.workers) as ex:
        res = list(ex.map(run_file, args.runs))
    groups: dict = {}
    for c, kind, a in res:
        groups.setdefault(kind, {}).setdefault(a, []).append(c)

    print("[2/3] slopes per template ...", flush=True)
    T: dict = {}       # kind -> level -> alpha -> (slope (4,), error (4,), n_runs, ratio 0.05-0.4)
    for kind, by_a in groups.items():
        for a, paths in sorted(by_a.items()):
            acc = E.merge(paths)
            for lv, dd in acc.items():
                if kind == "all_nohad" and lv == "ch":      # older caches: quarks only
                    continue
                r = E.ratio(dd)                                   # (B, 4, NR)
                sl = slope_fit(r, sig)
                reg = E.region_stats(r)
                T.setdefault(kind, {}).setdefault(lv, {})[a] = {
                    "slope": sl[0], "err": np.nanstd(sl[1:], 0, ddof=1), "n_runs": len(paths),
                    "ratio_pert": reg[0][:, 2], "ratio_pert_err": reg[1][:, 2],
                    "slope_own_weights": E.slope(r)[0]}
                print(f"  {kind:9s} {lv:5s} alpha_s {a:.5f} ({len(paths):2d} runs): slope "
                      + " ".join(f"{x:.4f}±{e:.4f}" for x, e in
                                 zip(sl[0], np.nanstd(sl[1:], 0, ddof=1))), flush=True)

    print("[3/3] sensitivity and effective coupling ...", flush=True)
    summary = {"alpha0": ALPHA0, "setting": KEY, "pt_bins": E.PT_LABELS,
               "fit_range": E.FIT_RANGE, "runs": args.runs, "data_inputs": D["inputs"],
               "templates": T, "data": {k: D[k] for k in ("slope", "stat", "syst")}}
    sens: dict = {}
    for kind, lvs in T.items():
        for lv, by_a in lvs.items():
            al = np.array(sorted(by_a))
            if len(al) < 2:
                continue
            S = np.array([by_a[a]["slope"] for a in al])        # (n_alpha, 4)
            Se = np.array([by_a[a]["err"] for a in al])
            rows = []
            for k in range(4):
                c, cov, chi2, ndf = linear_fit(al, S[:, k], Se[:, k])
                q = (linear_fit(al, S[:, k], Se[:, k], quadratic=True)
                     if len(al) >= 4 else None)
                rows.append({"s0": c[0], "b": c[1], "cov": cov, "chi2": chi2, "ndf": ndf,
                             "rel_sens": c[1] * ALPHA0 / c[0],
                             "rel_sens_err": np.sqrt(cov[1, 1]) * ALPHA0 / c[0],
                             "quad": None if q is None else {"c": q[0], "err": np.sqrt(np.diag(q[1])),
                                                             "chi2": q[2], "ndf": q[3]}})
            sens.setdefault(kind, {})[lv] = {"alphas": al, "rows": rows}
            print(f"  {kind:9s} {lv:5s}: d slope / d alpha_s = " + " ".join(
                f"{r['b']:.3f}±{np.sqrt(r['cov'][1, 1]):.3f}" for r in rows)
                + " ; d ln slope / d ln alpha_s = " + " ".join(
                f"{r['rel_sens']:.2f}±{r['rel_sens_err']:.2f}" for r in rows)
                + " ; chi2/ndf lin " + " ".join(f"{r['chi2']:.1f}/{r['ndf']}" for r in rows))
    summary["sensitivity"] = sens

    # effective coupling from the charged hadron-level templates
    main_rows = sens["charged"]["ch"]["rows"]
    eff = []
    for k, r in enumerate(main_rows):
        a, et = invert(D["slope"][k], [r["s0"], r["b"]], r["cov"])
        aq = invert_quadratic(D["slope"][k], r["quad"]["c"])
        em = abs(aq - a)                       # template model: quadratic instead of linear
        b = abs(r["b"])
        es, ey = D["stat"][k] / b, D["syst"][k] / b
        tot = float(np.sqrt(es**2 + ey**2 + et**2 + em**2))
        eff.append({"alpha_eff": a, "alpha_eff_quadratic": aq, "stat": es, "syst": ey,
                    "template": et, "template_model": em, "total": tot, "rel_total": tot / a,
                    "rel_stat": es / a, "rel_syst": ey / a, "rel_template": et / a,
                    "rel_template_model": em / a,
                    "syst_by_source": {n: abs(v[k]) / b for n, v in D["rows"].items()}})
        print(f"  {E.PT_LABELS[k]:9s}: alpha_eff = {a:.4f} ± {es:.4f} (data stat) ± {ey:.4f} "
              f"(data syst) ± {et:.4f} (template stat) ± {em:.4f} (linear vs quadratic)  "
              f"[{100 * tot / a:.1f}%; {a / ALPHA0 - 1:+.3f} relative to the default]")
    summary["alpha_eff"] = eff

    # combined over the bins: fixed-weight mean of the per-bin values (weights 1/total^2),
    # error sqrt(w C w) with the data covariance mapped by 1/b; the larger of the signed and the
    # same-sign correlation is quoted. Templates: Monte Carlo replicas of (s0, b) per bin.
    a_k = np.array([e["alpha_eff"] for e in eff])
    tot_k = np.array([e["total"] for e in eff])
    J = np.diag(1 / np.abs([r["b"] for r in main_rows]))
    comb = {}
    for lab, sub in (("4 bins", [0, 1, 2, 3]), ("first three bins", [0, 1, 2])):
        ix = np.ix_(sub, sub)
        res_ = {}
        for key, C in (("stat", np.diag(D["stat"] ** 2)), ("signed", data_covariance(D)),
                       ("same_sign", data_covariance(D, signed=False))):
            m, e, w = weighted_combination(a_k[sub], tot_k[sub], (J @ C @ J)[ix])
            res_[key] = e
        rng = np.random.default_rng(2026)
        mc = []
        for _ in range(N_MC):
            ar = [invert(D["slope"][k], rng.multivariate_normal(
                [main_rows[k]["s0"], main_rows[k]["b"]], main_rows[k]["cov"]),
                np.zeros((2, 2)))[0] for k in sub]
            mc.append(w @ np.array(ar))
        e_data = max(res_["signed"], res_["same_sign"])
        c = {"alpha_eff": m, "weights": w, "stat": res_["stat"],
             "data_signed": res_["signed"], "data_same_sign": res_["same_sign"],
             "syst": float(np.sqrt(max(e_data**2 - res_["stat"] ** 2, 0))),
             "template": float(np.std(mc, ddof=1)),
             "template_model": float(w @ np.array([eff[k]["template_model"] for k in sub]))}
        c["total"] = float(np.sqrt(e_data**2 + c["template"] ** 2 + c["template_model"] ** 2))
        c["rel_total"] = c["total"] / m
        # spread of the bins around the mean, total per-bin errors, correlations ignored
        c["spread_chi2"] = float(np.sum(((a_k[sub] - m) / tot_k[sub]) ** 2))
        c["spread_ndf"] = len(sub) - 1
        comb[lab] = c
        print(f"  combined ({lab}): alpha_eff = {m:.4f} ± {c['stat']:.4f} (stat) ± "
              f"{c['syst']:.4f} (syst; signed {res_['signed']:.4f} / same sign "
              f"{res_['same_sign']:.4f} incl. stat) ± {c['template']:.4f} (template stat) ± "
              f"{c['template_model']:.4f} (linear vs quadratic) [{100 * c['rel_total']:.1f}%]; spread chi2 {c['spread_chi2']:.2f}/{c['spread_ndf']}")
    summary["combined"] = comb
    _dump(summary)
    plot(summary, D)
    return 0


def _dump(summary):
    p = TABLES / "alphas_template.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(E._tojson(summary), indent=1))
    print(f"-> {p.relative_to(REPO)}")


def plot(S, D):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    T = S["templates"]["charged"]["ch"]
    rows = S["sensitivity"]["charged"]["ch"]["rows"]
    al = np.array(sorted(T))
    fig, axes = plt.subplots(1, 5, figsize=(19, 3.9))
    xx = np.linspace(al.min() - 0.005, al.max() + 0.005, 50)
    for k in range(4):
        ax = axes[k]
        y = [T[a]["slope"][k] for a in al]
        ye = [T[a]["err"][k] for a in al]
        ax.errorbar(al, y, ye, fmt="o", color="C0", label="Pythia 8 (charged, hadron level)")
        r = rows[k]
        ax.plot(xx, r["s0"] + r["b"] * (xx - ALPHA0), color="C0", lw=1)
        sd, et = D["slope"][k], np.hypot(D["stat"][k], D["syst"][k])
        ax.axhspan(sd - et, sd + et, color="k", alpha=0.15, label="data unfolded (stat ⊕ syst)")
        ax.axhline(sd, color="k", lw=1)
        e = S["alpha_eff"][k]
        ax.axvspan(e["alpha_eff"] - e["total"], e["alpha_eff"] + e["total"], color="C3", alpha=0.15)
        ax.axvline(ALPHA0, color="grey", ls=":", lw=1)
        ax.set_title(f"jet pT {S['pt_bins'][k]} GeV")
        ax.set_xlabel("TimeShower:alphaSvalue")
        if k == 0:
            ax.set_ylabel("slope d(E3C/E2C)/d ln R_L, 0.05–0.4")
            ax.legend(fontsize=7, loc="upper left")
    ax = axes[4]
    x = np.arange(4)
    ae = [e["alpha_eff"] for e in S["alpha_eff"]]
    ax.errorbar(x, ae, [e["total"] for e in S["alpha_eff"]], fmt="o", color="C3",
                label="per bin (total)")
    ax.errorbar(x, ae, [np.hypot(e["stat"], e["template"]) for e in S["alpha_eff"]], fmt="none",
                color="k", capsize=3, label="stat ⊕ templates")
    c = S["combined"]["4 bins"]
    ax.axhspan(c["alpha_eff"] - c["total"], c["alpha_eff"] + c["total"], color="C3", alpha=0.15,
               label="combined, 4 bins")
    ax.axhline(ALPHA0, color="grey", ls=":", lw=1, label="Pythia 8 default 0.1365")
    ax.set_xticks(x, S["pt_bins"], fontsize=8)
    ax.set_xlabel("jet pT [GeV]")
    ax.set_ylabel("effective TimeShower:alphaSvalue")
    ax.set_ylim(top=ALPHA0 + 0.007)
    ax.set_title("generator parameter, not α_s(m_Z)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    out = REPO / "results" / "figures" / "eec_e3c_alphas_template.png"
    fig.savefig(out, dpi=130)
    print(f"-> {out.relative_to(REPO)}")


if __name__ == "__main__":
    raise SystemExit(main())
