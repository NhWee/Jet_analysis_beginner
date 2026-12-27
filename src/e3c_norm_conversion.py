"""Convert E3C/E2C from the jet-pT to the sum-pT normaliser with a generator (docs/e3c_followups.md, part D).

    C(R_L) = (E3C/E2C with z = pT / sum pT) / (E3C/E2C with z = pT / pT_jet)

per jet-pT bin, generator level, charged particles pT > 1 GeV, contact terms included. pT_jet is the full
generator jet pT, neutral particles included. A calculation normalised to the jet pT could be compared
with the data after multiplying it with C. The question is how much C depends on the generator, on its
shower coupling and on the quark/gluon mix. Definitions and criteria were fixed in §D1 before any C was
computed. This is a generator study, not a theory calculation; ``TimeShower:alphaSvalue`` is not
alpha_s(m_Z).

For generators A and B:  delta(A -> B) = slope(C_A R_jet,B) / slope(R_sum,B) - 1.
Two versions: with size, and shape only (each ratio divided by its plain mean over the fit range).

Stages:
  inputs    per file, the bootstrap sums of both normalisers with the same event weights (N_BOOT
            replicas), for all / quark / gluon jets; for the SIM files also with the jet pT of the
            particles above 0.2 GeV ("pt02", the threshold of pythia_jets.py) and with the reco-pT loss of
            the first bin imitated in the second ("loss");
  weights   the fit weights of §9: bootstrap errors of the unfolded data ratio. Only the GEANT4 response
            and the data are needed, not the detector model; same functions and random numbers as
            e3c_followups.unfold, so the documented data slopes must come out;
  analysis  the numbers and the figure;
  posthoc   checks added after the result was known (§D4);
  more-inputs, more   the 62 further default runs of §D6, with the criteria fixed there;
  herwig-inputs, herwig   the runs of herwig_jets.py, with the criteria of §D8;
  herwig-posthoc   the check of §D9 added after the result.

Usage (inputs: docs/e3c_followups.md, Reproduction):
  python src/e3c_norm_conversion.py --stage inputs weights --workers 3
  python src/e3c_norm_conversion.py --stage analysis posthoc
Output: results/tables/e3c_norm_conversion.json, results/figures/eec_e3c_norm_conversion.png
"""

from __future__ import annotations

import argparse
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import e3c_followups as F  # noqa: E402
import e3c_inputs as I  # noqa: E402
import unfold_e3c as X  # noqa: E402
import unfold_mod as U  # noqa: E402
from e3c_fit_range import limits  # noqa: E402
from halfrise_study import flavour_class  # noqa: E402
from jeteec import fastresp  # noqa: E402

CACHE = E.REPO / "data" / "interim" / "e3c_norm"
N_BOOT = 200
RANGES = ("N", "U288")
BIN_WEIGHTS = np.array([0.26, 0.46, 0.19, 0.09])     # §9, combination over the pT bins
LIMITS = (0.009, 0.026)                              # §D1
CLASSES = ("negligible", "usable with an error term", "not suitable")
P8_JET_THRESHOLD = 0.2                               # particle pT cut before the clustering in Pythia 8
DX_QUARK = 0.05
KEYS = ("S2", "S3", "S2j", "S3j", "W", "WPT")


# ------------------------------------------------------------------------------ definitions
def conversion(s):
    """C per bin from bootstrap sums, (B, NPT, NR)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return E.ratio(s) / E.ratio(s, "j")


def slopes(W, V, r, shape=False):
    """Slope of r; ``shape``: of r divided by its mean over the fit range (``V``)."""
    q = F.apply(W, r)
    return q / F.apply(V, r) if shape else q


def transfer(W, V, C_a, rj_b, rs_b, shape=False):
    """delta(A -> B): relative error of B's sum-pT slope when it is made from B's jet-pT ratio and C of A."""
    return slopes(W, V, C_a * rj_b, shape) / slopes(W, V, rs_b, shape) - 1


def verdict(values, errors):
    """(class of the largest |value|, class of the largest |value| + 1.96 error) by §D1."""
    v, e = np.abs(np.asarray(values, float)), np.asarray(errors, float)
    return tuple(CLASSES[int(np.searchsorted(LIMITS, x, side="left"))]
                 for x in (v.max(), (v + 1.96 * e).max()))


def mix(q, g, xq):
    """Sums per jet of a mixture with quark-jet fraction ``xq`` (B, NPT), both normalisers."""
    return {k: xq[..., None] * q[k] / q["W"][..., None] + (1 - xq)[..., None] * g[k] / g["W"][..., None]
            for k in ("S2", "S3", "S2j", "S3j")}


def vector_pt(n, pt, phi, threshold=0.0):
    """|vector sum of pT| per jet of the particles above ``threshold``; ``n`` particles per jet."""
    jet = np.repeat(np.arange(len(n)), n)
    ok = np.asarray(pt) > threshold
    x, y = (np.bincount(jet[ok], weights=(np.asarray(pt, float) * f(np.asarray(phi, float)))[ok],
                        minlength=len(n)) for f in (np.cos, np.sin))
    return np.hypot(x, y)


# ------------------------------------------------------------------------------ inputs
def gen_file(path):
    """Bootstrap sums of one SIM file (particles of sim_particles.py) or one Pythia 8 run."""
    path = pathlib.Path(path)
    out = CACHE / f"sums_{path.name}"
    if out.exists():
        return path.name
    d = np.load(path)
    sim = "g_n" in d.files
    if sim:
        g = E._parts(d["g_n"], d["g_pt"], d["g_eta"], d["g_phi"], d["g_charge"])
        jpt, w, fl, key = d["gen_pt"], d["weight"], d["hard_pid"], d["event_key"]
        extra = {"orig_total_weight": float(d["orig_total_weight"])}
        seed = E._seed(path.name, "e3c-boot")
    else:
        if bool(d["all_particles"]):
            raise SystemExit(f"{path.name}: needs a charged-particle run")
        g = E._parts(d["n_ch"], d["pt"], d["eta"], d["phi"], d["charge"])
        jpt, w, fl, key = d["jet_pt"], d["jet_w"], d["flavour"], d["jet_event"]
        extra = {"settings": d["settings"]}
        seed = E._seed(path.name, "alphas-boot")
    g = g[g.pt > U.PT_MIN]
    spt = E.ak.to_numpy(E.ak.sum(g.pt, axis=1)).astype(float)
    h2, h3d, h3c = fastresp.per_jet_histograms(g, U.BINS)
    h3 = h3d + h3c
    jb, fc = E.pt_bin(jpt), flavour_class(fl)
    levels = {"all": (h2, h3, spt, jb, jpt), "quark": (h2, h3, spt, np.where(fc == 0, jb, -1), jpt),
              "gluon": (h2, h3, spt, np.where(fc == 1, jb, -1), jpt)}
    if sim:
        p02 = jet_pt_threshold(path.stem, jpt)
        levels["pt02"] = (h2, h3, spt, E.pt_bin(p02), p02)
        lost = d["corr_pt"] < E.PT_EDGES[1]
        levels["loss"] = (h2, h3, spt, np.where((jb == 1) & ~lost, 1, -1), jpt)
        extra["pt02_shift"] = np.average(p02 / jpt - 1, weights=w)
    acc = E.accumulate(levels, w, seed, n_boot=N_BOOT, event=E.event_index(key))
    I._save(out, **{f"{lv}__{k}": v for lv, x in acc.items() for k, v in x.items()}, **extra)
    return path.name


def jet_pt_threshold(stem, gen_pt):
    """GEN jet pT of a SIM file from its particles above P8_JET_THRESHOLD, in the order of sim_particles.py.

    Without a threshold the same sum must return the stored GEN jet pT (neutral particles included);
    this is checked for every jet.
    """
    import energyflow as ef
    from analyze_mod import SELECTION
    raw = next(U.RAW.glob(f"SIM*/{stem}.h5"))
    ds = ef.mod.MODDataset(str(raw), SELECTION, store_gens=True, store_pfcs=False)
    gp, gens = np.asarray(ds.gen_jet_pts, float), list(ds.gens)
    gens = [x for x, p in zip(gens, gp) if p > 0 and len(x) > 0]
    n = np.array([len(x) for x in gens])
    a = np.concatenate([x[:, [0, 2]] for x in gens])
    full = vector_pt(n, a[:, 0], a[:, 1])
    if len(full) != len(gen_pt) or np.max(np.abs(full / gen_pt - 1)) > 1e-3:
        raise RuntimeError(f"{stem}: GEN jet pT is not the vector sum of the GEN particles")
    return vector_pt(n, a[:, 0], a[:, 1], P8_JET_THRESHOLD)


def response_file(path):
    """GEANT4 response of one SIM file, no |eta| split (the "geant" variant of e3c_inputs.sim_file)."""
    path = pathlib.Path(path)
    out = CACHE / f"geant_{path.name}"
    if out.exists():
        return path.name
    d = np.load(path)
    g = E._parts(d["g_n"], d["g_pt"], d["g_eta"], d["g_phi"], d["g_charge"])
    r = E._parts(d["r_n"], d["r_pt"], d["r_eta"], d["r_phi"], d["r_charge"])
    acc = I._resp(g, r, U.jet_bin(d["gen_pt"], U.GEN_JET_EDGES), U.jet_bin(d["corr_pt"], U.RECO_JET_EDGES),
                  d["weight"], d["group"], I.eta_bin(d["jet_eta"]), "geant")
    I._save(out, orig_total_weight=float(d["orig_total_weight"]), **I.legacy(acc))
    return path.name


def fit_weights():
    """{sig, ratio, boot, n_iter}: the unfolded data ratio and its bootstrap error (§9 fit weights)."""
    out = CACHE / "fit_weights.npz"
    if out.exists():
        return dict(np.load(out))
    files, sc = sim_files("geant_")
    S: dict = {}
    for p, s in zip(files, sc):
        d = np.load(p)
        for k in d.files:
            if k != "orig_total_weight":
                S[k] = S[k] + d[k] * s if k in S else d[k] * s
    D = F.load_data(True)
    d2, d3 = U.data_hist(D, "2"), U.data_hist(D, "3")
    db2, db3 = X.event_boot(D, X.N_BOOT_DATA, np.random.default_rng(X.SEED))
    nom = X.Pair(S, "geant")
    t2, t3 = nom.unfold(d2, d3, X.N_ITER_MAX, return_all=True)
    b = [nom.unfold(p, q, X.N_ITER_MAX, return_all=True) for p, q in zip(db2, db3)]
    n = max(U.choose_iterations(t2, np.array([x[0] for x in b]), X.N_ITER_MAX)[0],
            U.choose_iterations(t3, np.array([x[1] for x in b]), X.N_ITER_MAX)[0])
    boot = np.array([X.ratio_of(q[n - 1], p[n - 1]) for p, q in b])
    I._save(out, sig=np.nanstd(boot, 0, ddof=1), ratio=X.ratio_of(t3[n - 1], t2[n - 1]), boot=boot, n_iter=n)
    return dict(np.load(out))


def sim_files(prefix):
    """Caches of the 27 SIM files and their slice weights."""
    from analyze_mod_sim import _sim_files
    from response_model import slice_scales
    files = _sim_files(list(F.SIM_FILES))
    ps = [CACHE / f"{prefix}{pathlib.Path(f).stem}.npz" for _, f in files]
    return ps, slice_scales(files, [float(np.load(p)["orig_total_weight"]) for p in ps])


def load_sums(paths, scales=None):
    """{level: sums} added over files."""
    tot: dict = {}
    for p, s in zip(paths, scales or [1.0] * len(paths)):
        d = np.load(p)
        for key in d.files:
            if "__" in key:
                lv, k = key.split("__")
                t = tot.setdefault(lv, {})
                t[k] = t[k] + d[key] * s if k in t else d[key] * s
    return tot


def template_runs():
    """{TimeShower:alphaSvalue: caches}; refuses an incomplete set."""
    out: dict = {}
    for p in sorted(CACHE.glob("sums_nominal_s22*.npz")) + sorted(CACHE.glob("sums_as*_s6*.npz")):
        out.setdefault(F.parse_settings(np.load(p)["settings"])[0], []).append(p)
    if len(out) != 5 or any(len(v) != 8 for v in out.values()):
        raise SystemExit(f"need 5 couplings x 8 runs, found { {k: len(v) for k, v in out.items()} }")
    return dict(sorted(out.items()))


# ------------------------------------------------------------------------------ analysis
def ve4(x):
    """Value and error per pT bin and for the mean with BIN_WEIGHTS; ``x`` (B, 4)."""
    v, e = E.val_err(x)
    m, em = E.val_err(x @ BIN_WEIGHTS)
    return {"value": v, "err": e, "mean": float(m), "mean_err": float(em)}


def normalise(V, r):
    return r / F.apply(V, r)[..., None]


def coupling_bias(W, V, al, rs, conv, q_data, shape):
    """a_eff from converted templates minus a_eff from the true sum-pT templates (same replicas).

    ``rs``, ``conv``: (n_alpha, B, 4, NR) true and converted ratios. For the data value ``q_data`` (4,)
    and for pseudo-data on the true template line at each coupling.
    """
    if shape:
        rs, conv = normalise(V, rs), normalise(V, conv)
    T, K = F.Coupling(W, al, rs), F.Coupling(W, al, conv)

    def diff(q):
        return ve4(np.vstack([K.a_eff(q)[0] - T.a_eff(q)[0], K.a_replicas(q) - T.a_replicas(q)]))
    out = {"a_true": T.a_eff(q_data)[0], "a_converted": K.a_eff(q_data)[0], "bias": diff(q_data),
           "sensitivity": T.b * F.ALPHA0 / [f[0][0] for f in T.fits],
           "sensitivity_converted": K.b * F.ALPHA0 / [f[0][0] for f in K.fits]}
    q0 = np.array([f[0][0] for f in T.fits])
    out["pseudo"] = {f"{a:.5f}": diff(q0 + T.b * (a - F.ALPHA0)) for a in al}
    return out


def analyse():
    fw = fit_weights()
    ps, sc = sim_files("sums_")
    runs = template_runs()
    cr = sorted(CACHE.glob("sums_croff_s32*.npz"))
    if len(cr) != 4:
        raise SystemExit("need 4 CR-off runs")
    T = {a: load_sums(p) for a, p in runs.items()}
    S = {"Pythia 6": load_sums(ps, sc), "Pythia 8": T[F.ALPHA0], "Pythia 8 CR off": load_sums(cr)}
    al = np.array(list(T))
    out = {"n_iter": int(fw["n_iter"]), "sig": fw["sig"], "ranges": {}, "alphas": al,
           "pt02_shift": [float(np.load(p)["pt02_shift"]) for p in ps],
           "quark_fraction": {}, "C": {}, "ratios": {}}
    Rs = {g: E.ratio(s["all"]) for g, s in S.items()}
    Rj = {g: E.ratio(s["all"], "j") for g, s in S.items()}
    C = {g: conversion(s["all"]) for g, s in S.items()}
    Cf = {(g, f): conversion(S[g][f]) for g in S for f in ("quark", "gluon")}
    xq = {g: s["quark"]["W"] / (s["quark"]["W"] + s["gluon"]["W"]) for g, s in S.items()}
    ts, tj = (np.array([E.ratio(s["all"], n) for s in T.values()]) for n in ("", "j"))
    for g in S:
        out["quark_fraction"][g] = E.val_err(xq[g])
        out["C"][g] = E.val_err(C[g])
        for f in ("quark", "gluon"):
            out["C"][f"{g} {f}"] = E.val_err(Cf[g, f])
    out["C"].update({f"alphaSvalue {a}": E.val_err(r / j) for a, r, j in zip(al, ts, tj)})
    for name in RANGES:
        lo, hi = limits(name)
        W, V = F.slope_matrix(fw["sig"], lo, hi), F.value_matrix(lo, hi)
        R: dict = {"edges": (lo, hi)}
        for lab, sh in (("size", False), ("shape", True)):
            def sl(r):
                return slopes(W, V, r, sh)                      # noqa: B023
            def dl(c, j, s):
                return transfer(W, V, c, j, s, sh)              # noqa: B023
            r: dict = {}
            r["data"] = sl(fw["ratio"]), np.nanstd(sl(fw["boot"]), 0, ddof=1)
            r["slope_sum"] = {g: ve4(sl(Rs[g])) for g in S}
            r["slope_jet"] = {g: ve4(sl(Rj[g])) for g in S}
            r["change"] = {g: ve4(sl(Rs[g]) / sl(Rj[g]) - 1) for g in S}   # effect of the conversion
            r["transfer"] = {f"{a} -> {b}": ve4(dl(C[a], Rj[b], Rs[b])) for a in S for b in S if a != b}
            vals = np.array([v["value"] for v in r["transfer"].values()])
            errs = np.array([v["err"] for v in r["transfer"].values()])
            r["verdict"] = {"max": float(np.abs(vals).max()),
                            "max_upper": float((np.abs(vals) + 1.96 * errs).max()),
                            "classes": verdict(vals, errs)}
            r["transfer_coupling"] = {f"{F.ALPHA0} -> {a}": ve4(dl(C["Pythia 8"], j, s))
                                      for a, j, s in zip(al, tj, ts) if a != F.ALPHA0}
            q = sl(fw["ratio"])
            r["coupling"] = {g: coupling_bias(W, V, al, ts, C[g][None] * tj, q, sh) for g in S}
            r["quark_fraction_shift"], r["flavour"] = {}, {}
            for g in S:
                a, b = S[g]["quark"], S[g]["gluon"]
                m = mix(a, b, xq[g])
                r["quark_fraction_shift"][g] = ve4(dl(conversion(mix(a, b, xq[g] + DX_QUARK)),
                                                      E.ratio(m, "j"), E.ratio(m)))
                r["flavour"][g] = {
                    "slope_sum": {f: ve4(sl(E.ratio(S[g][f]))) for f in ("quark", "gluon")},
                    "slope_jet": {f: ve4(sl(E.ratio(S[g][f], "j"))) for f in ("quark", "gluon")},
                    "change": {f: ve4(sl(E.ratio(S[g][f])) / sl(E.ratio(S[g][f], "j")) - 1)
                               for f in ("quark", "gluon")},
                    "inclusive C on": {f: ve4(dl(C[g], E.ratio(S[g][f], "j"), E.ratio(S[g][f])))
                                       for f in ("quark", "gluon")}}
            # same flavour, different generator; and Pythia 8 -> 6 with Pythia 6's quark fraction
            r["transfer_flavour"] = {
                f"Pythia 8 -> Pythia 6, {f}": ve4(dl(Cf["Pythia 8", f], E.ratio(S["Pythia 6"][f], "j"),
                                                     E.ratio(S["Pythia 6"][f]))) for f in ("quark", "gluon")}
            m6 = mix(S["Pythia 6"]["quark"], S["Pythia 6"]["gluon"], xq["Pythia 6"])
            for x in ("Pythia 8", "Pythia 6"):
                m8 = mix(S["Pythia 8"]["quark"], S["Pythia 8"]["gluon"], xq[x])
                r["transfer_flavour"][f"Pythia 8 -> Pythia 6, tagged, quark fraction of {x}"] = ve4(
                    dl(conversion(m8), E.ratio(m6, "j"), E.ratio(m6)))
            # checks: 0.2 GeV threshold of the jet pT, reco-pT loss (second pT bin only)
            s = S["Pythia 6"]
            r["check_pt02"] = ve4(dl(conversion(s["pt02"]), Rj["Pythia 6"], Rs["Pythia 6"]))
            x = dl(conversion(s["loss"]), Rj["Pythia 6"], Rs["Pythia 6"])[:, 1]
            r["check_loss_450_550"] = E.val_err(x)
            R[lab] = r
        out["ranges"][name] = R
    kept = S["Pythia 6"]["loss"]["W"][0, 1] / S["Pythia 6"]["all"]["W"][0, 1]
    out["loss_fraction_450_550"] = float(1 - kept)
    return out


def null_test(reps):
    """What the bootstrap says about delta = 0. ``reps``: (n_pairs, B, 4), replica 0 is the result.

    chi2 of the four pT bins per pair, and the distribution of the largest |delta| over pairs and bins if
    the true differences were zero (replicas centred on the result): (median, probability above LIMITS[1]).
    """
    d = reps[:, 1:] - reps[:, :1]
    chi2 = np.sum((reps[:, 0] / d.std(1, ddof=1)) ** 2, -1)
    m = np.abs(d).max(axis=(0, 2))
    return chi2, float(np.median(m)), float(np.mean(m > LIMITS[1]))


def posthoc():
    """Checks added after the result of §D1 was known; they do not change its verdict (§D4).

    C of the default coupling is replaced by the mean of C over the five couplings. They are symmetric
    around the default, so a linear dependence on the coupling drops out and five times more events
    contribute. Also: null distribution of the largest |delta|, and the spread of the single runs.
    """
    fw, runs = fit_weights(), template_runs()
    T = {a: load_sums(p) for a, p in runs.items()}
    al = np.array(list(T))
    if abs(al.mean() - F.ALPHA0) > 1e-9:
        raise SystemExit("couplings are not symmetric around the default")
    ts, tj = (np.array([E.ratio(s["all"], n) for s in T.values()]) for n in ("", "j"))
    cm = (ts / tj).mean(0)
    G = {"Pythia 6": load_sums(*sim_files("sums_"))["all"], "Pythia 8": T[F.ALPHA0]["all"],
         "Pythia 8 CR off": load_sums(sorted(CACHE.glob("sums_croff_s32*.npz")))["all"]}
    single = [load_sums([p])["all"] for p in runs[F.ALPHA0]]
    out: dict = {}
    for name in RANGES:
        W, V = F.slope_matrix(fw["sig"], *limits(name)), F.value_matrix(*limits(name))
        for lab, sh in (("size", False), ("shape", True)):
            def dl(c, s):
                return transfer(W, V, c, E.ratio(s, "j"), E.ratio(s), sh)       # noqa: B023
            pairs = [(a, b) for a in G for b in G if a != b]
            chi2, med, prob = null_test(np.array([dl(conversion(G[a]), G[b]) for a, b in pairs]))
            x = np.array([dl(conversion(s), G["Pythia 6"]) for s in single])
            v, e = x[:, 0], x[:, 1:].std(1, ddof=1)
            mean = (v / e**2).sum(0) / (1 / e**2).sum(0)
            b = coupling_bias(W, V, al, ts, cm[None] * tj, slopes(W, V, fw["ratio"], sh), sh)
            out[f"{name} {lab}"] = {
                "chi2 (4 bins)": {f"{a} -> {b_}": float(c) for (a, b_), c in zip(pairs, chi2)},
                "largest |delta| if the truth were 0: median": med, "probability above the upper limit": prob,
                "single runs -> Pythia 6, chi2 (7 per bin)": (((v - mean) / e) ** 2).sum(0),
                "mean C -> Pythia 6": ve4(dl(cm, G["Pythia 6"])),
                "mean C -> Pythia 8 CR off": ve4(dl(cm, G["Pythia 8 CR off"])),
                "bias": b}
            r = out[f"{name} {lab}"]
            print(f"\n[{name} {lab}]")
            for k, z in r.items():
                if k == "bias":
                    print("  mean C, data: bias x1e4", _p(z["bias"], 1e4, 1), "; sensitivity",
                          z["sensitivity"].round(3), "->", z["sensitivity_converted"].round(3))
                    for a, q in z["pseudo"].items():
                        print(f"     pseudo-data at {a}: bias x1e4 {_p(q, 1e4, 1)}")
                else:
                    print(f"  {k}:", "% " + _p(z) if "->" in k and isinstance(z, dict) else z)
    return out


MORE_P8 = ("s23*", "s24*", "s25*")                   # §D6: 8 + 8 + 46 default runs
N_MORE = 62
JOINT_WEIGHTS = np.array([0.0, 0.46, 0.19, 0.09]) / 0.74       # §9 weights without the first bin
EDGE_PT = (430.0, 450.0)                             # part of the first bin with < 2% selection loss


def joint_verdict(x):
    """Verdict of §D6 from replicas of delta, (B, 4); the first pT bin is ignored."""
    from scipy.stats import chi2
    d, e = (a[1:] for a in E.val_err(x))
    m, em = (float(a) for a in E.val_err(x @ JOINT_WEIGHTS))
    w = 1 / e**2
    c2 = float(np.sum(w * (d - np.sum(w * d) / w.sum()) ** 2))
    p = float(chi2.sf(c2, 2))
    agree = p >= 0.05 and not np.any(np.abs(d) - 1.96 * e > LIMITS[1])
    upper, lower = abs(m) + 1.96 * em, abs(m) - 1.96 * em
    if lower > LIMITS[1]:
        v = CLASSES[2]
    elif upper > LIMITS[1] or not agree:
        v = "not resolved"
    else:
        v = CLASSES[0] if upper <= LIMITS[0] else CLASSES[1]
    return {"mean": m, "mean_err": em, "upper": upper, "chi2": c2, "p": p, "verdict": v}


def edge_file(path):
    """Sums of one file for EDGE_PT only (stored in the first pT bin)."""
    path = pathlib.Path(path)
    out = CACHE / f"edge_{path.name}"
    if out.exists():
        return path.name
    d = np.load(path)
    k = (("g_n", "g_pt", "g_eta", "g_phi", "g_charge", "gen_pt", "weight", "event_key") if "g_n" in d.files else
         ("n_ch", "pt", "eta", "phi", "charge", "jet_pt", "jet_w", "jet_event"))
    g = E._parts(*(d[x] for x in k[:5]))
    jpt, w = d[k[5]], d[k[6]]
    m = (jpt >= EDGE_PT[0]) & (jpt < EDGE_PT[1])
    g = g[m]
    g = g[g.pt > U.PT_MIN]
    h2, h3d, h3c = fastresp.per_jet_histograms(g, U.BINS)
    lv = {"all": (h2, h3d + h3c, E.ak.to_numpy(E.ak.sum(g.pt, axis=1)).astype(float), np.zeros(m.sum(), int), jpt[m])}
    acc = E.accumulate(lv, w[m], E._seed(path.name, "edge-boot"), n_boot=N_BOOT, event=E.event_index(d[k[7]][m]))
    extra = {"orig_total_weight": float(d["orig_total_weight"])} if "g_n" in d.files else {}
    I._save(out, **{f"all__{a}": v for a, v in acc["all"].items()}, **extra)
    return path.name


def more_analysis():
    """§D6: the 62 new default runs against Pythia 6."""
    fw, runs = fit_weights(), template_runs()
    new = [p for x in MORE_P8 for p in sorted(CACHE.glob(f"sums_nominal_{x}.npz"))]
    old = sorted(CACHE.glob("sums_nominal_s22*.npz"))
    if len(new) != N_MORE or len(old) != 8:
        raise SystemExit(f"need {N_MORE} new and 8 old default runs, found {len(new)} and {len(old)}")
    s6 = load_sums(*sim_files("sums_"))
    s8 = {"62 new runs": load_sums(new), "all 70 runs": load_sums(new + old)}
    e6 = load_sums(*sim_files("edge_"))["all"]
    e8 = load_sums([CACHE / p.name.replace("sums_", "edge_") for p in new])["all"]
    cr = load_sums(sorted(CACHE.glob("sums_croff_s32*.npz")))["all"]
    T = {a: load_sums(p)["all"] for a, p in runs.items()}
    al = np.array(list(T))
    ts, tj = (np.array([E.ratio(s, n) for s in T.values()]) for n in ("", "j"))
    out: dict = {"n_runs": len(new)}
    for name in RANGES:
        W, V = F.slope_matrix(fw["sig"], *limits(name)), F.value_matrix(*limits(name))
        for lab, sh in (("size", False), ("shape", True)):
            def dl(c, s):
                return transfer(W, V, c, E.ratio(s, "j"), E.ratio(s), sh)       # noqa: B023
            r: dict = {}
            for k, s in s8.items():
                C = conversion(s["all"])
                x = dl(C, s6["all"])
                r[k] = {"delta": ve4(x), "joint": joint_verdict(x),
                        "quark": ve4(dl(conversion(s["quark"]), s6["quark"])),
                        "gluon": ve4(dl(conversion(s["gluon"]), s6["gluon"])),
                        "slope change": ve4(slopes(W, V, E.ratio(s["all"]), sh)
                                            / slopes(W, V, E.ratio(s["all"], "j"), sh) - 1),
                        "CR off -> default": ve4(dl(conversion(cr), s["all"])),
                        "bias": coupling_bias(W, V, al, ts, C[None] * tj, slopes(W, V, fw["ratio"], sh), sh)}
            one = np.array([dl(conversion(load_sums([p])["all"]), s6["all"]) for p in new])     # calibration
            v, e = one[:, 0], one[:, 1:].std(1, ddof=1)
            m = (v / e**2).sum(0) / (1 / e**2).sum(0)
            r["single runs, chi2 (61 per bin)"] = (((v - m) / e) ** 2).sum(0)
            with np.errstate(divide="ignore", invalid="ignore"):
                r["430-450 GeV"] = [float(a[0]) for a in E.val_err(dl(conversion(e8), e6))]
            out[f"{name} {lab}"] = r
            print(f"\n[{name} {lab}]")
            for k in s8:
                q = r[k]
                print(f"  {k}: delta % {_p(q['delta'])}\n     joint {q['joint']}")
                for z in ("quark", "gluon", "slope change", "CR off -> default"):
                    print(f"     {z}: % {_p(q[z])}")
                print("     coupling bias x1e4", _p(q["bias"]["bias"], 1e4, 1))
                for a, z in q["bias"]["pseudo"].items():
                    print(f"        pseudo-data at {a}: {_p(z, 1e4, 1)}")
            print("  430-450 GeV: % {:+.2f}±{:.2f}".format(*(100 * np.array(r["430-450 GeV"]))),
                  "| single runs chi2", r["single runs, chi2 (61 per bin)"].round(1))
    out["overall"] = overall([out[f"{n} {x}"]["62 new runs"]["joint"]["verdict"]
                              for n in RANGES for x in ("size", "shape")])
    print("\nOVERALL:", out["overall"])
    return out


N_HERWIG = 48                                        # §D8: runs herwig_s410000-s414700, steps of 100


def overall(verdicts):
    """The worst of several verdicts of ``joint_verdict``."""
    return min(verdicts, key=[CLASSES[2], "not resolved", CLASSES[1], CLASSES[0]].index)


def herwig_analysis():
    """§D8: C of Pythia 8 (70 runs) and of Pythia 6 applied to Herwig 7."""
    fw, runs = fit_weights(), template_runs()
    hw = sorted(CACHE.glob("sums_herwig_s41*.npz"))
    p8 = [p for x in ("s22*", *MORE_P8) for p in sorted(CACHE.glob(f"sums_nominal_{x}.npz"))]
    if len(hw) != N_HERWIG or len(p8) != N_MORE + 8:
        raise SystemExit(f"need {N_HERWIG} Herwig and {N_MORE + 8} Pythia 8 runs, found {len(hw)} and {len(p8)}")
    H = load_sums(hw)
    R = {"Pythia 8": load_sums(p8), "Pythia 6": load_sums(*sim_files("sums_"))}
    T = {a: load_sums(p)["all"] for a, p in runs.items()}
    al = np.array(list(T))
    ts, tj = (np.array([E.ratio(s, n) for s in T.values()]) for n in ("", "j"))
    out: dict = {"n_runs": len(hw), "quark_fraction": {
        g: E.val_err(s["quark"]["W"] / (s["quark"]["W"] + s["gluon"]["W"])) for g, s in {"Herwig": H, **R}.items()}}
    print("quark fraction", {g: np.round(v[0], 3) for g, v in out["quark_fraction"].items()})
    for name in RANGES:
        W, V = F.slope_matrix(fw["sig"], *limits(name)), F.value_matrix(*limits(name))
        for lab, sh in (("size", False), ("shape", True)):
            def dl(c, s):
                return transfer(W, V, conversion(c), E.ratio(s, "j"), E.ratio(s), sh)       # noqa: B023
            q = slopes(W, V, fw["ratio"], sh)
            r: dict = {"data slope": q}
            for g, s in {"Herwig": H, **R}.items():
                a, b = (slopes(W, V, E.ratio(s["all"], n), sh) for n in ("", "j"))
                r[f"slope {g}"], r[f"slope change {g}"] = ve4(a), ve4(a / b - 1)
            for g, s in R.items():
                x = dl(s["all"], H["all"])
                r[f"{g} -> Herwig"] = {"delta": ve4(x), "joint": joint_verdict(x),
                                       "quark": ve4(dl(s["quark"], H["quark"])), "gluon": ve4(dl(s["gluon"], H["gluon"]))}
            r["bias, C of Herwig"] = coupling_bias(W, V, al, ts, conversion(H["all"])[None] * tj, q, sh)
            ref = conversion(R["Pythia 8"]["all"])
            one = np.array([transfer(W, V, ref[:1], E.ratio(z, "j"), E.ratio(z), sh)
                            for z in (load_sums([p])["all"] for p in hw)])                       # calibration
            v, e = one[:, 0], one[:, 1:].std(1, ddof=1)
            m = (v / e**2).sum(0) / (1 / e**2).sum(0)
            r["single runs, chi2 (47 per bin)"] = (((v - m) / e) ** 2).sum(0)
            out[f"{name} {lab}"] = r
            print(f"\n[{name} {lab}] data slope", q.round(4))
            for k, z in r.items():
                if "->" in k:
                    print(f"  {k}: delta % {_p(z['delta'])}\n     joint {z['joint']}\n     quark % {_p(z['quark'])}"
                          f"\n     gluon % {_p(z['gluon'])}")
                elif k.startswith("slope"):
                    print(f"  {k}:", ("% " + _p(z)) if "change" in k else _p(z, 1, 4))
            print("  bias with C of Herwig x1e4", _p(r["bias, C of Herwig"]["bias"], 1e4, 1),
                  "| single runs chi2", r["single runs, chi2 (47 per bin)"].round(1))
    out["overall"] = overall([out[f"{n} {x}"][f"{g} -> Herwig"]["joint"]["verdict"]
                              for n in RANGES for x in ("size", "shape") for g in R])
    print("\nOVERALL:", out["overall"])
    return out


def f_moments(n, pt, jet_pt, w, jb):
    """Weighted <f>, <f^2>, <f^3> per pT bin (4, 3) and the weight (4,); f = sum pT (pT > PT_MIN) / jet pT."""
    jet = np.repeat(np.arange(len(n)), n)
    ok = pt > U.PT_MIN
    f = np.bincount(jet[ok], weights=pt[ok].astype(float), minlength=len(n)) / jet_pt
    return (np.array([[np.sum((w * f**k)[jb == b]) for k in (1, 2, 3)] for b in range(4)]),
            np.array([w[jb == b].sum() for b in range(4)]))


def herwig_posthoc():
    """§D9, added after the result: is the size of C set by the distribution of f = sum pT / jet pT?"""
    from analyze_mod_sim import _sim_files
    from response_model import _sim_path
    ps, sc = sim_files("sums_")
    sim = [_sim_path(f) for _, f in _sim_files(list(F.SIM_FILES))]
    p8 = [p for x in ("s22*", *MORE_P8) for p in sorted(F.PYTHIA.glob(f"nominal_{x}.npz"))]
    hw = sorted(F.PYTHIA.glob("herwig_s41*.npz"))
    out: dict = {}
    C = {}
    for g, files, scale in (("Herwig", hw, None), ("Pythia 8", p8, None), ("Pythia 6", sim, sc)):
        mom, tot = np.zeros((4, 3)), np.zeros(4)
        for p, c in zip(files, scale or [1.0] * len(files)):
            d = np.load(p)
            k = ("n_ch", "pt", "jet_pt", "jet_w") if scale is None else ("g_n", "g_pt", "gen_pt", "weight")
            a = [d[x] for x in k]
            m, t = f_moments(*a, E.pt_bin(a[2]))
            mom, tot = mom + c * m, tot + c * t
        mom /= tot[:, None]
        out[g] = {"mean f": mom[:, 0], "rms f": np.sqrt(mom[:, 1] - mom[:, 0] ** 2), "f3/f2": mom[:, 2] / mom[:, 1]}
        C[g] = conversion(load_sums([CACHE / f"sums_{p.name}" for p in files] if scale is None else ps, scale)["all"])
    for g in ("Pythia 8", "Pythia 6"):
        out[g]["expected level of C over Herwig - 1"] = out["Herwig"]["f3/f2"] / out[g]["f3/f2"] - 1
        for name in RANGES:
            V = F.value_matrix(*limits(name))
            out[g][f"level of C over Herwig - 1, {name}"] = E.val_err(F.apply(V, C[g]) / F.apply(V, C["Herwig"]) - 1)
    for g, x in out.items():
        for k, v in x.items():
            print(g, k, np.round(v, 4).tolist())
    return out


def _p(d, scale=100.0, n=2):
    return (" ".join(f"{a * scale:+.{n}f}±{b * scale:.{n}f}" for a, b in zip(d["value"], d["err"]))
            + f" | mean {d['mean'] * scale:+.{n}f}±{d['mean_err'] * scale:.{n}f}")


def report(out):
    print("n_iter", out["n_iter"], "pt02 shift", np.mean(out["pt02_shift"]), "lost in the imitation",
          round(out["loss_fraction_450_550"], 3))
    for g, (x, e) in out["quark_fraction"].items():
        print(f"  quark fraction {g}: " + " ".join(f"{a:.3f}" for a in x))
    for name, R in out["ranges"].items():
        for lab in ("size", "shape"):
            r = R[lab]
            print(f"\n=== {name} {R['edges'][0]:.3f}-{R['edges'][1]:.3f}, {lab} ===")
            print("  data slope", " ".join(f"{a:.4f}±{b:.4f}" for a, b in zip(*r["data"])))
            for g in r["slope_sum"]:
                print(f"  {g}: sum {_p(r['slope_sum'][g], 1, 4)}\n     jet {_p(r['slope_jet'][g], 1, 4)}"
                      f"\n     change % {_p(r['change'][g])}")
            for k in ("transfer", "transfer_coupling", "transfer_flavour", "quark_fraction_shift"):
                for a, v in r[k].items():
                    print(f"  [{k}] {a}: % {_p(v)}")
            print("  VERDICT", r["verdict"])
            for g, c in r["coupling"].items():
                print(f"  [coupling, C of {g}] a_true {np.round(c['a_true'], 4)} a_conv "
                      f"{np.round(c['a_converted'], 4)}; bias x1e4 {_p(c['bias'], 1e4, 1)}; sens "
                      f"{np.round(c['sensitivity'], 3)} -> {np.round(c['sensitivity_converted'], 3)}")
                if g == "Pythia 8":
                    for a, v in c["pseudo"].items():
                        print(f"      pseudo-data at {a}: bias x1e4 {_p(v, 1e4, 1)}")
            for g, d in r["flavour"].items():
                for k, v in d.items():
                    print(f"  [flavour {g}] {k}: " + "; ".join(
                        f"{f} {_p(x, 1, 4) if 'slope' in k else _p(x)}" for f, x in v.items()))
            print("  check pt02 %", _p(r["check_pt02"]), "| check loss 450-550 % {:+.2f}±{:.2f}".format(
                *(100 * np.array(r["check_loss_450_550"]))))


# ------------------------------------------------------------------------------ main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", nargs="+", choices=("inputs", "weights", "analysis", "posthoc", "more-inputs", "more",
                                                      "herwig-inputs", "herwig", "herwig-posthoc"), default=["analysis"])
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    from analyze_mod_sim import _sim_files
    from response_model import _sim_path
    from sim_particles import CACHE as SC
    sim = [_sim_path(f) for _, f in _sim_files(list(F.SIM_FILES))]
    p8 = [str(p) for pat in ("nominal_s22*", "croff_s32*", "as*_s6*") for p in sorted(F.PYTHIA.glob(pat + ".npz"))]
    jobs = [(gen_file, p) for p in sim + p8] if "inputs" in args.stage else []
    if "weights" in args.stage:
        I.CACHE.mkdir(parents=True, exist_ok=True)
        jobs += [(response_file, p) for p in sim]
        jobs += [(I.data_file, (str(SC / (p.stem + ".npz")), False)) for p in U._data_files(18)]
    with ProcessPoolExecutor(args.workers) as ex:
        for f in [ex.submit(fn, a) for fn, a in jobs]:
            print("done", f.result(), flush=True)
    if "weights" in args.stage:
        fw = fit_weights()
        W = F.slope_matrix(fw["sig"], *limits("N"))
        print("n_iter", fw["n_iter"], "data slope", F.apply(W, fw["ratio"]).round(4), "±",
              np.nanstd(F.apply(W, fw["boot"]), 0, ddof=1).round(4))
    if "more-inputs" in args.stage:
        new = [str(p) for x in MORE_P8 for p in sorted(F.PYTHIA.glob(f"nominal_{x}.npz"))]
        with ProcessPoolExecutor(args.workers) as ex:
            for f in [ex.submit(fn, p) for fn, ps in ((gen_file, new), (edge_file, sim + new)) for p in ps]:
                f.result()
    if "herwig-inputs" in args.stage:
        with ProcessPoolExecutor(args.workers) as ex:
            list(ex.map(gen_file, [str(p) for p in sorted(F.PYTHIA.glob("herwig_s41*.npz"))]))
    if "analysis" in args.stage:
        out = analyse()
        report(out)
        X._dump(out, "e3c_norm_conversion.json")
        plot(out)
    if "posthoc" in args.stage:
        X._dump(posthoc(), "e3c_norm_conversion_posthoc.json")
    if "more" in args.stage:
        X._dump(more_analysis(), "e3c_norm_conversion_more.json")
    if "herwig" in args.stage:
        X._dump(herwig_analysis(), "e3c_norm_conversion_herwig.json")
    if "herwig-posthoc" in args.stage:
        X._dump(herwig_posthoc(), "e3c_norm_conversion_herwig_posthoc.json")
    return 0


COL = {"Pythia 6": "#008f82", "Pythia 8": "#c2571a", "Pythia 8 CR off": "#7a5cc7"}


def plot(out):
    """C per pT bin, its ratio to the Pythia 8 default, and delta for the pairs of generators."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    m = (F.CENTRES > 0.01) & (F.CENTRES < 0.5)
    x = F.CENTRES[m]
    fig = plt.figure(figsize=(17, 13))
    gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1.05], hspace=0.38, wspace=0.12)
    ref = out["C"]["Pythia 8"][0]
    top = [fig.add_subplot(gs[0, k]) for k in range(4)]
    mid = [fig.add_subplot(gs[1, k]) for k in range(4)]
    a_lo, a_hi = out["alphas"][0], out["alphas"][-1]
    for k in range(4):
        for ax in (top[k], mid[k]):
            ax.axvspan(*limits("N"), color="0.95", lw=0)
            ax.axvline(limits("U288")[1], color="0.6", lw=1, ls=":")
            ax.set_xscale("log")
            ax.set_xlabel("R_L")
        for g, c in COL.items():
            v, e = (a[k][m] for a in out["C"][g])
            top[k].plot(x, v, color=c, lw=2, label=g)
            top[k].fill_between(x, v - e, v + e, color=c, alpha=0.25, lw=0)
            if g != "Pythia 8":
                mid[k].errorbar(x, v / ref[k][m], yerr=e / ref[k][m], color=c, lw=1.5, marker="o", ms=4, label=g)
        for a, ls in ((a_lo, "--"), (a_hi, "-")):
            mid[k].plot(x, out["C"][f"alphaSvalue {a}"][0][k][m] / ref[k][m], color="0.35", lw=1.4, ls=ls,
                        label=f"Pythia 8, shower coupling {a:.4f}")
        mid[k].axhline(1, color="0.5", lw=0.8)
        top[k].set_title(f"jet pT {E.PT_LABELS[k]} GeV")
    for row, txt in ((top, "C = ratio(Σ pT) / ratio(jet pT)"), (mid, "C / C(Pythia 8 default)")):
        lim = [f(ax.get_ylim()[i] for ax in row) for i, f in enumerate((min, max))]
        for i, ax in enumerate(row):
            ax.set_ylim(lim)
            if i:
                ax.set_yticklabels([])
        row[0].set_ylabel(txt)
    pairs = list(out["ranges"]["N"]["size"]["transfer"])
    y = np.arange(len(pairs))[::-1]
    low = [fig.add_subplot(gs[2, i * 2:i * 2 + 2]) for i in range(2)]
    for ax, lab, txt in zip(low, ("size", "shape"), ("with size", "shape only")):
        for lim, c in zip(LIMITS[::-1], ("0.95", "0.87")):
            ax.axvspan(-100 * lim, 100 * lim, color=c, lw=0)
        ax.axvline(0, color="0.5", lw=0.8)
        r = out["ranges"]["N"][lab]["transfer"]
        for k in range(4):
            d = [100 * r[p]["value"][k] for p in pairs]
            e = [100 * r[p]["err"][k] for p in pairs]
            ax.errorbar(d, y + 0.27 - 0.18 * k, xerr=e, fmt="osD^"[k], color=plt.cm.Blues(0.4 + 0.2 * k), ms=6, lw=1.6,
                        label=f"{E.PT_LABELS[k]} GeV")
        ax.set_xlabel("δ, error of the converted Σ pT slope [%]")
        ax.set_title(f"δ (R_L 0.048–0.380), {txt}")
        ax.set_yticks(y, [p.replace("->", "→") for p in pairs] if ax is low[0] else [])
    top[0].legend(frameon=False, fontsize=9)
    mid[0].legend(frameon=False, fontsize=8)
    low[1].legend(frameon=False, fontsize=9, loc="center left", bbox_to_anchor=(1.0, 0.5))
    p = E.REPO / "results" / "figures" / "eec_e3c_norm_conversion.png"
    fig.savefig(p, dpi=120, bbox_inches="tight")
    plt.close(fig)
    print(f"-> {p.relative_to(E.REPO)}")


if __name__ == "__main__":
    raise SystemExit(main())
