"""Shared machinery of docs/e3c_followups.md: one unfolding, any fit range or observable afterwards.

The unfolded E3C/E2C ratio r (4 pT bins x 50 R_L bins) is needed only once. Everything derived from it
here is a *linear functional* of r at fixed fit weights: the slope over any R_L range, the mean value
over a range, and the effective shower coupling a0 + (q - q0) / b that belongs to either. The
uncertainties then follow from the stored variations of r:

  boot    event-bootstrap replicas of the data (statistics; one set of event weights, so that two
          functionals, or two groups of jets, are compared with their correlation);
  shifts  per systematic source a list of alternative shifts of r (JES +3% and -3%, Pythia 8 and
          CR off); a functional takes the alternative with its largest |shift|, as unfold_e3c_syst.py;
  resp    resampled response sub-samples (response statistics).

``unfold`` repeats unfold_e3c.py + unfold_e3c_syst.py (same sources, sizes and random numbers) from the
caches of e3c_inputs.py, with or without the coincident (i, i, j) terms and for any |eta| interval.
Its result is cached; e3c_fit_range.py, e3c_value_slope.py and e3c_qg_split.py use it.
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import e3c_inputs as I  # noqa: E402
import unfold_e3c as X  # noqa: E402
import unfold_e3c_syst as Y  # noqa: E402
import unfold_mod as U  # noqa: E402
from halfrise_study import half_rise  # noqa: E402
from alphas_template import ALPHA0, invert, invert_quadratic, linear_fit, parse_settings  # noqa: E402

CACHE = I.CACHE
NR = U.NR
CENTRES = U.CENTRES
SIM_FILES = ("SIM170:1", "SIM300:6", "SIM470:6", "SIM600:5", "SIM800:3", "SIM1000:2", "SIM1400:2",
             "SIM1800:2")
PYTHIA = E.REPO / "data" / "interim" / "pythia_jets"
P8 = sorted(PYTHIA.glob("nominal_s22*.npz"))
P8CR = sorted(PYTHIA.glob("croff_s32*.npz"))
RESPONSE_STAT = "response statistics"
UNCORRELATED = (RESPONSE_STAT,)          # rows independent between pT bins


# ------------------------------------------------------------------------------ functionals
def bins_in(lo, hi):
    """Mask of the R_L bins whose centre lies in (lo, hi)."""
    return (CENTRES > lo) & (CENTRES < hi)


def slope_matrix(sig, lo, hi):
    """(4, NR) weights W with slope_k = sum_j W[k, j] r[k, j]: unfold_e3c.slope_fit over (lo, hi)."""
    m = bins_in(lo, hi)
    x = np.log(CENTRES[m])
    W = np.zeros((4, NR))
    for k in range(4):
        w = 1 / np.asarray(sig)[k, m] ** 2
        xm = np.sum(w * x) / w.sum()
        W[k, m] = w * (x - xm) / np.sum(w * (x - xm) ** 2)
    return W


def curvature_matrix(sig, lo, hi):
    """(4, NR) weights giving the coefficient c2 of (ln R_L)^2 in a weighted quadratic fit."""
    m = bins_in(lo, hi)
    x = np.log(CENTRES[m])
    x = x - x.mean()                     # c2 does not depend on the origin of ln R_L
    Q = np.vstack([np.ones_like(x), x, x**2]).T
    W = np.zeros((4, NR))
    for k in range(4):
        w = 1 / np.asarray(sig)[k, m] ** 2
        W[k, m] = np.linalg.solve(Q.T @ (Q * w[:, None]), (Q * w[:, None]).T)[2]
    return W


def value_matrix(lo, hi):
    """(4, NR) weights of the plain mean over the bins of (lo, hi) (the documented 'ratio value')."""
    m = bins_in(lo, hi)
    return np.tile(m / m.sum(), (4, 1))


def apply(W, r):
    """sum_j W[k, j] r[..., k, j] over the bins with weight (other bins may be NaN)."""
    return np.where(W != 0, np.where(W != 0, r, 0) * W, 0).sum(-1)


# ------------------------------------------------------------------------------ inputs
def _load_sum(paths, scales, cats):
    """Sum of response caches with file scales, |eta| intervals ``cats`` added up."""
    S: dict = {}
    for p, s in zip(paths, scales):
        d = np.load(p)
        for k in d.files:
            if k == "orig_total_weight":
                continue
            a = d[k]
            if k.endswith("T_by_reco"):
                a = a[list(cats)].sum(0)
            else:
                a = a.reshape(I.N_ETA, U.N_GROUPS, *a.shape[1:])[list(cats)].sum(0)
            S[k] = S[k] + a * s if k in S else a * s
    return S


def load_responses(contact=True, cats=range(I.N_ETA), p8=None, p8cr=None):
    """Merged responses under the key names of unfold_e3c.py ("e2_geant_T", "e3_geant_T", ...)."""
    from analyze_mod_sim import _sim_files
    from response_model import slice_scales
    files = _sim_files(list(SIM_FILES))
    names = [pathlib.Path(f).stem + ".npz" for _, f in files]
    ow = [float(np.load(CACHE / f"resp_geant_{n}")["orig_total_weight"]) for n in names]
    sc = slice_scales(files, ow)
    S: dict = {}
    for v in I.SIM_VARIANTS:
        S.update(_load_sum([CACHE / f"resp_{v}_{n}" for n in names], sc, cats))
    for lab, runs in (("p8m", P8 if p8 is None else p8), ("p8cr", P8CR if p8cr is None else p8cr)):
        ps = [CACHE / f"resp_{lab}_{pathlib.Path(p).name}" for p in runs]
        S.update(_load_sum(ps, [1.0] * len(ps), cats))
    for k in [k for k in S if k.startswith("e3d_")]:
        c = S.pop("e3c_" + k[4:])
        S["e3_" + k[4:]] = S.pop(k) + (c if contact else 0)
    return S


def load_data(contact=True, n_files=18):
    """Per-jet reco histograms with the names unfold_mod.data_hist reads (H_2, H_3)."""
    D: dict = {k: [] for k in ("H_2", "H_3", "corr_pt", "weight", "event", "eta", "rank")}
    off = 0
    for p in U._data_files(n_files):
        d = np.load(CACHE / f"data_{p.stem}.npz")
        D["H_2"].append(d["H_e2"])
        D["H_3"].append(d["H_e3d"] + d["H_e3c"] if contact else d["H_e3d"])
        D["event"].append(d["event"] + off)
        off += int(d["event"].max()) + 1
        for k in ("corr_pt", "weight", "eta", "rank"):
            D[k].append(d[k])
    return {k: np.concatenate(v) for k, v in D.items()}


def select(D, mask):
    """The same data with the weight of the other jets set to 0: event numbering is unchanged, so
    the bootstrap draws the same event weights for every selection."""
    return {**D, "weight": D["weight"] * mask}


# ------------------------------------------------------------------------------ unfolding
class Unfolded:
    """Nominal unfolded ratio and its variations (see the module docstring)."""

    def __init__(self, ratio, boot, resp, shifts, truth, sig, n_iter, extra=None):
        self.ratio, self.boot, self.resp, self.shifts = ratio, boot, resp, shifts
        self.truth, self.sig, self.n_iter, self.extra = truth, sig, int(n_iter), extra or {}

    def save(self, path):
        I._save(pathlib.Path(path), ratio=self.ratio, boot=self.boot, resp=self.resp, sig=self.sig,
                n_iter=self.n_iter, **{f"shift__{k}": v for k, v in self.shifts.items()},
                **{f"truth__{k}": v for k, v in self.truth.items()},
                **{f"extra__{k}": v for k, v in self.extra.items()})

    @classmethod
    def load(cls, path):
        d = np.load(path)

        def grp(p):
            return {k[len(p):]: d[k] for k in d.files if k.startswith(p)}
        return cls(d["ratio"], d["boot"], d["resp"], grp("shift__"), grp("truth__"), d["sig"],
                   d["n_iter"], grp("extra__"))

    # -- a linear functional W (4, NR), optionally divided per pT bin by ``scale``
    def value(self, W):
        return apply(W, self.ratio)

    def replicas(self, W):
        return apply(W, self.boot)

    def rows(self, W):
        """{source: (4,)} signed shifts of the functional; largest alternative per pT bin."""
        out = {}
        for k, alt in self.shifts.items():
            q = apply(W, alt)                                    # (n_alt, 4)
            out[k] = q[np.argmax(np.abs(q), axis=0), np.arange(4)]
        out[RESPONSE_STAT] = np.nanstd(apply(W, self.resp), 0, ddof=1)
        return out


def difference(a, b):
    """a - b of two unfoldings of the same data (same bootstrap weights, shifts and response draws)."""
    return Unfolded(a.ratio - b.ratio, a.boot - b.boot, a.resp - b.resp,
                    {k: a.shifts[k] - b.shifts[k] for k in a.shifts},
                    {k: a.truth[k] - b.truth[k] for k in a.truth}, a.sig, a.n_iter, {})


def half_rise_rl(t2):
    """Half-rise R_L of the E2C in the four reported gen jet bins (flat gen histogram ``t2``)."""
    v = X.gen_view(t2)
    return np.array([half_rise(v[k], 1.0) for k in range(4)])


def quad(rows):
    return np.sqrt(sum(np.square(v) for v in rows.values()))


def bin_covariance(stat, rows, signed):
    """4x4 covariance over the pT bins: statistics and ``UNCORRELATED`` rows diagonal, the others fully
    correlated, with their sign or with the same sign everywhere (alphas_template.data_covariance)."""
    C = np.diag(np.asarray(stat) ** 2)
    for k, v in rows.items():
        v = np.asarray(v)
        C = C + (np.diag(v**2) if k in UNCORRELATED else
                 np.outer(v, v) if signed else np.outer(np.abs(v), np.abs(v)))
    return C


def unfold(contact=True, cats=None, rank=None, n_iter=None, n_boot=None, D=None, S=None, tag=None,
           sig=None):
    """Unfold the data (all jets, or |eta| intervals ``cats``) with all systematic variations.

    Follows unfold_e3c_syst.main step by step, including the order of the random draws, so that the
    inclusive result with contact terms reproduces docs/e3c_feasibility.md §6c.
    """
    cats = list(range(I.N_ETA)) if cats is None else list(cats)
    tag = tag or ("contact" if contact else "nocontact") + "_eta" + "".join(map(str, cats))
    path = CACHE / f"unfolded_{tag}.npz"
    if path.exists():
        return Unfolded.load(path)
    n_boot = n_boot or X.N_BOOT_DATA
    S = load_responses(contact, cats) if S is None else S
    D = load_data(contact) if D is None else D
    if len(cats) < I.N_ETA:
        D = select(D, np.isin(I.eta_bin(D["eta"]), cats))
    rng = np.random.default_rng(X.SEED)
    d2, d3 = U.data_hist(D, "2"), U.data_hist(D, "3")
    db2, db3 = X.event_boot(D, n_boot, rng)
    nom = X.Pair(S, "geant")
    if n_iter is None:
        t2, t3 = nom.unfold(d2, d3, X.N_ITER_MAX, return_all=True)
        b = [nom.unfold(p, q, X.N_ITER_MAX, return_all=True) for p, q in zip(db2, db3)]
        n_iter = max(U.choose_iterations(t2, np.array([x[0] for x in b]), X.N_ITER_MAX)[0],
                     U.choose_iterations(t3, np.array([x[1] for x in b]), X.N_ITER_MAX)[0])
    n = n_iter

    def both(a, b):
        """Ratio (4, NR) with the E2C half-rise R_L of the pT bin appended as column NR."""
        return np.column_stack([X.ratio_of(b, a), half_rise_rl(a)])

    def unf(v="geant", d=(d2, d3), prior=(None, None), nn=n, groups=None):
        return both(*X.Pair(S, v, groups).unfold(d[0], d[1], nn, prior2=prior[0], prior3=prior[1]))

    ratio = unf()
    boot = np.array([both(*nom.unfold(p, q, n)) for p, q in zip(db2, db3)])
    T = (S["e2_geant_T"].sum(0), S["e3_geant_T"].sum(0))
    sh = {"tracking efficiency (3%)": [unf("trk", prior=T) - ratio],
          "dense-core tracking (3%, dR < 0.01)": [unf("dense", prior=T) - ratio],
          "jet pT resolution (+10%)": [unf("jer", prior=T) - ratio],
          "jet energy scale (±3%)": [
              unf(d=(U.data_hist(D, "2", pt_scale=f), U.data_hist(D, "3", pt_scale=f))) - ratio
              for f in (1.03, 0.97)],
          "prior (Pythia 6 -> 8 R_L shape)": [
              unf(prior=(Y.reweighted_prior(S, "e2"), Y.reweighted_prior(S, "e3"))) - ratio]}
    p6 = (S["e2_p6m_T"].sum(0), S["e3_p6m_T"].sum(0))
    r6 = unf("p6m", prior=p6)
    sh["response model (Pythia 8 / CR off)"] = [unf(v, prior=p6) - r6 for v in ("p8m", "p8cr")]
    sh["iterations (n -> n+1)"] = [unf(nn=n + 1) - ratio]
    Tb = {o: S[f"{o}_T_by_reco"].reshape(U.N_RECO_JET, U.N_GEN_JET, NR) for o in ("e2", "e3")}
    share = Tb["e2"][0, 2].sum() / Tb["e2"][:, 2].sum()
    lost = np.zeros_like(ratio)
    with np.errstate(divide="ignore", invalid="ignore"):
        ra, rb = Tb["e3"][0, 2] / Tb["e2"][0, 2], Tb["e3"][1, 2] / Tb["e2"][1, 2]
        lost[0, :NR] = np.nan_to_num(share * (ra / rb - 1)) * ratio[0, :NR]
        # half-rise: the first bin's E2C shape distorted by the same proxy as in unfold_e3c_syst.py
        ea, eb = (Tb["e2"][i, 2] / Tb["e2"][i, 2].sum() for i in (0, 1))
        t0 = S["e2_geant_T"].sum(0).reshape(U.N_GEN_JET, NR)
        t1 = t0.copy()
        t1[1] = t0[1] * (1 + np.nan_to_num(share * (ea / eb - 1)))
        lost[0, NR] = (half_rise_rl(t1)[0] / half_rise_rl(t0)[0] - 1) * ratio[0, NR]
    sh["jets lost below 375 GeV (bin 1)"] = [lost]
    resp = np.array([unf(groups=rng.choice(U.N_GROUPS, size=U.N_GROUPS)) for _ in range(X.N_BOOT_RESP)])
    truth = {v: both(S[f"e2_{v}_T"].sum(0), S[f"e3_{v}_T"].sum(0))
             for v in ("geant", "p8m", "p8cr")}
    extra = {"reco": X.ratio_of(d3, d2, X.reco_view), "bbb": X.ratio_of(d3, d2, X.reco_view)
             * truth["geant"][:, :NR] / X.ratio_of(S["e3_geant_R"].sum(0), S["e2_geant_R"].sum(0), X.reco_view),
             "resp_p8m": np.array([unf("p8m", prior=p6, groups=rng.choice(U.N_GROUPS, size=U.N_GROUPS))
                                   for _ in range(30)]),
             "resp_p8cr": np.array([unf("p8cr", prior=p6, groups=rng.choice(U.N_GROUPS, size=U.N_GROUPS))
                                    for _ in range(30)])}
    hr = {"hr": ratio[:, NR], "hr_boot": boot[..., NR], "hr_resp": resp[..., NR],
          **{f"hr_shift__{k}": np.array(v)[..., NR] for k, v in sh.items()}}
    extra = {k: v[..., :NR] for k, v in extra.items()}
    out = Unfolded(ratio[:, :NR], boot[..., :NR], resp[..., :NR],
                   {k: np.array(v)[..., :NR] for k, v in sh.items()},
                   {k: v[:, :NR] for k, v in truth.items()},
                   np.nanstd(boot[..., :NR], 0, ddof=1) if sig is None else sig, n, {**extra, **hr})
    out.save(path)
    return out


# ------------------------------------------------------------------------------ templates
def gen_sum(paths, level, scales=None):
    """Bootstrap sums of one generator level (e3c_inputs.gen_file) over files: dict S2, S3, ..."""
    tot: dict = {}
    for p, s in zip(paths, scales or [1.0] * len(paths)):
        d = np.load(p)
        for k in ("S2", "S3", "S2j", "S3j", "W", "WPT"):
            a = d[f"{level}__{k}"] * s
            tot[k] = tot[k] + a if k in tot else a
    return tot


def sim_gen_sum(level):
    """Pythia 6 (MOD SIM, GEN level) with the slice weights."""
    from analyze_mod_sim import _sim_files
    from response_model import slice_scales
    files = _sim_files(list(SIM_FILES))
    ps = [CACHE / f"gen_{pathlib.Path(f).stem}.npz" for _, f in files]
    return gen_sum(ps, level, slice_scales(files, [float(np.load(p)["orig_total_weight"]) for p in ps]))


def template_groups(pattern=("nominal_s22*", "as*_s6*"), all_particles=False, hadron=True):
    """{alpha_s: [gen caches]} of the coupling templates."""
    out: dict = {}
    for pat in pattern:
        for p in sorted(CACHE.glob(f"gen_{pat}.npz")):
            d = np.load(p)
            a, had = parse_settings(d["settings"])
            if bool(d["all_particles"]) == all_particles and had == hadron:
                out.setdefault(a, []).append(p)
    return dict(sorted(out.items()))


def template_ratios(groups, level="all", norm=""):
    """alphas (n,), ratios (n, 1 + n_boot, 4, NR); replica 0 is nominal."""
    return (np.array(list(groups)),
            np.array([E.ratio(gen_sum(p, level), norm) for p in groups.values()]))


class Coupling:
    """Template line q(a) = q0 + b (a - a0) of a functional per pT bin, and its inversion."""

    def __init__(self, W, alphas, ratios):
        self.alphas = np.asarray(alphas)
        self.q = apply(W, ratios)                                # (n_alpha, 1 + n_boot, 4)
        self.err = np.nanstd(self.q[:, 1:], 1, ddof=1)           # (n_alpha, 4)
        self.fits = [linear_fit(self.alphas, self.q[:, 0, k], self.err[:, k]) for k in range(4)]
        self.quads = [linear_fit(self.alphas, self.q[:, 0, k], self.err[:, k], quadratic=True)
                      if len(self.alphas) > 3 else None for k in range(4)]
        self.b = np.array([f[0][1] for f in self.fits])
        self.b_err = np.array([np.sqrt(f[1][1, 1]) for f in self.fits])

    def a_eff(self, q):
        """(a_eff, analytic template error), each (4,)."""
        r = [invert(q[k], self.fits[k][0], self.fits[k][1]) for k in range(4)]
        return np.array([x[0] for x in r]), np.array([x[1] for x in r])

    def a_quad(self, q):
        """As a_eff with the quadratic template fit; nan where the parabola never reaches q."""
        out = np.full(4, np.nan)
        for k in range(4):
            c0, c1, c2 = self.quads[k][0]
            if c1**2 - 4 * c2 * (c0 - q[k]) >= 0:
                out[k] = invert_quadratic(q[k], self.quads[k][0])
        return out

    def a_replicas(self, q):
        """a_eff for every template bootstrap replica (n_boot, 4): correlated between functionals."""
        out = np.zeros((self.q.shape[1] - 1, 4))
        for b in range(len(out)):
            for k in range(4):
                c = linear_fit(self.alphas, self.q[:, b + 1, k], self.err[:, k])[0]
                out[b, k] = ALPHA0 + (q[k] - c[0]) / c[1]
        return out


def coupling_result(U_, W, C):
    """Effective coupling per pT bin of functional W: central value and every error component."""
    q = U_.value(W)
    a, et = C.a_eff(q)
    rows = {k: v / (np.abs(C.b) if k in UNCORRELATED else C.b) for k, v in U_.rows(W).items()}
    stat = np.nanstd(U_.replicas(W), 0, ddof=1) / np.abs(C.b)
    model = np.abs(C.a_quad(q) - a)
    syst = quad(rows)
    return {"a": a, "stat": stat, "rows": rows, "syst": syst, "template": et, "template_model": model,
            "total": np.sqrt(stat**2 + syst**2 + et**2 + model**2)}


def coupling_difference(U_, Wa, Ca, Wb, Cb):
    """a_eff[Wa] - a_eff[Wb] from the same data and templates, all correlations kept.

    Every data variation (replica, systematic shift, response sample) and every template replica is
    applied to both functionals before the difference is taken.
    """
    qa, qb = U_.value(Wa), U_.value(Wb)
    W = Wa / Ca.b[:, None] - Wb / Cb.b[:, None]
    stat = np.nanstd(U_.replicas(W), 0, ddof=1)
    rows = U_.rows(W)
    tmpl = np.nanstd(Ca.a_replicas(qa) - Cb.a_replicas(qb), 0, ddof=1)
    d = Ca.a_eff(qa)[0] - Cb.a_eff(qb)[0]
    model = np.abs((Ca.a_quad(qa) - Cb.a_quad(qb)) - d)
    syst = quad(rows)
    return {"a": d, "stat": stat, "rows": rows, "syst": syst, "template": tmpl, "template_model": model,
            "total": np.sqrt(stat**2 + syst**2 + tmpl**2 + model**2)}


def combine(res, weights=None, sub=range(4)):
    """Fixed-weight mean over pT bins with the larger of the signed / same-sign covariances (§9)."""
    sub = list(sub)
    w = 1 / res["total"][sub] ** 2 if weights is None else np.asarray(weights, float)[sub]
    w = w / w.sum()
    ix = np.ix_(sub, sub)
    e = [float(np.sqrt(w @ bin_covariance(res["stat"], res["rows"], s)[ix] @ w)) for s in (True, False)]
    stat = float(np.sqrt(np.sum((w * res["stat"][sub]) ** 2)))
    t = float(np.sqrt(np.sum((w * res["template"][sub]) ** 2)))
    m = float(w @ res["template_model"][sub])
    data = max(e)
    return {"a": float(w @ res["a"][sub]), "weights": w, "stat": stat, "data": data, "signed": e[0],
            "same_sign": e[1], "template": t, "template_model": m,
            "total": float(np.sqrt(data**2 + t**2 + m**2))}
