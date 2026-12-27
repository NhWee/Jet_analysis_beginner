"""Jet-to-jet spread of f = sum pT (charged, pT > 1 GeV) / jet pT in the 2011A data (docs/e3c_followups.md, part E).

Part D found that the size of the jet-pT -> sum-pT conversion is set by <f^3>/<f^2>, and that Herwig 7 has a
wider f distribution than Pythia. This script measures the distribution: a two-dimensional (jet pT bin x f)
iterative unfolding with the MOD SIM response (Pythia 6 + GEANT4). The compared quantities do not depend on a
common scale of f, so a global error of the jet energy scale or of the track pT sum cancels to first order:

    kappa = <f^3> / (<f^2> <f>)         (primary: level of C = 1 / (kappa <f>))
    r     = rms(f) / <f>

Stages:
  inputs   per file, one row per jet: jet pT, f, f with 3% of the tracks lost, and the same at GEN level;
  mc       closure of the unfolding with SIM as pseudo-data and expected uncertainties; the data are not read;
  expected expected separation of the generators by the forward fit; only jet counts are taken from the data;
  data     forward fit of the reco spectra (criteria of §E2) and the unfolded moments;
  posthoc  the fit in parts of the f range, added after the result (§E4).

Usage:  python src/e3c_fspread.py --stage inputs mc expected --workers 4
        python src/e3c_fspread.py --stage data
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
import e3c_norm_conversion as N  # noqa: E402
import unfold_e3c as X  # noqa: E402
import unfold_mod as U  # noqa: E402
from jeteec import unfold  # noqa: E402

CACHE = E.REPO / "data" / "interim" / "e3c_fspread"
F_EDGES = np.linspace(0, 1.2, 31)                    # bins of f; values outside go to the first / last bin
NF = len(F_EDGES) - 1
NG, NRJ = len(U.GEN_JET_EDGES) - 1, len(U.RECO_JET_EDGES) - 1
REPORT = slice(2, 5)                                 # GEN jet bins 450-550, 550-700, 700-1000 GeV
W3 = np.array([0.46, 0.19, 0.09]) / 0.74             # §D6
TRACK_DROP, DENSE_DR, JER, JES, NEUTRAL = 0.03, 0.01, 0.10, 0.03, 0.03
N_ITER_MAX, N_BOOT = 12, 200
QUANTITIES = ("kappa", "r", "mean", "level")


# ------------------------------------------------------------------------------ definitions
def quantities(m):
    """{kappa, r, mean, level} from moments (..., 3) = <f>, <f^2>, <f^3>; level = <f^2>/<f^3> (§D9)."""
    a, b, c = (m[..., k] for k in range(3))
    return {"kappa": c / (b * a), "r": np.sqrt(b - a**2) / a, "mean": a, "level": b / c}


def f_bin(f):
    return np.clip(np.searchsorted(F_EDGES, f, side="right") - 1, 0, NF - 1)


def cell(pt, f, edges):
    return U.jet_bin(pt, edges) * NF + f_bin(f)


class Response:
    """Migration matrix of jets (columns: truth cells) and the mean f^k per truth cell."""

    def __init__(self, gpt, gf, rpt, rf, w):
        t, r = cell(gpt, gf, U.GEN_JET_EDGES), cell(rpt, rf, U.RECO_JET_EDGES)
        ok = U.jet_bin(rpt, U.RECO_JET_EDGES) >= 0
        self.T = np.bincount(t, weights=w, minlength=NG * NF)
        M = np.bincount(r[ok] * NG * NF + t[ok], weights=w[ok], minlength=NRJ * NF * NG * NF)
        self.M = M.reshape(NRJ * NF, NG * NF)
        with np.errstate(divide="ignore", invalid="ignore"):
            self.A = np.where(self.T > 0, self.M / self.T, 0.0)
            self.fk = np.array([np.bincount(t, weights=w * gf**k, minlength=NG * NF) / self.T for k in (1, 2, 3)])
        c = np.tile((F_EDGES[1:] + F_EDGES[:-1]) / 2, NG)
        self.fk = np.where(self.T > 0, self.fk, [c, c**2, c**3])

    def moments(self, t):
        """(..., 3 pT bins, 3) moments of the unfolded truth ``t`` (..., NG * NF)."""
        n = t.reshape(*t.shape[:-1], NG, NF).sum(-1)[..., REPORT]
        return np.stack([(t * k).reshape(*t.shape[:-1], NG, NF).sum(-1)[..., REPORT] / n for k in self.fk], -1)

    def unfold(self, d, n_iter, prior=None, return_all=False):
        r = unfold.dagostini(d, self.A, self.T if prior is None else prior, n_iter, return_all=return_all)
        return np.array(r[1]) if return_all else r


def reco_hist(pt, f, w):
    ok = U.jet_bin(pt, U.RECO_JET_EDGES) >= 0
    return np.bincount(cell(pt, f, U.RECO_JET_EDGES)[ok], weights=w[ok], minlength=NRJ * NF)


# ------------------------------------------------------------------------------ inputs
def per_jet_sum(n, pt, keep):
    return np.bincount(np.repeat(np.arange(len(n)), n)[keep], weights=pt[keep].astype(float), minlength=len(n))


def input_file(path):
    from jeteec import detmodel as dm
    path = pathlib.Path(path)
    out = CACHE / f"f_{path.name}"
    if out.exists():
        return path.name
    d = np.load(path)
    if "r_n" not in d.files:                         # generator run of pythia_jets.py / herwig_jets.py
        s = per_jet_sum(d["n_ch"], d["pt"], d["pt"] > U.PT_MIN)
        nc = per_jet_sum(d["n_ch"], np.ones(len(d["pt"])), d["pt"] > U.PT_MIN)
        res = {"g_pt": d["jet_pt"], "g_s": s, "g_nc": nc, "w": d["jet_w"], "event": E.event_index(d["jet_event"])}
    else:
        n, pt = d["r_n"], d["r_pt"]
        ok = pt > U.PT_MIN
        res = {"r_pt": d["corr_pt"], "r_s": per_jet_sum(n, pt, ok), "r_all": per_jet_sum(n, pt, pt > 0),
               "w": d["weight"], "event": E.event_index(d["event_key"])}
        if "g_n" in d.files:
            rng = np.random.default_rng(E._seed(path.name, "f-trk"))
            res["r_trk"] = per_jet_sum(n, pt, ok & (rng.random(len(pt)) >= TRACK_DROP))
            nn = dm.nearest_neighbour_dr(E._parts(n, pt, d["r_eta"], d["r_phi"], d["r_charge"]))
            res["r_dense"] = per_jet_sum(n, pt, ok & ~((nn < DENSE_DR) & (rng.random(len(pt)) < TRACK_DROP)))
            res["r_jet"] = per_jet_sum(n, pt, ok) * np.where(rng.random(len(n)) < TRACK_DROP, 0.5, 1.0)
            g = d["g_pt"] > U.PT_MIN
            res.update(g_pt=d["gen_pt"], g_s=per_jet_sum(d["g_n"], d["g_pt"], g),
                       g_nc=per_jet_sum(d["g_n"], np.ones(len(g)), g), group=d["group"],
                       orig_total_weight=float(d["orig_total_weight"]))
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez(out, **res)
    return path.name


def _cat(paths, scales=None):
    cols: dict = {}
    off = 0
    for p, s in zip(paths, scales or [1.0] * len(paths)):
        d = np.load(p)
        for k in d.files:
            if k != "orig_total_weight":
                cols.setdefault(k, []).append(d[k] * s if k == "w" else d[k] + off if k == "event" else d[k])
        off += int(d["event"].max()) + 1
    return {k: np.concatenate(v) for k, v in cols.items()}


def load_sim():
    from analyze_mod_sim import _sim_files
    from response_model import _sim_path, slice_scales
    files = _sim_files(list(F.SIM_FILES))
    ps = [CACHE / f"f_{pathlib.Path(_sim_path(f)).name}" for _, f in files]
    return _cat(ps, slice_scales(files, [float(np.load(p)["orig_total_weight"]) for p in ps]))


GEN_RUNS = {"Pythia 8": [f"nominal_{x}.npz" for x in ("s22*", *N.MORE_P8)], "Herwig 7": ["herwig_s41*.npz"],
            "Pythia 8 CR off": ["croff_s32*.npz"]}


def load_gen(name):
    return _cat([p for x in GEN_RUNS[name] for p in sorted(CACHE.glob("f_" + x))])


def gen_moments(d, n_boot=N_BOOT, seed=1):
    """(1 + n_boot, 3, 3) moments at GEN level with an event bootstrap."""
    b, f = U.jet_bin(d["g_pt"], U.GEN_JET_EDGES), d["g_s"] / d["g_pt"]
    rng = np.random.default_rng(seed)
    ne = int(d["event"].max()) + 1
    out = np.empty((n_boot + 1, 3, 3))
    sel = [np.nonzero(b == k)[0] for k in (2, 3, 4)]
    cols = [np.stack([d["w"][s] * f[s] ** k for k in range(4)]) for s in sel]
    for i in range(n_boot + 1):
        p = np.ones(ne) if i == 0 else rng.poisson(1.0, ne)
        for q, (s, c) in enumerate(zip(sel, cols)):
            m = c @ p[d["event"][s]]
            out[i, q] = m[1:] / m[0]
    return out


# ------------------------------------------------------------------------------ unfolding with variations
def f_reweight(sim, gen, with_n=False):
    """Jet weights that give SIM the f distribution (or f x number of charged particles) of ``gen`` per pT bin."""
    n_edges = np.array([0, 8, 12, 16, 20, 24, 28, 34, 42, 1000]) if with_n else np.array([0, 1000])

    def idx(d):
        fb = np.minimum(f_bin(d["g_s"] / d["g_pt"]) // (2 if with_n else 1), NF - 1)
        nb = np.clip(np.searchsorted(n_edges, d["g_nc"], side="right") - 1, 0, len(n_edges) - 2)
        return np.maximum(U.jet_bin(d["g_pt"], U.GEN_JET_EDGES), 0) * NF * 20 + fb * 20 + nb
    a, b = (np.bincount(idx(d), weights=d["w"], minlength=NG * NF * 20).reshape(NG, -1) for d in (sim, gen))
    cnt = np.bincount(idx(gen), minlength=NG * NF * 20).reshape(NG, -1)
    a, b = a / a.sum(1, keepdims=True), b / b.sum(1, keepdims=True)
    q = np.where((a > 0) & (cnt >= 10), b / np.where(a > 0, a, 1), 1.0)
    q[0] = 1.0                                       # below 375 GeV the generators are not complete
    return np.clip(q, 0.1, 10).ravel()[idx(sim)]


def sim_variants(s):
    """{source: (reco pT, reco sum pT)} for the response."""
    pt, S = s["r_pt"], s["r_s"]
    return {"nominal": (pt, S), "tracking efficiency (3%)": (pt, s["r_trk"]), "dense-core tracking (3%)": (pt, s["r_dense"]),
            "3% of jets lose half of their tracks": (pt, s["r_jet"]),
            "jet pT resolution (+10%)": (s["g_pt"] + (1 + JER) * (pt - s["g_pt"]), S),
            "neutral response (+3%)": (s["r_all"] + (1 + NEUTRAL) * (pt - s["r_all"]), S),
            "neutral response (-3%)": (s["r_all"] + (1 - NEUTRAL) * (pt - s["r_all"]), S)}


def measure(data, sim, gens, mask=None, n_boot=N_BOOT, verbose=True):
    """Unfold ``data`` (r_pt, r_s, w, event). Returns values, bootstrap and shifts per quantity (3 pT bins)."""
    if mask is not None:
        sim = {k: v[mask] for k, v in sim.items()}
    gf = sim["g_s"] / sim["g_pt"]
    V = sim_variants(sim)

    def resp(name, w=None):
        pt, S = V[name]
        return Response(sim["g_pt"], gf, pt, S / pt, sim["w"] if w is None else w)
    R = resp("nominal")
    d = reco_hist(data["r_pt"], data["r_s"] / data["r_pt"], data["w"])
    rng = np.random.default_rng(20261227)
    c = cell(data["r_pt"], data["r_s"] / data["r_pt"], U.RECO_JET_EDGES)
    ne = int(data["event"].max()) + 1
    B = np.array([np.bincount(c, weights=data["w"] * rng.poisson(1.0, ne)[data["event"]], minlength=NRJ * NF)
                  for _ in range(n_boot)])
    t = R.unfold(d, N_ITER_MAX, return_all=True)
    b = np.array([R.unfold(x, N_ITER_MAX, return_all=True) for x in B])          # (boot, iterations, cells)
    qa = [quantities(R.moments(x))["kappa"] for x in t]
    # first n >= 2 where kappa moves by less than half a statistical error in every bin
    n = N_ITER_MAX
    for i in range(2, N_ITER_MAX + 1):
        s = quantities(R.moments(b[:, i - 1]))["kappa"].std(0, ddof=1)
        if np.all(np.abs(qa[i - 1] - qa[i - 2]) < 0.5 * s):
            n = i
            break
    n = min(n, N_ITER_MAX - 1)
    nom, boot = quantities(R.moments(t[n - 1])), quantities(R.moments(b[:, n - 1]))
    un = {k: quantities(resp(k).moments(resp(k).unfold(d, n))) for k in V if k != "nominal"}
    un["iterations (n -> n+1)"] = quantities(R.moments(t[n]))
    un["iterations (n -> 2n)"] = quantities(R.moments(t[min(2 * n, N_ITER_MAX) - 1]))
    for s in (1 + JES, 1 - JES):
        x = reco_hist(data["r_pt"] * s, data["r_s"] / data["r_pt"] / s, data["w"])
        un[f"jet energy scale ({100 * (s - 1):+.0f}%)"] = quantities(R.moments(R.unfold(x, n)))
    for g, v in gens.items():
        for wn in (False, True):
            Q = resp("nominal", sim["w"] * f_reweight(sim, v, wn))
            un[f"prior: {g}, {'f and n' if wn else 'f'}"] = quantities(Q.moments(Q.unfold(d, n)))
    grp = sim["group"]
    rs = []
    for i in range(40):                              # response statistics: resampled sub-samples
        w = sim["w"] * np.bincount(rng.integers(0, U.N_GROUPS, U.N_GROUPS), minlength=U.N_GROUPS)[grp]
        Q = resp("nominal", w)
        rs.append(quantities(Q.moments(Q.unfold(d, n))))
    out = {"n_iter": n, "value": nom, "boot": boot,
           "shift": {k: {q: v[q] - nom[q] for q in QUANTITIES} for k, v in un.items()},
           "resp": {q: np.std([x[q] for x in rs], 0, ddof=1) for q in QUANTITIES}, "R": R, "d": d, "t": t[n - 1]}
    return out


PAIRS = (("neutral response (+3%)", "neutral response (-3%)"), ("jet energy scale (+3%)", "jet energy scale (-3%)"),
         ("iterations (n -> n+1)", "iterations (n -> 2n)"))


def systematic(o, q):
    """{source: signed shift (3,)}; two-sided and prior variations keep the largest shift per bin."""
    s = {k: v[q] for k, v in o["shift"].items()}
    out = {}
    pri = [k for k in s if k.startswith("prior")]
    for ks in (*PAIRS, tuple(pri)):
        a = np.array([s.pop(k) for k in ks])
        out[" / ".join(ks) if len(ks) == 2 else "prior (largest)"] = a[np.abs(a).argmax(0), np.arange(3)]
    return {**s, **out}


def combined(o, q):
    """Weighted mean over the bins, its statistical and systematic error (each source coherent over the bins)."""
    v = float(o["value"][q] @ W3)
    st = float((o["boot"][q] @ W3).std(ddof=1))
    sy = {k: float(np.abs(x) @ W3) for k, x in systematic(o, q).items()}
    sy["response statistics"] = float(o["resp"][q] @ W3)
    return v, st, float(np.sqrt(sum(x**2 for x in sy.values()))), sy


def show(o, truth=None):
    print(" iterations", o["n_iter"])
    for q in QUANTITIES:
        v, st, sy, src = combined(o, q)
        print(f" {q:6s}", o["value"][q].round(4), "stat", o["boot"][q].std(0, ddof=1).round(4), f"| mean {v:.4f} ± {st:.4f} ± {sy:.4f}",
              "" if truth is None else f"| truth {np.round(truth[q], 4)} mean {truth[q] @ W3:.4f}, bias {100 * (v / (truth[q] @ W3) - 1):+.2f}%")
        print("        syst % of value:", {k: round(100 * x / v, 2) for k, x in src.items()})


# ------------------------------------------------------------------------------ forward fit of the reco spectra (§E2)
NUISANCES = ("tracking efficiency (3%)", "dense-core tracking (3%)", "3% of jets lose half of their tracks",
             "jet pT resolution (+10%)", "neutral response (3%)", "jet energy scale (3%)")
F_MIN = 2e-4                                         # bins with less than this fraction of the jets are not fitted
CORR_LENGTH = 0.15                                   # in f, of the correlated model error
CONFIGS = {                                          # model error per bin: uncorrelated, correlated; prior width; bins
    "nominal": {"unc": 0.02, "cor": 0.03}, "larger model error": {"unc": 0.05, "cor": 0.05},
    "nuisance priors x 2": {"unc": 0.02, "cor": 0.03, "prior": 2.0},
    "nuisances free per pT bin": {"unc": 0.02, "cor": 0.03, "split": True},
    "core only (f 0.2-1)": {"unc": 0.02, "cor": 0.03, "core": (0.2, 1.0)}}
DELTA_CHI2 = 9.0                                     # §E2


class ForwardFit:
    """Reco f spectra (450-1000 GeV, each pT bin normalised) of a generator behind the SIM detector.

    A generator is SIM reweighted in (f, number of charged particles) at GEN level, so that the response of
    every jet is the GEANT4 one. Each nuisance moves the spectra linearly, with a unit Gaussian prior.
    """

    def __init__(self, sim, gens):
        self.w = {"Pythia 6": sim["w"], **{g: sim["w"] * f_reweight(sim, d, True) for g, d in gens.items()}}
        V = sim_variants(sim)
        self.T, self.D = {}, {}
        for g, w in self.w.items():
            t = {k: self.spectrum(pt, S, w) for k, (pt, S) in V.items()}
            t.update({s: self.spectrum(sim["r_pt"] * (1 + s), sim["r_s"], w) for s in (JES, -JES)})
            n = t["nominal"]
            d = [t[k] - n for k in NUISANCES[:4]]
            d += [(t["neutral response (+3%)"] - t["neutral response (-3%)"]) / 2, (t[JES] - t[-JES]) / 2]
            self.T[g], self.D[g] = n, np.array(d)
        h, h2 = (self.counts(sim["r_pt"], sim["r_s"], sim["w"] ** k) for k in (1, 2))
        self.stat = h2 / h.sum(1, keepdims=True) ** 2          # variance of the SIM templates

    @staticmethod
    def counts(pt, S, w):
        return reco_hist(pt, S / pt, w)[NF:4 * NF].reshape(3, NF)

    def spectrum(self, pt, S, w):
        h = self.counts(pt, S, w)
        return h / h.sum(1, keepdims=True)

    def mixture(self, a, b, x):
        """Template (1 - x) a + x b."""
        return (1 - x) * self.T[a] + x * self.T[b], (1 - x) * self.D[a] + x * self.D[b]

    def chi2(self, y, var, model, unc, cor, prior=1.0, split=False, core=None):
        """(chi2 with profiled nuisances, pulls, number of bins). ``var``: data variance of ``y``, (3, NF)."""
        n, D = model
        c = (F_EDGES[1:] + F_EDGES[:-1]) / 2
        use = self.use & (c > core[0]) & (c < core[1]) if core else self.use
        bins, f = (a[use] for a in np.meshgrid(np.arange(3), c, indexing="ij"))
        m = n[use]
        C = np.diag((var + self.stat)[use] + (unc * m) ** 2)
        C += np.outer(m, m) * cor**2 * np.exp(-0.5 * ((f[:, None] - f) / CORR_LENGTH) ** 2)   # coherent over pT bins
        A = D[:, use]
        if split:
            A = np.concatenate([A * (bins == k) for k in range(3)])
        # Gaussian priors of the nuisances are added to the covariance: same chi2 as explicit profiling
        K = np.linalg.inv(C + prior**2 * A.T @ A)
        res = y[use] - m
        return float(res @ K @ res), prior**2 * A @ K @ res, int(use.sum())

    def fit(self, y, var, cfg):
        """chi2 per generator, and x of the mixtures Pythia -> Herwig (0 = Pythia, 1 = Herwig) with its error."""
        self.use = np.min(list(self.T.values()), 0) > F_MIN
        out = {"chi2": {}, "pulls": {}, "x": {}}
        for g in self.T:
            out["chi2"][g], p, out["n_bins"] = self.chi2(y, var, (self.T[g], self.D[g]), **cfg)
            out["pulls"][g] = dict(zip(NUISANCES, p[:len(NUISANCES)]))
        xs = np.linspace(-1.5, 3.0, 91)
        for a in ("Pythia 8", "Pythia 6"):
            c = np.array([self.chi2(y, var, self.mixture(a, "Herwig 7", x), **cfg)[0] for x in xs])
            i = int(np.clip(c.argmin(), 1, len(xs) - 2))
            q = np.polyfit(xs[i - 1:i + 2] - xs[i], c[i - 1:i + 2], 2)
            out["x"][a] = (float(xs[i] - q[1] / (2 * q[0])), float(1 / np.sqrt(q[0])), float(c.min()))
        return out


def preference(results):
    """§E2: generators whose chi2 is more than DELTA_CHI2 above the best one in every configuration."""
    bad = [{g for g, c in r["chi2"].items() if c - min(r["chi2"].values()) > DELTA_CHI2} for r in results]
    return sorted(set.intersection(*bad))


def data_stage():
    from scipy.stats import chi2
    sim = load_sim()
    gens = {g: load_gen(g) for g in ("Pythia 8", "Herwig 7")}
    data = _cat([CACHE / f"f_{p.stem}.npz" for p in U._data_files(18)])
    ff = ForwardFit(sim, gens)
    h, h2 = (ff.counts(data["r_pt"], data["r_s"], data["w"] ** k) for k in (1, 2))
    y, var = h / h.sum(1, keepdims=True), h2 / h.sum(1, keepdims=True) ** 2
    out: dict = {"spectra": {"data": y, "data err": np.sqrt(var), **ff.T}, "fit": {}}
    for g, t in {"data": y, **ff.T}.items():         # reco-level moments, no correction
        c = (F_EDGES[1:] + F_EDGES[:-1]) / 2
        m = np.stack([t @ c**k for k in (1, 2, 3)], -1)
        print(f"  reco {g:9s}", {k: v.round(4).tolist() for k, v in quantities(m).items() if k != "level"})
    for name, cfg in CONFIGS.items():
        q = out["fit"][name] = ff.fit(y, var, cfg)
        q["p"] = {g: float(chi2.sf(c, q["n_bins"])) for g, c in q["chi2"].items()}
        print(f"[{name}] bins {q['n_bins']} chi2", {k: round(v, 1) for k, v in q["chi2"].items()}, "p", {k: f"{v:.2g}" for k, v in q["p"].items()},
              "\n    x", {k: f"{v[0]:.2f}±{v[1]:.2f} (chi2 {v[2]:.1f})" for k, v in q["x"].items()})
        for g, z in q["pulls"].items():
            print("    pulls", g, {k: round(float(v), 2) for k, v in z.items()})
    plot(ff, y, var)
    out["described"] = [g for g, p in out["fit"]["nominal"]["p"].items() if p > 0.05]
    out["disfavoured"] = preference(list(out["fit"].values()))
    print("DESCRIBED (p > 0.05, nominal):", out["described"], "| DISFAVOURED:", out["disfavoured"])
    o = measure(data, sim, gens)
    print("\nunfolded (secondary)")
    show(o)
    out["unfolded"] = {q: {"bins": o["value"][q], "stat": o["boot"][q].std(0, ddof=1), "mean": combined(o, q)} for q in QUANTITIES}
    out["unfolded"]["n_iter"] = o["n_iter"]
    X._dump(out, "e3c_fspread.json")


COL = {"Pythia 6": "#008f82", "Pythia 8": "#c2571a", "Herwig 7": "#3a6fd8"}


def plot(ff, y, var):
    """Data / generator per pT bin, before and after the nuisance parameters of the nominal fit."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    c = (F_EDGES[1:] + F_EDGES[:-1]) / 2
    fig, ax = plt.subplots(3, 3, figsize=(16, 12), sharex=True, gridspec_kw={"hspace": 0.12, "wspace": 0.08})
    for k, lab in enumerate(("450-550", "550-700", "700-1000")):
        m = ff.use[k]
        ax[0, k].errorbar(c[m], y[k][m], np.sqrt(var[k][m]), xerr=0.02, fmt="o", ms=5, color="0.1", lw=1.2, label="data", zorder=5)
        for g, col in COL.items():
            ax[0, k].step(c[m], ff.T[g][k][m], where="mid", color=col, lw=2, label=g)
            _, p, _ = ff.chi2(y, var, (ff.T[g], ff.D[g]), 0.02, 0.03)
            fit = ff.T[g] + np.tensordot(p, ff.D[g], 1)
            for row, t in ((1, ff.T[g]), (2, fit)):
                ax[row, k].errorbar(c[m], (y / t)[k][m], (np.sqrt(var + ff.stat) / t)[k][m], color=col, marker="o", ms=4.5, lw=2, label=g)
        ax[0, k].set_title(f"jet pT {lab} GeV (reconstructed)")
        ax[2, k].set_xlabel("f = sum pT(charged, > 1 GeV) / jet pT, reconstructed")
        for row in (1, 2):
            ax[row, k].axhline(1, color="0.5", lw=0.8)
            ax[row, k].axhspan(0.98, 1.02, color="0.93", lw=0, zorder=0)
            ax[row, k].set_ylim(0.72, 1.32)
        for row in range(3):
            ax[row, k].grid(alpha=0.25, lw=0.6)
            if k:
                ax[row, k].tick_params(labelleft=False)
    top = max(a.get_ylim()[1] for a in ax[0])
    for a in ax[0]:
        a.set_ylim(0, top)
    ax[0, 0].set_ylabel("fraction of jets per bin")
    ax[1, 0].set_ylabel("data / generator, before the fit")
    ax[2, 0].set_ylabel("data / generator, after the nuisance fit")
    ax[0, 0].legend(frameon=False)
    ax[1, 0].legend(frameon=False, ncol=3)
    out = E.REPO / "results" / "figures" / "eec_e3c_fspread.png"
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print("->", out)


def posthoc_stage():
    """§E4, added after the result: which part of the f range decides, on data and with each generator as data."""
    sim = load_sim()
    ff = ForwardFit(sim, {g: load_gen(g) for g in ("Pythia 8", "Herwig 7")})
    data = _cat([CACHE / f"f_{p.stem}.npz" for p in U._data_files(18)])
    h, h2 = (ff.counts(data["r_pt"], data["r_s"], data["w"] ** k) for k in (1, 2))
    y, var = h / h.sum(1, keepdims=True), h2 / h.sum(1, keepdims=True) ** 2
    out: dict = {}
    for lo, hi in ((0.0, 0.88), (0.2, 0.88), (0.2, 0.8), (0.2, 1.0), (0.0, 1.0)):
        for lab, cfg in (("nominal", CONFIGS["nominal"]), ("larger model error", CONFIGS["larger model error"])):
            z = {g: ff.fit(t, var, {**cfg, "core": (lo, hi)}) for g, t in {"data": y, **ff.T}.items()}
            out[f"{lo}-{hi}, {lab}"] = z
            print(f"f {lo}-{hi} {lab}: bins {z['data']['n_bins']}")
            for g, q in z.items():
                print(f"    {g:9s} chi2", {k: round(v, 1) for k, v in q["chi2"].items()}, "x",
                      {k: f"{v[0]:.2f}±{v[1]:.2f}" for k, v in q["x"].items()})
    X._dump(out, "e3c_fspread_posthoc.json")


def forward_stage(n_data):
    """Expected separation: each generator as data with ``n_data`` jets per pT bin."""
    sim = load_sim()
    ff = ForwardFit(sim, {g: load_gen(g) for g in ("Pythia 8", "Herwig 7")})
    out: dict = {}
    for name, cfg in CONFIGS.items():
        print(f"[{name}] {cfg}")
        for g, y in ff.T.items():
            r = ff.fit(y, y / n_data[:, None], cfg)
            out[f"{name}: {g}"] = r
            print(f"  truth {g:9s} chi2", {k: round(v, 1) for k, v in r["chi2"].items()}, "x",
                  {k: f"{v[0]:.2f}±{v[1]:.2f}" for k, v in r["x"].items()}, "bins", r["n_bins"])
    return out


def mc_stage():
    sim = load_sim()
    G = {g: load_gen(g) for g in GEN_RUNS}
    out: dict = {"generators": {}}
    print("generators, 450-550 / 550-700 / 700-1000 and weighted mean")
    for g, d in {"Pythia 6": sim, **G}.items():
        q = quantities(gen_moments(d))
        out["generators"][g] = {k: (v[0], v[1:].std(0, ddof=1), float(v[0] @ W3), float((v[1:] @ W3).std(ddof=1))) for k, v in q.items()}
        for k, v in out["generators"][g].items():
            print(f"  {g:16s} {k:6s}", v[0].round(4), "±", v[1].round(4), f"mean {v[2]:.4f} ± {v[3]:.4f}")
    # closure: pseudo-data from the odd SIM sub-samples, response from the even ones
    odd = sim["group"] % 2 == 1
    pri = {g: G[g] for g in ("Pythia 8", "Herwig 7")}
    f = sim["g_s"] / sim["g_pt"]
    b = U.jet_bin(sim["g_pt"], U.GEN_JET_EDGES)
    for name, w in (("Pythia 6", np.ones(len(odd))), ("reweighted to Herwig 7 (f)", f_reweight(sim, G["Herwig 7"])),
                    ("reweighted to Herwig 7 (f and n)", f_reweight(sim, G["Herwig 7"], True)),
                    ("reweighted to Pythia 8 (f and n)", f_reweight(sim, G["Pythia 8"], True))):
        ps = {k: sim[k][odd] for k in ("r_pt", "r_s", "event")} | {"w": (sim["w"] * w)[odd]}
        ww = sim["w"] * w * odd
        m = np.array([[np.sum((ww * f**k)[b == j]) / ww[b == j].sum() for k in (1, 2, 3)] for j in (2, 3, 4)])
        o = measure(ps, sim, pri, mask=~odd, n_boot=50)
        print(f"\nclosure, pseudo-data: {name}")
        show(o, quantities(m))
        out[f"closure {name}"] = {q: (combined(o, q)[:3], quantities(m)[q] @ W3) for q in QUANTITIES}
    X._dump(out, "e3c_fspread_mc.json")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", nargs="+", choices=("inputs", "mc", "expected", "data", "posthoc"), default=["mc"])
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    if "inputs" in args.stage:
        from analyze_mod_sim import _sim_files
        from response_model import _sim_path
        from sim_particles import CACHE as SC
        ps = [_sim_path(f) for _, f in _sim_files(list(F.SIM_FILES))]
        ps += [SC / f"{p.stem}.npz" for p in U._data_files(18)]
        ps += [p for v in GEN_RUNS.values() for x in v for p in sorted(F.PYTHIA.glob(x))]
        with ProcessPoolExecutor(args.workers) as ex:
            print(len(list(ex.map(input_file, map(str, ps)))), "files")
    if "mc" in args.stage:
        mc_stage()
    if "expected" in args.stage:
        n = np.zeros(3)
        for p in U._data_files(18):                  # only the number of jets per pT bin is taken from the data
            b = U.jet_bin(np.load(CACHE / f"f_{p.stem}.npz")["r_pt"], U.RECO_JET_EDGES)
            n += [np.sum(b == k) for k in (1, 2, 3)]
        X._dump(forward_stage(n), "e3c_fspread_expected.json")
    if "data" in args.stage:
        data_stage()
    if "posthoc" in args.stage:
        posthoc_stage()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
