"""Stage 2 of docs/alphas_extraction.md: NLL prediction of the E3C/E2C shape for CMS 2011A jets, and its uncertainty.

All partons, normalised to the jet pT, no non-perturbative effects, no matching at R_L ~ R. No data are read here.
  table      decomposition of the pp hard moments printed in arXiv:2307.07510 into in-jet splitting and mixture change
  predict    slopes, uncertainty terms, coupling sensitivity, expected alpha_s uncertainty

Usage: python src/alphas_theory.py        (needs results/tables/dijet_flavour.json from src/dijet_flavour.py)
Output: results/tables/alphas_theory.json
"""

from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

from jeteec import nll as T  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
TAB = REPO / "results" / "tables"
R_JET = 0.5
PT_LABELS = ("375-450", "450-550", "550-700", "700-1000")
MEAN_PT = np.array([405.0, 489.0, 603.0, 783.0])          # e3c_feasibility.md §7
EDGES = np.logspace(-3, 0, 51)
CENTRES = np.sqrt(EDGES[1:] * EDGES[:-1])
BINS = {"N": np.arange(28, 43), "U288": np.arange(28, 41)}
PDF_NOMINAL, PDF_ALT = "NNPDF31_nnlo_as_0118", "CT14lo"
DF = 0.078                                                 # NLO change of the quark fraction, from ``table``
K_INJET = 1.23                                             # size of the in-jet part in the table relative to [K]
DATA_REL = np.array([0.027, 0.020, 0.032, 0.044])          # slope errors of e3c_feasibility.md §6c

# arXiv:2307.07510, table in "pp -> jj Hard function": h0^q, then a h1^q, a h1^g, a hdot1^q, a hdot1^g
PAPER = {325.0: (0.3571, {2: (0.1003, 0.3304, 0.0546, 0.2149), 3: (0.1463, 0.4996, 0.0393, 0.1379)}),
         525.0: (0.4417, {2: (0.1337, 0.2473, 0.0568, 0.1816), 3: (0.1820, 0.3894, 0.0417, 0.1150)})}


def table():
    """Fit K and df of  a h1 = K a h1(in jet) + (df, -df),  a hdot1 = K a hdot1(in jet)  to the eight printed numbers."""
    out = {}
    for pt, (fq, t) in PAPER.items():
        f, lr = np.array([fq, 1 - fq]), np.log(0.4**2)
        a = float(T.alpha_s(pt)) / (4 * np.pi)
        A, b = [], []
        for N in (2, 3):
            h = a * T.hard(N, f, lr)
            hd = a * (f @ T.injet_moments(N)[1] - lr * T.anomalous(N)[1] @ f)
            A += [[h[0], 1], [h[1], -1], [hd[0], 0], [hd[1], 0]]
            b += t[N]
        A, b = np.array(A), np.array(b)
        p = np.linalg.lstsq(A, b, rcond=None)[0]
        out[pt] = {"a": a, "K": p[0], "df": p[1], "printed": b, "fit": A @ p, "max_residual": np.abs(A @ p - b).max(),
                   "K_only_residual": np.abs(A[:, 0] * (A[:, 0] @ b / (A[:, 0] @ A[:, 0])) - b).max()}
    return out


class Shape:
    """NLL (or LL) shape of the ratio in one pT bin, with switches for every uncertainty term."""

    def __init__(self, k, fq, accuracy="NLL", nf=5, order=60):
        self.th = T.Theory(MEAN_PT[k], R_JET, fq, nf, accuracy, order)

    def shape(self, asmz, bins, kmu=(1.0, 1.0), df=DF, K=1.0):
        rl = CENTRES[bins]
        d = []
        for N, km in zip((3, 2), kmu):
            mu = km * self.th.pt * R_JET / 2
            a = float(T.alpha_s(mu, asmz, self.th.nf)) / (4 * np.pi)
            # DF is a * df at the scale of its source; a change of the mixture proportional to a
            a0 = float(T.alpha_s(self.th.pt, asmz, self.th.nf)) / (4 * np.pi)
            inj = self.th.f0 @ T.injet_moments_cached(N, self.th.nf) * (K - 1)
            d.append(self.th.dist(N, rl, asmz, km, np.array([df, -df]) / a0 + inj))
        r = d[0] / d[1]
        return r / r.mean()

    def slope(self, asmz, bins, W=None, **kw):
        y = self.shape(asmz, bins, **kw)
        x = np.log(CENTRES[bins])
        return float(np.polyfit(x, y, 1)[0]) if W is None else float(W @ y)


def quark_fractions():
    d = json.loads((TAB / "dijet_flavour.json").read_text())
    return {p: np.array([d[p][lab][0] for lab in PT_LABELS]) for p in d}


def predict(name, asmz=0.118, weights=None):
    """Slope and relative shifts of every term. ``weights`` (4, n): slope weights (default unweighted fit)."""
    b, q = BINS[name], quark_fractions()
    f0, f1 = q[PDF_NOMINAL], q[PDF_ALT]
    W = [None] * 4 if weights is None else weights
    out = {k: [] for k in ("slope", "scale_up", "scale_down", "hard K", "hard df", "q/g fraction", "LL", "sensitivity")}
    for k in range(4):
        th = Shape(k, f0[k])
        s = th.slope(asmz, b, W[k])
        sc = [th.slope(asmz, b, W[k], kmu=p) / s - 1 for p in T.SEVEN_POINT]
        out["slope"].append(s)
        out["scale_up"].append(max(sc)), out["scale_down"].append(min(sc))
        out["hard K"].append(th.slope(asmz, b, W[k], K=K_INJET) / s - 1)
        out["hard df"].append(th.slope(asmz, b, W[k], df=0.0) / s - 1)
        out["q/g fraction"].append(Shape(k, f1[k]).slope(asmz, b, W[k]) / s - 1)
        out["LL"].append(Shape(k, f0[k], "LL").slope(asmz, b, W[k]) / s - 1)
        e = 0.02
        out["sensitivity"].append(np.log(th.slope(asmz * (1 + e), b, W[k]) / th.slope(asmz * (1 - e), b, W[k]))
                                  / np.log((1 + e) / (1 - e)))
    out = {k: np.array(v) for k, v in out.items()}
    scale = np.maximum(np.abs(out["scale_up"]), np.abs(out["scale_down"]))
    # missing higher logarithms beyond scale variation: the next term of a geometric series LL -> NLL -> NNLL
    out["next order"] = out["LL"] ** 2
    out["theory"] = np.sqrt(scale**2 + out["hard K"] ** 2 + out["hard df"] ** 2 + out["q/g fraction"] ** 2 + out["next order"] ** 2)
    return out


def main():
    res = {"table": {str(int(k)): v for k, v in table().items()}}
    for pt, v in res["table"].items():
        print(f"table {pt}: K = {v['K']:.3f}, df = {v['df']:.4f}, largest residual {v['max_residual']:.4f} "
              f"(without df: {v['K_only_residual']:.3f}); numbers {np.round(v['fit'], 4)} vs {v['printed']}")
    f = lambda v, n=2, s=1: " ".join(f"{x * s:+.{n}f}" for x in v)  # noqa: E731
    wt = np.array([0.26, 0.46, 0.19, 0.09])
    for name in BINS:
        p = predict(name)
        print(f"\n{name}: NLL shape slope at alpha_s = 0.118:", f(p["slope"], 4), "| sensitivity", f(p["sensitivity"]))
        for k in ("scale_up", "scale_down", "hard K", "hard df", "q/g fraction", "LL", "next order", "theory"):
            print(f"   {k:14s} {f(p[k], 1, 100)} %")
        th = p["theory"] / p["sensitivity"]
        ex = DATA_REL / p["sensitivity"]
        p["expected_theory"], p["expected_data"] = th, ex
        p["expected_theory_combined"], p["expected_data_combined"] = wt @ th, wt @ ex
        p["expected_LL_NLL_full"] = wt @ (np.abs(p["LL"]) / p["sensitivity"])
        print(f"   expected d alpha_s / alpha_s: theory {f(th, 1, 100)} %, data {f(ex, 1, 100)} %; combined (coherent): theory "
              f"{100 * (wt @ th):.1f} %, data {100 * (wt @ ex):.1f} %; full LL -> NLL shift {100 * p['expected_LL_NLL_full']:.0f} %")
        res[name] = p
    (TAB / "alphas_theory.json").write_text(json.dumps(res, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o)))


if __name__ == "__main__":
    main()
