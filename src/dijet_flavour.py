"""Leading-order quark fraction of inclusive jets in pp -> jj, for the hard function of jeteec.nll.

All 2 -> 2 QCD processes with nf = 5 massless flavours; squared matrix elements of Combridge, Kripfganz and Ranft
as given in Ellis, Stirling, Webber, "QCD and Collider Physics", Table 7.1 (/ g^4, averaged and summed).
mu_R = mu_F = pT. Both outgoing partons count as jets. PDFs through LHAPDF, which lives in the Herwig environment:

  $HW/bin/python3 src/dijet_flavour.py          -> results/tables/dijet_flavour.json
Check: the LO quark fractions h0^q printed in arXiv:2307.07510 (13 TeV, |eta| < 1.5, NNPDF31_nnlo_as_0118).
"""

from __future__ import annotations

import json
import pathlib

import numpy as np

OUT = pathlib.Path(__file__).resolve().parents[1] / "results" / "tables" / "dijet_flavour.json"
Q = [i for i in range(-5, 6) if i]
NF = 5


def me(s, t, u):
    """Average |M|^2 / g^4 of the classes; t is the squared momentum transfer from the first incoming to the first outgoing."""
    s2, t2, u2 = s * s, t * t, u * u
    return {"qQ_qQ": 4 / 9 * (s2 + u2) / t2,
            "qq_qq": 4 / 9 * ((s2 + u2) / t2 + (s2 + t2) / u2) - 8 / 27 * s2 / (u * t),
            "qqb_QQb": 4 / 9 * (t2 + u2) / s2,
            "qqb_qqb": 4 / 9 * ((s2 + u2) / t2 + (t2 + u2) / s2) - 8 / 27 * u2 / (s * t),
            "qqb_gg": 32 / 27 * (t2 + u2) / (t * u) - 8 / 3 * (t2 + u2) / s2,
            "gg_qqb": 1 / 6 * (t2 + u2) / (t * u) - 3 / 8 * (t2 + u2) / s2,
            "qg_qg": -4 / 9 * (s2 + u2) / (s * u) + (u2 + s2) / t2,
            "gg_gg": 9 / 2 * (3 - t * u / s2 - s * u / t2 - s * t / u2)}


def fraction(pdf, ecm, ptlo, pthi, etamax, recoil=None, npt=24, ny=40):
    """(quark fraction, mean pT) of jets with |eta| < etamax; the recoil jet has |eta| < recoil (default: any)."""
    x, w = np.polynomial.legendre.leggauss(npt)
    lp = 0.5 * (np.log(pthi / ptlo) * x + np.log(pthi * ptlo))
    wp = 0.5 * np.log(pthi / ptlo) * w
    y, wy = np.polynomial.legendre.leggauss(ny)
    sig = np.zeros(2)
    ptm = 0.0
    for l, wl in zip(lp, wp):
        pt = np.exp(l)
        als, ymax = pdf.alphasQ(pt), min(np.arccosh(ecm / (2 * pt)), recoil or 99.0)
        for a, wa in zip(etamax * y, etamax * wy):                    # the jet we look at: "first outgoing"
            for b, wb in zip(ymax * y, ymax * wy):
                x1, x2 = pt / ecm * (np.exp(a) + np.exp(b)), pt / ecm * (np.exp(-a) + np.exp(-b))
                if x1 >= 1 or x2 >= 1:
                    continue
                s = x1 * x2 * ecm**2
                t, u = -s / (1 + np.exp(a - b)), -s / (1 + np.exp(b - a))
                f1, f2 = pdf.xfxQ(None, x1, pt), pdf.xfxQ(None, x2, pt)
                f1, f2 = {k: f1.get(k, 0) for k in [21, *Q]}, {k: f2.get(k, 0) for k in [21, *Q]}
                m, n = me(s, t, u), me(s, u, t)                      # n: jet <-> recoil exchanged
                S1, S2 = sum(f1[q] for q in Q), sum(f2[q] for q in Q)
                same = sum(f1[q] * f2[q] for q in Q)
                anti = sum(f1[q] * f2[-q] for q in Q)
                diff = S1 * S2 - same - anti
                # identical final states: both jets are counted, 1/2 for the phase space, so the sum over
                # "which one is the jet we look at" gives the plain matrix element once
                quark = (diff * (m["qQ_qQ"] + n["qQ_qQ"]) + same * m["qq_qq"]
                         + anti * ((m["qqb_qqb"] + n["qqb_qqb"]) + 2 * (NF - 1) * m["qqb_QQb"])
                         + f1[21] * f2[21] * 2 * NF * m["gg_qqb"]
                         + S1 * f2[21] * m["qg_qg"] + f1[21] * S2 * n["qg_qg"])
                gluon = (anti * m["qqb_gg"] + f1[21] * f2[21] * m["gg_gg"]
                         + S1 * f2[21] * n["qg_qg"] + f1[21] * S2 * m["qg_qg"])
                jac = wl * wa * wb * als**2 / s**2 * pt**2
                sig += np.array([quark, gluon]) * jac
                ptm += (quark + gluon) * jac * pt
    return sig[0] / sig.sum(), ptm / sig.sum()


def main():
    import lhapdf
    lhapdf.setVerbosity(0)
    out = {}
    for name in ("NNPDF31_nnlo_as_0118", "CT14nlo", "CT14lo"):
        p = lhapdf.mkPDF(name, 0)

        class P:                                                   # one interface for all flavours
            alphasQ = staticmethod(p.alphasQ)
            xfxQ = staticmethod(lambda _, x, q: p.xfxQ(x, q))
        r = {"paper_300_350": fraction(P, 13000., 300., 350., 1.5, 1.5), "paper_500_550": fraction(P, 13000., 500., 550., 1.5, 1.5)}
        for lo, hi in ((375, 450), (450, 550), (550, 700), (700, 1000)):
            r[f"{lo}-{hi}"] = fraction(P, 7000., lo, hi, 1.9)
        out[name] = r
        print(name, {k: tuple(round(float(x), 4) for x in v) for k, v in r.items()})
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
