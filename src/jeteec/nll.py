"""Collinear resummation of the projected energy correlators E2C and E3C inside jets, LL and NLL.

Sources (arXiv TeX, equation labels in brackets):
  [C]  Chen, Gao, Li, Xu, Zhang, Zhu, arXiv:2307.07510 (E3C; N = 3 moments, jet constants, method);
  [D]  Dixon, Moult, Zhu, arXiv:1905.01310 (EEC; N = 2 moments, jet constants);
  [K]  Kang, Ringer, Vitev, arXiv:1606.07063 (one-loop in-jet coefficients for anti-kT).

Conventions: a = alpha_s / (4 pi). Flavour vectors are (q, g), q summed over quarks and antiquarks.
``J`` is a row vector and gamma[i][j] = gamma_T,ij, so that the jet RGE [C eq:jet_evo] reads
  dJ(L)/dln mu^2 = int dy y^N J(L + ln y^2) . P(y),   gamma^(n) = -int dy y^N ln^n(y) P(y),
with L = ln(R_L^2 pT^2 / mu^2). The cumulant is Sigma = int dx x^N J(L + ln x^2) . H(x) [C eq:fac_nu_pp].

Expanded solution [C sec:pert_res]: J = sum_i a^i (c_ii L^i + c_i,i-1 L^(i-1)), normalised to J = (1, 1) at
tree level ([C] keeps 2^-N instead; it cancels in shapes). Inserting it in the RGE gives
  LL :  i c_ii = c_{i-1,i-1} (gamma0 - (i-1) beta0)
  NLL:  (i-1) c_{i,i-1} = c_{i-1,i-2} (gamma0 - (i-1) beta0) + 2 (i-1) c_{i-1,i-1} gamma0'
                          + c_{i-2,i-2} (gamma1 - (i-2) beta1),   c_10 = j1 (one-loop constant).

Hard function of a jet: H = f0 + a h1(mu). The jet is normalised to its own pT, so that h1 has two parts:
  * the splitting of the jet's parton i inside the anti-kT jet, [K eq:nloresult] (``injet_moments``);
  * a change of the quark/gluon mixture at NLO, ``df``, which is not known here and enters as an uncertainty.
The approximation is the narrow-jet limit of [K]; [C] has h1 from a full NLO calculation, for other kinematics.
"""

from __future__ import annotations

import functools

import numpy as np
from scipy.integrate import quad

CA, CF, TF = 3.0, 4.0 / 3.0, 0.5
Z2, Z3 = np.pi**2 / 6, 1.2020569031595942
MZ = 91.1876


def beta(nf=5):
    """beta_0, beta_1 [C eq:beta]."""
    return 11 / 3 * CA - 4 / 3 * TF * nf, 34 / 3 * CA**2 - 20 / 3 * CA * TF * nf - 4 * CF * TF * nf


def anomalous(N, nf=5):
    """(gamma0, gamma0', gamma1), each [[qq, qg], [gq, gg]], for N = 2 [D appendix] or 3 [C appendix].

    Two misprints of [C] are corrected; both corrections are fixed by equations of [C] itself
    (tests/test_nll.py): gamma0_qg is -11/30 nf (printed without the sign), needed for the log of J_g^(1)
    [C eq:jet_one_loop], and the first C_F^2 term of gamma1_qq is -628/15 zeta_2 (printed without zeta_2),
    needed for the O(a^2) expansion [C sec. Fixed-order expansion].
    """
    if N == 2:
        g0 = [[25 / 6 * CF, -7 / 15 * nf], [-7 / 6 * CF, 14 / 5 * CA + 2 / 3 * nf]]
        d0 = [[(4 * Z2 - 385 / 72) * CF, 119 / 900 * nf], [49 / 72 * CF, (4 * Z2 - 4319 / 900) * CA]]
        g1 = [[(-16 * Z3 + 24 * Z2 - 1693 / 48) * CF**2 + (8 * Z3 - 86 / 3 * Z2 + 459 / 8) * CA * CF
               - 5453 / 1800 * CF * nf,
               (28 / 15 * Z2 + 619 / 2700) * CA * nf - 833 / 216 * CF * nf - 4 / 25 * nf**2],
              [(28 / 3 * Z2 - 2977 / 432) * CF**2 + (-14 / 3 * Z2 - 39451 / 5400) * CA * CF,
               (-8 * Z3 + 52 / 15 * Z2 + 2158 / 675) * CA**2 + (-16 / 3 * Z2 + 3803 / 1350) * CA * nf
               + 12839 / 5400 * CF * nf]]
    elif N == 3:
        g0 = [[157 / 30 * CF, -11 / 30 * nf], [-11 / 15 * CF, 21 / 5 * CA + 2 / 3 * nf]]
        d0 = [[(4 * Z2 - 10169 / 1800) * CF, 137 / 1800 * nf], [247 / 900 * CF, (4 * Z2 - 2453 / 450) * CA]]
        g1 = [[(-628 / 15 * Z2 + 2905763 / 54000) * CF**2 + 16157 / 675 * CA * CF - 13427 / 3000 * CF * nf,
               (44 / 15 * Z2 - 60391 / 27000) * CA * nf - 166729 / 54000 * CF * nf - 6 / 25 * nf**2],
              [(88 / 15 * Z2 - 104389 / 27000) * CF**2 - 142591 / 13500 * CA * CF,
               (-168 / 5 * Z2 + 90047 / 1500) * CA**2 + (-16 / 3 * Z2 + 2273 / 1350) * CA * nf
               + 57287 / 27000 * CF * nf]]
    else:
        raise ValueError(N)
    return np.array(g0), np.array(d0), np.array(g1)


def jet_constant(N, nf=5):
    """One-loop jet constants (q, g): [D eq:oneloopquarkjetconstant, eq:oneloopgluonjetconstant] for N = 2,
    [C eq:jet_one_loop] for N = 3 (there times 2^3)."""
    if N == 2:
        return np.array([-37 / 3 * CF, -898 / 75 * CA - 14 / 25 * nf])
    if N == 3:
        return np.array([-37 / 2 * CF, -449 / 25 * CA - 21 / 25 * nf])
    raise ValueError(N)


def coefficients(N, nf=5, order=60, j1=None):
    """(c_LL[i], c_NLL[i]) for i = 0 .. order: c_ii and c_i,i-1 (c_NLL[0] = 0)."""
    b0, b1 = beta(nf)
    g0, d0, g1 = anomalous(N, nf)
    one = np.eye(2)
    ll, nl = np.zeros((order + 1, 2)), np.zeros((order + 1, 2))
    ll[0] = 1.0
    nl[1] = jet_constant(N, nf) if j1 is None else j1
    for i in range(1, order + 1):
        ll[i] = ll[i - 1] @ (g0 - (i - 1) * b0 * one) / i
        if i >= 2:
            nl[i] = (nl[i - 1] @ (g0 - (i - 1) * b0 * one) + 2 * (i - 1) * ll[i - 1] @ d0
                     + ll[i - 2] @ (g1 - (i - 2) * b1 * one)) / (i - 1)
    return ll, nl


# ------------------------------------------------------------------ one-loop splitting inside the jet
def _splittings(nf):
    """{(i, j): (P_ji without its delta function, O(eps) part P')} in units of a (twice alpha_s/2pi):
    parton i -> parton j with momentum fraction z. [K eq:nloresult]; P_gg is the full one (both gluons)."""
    return {("q", "q"): (lambda z: 2 * CF * (1 + z * z) / (1 - z), lambda z: 2 * CF * (1 - z)),
            ("q", "g"): (lambda z: 2 * CF * (1 + (1 - z) ** 2) / z, lambda z: 2 * CF * z),
            ("g", "g"): (lambda z: 4 * CA * (1 - z + z * z) ** 2 / (z * (1 - z)), lambda z: 0.0),
            ("g", "q"): (lambda z: 2 * nf * 2 * TF * (z * z + (1 - z) ** 2),
                         lambda z: 2 * nf * 4 * TF * z * (1 - z))}


def _int(f):
    return quad(f, 0, 1, epsabs=1e-11, epsrel=1e-11, limit=400)[0]


def injet_moments(N, nf=5):
    """(h, hdot): h[i, j] = N-th moment of H_j in a jet started by parton i, at mu = pT R, order a.

    One parton of fraction z in a two-parton anti-kT jet has the weight P ln(z^2 (1-z)^2) + P'
    [K eq:nloresult, terms with delta(1-z)]. The no-splitting term is minus the number of splittings, because
    the correlators are normalised to the number of jets (the other terms of [K] change only that number).
    """
    s = _splittings(nf)
    h, hd = np.zeros((2, 2)), np.zeros((2, 2))

    def w(ij, z):
        p, pe = s[ij]
        return p(z) * 2 * np.log(z * (1 - z)) + pe(z)

    # q -> q(z) g(1-z), one configuration per z. x^N - 1 is the splitting minus the virtual term.
    h[0, 0] = _int(lambda z: (z**N - 1) * w(("q", "q"), z))
    h[0, 1] = _int(lambda z: z**N * w(("q", "g"), z))
    # g -> gg: P_gg counts both gluons, so the number of splittings is 1/2 of its integral; symmetrised
    # (z^N + (1-z)^N - 1) / 2. g -> q qbar: P_qg counts both quarks.
    h[1, 1] = _int(lambda z: 0.5 * (z**N + (1 - z) ** N - 1) * w(("g", "g"), z)
                   - 0.5 * w(("g", "q"), z))
    h[1, 0] = _int(lambda z: z**N * w(("g", "q"), z))
    for i, a in enumerate("qg"):
        for j, b in enumerate("qg"):
            hd[i, j] = _int(lambda z: z**N * np.log(z) * w((a, b), z))
    return h, hd


@functools.lru_cache(None)
def injet_moments_cached(N, nf=5):
    return injet_moments(N, nf)[0]


def hard(N, f0, log_h, nf=5, df=None):
    """h1(N) for the flavour fractions f0 = (f_q, f_g) and log_h = ln(pT^2 R^2 / mu^2)."""
    f0 = np.asarray(f0, float)
    h = f0 @ injet_moments_cached(N, nf) + anomalous(N, nf)[0] @ f0 * -log_h
    return h if df is None else h + np.asarray(df, float)


# ------------------------------------------------------------------ coupling and distributions
def alpha_s(mu, asmz=0.118, nf=5):
    """Two-loop running, solved numerically from m_Z (fixed nf). [C eq:beta]"""
    b0, b1 = beta(nf)
    a = asmz / (4 * np.pi)

    def F(x):                      # -d ln mu^2 = da / (a^2 (b0 + b1 a))
        return 1 / (b0 * x) + b1 / b0**2 * np.log(b0 * x / (1 + b1 / b0 * x))
    t = np.log(np.asarray(mu, float) ** 2 / MZ**2)
    target = F(a) + t
    x = 1 / (b0 * np.maximum(target, 1.0))
    for _ in range(60):
        x = x - (F(x) - target) * (-(x**2) * (b0 + b1 * x))
    return 4 * np.pi * x


def distribution(N, L, a, f0, h1, accuracy="NLL", nf=5, order=60, coef=None):
    """dSigma^[N] / dL at L = ln(R_L^2 pT^2 / mu^2), truncated at LL or NLL (orders a^i L^(i-1), a^i L^(i-2))."""
    ll, nl = coefficients(N, nf, order) if coef is None else coef
    L = np.asarray(L, float)
    f0, h1 = np.asarray(f0, float), np.asarray(h1, float)
    i = np.arange(1, order + 1)
    A = (ll[1:] @ f0) * i * a**i
    out = np.polynomial.polynomial.polyval(L, A)
    if accuracy == "NLL":
        k = np.arange(2, order + 1)
        B = (nl[2:] @ f0 + ll[1:-1] @ h1) * (k - 1) * a**k
        out = out + np.polynomial.polynomial.polyval(L, B)
    elif accuracy != "LL":
        raise ValueError(accuracy)
    return out


class Theory:
    """E3C/E2C against R_L for one jet pT, R and quark fraction."""

    def __init__(self, pt, R, fq, nf=5, accuracy="NLL", order=60):
        self.pt, self.R, self.nf, self.accuracy, self.order = pt, R, nf, accuracy, order
        self.f0 = np.array([fq, 1 - fq])
        self.coef = {N: coefficients(N, nf, order) for N in (2, 3)}

    def dist(self, N, rl, asmz, k=1.0, df=None, hard_scale=0.5):
        """dSigma^[N]/dL with mu = k * hard_scale * pT * R (CMS arXiv:2402.13864: pT R / 2)."""
        mu = k * hard_scale * self.pt * self.R
        L = np.log((np.asarray(rl) * self.pt / mu) ** 2)
        h1 = hard(N, self.f0, np.log((self.pt * self.R / mu) ** 2), self.nf, df)
        a = float(alpha_s(mu, asmz, self.nf)) / (4 * np.pi)
        return distribution(N, L, a, self.f0, h1, self.accuracy, self.nf, self.order, self.coef[N])

    def ratio(self, rl, asmz, k3=1.0, k2=1.0, df=None, hard_scale=0.5):
        return (self.dist(3, rl, asmz, k3, df, hard_scale) / self.dist(2, rl, asmz, k2, df, hard_scale))


SEVEN_POINT = ((1, 1), (0.5, 0.5), (2, 2), (1, 2), (2, 1), (1, 0.5), (0.5, 1))     # [C sec:resummation_ee_sub1]
