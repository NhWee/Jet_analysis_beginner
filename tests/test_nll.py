"""NLL resummation of jeteec.nll against the fixed-order formulae of its source papers."""

import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).parents[1] / "src"))

from jeteec import nll as T  # noqa: E402

CA, CF, TF, Z2, Z3, PI2 = T.CA, T.CF, T.TF, T.Z2, T.Z3, np.pi**2


@pytest.fixture(params=[3, 5, 6])
def nf(request):
    return request.param


# e+e- and Higgs hard constants at mu = Q, (h0, h1) in the normalisation J_tree = 2^-N of 2307.07510
def ee(N):
    return np.array([2., 0.]), {2: np.array([131 / 4, -71 / 12]) * CF, 3: np.array([11909 / 300, -547 / 150]) * CF}[N]


def expand(N, f0, h1, nf):
    """Coefficients of a, a^2 L, a^2, a^3 L^2, a^3 L of dSigma/dL."""
    ll, nl = T.coefficients(N, nf, 5)
    return (ll[1] @ f0, 2 * ll[2] @ f0, nl[2] @ f0 + ll[1] @ h1, 3 * ll[3] @ f0, 2 * (nl[3] @ f0 + ll[2] @ h1))


def test_e2c_expansion_ee(nf):
    """2307.07510, App. 'Fixed-order expansion', first equation (N = 2).

    Its C_A term at a^2 is printed as 35336/675. 35366/675 is used here: it is the value that agrees with
    the independent 1905.01310, eq:QCDas3analytic (next assertion, exact fractions)."""
    n = nf * TF
    a1, a2l, a2, a3ll, a3l = np.array(expand(2, *ee(2), nf)) / 4
    assert a1 == pytest.approx(1.5 * CF)
    assert a2l == pytest.approx(CF * (53 / 30 * n + 25 / 4 * CF - 107 / 15 * CA))
    assert a2 == pytest.approx(CF * (-4913 / 450 * n + (-8263 / 216 + 43 / 9 * PI2 - 8 * Z3) * CF
                                     + (35366 / 675 - 25 / 9 * PI2 + 4 * Z3) * CA))
    if nf == 5:
        assert a2 == pytest.approx(16 / 9 * Z3 - 424 / 27 * Z2 + 638941 / 6075, rel=1e-10)
    assert a3ll == pytest.approx(CF * (8059 / 300 * CA**2 - 340 / 9 * CF * CA + 625 / 48 * CF**2
                                       - 16259 / 900 * CA * n + 4619 / 360 * CF * n + 92 / 45 * n**2))
    assert a3l == pytest.approx(CF * (
        -17734 / 675 * n**2 + (-64 * Z3 / 3 - 6760183 / 32400 + 416 * PI2 / 27) * CF * n
        + (32 * Z3 / 3 + 6644267 / 27000 - 36 * PI2 / 5) * CA * n
        + (-172 * Z3 / 3 - 723533 / 2592 + 1849 * PI2 / 54) * CF**2
        + (-74 * Z3 / 3 - 2916859 / 6750 + 503 * PI2 / 30) * CA**2
        + (262 * Z3 / 3 + 105425 / 144 - 550 * PI2 / 9) * CF * CA))


def test_e3c_expansion_ee(nf):
    """2307.07510, App. 'Fixed-order expansion', second equation (N = 3)."""
    n = nf * TF
    a1, a2l, a2, a3ll, a3l = np.array(expand(3, *ee(3), nf)) / 8
    assert a1 == pytest.approx(9 / 8 * CF)
    assert a2l == pytest.approx(CF * (139 / 100 * n + 471 / 80 * CF - 979 / 200 * CA))
    assert a2 == pytest.approx(CF * (-24863 / 3000 * n - 21 / 10 * CF + 66769 / 3000 * CA))
    assert a3ll == pytest.approx(CF * (17743 / 1000 * CA**2 - 412753 / 12000 * CF * CA + 24649 / 1600 * CF**2
                                       - 19019 / 1500 * CA * n + 35369 / 3000 * CF * n + 128 / 75 * n**2))
    assert a3l == pytest.approx(CF * (
        -4559891 / 22500 * CA**2 - 814823 / 48000 * CF**2 + (34399441 / 120000 - 11 * PI2 / 2) * CF * CA
        + (2 * PI2 - 1026851 / 10000) * CF * n + 3055907 / 22500 * CA * n - 23494 / 1125 * n**2))


def test_e2c_numerical_values():
    """1905.01310, eq:QCDas3numerical and eq:Higgsas3numerical (nf = 5; J_tree = 1 and h0 = 1/2)."""
    got = expand(2, np.array([.5, 0]), np.array([131 / 16, -71 / 48]) * CF, 5)
    assert got == pytest.approx((2, -11.5333, 81.4809, 45.1489, -1037.73), rel=1e-5)
    got = expand(2, np.array([0, .5]), np.array([-163 / 200 * 5, 5107 / 300 * CA - 79 / 60 * 5]), 5)
    assert got == pytest.approx((4.7, 14.4467, 365.116, -12.5484, 1001.43), rel=1e-5)


@pytest.mark.parametrize("N", [2, 3])
def test_lo_moments_and_jet_constants_from_splitting_functions(N, nf):
    """gamma0, gamma0' and j1 by integrating the splitting functions (independent of the printed values)."""
    s = T._splittings(nf)
    g0, d0, _ = T.anomalous(N, nf)

    def I(f):
        return quad(f, 0, 1, epsabs=1e-11, limit=400)[0]
    qq, gq, gg, qg = (s[k][0] for k in (("q", "q"), ("q", "g"), ("g", "g"), ("g", "q")))
    assert -I(lambda z: (z**N - 1) * qq(z)) == pytest.approx(g0[0, 0])
    assert -I(lambda z: z**N * gq(z)) == pytest.approx(g0[1, 0])
    assert -I(lambda z: z**N * qg(z)) == pytest.approx(g0[0, 1])
    # the delta(1-z) term of P_gg from momentum conservation, int z (P_gg + P_qg) = 0
    assert (-I(lambda z: (z ** (N - 1) - 1) * z * gg(z)) + I(lambda z: z * qg(z))) == pytest.approx(g0[1, 1])
    for (i, j), f in {(0, 0): qq, (1, 0): gq, (1, 1): gg, (0, 1): qg}.items():
        assert -I(lambda z: z**N * np.log(z) * f(z)) == pytest.approx(d0[i, j])
    # anti-kT jet of radius R: all of the correlator is at R_L < R, so J + H = 1 at R_L = R, mu = pT R
    h, _ = T.injet_moments(N, nf)
    assert -h.sum(1) == pytest.approx(T.jet_constant(N, nf))


def test_injet_number_and_momentum():
    """The in-jet moments keep the jet's momentum: N = 1 sums to zero."""
    assert T.injet_moments(1, 5)[0].sum(1) == pytest.approx([0, 0], abs=1e-9)


@pytest.mark.parametrize("N", [2, 3])
def test_ll_closed_form(N):
    """LL series against (alpha_s ratio)^(-gamma0/beta0), 1905.01310 eq:jetLLresum."""
    b0 = T.beta()[0]
    g0 = T.anomalous(N)[0]
    ll, _ = T.coefficients(N, 5, 120)
    v, V = np.linalg.eig(g0)
    a = 0.12 / (4 * np.pi)
    for L in (0.5, -1.0, -4.0):
        X = 1 + a * b0 * L                        # alpha_s(mu) / alpha_s(R_L pT) at one loop
        exact = np.ones(2) @ V @ np.diag(X ** (v / b0)) @ np.linalg.inv(V)
        assert np.polynomial.polynomial.polyval(a * L, ll) == pytest.approx(exact, rel=1e-9)


def test_scale_dependence_is_one_order_higher():
    """d ln(dSigma)/d ln mu^2 vanishes as a at LL and as a^2 at NLL, at fixed a L."""
    b0, b1 = T.beta()
    f0 = np.array([.6, .4])
    for N in (2, 3):
        for acc, power in (("LL", 1), ("NLL", 2)):
            r = []
            for a in (1e-3, 5e-4):
                def D(t):                          # t = ln mu^2 shift; small step at two loops
                    aa = a - t * (b0 * a**2 + b1 * a**3) + t * t * b0**2 * a**3
                    return T.distribution(N, -0.03 / a - t, aa, f0, T.hard(N, f0, -t), acc, coef=T.coefficients(N))
                r.append(abs(D(.01) - D(-.01)) / .02 / D(0))
            assert np.log2(r[0] / r[1]) == pytest.approx(power, abs=0.1)


def test_running_coupling():
    assert T.alpha_s(T.MZ, 0.118) == pytest.approx(0.118)
    b0, b1 = T.beta()
    mu, e = 60.0, 1e-4
    a = T.alpha_s(mu) / (4 * np.pi)
    d = (T.alpha_s(mu * np.exp(e / 2)) - T.alpha_s(mu * np.exp(-e / 2))) / (4 * np.pi) / (2 * e / 2)
    assert d == pytest.approx(-2 * a**2 * (b0 + b1 * a), rel=1e-5)
