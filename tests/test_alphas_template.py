"""Hand-calculated tests of the alpha_s template helpers (src/alphas_template.py)."""

import pathlib
import sys

import numpy as np
import pytest

SRC = pathlib.Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))

import alphas_template as A  # noqa: E402


def test_parse_settings():
    assert A.parse_settings([]) == (0.1365, True)
    assert A.parse_settings(["TimeShower:alphaSvalue=0.12285"]) == (0.12285, True)
    assert A.parse_settings(["timeshower:alphasvalue = 0.15", "HadronLevel:all = off"]) == (0.15, False)
    # other keys do not touch the coupling; the initial-state shower is a different key
    assert A.parse_settings(["ColourReconnection:reconnect=off",
                             "SpaceShower:alphaSvalue=0.12"]) == (0.1365, True)
    assert A.parse_settings(["HadronLevel:all=on"]) == (0.1365, True)


def test_linear_fit_exact_line_and_two_point_errors():
    x0, h, sig = 0.1365, 0.01, 0.003
    x = np.array([x0 - h, x0 + h])
    y = 2 + 3 * (x - x0)
    c, cov, chi2, ndf = A.linear_fit(x, y, [sig, sig])
    np.testing.assert_allclose(c, [2, 3], rtol=1e-12)
    assert chi2 == pytest.approx(0, abs=1e-20) and ndf == 0
    # two symmetric points: var(c0) = sig^2 / 2, var(c1) = sig^2 / (2 h^2), no correlation
    np.testing.assert_allclose(cov, [[sig**2 / 2, 0], [0, sig**2 / (2 * h**2)]], atol=1e-15)


def test_linear_fit_chi2_and_quadratic():
    # points 0, 1, 0 at x0 - 1, x0, x0 + 1, unit errors: line c0 = 1/3, c1 = 0, chi2 = 2/3
    x = A.ALPHA0 + np.array([-1.0, 0.0, 1.0])
    c, _, chi2, ndf = A.linear_fit(x, [0, 1, 0], [1, 1, 1])
    np.testing.assert_allclose(c, [1 / 3, 0], atol=1e-12)
    assert chi2 == pytest.approx(2 / 3) and ndf == 1
    # the parabola 1 - d^2 goes through them exactly
    c, _, chi2, ndf = A.linear_fit(x, [0, 1, 0], [1, 1, 1], quadratic=True)
    np.testing.assert_allclose(c, [1, 0, -1], atol=1e-12)
    assert chi2 == pytest.approx(0, abs=1e-20) and ndf == 0


def test_invert_by_hand():
    s0, b = 0.20, 1.5
    a, e = A.invert(0.185, [s0, b], np.zeros((2, 2)))
    assert a == pytest.approx(0.1365 - 0.01)
    assert e == 0
    # template error: sqrt(var s0 / b^2 + (a - a0)^2 var b / b^2)
    v0, vb = 0.002**2, 0.1**2
    a, e = A.invert(0.185, [s0, b], np.diag([v0, vb]))
    assert e == pytest.approx(np.sqrt(v0 / b**2 + 0.01**2 * vb / b**2))
    # a positive covariance of s0 and b with a < a0 adds: g = (-1/b, +0.01/b)
    a, e2 = A.invert(0.185, [s0, b], np.array([[v0, -1e-5], [-1e-5, vb]]))
    g = np.array([-1 / b, 0.01 / b])
    assert e2 == pytest.approx(np.sqrt(g @ np.array([[v0, -1e-5], [-1e-5, vb]]) @ g))


def test_gls_common_by_hand():
    d, e, chi2, ndf = A.gls_common([1, 3], [1, 1], np.eye(2))
    assert (d, e, chi2, ndf) == (pytest.approx(2), pytest.approx(1 / np.sqrt(2)),
                                 pytest.approx(2), 1)
    d, e, chi2, _ = A.gls_common([2, 4], [1, 2], np.eye(2))
    assert d == pytest.approx(2) and e == pytest.approx(1 / np.sqrt(5)) and chi2 == pytest.approx(0)
    # a correlated error does not average down: var = (1 + rho) / 2 for two equal measurements
    rho = 0.6
    _, e, _, _ = A.gls_common([1, 1], [1, 1], np.array([[1, rho], [rho, 1]]))
    assert e == pytest.approx(np.sqrt((1 + rho) / 2))


def test_data_covariance_correlated_rows():
    D = {"stat": np.array([1.0, 2, 3, 4]),
         "rows": {"jes": np.array([1.0, -1, 0, 2]),
                  "response statistics": np.array([0.5, 0.5, 0.5, 0.5])}}
    C = A.data_covariance(D)
    exp = np.diag([1.0, 4, 9, 16]) + np.outer([1, -1, 0, 2], [1, -1, 0, 2]) + 0.25 * np.eye(4)
    np.testing.assert_allclose(C, exp)

