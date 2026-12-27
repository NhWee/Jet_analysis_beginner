"""Hand-calculated tests for src/e3c_fspread.py (docs/e3c_followups.md, part E)."""

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

pytest.importorskip("numba")
import e3c_fspread as S  # noqa: E402


def test_quantities_and_scale():
    f = np.array([0.4, 0.8])
    m = np.array([np.mean(f**k) for k in (1, 2, 3)])         # 0.6, 0.4, 0.288
    q = S.quantities(m)
    assert q["kappa"] == pytest.approx(0.288 / (0.4 * 0.6))
    assert q["r"] == pytest.approx(0.2 / 0.6)
    assert q["level"] == pytest.approx(0.4 / 0.288)
    p = S.quantities(m * 0.9 ** np.arange(1, 4))             # a common scale of f
    assert p["kappa"] == pytest.approx(q["kappa"]) and p["r"] == pytest.approx(q["r"])


def test_response_without_smearing_returns_the_truth():
    pt, f = np.array([500.0, 500, 600, 800]), np.array([0.41, 0.83, 0.5, 0.7])
    w = np.array([1.0, 3, 1, 1])
    R = S.Response(pt, f, pt, f, w)
    t = R.unfold(S.reco_hist(pt, f, 2 * w), 3)
    assert t.sum() == pytest.approx(12)
    m = R.moments(t)
    assert m[0, 0] == pytest.approx((0.41 + 3 * 0.83) / 4)
    assert m[1].tolist() == pytest.approx([0.5, 0.25, 0.125])


def test_per_jet_sum():
    s = S.per_jet_sum(np.array([2, 0, 1]), np.array([3.0, 0.5, 7.0]), np.array([True, False, True]))
    assert s.tolist() == [3, 0, 7]


def test_reweighting_gives_the_target_distribution():
    # one GEN pT bin; SIM: half of the jets at f = 0.42, half at 0.62; target: 1 to 3
    n = 40
    f = np.r_[np.full(n, 0.42), np.full(n, 0.62)]
    a = {"g_pt": np.full(2 * n, 500.0), "g_s": 500 * f, "g_nc": np.full(2 * n, 10.0), "w": np.ones(2 * n)}
    q = S.f_reweight(a, {**a, "w": np.r_[np.ones(n), np.full(n, 3.0)]})
    assert q[:n] == pytest.approx(0.5) and q[n:] == pytest.approx(1.5)


def test_chi2_profiles_a_nuisance():
    # one nuisance that explains the residual: prior 1, statistical variance v, shift of z units:
    # chi2 = z^2 / (1 + v / |D|^2)
    ff = object.__new__(S.ForwardFit)
    ff.use, ff.stat = np.zeros((3, S.NF), bool), np.zeros((3, S.NF))
    ff.use[0, 15] = True
    T, D = np.zeros((3, S.NF)), np.zeros((1, 3, S.NF))
    T[0, 15], D[0, 0, 15] = 0.5, 0.1
    y = T + 2 * D[0]
    c, p, n = ff.chi2(y, np.full((3, S.NF), 0.01), (T, D), 0.0, 0.0)
    assert n == 1
    assert c == pytest.approx(4 / (1 + 1.0)) and p[0] == pytest.approx(1.0)


def test_preference_needs_every_configuration():
    a = {"chi2": {"A": 70.0, "B": 80.0, "C": 100.0}}
    b = {"chi2": {"A": 60.0, "B": 65.0, "C": 75.0}}
    assert S.preference([a, b]) == ["C"]
