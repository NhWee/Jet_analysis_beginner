"""Hand-calculated tests for src/e3c_norm_conversion.py (docs/e3c_followups.md, part D)."""

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

pytest.importorskip("numba")
import e3c_feasibility as E  # noqa: E402
import e3c_followups as F  # noqa: E402
import e3c_norm_conversion as N  # noqa: E402

LN = np.log(F.CENTRES)
LO, HI = 0.0479, 0.3802


def _wv():
    return F.slope_matrix(np.ones((4, 50)), LO, HI), F.value_matrix(LO, HI)


def test_conversion_of_two_jets_by_hand():
    # one pT bin, one filled R_L bin. Jet 1: E2C 0.4, E3C 0.6, sum pT 200 of 400 GeV (f = 1/2);
    # jet 2: E2C 0.2, E3C 0.4, sum pT 400 of 400 GeV (f = 1).
    h2, h3 = np.zeros((2, 50)), np.zeros((2, 50))
    h2[:, 30], h3[:, 30] = [0.4, 0.2], [0.6, 0.4]
    lv = {"all": (h2, h3, np.array([200.0, 400]), np.array([0, 0]), np.array([400.0, 400]))}
    s = E.accumulate(lv, np.ones(2), 1, n_boot=2, event=np.arange(2))["all"]
    # sum pT: 1.0 / 0.6; jet pT: (0.6/8 + 0.4) / (0.4/4 + 0.2) = 0.475 / 0.3
    assert E.ratio(s)[0, 0, 30] == pytest.approx(1 / 0.6)
    assert E.ratio(s, "j")[0, 0, 30] == pytest.approx(0.475 / 0.3)
    assert N.conversion(s)[0, 0, 30] == pytest.approx((1 / 0.6) / (0.475 / 0.3))


def test_common_f_changes_the_size_but_not_the_shape():
    W, V = _wv()
    rs = np.tile(1.3 + 0.2 * LN, (1, 4, 1))
    rj = 0.6 * rs                                    # all jets have f = 0.6
    np.testing.assert_allclose(N.slopes(W, V, rj), 0.12)
    np.testing.assert_allclose(N.slopes(W, V, rj, True), N.slopes(W, V, rs, True))
    m = F.bins_in(LO, HI)
    np.testing.assert_allclose(N.slopes(W, V, rs, True), 0.2 / (1.3 + 0.2 * LN[m].mean()))


def test_transfer_separates_size_and_shape():
    W, V = _wv()
    rs = np.tile(1.3 + 0.2 * LN, (1, 4, 1))
    c = np.full((1, 4, 50), 1.7)
    rj = rs / c
    np.testing.assert_allclose(N.transfer(W, V, c, rj, rs), 0, atol=1e-12)
    np.testing.assert_allclose(N.transfer(W, V, 1.02 * c, rj, rs), 0.02)
    np.testing.assert_allclose(N.transfer(W, V, 1.02 * c, rj, rs, True), 0, atol=1e-12)
    # C_A R_jet = R_sum + 0.01 ln R_L: the slope is 0.21 instead of 0.20
    ca = (rs + 0.01 * LN) / rj
    np.testing.assert_allclose(N.transfer(W, V, ca, rj, rs), 0.05)


def test_verdict_classes():
    assert N.verdict([0.004, -0.009], [0, 0]) == ("negligible", "negligible")
    assert N.verdict([0.004, -0.008], [0, 0.001]) == ("negligible", "usable with an error term")
    assert N.verdict([-0.02], [0.005]) == ("usable with an error term", "not suitable")
    assert N.verdict([0.0261], [0]) == ("not suitable", "not suitable")


def test_mixture_of_both_normalisers():
    q = {k: np.array([[[v]]]) for k, v in (("S2", 4.0), ("S3", 6.0), ("S2j", 2.0), ("S3j", 1.0))}
    g = {k: np.array([[[v]]]) for k, v in (("S2", 20.0), ("S3", 50.0), ("S2j", 5.0), ("S3j", 10.0))}
    q["W"], g["W"] = np.array([[2.0]]), np.array([[5.0]])
    m = N.mix(q, g, np.array([[0.75]]))
    # per jet: E2C 2 and 4, E3C 3 and 10; jet pT: 1 and 1, 0.5 and 2
    assert m["S2"][0, 0, 0] == pytest.approx(2.5) and m["S3"][0, 0, 0] == pytest.approx(4.75)
    assert m["S2j"][0, 0, 0] == pytest.approx(1.0) and m["S3j"][0, 0, 0] == pytest.approx(0.875)
    assert N.conversion(m)[0, 0, 0] == pytest.approx((4.75 / 2.5) / 0.875)


def test_vector_pt_with_threshold():
    # jet 1: 3 GeV along x and 4 GeV along y; jet 2: 10 GeV and a 0.1 GeV particle on the same axis
    n = np.array([2, 2])
    pt, phi = np.array([3.0, 4, 10, 0.1]), np.array([0, np.pi / 2, 1.0, 1.0])
    np.testing.assert_allclose(N.vector_pt(n, pt, phi), [5, 10.1])
    np.testing.assert_allclose(N.vector_pt(n, pt, phi, 0.2), [5, 10])


def test_coupling_bias_of_a_known_distortion():
    # true ratio 1.3 + (0.2 + 2 (a - a0)) x; the converted one reacts only with 1.6 (a - a0), as if C
    # depended on the coupling. A true shift of -0.010 is then read as -0.0125.
    W, V = _wv()
    al = np.array([0.1092, 0.12285, F.ALPHA0, 0.15015, 0.1638])
    x = LN - LN[F.bins_in(LO, HI)].mean()            # mean of the ratio 1.3 for every coupling
    rng = np.random.default_rng(1)
    noise = rng.normal(0, 1e-6, (5, 21, 4, 50)) * (np.arange(21) > 0)[None, :, None, None]
    rs, conv = (np.array([1.3 + (0.2 + b * (a - F.ALPHA0)) * x for a in al])[:, None, None, :] + noise
                for b in (2.0, 1.6))
    r = N.coupling_bias(W, V, al, rs, conv, np.full(4, 0.18), False)
    np.testing.assert_allclose(r["a_true"], F.ALPHA0 - 0.010, atol=1e-5)
    np.testing.assert_allclose(r["bias"]["value"], -0.0025, atol=1e-5)
    np.testing.assert_allclose(r["pseudo"]["0.13650"]["value"], 0, atol=1e-5)
    np.testing.assert_allclose(r["pseudo"]["0.16380"]["value"], 0.0273 * 0.25, atol=1e-5)
    # shape only: the same slopes divided by the common mean 1.3
    r = N.coupling_bias(W, V, al, rs, conv, np.full(4, 0.18 / 1.3), True)
    np.testing.assert_allclose(r["bias"]["value"], -0.0025, atol=1e-5)


def test_null_test_by_hand():
    # one pair; result 2 and 0 ... with replicas scattering by +-1 around it
    r = np.array([[[2.0, 0, 0, 0], [3, 1, 1, 1], [1, -1, -1, -1]]])
    chi2, med, prob = N.null_test(r)
    # sd of (+1, -1) with ddof 1 is sqrt(2): chi2 = 4 / 2; largest |delta| of the centred replicas is 1
    assert chi2[0] == pytest.approx(2) and med == 1 and prob == 1
    assert N.null_test(r * 0.01)[2] == 0


def _reps(value, err):
    """Two replicas at value +- err / sqrt(2): their sd (ddof 1) is err."""
    v, e = np.asarray(value, float), np.asarray(err, float) / np.sqrt(2)
    return np.array([v, v + e, v - e])


def test_joint_verdict():
    def j(v, e):
        return N.joint_verdict(_reps(v, e))
    # weights 0.46 / 0.19 / 0.09 over 0.74; the first bin does not count
    r = j([0.5, 0.0074, 0.0074, 0.0074], [0.1, 0.005, 0.005, 0.005])
    assert r["mean"] == pytest.approx(0.0074) and r["mean_err"] == pytest.approx(0.005)
    assert r["chi2"] == pytest.approx(0, abs=1e-12) and r["verdict"] == N.CLASSES[1]
    assert j([0, 0, 0, 0], [1, 0.004, 0.004, 0.004])["verdict"] == N.CLASSES[0]
    assert j([0, 0.02, 0.02, 0.02], [1, 0.005, 0.005, 0.005])["verdict"] == "not resolved"
    assert j([0, 0.04, 0.04, 0.04], [1, 0.005, 0.005, 0.005])["verdict"] == N.CLASSES[2]
    # +2%, -3%, -4% cancel in the mean but not in the chi2
    r = j([0, 0.02, -0.03, -0.04], [1, 0.005, 0.005, 0.005])
    assert abs(r["mean"]) < 0.001 and r["p"] < 0.05 and r["verdict"] == "not resolved"


def test_overall_is_the_worst_verdict():
    a, b, c = N.CLASSES
    assert N.overall([a, b]) == b
    assert N.overall([b, "not resolved", a]) == "not resolved"
    assert N.overall([b, "not resolved", c]) == c


def test_f_moments_by_hand():
    # jet 1: 100 + 100 GeV (0.5 GeV below the threshold) of 400: f = 1/2; jet 2: 400 of 400: f = 1, weight 3
    m, t = N.f_moments(np.array([3, 1]), np.array([100, 100, 0.5, 400]), np.array([400.0, 400]), np.array([1.0, 3]),
                       np.array([0, 0]))
    assert t.tolist() == [4, 0, 0, 0]
    assert m[0].tolist() == pytest.approx([3.5, 3.25, 3.125])
