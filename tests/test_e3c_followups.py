"""Hand-calculated tests for the machinery of docs/e3c_followups.md."""

import pathlib
import sys

import numpy as np
import pytest

SRC = pathlib.Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))

pytest.importorskip("numba")
import e3c_fit_range as R  # noqa: E402
import e3c_followups as F  # noqa: E402
import e3c_inputs as I  # noqa: E402
import unfold_e3c as X  # noqa: E402

LN = np.log(F.CENTRES)


def _unfolded(ratio, shifts):
    boot = ratio + np.array([[[0.01]], [[-0.01]]]) * np.ones((2, 4, 50))
    return F.Unfolded(ratio, boot, boot, shifts, {}, np.ones((4, 50)), 3)


def test_slope_and_curvature_of_a_known_parabola():
    r = np.tile(1.3 + 0.2 * LN + 0.05 * LN**2, (4, 1))
    sig = np.linspace(1, 2, 200).reshape(4, 50)
    c2 = F.apply(F.curvature_matrix(sig, 0.05, 0.4), r)
    np.testing.assert_allclose(c2, 0.05)
    line = np.tile(1.3 + 0.2 * LN, (4, 1))
    W = F.slope_matrix(sig, 0.05, 0.4)
    np.testing.assert_allclose(F.apply(W, line), 0.2)
    # identical to the documented estimator, also for the parabola
    np.testing.assert_allclose(F.apply(W, r), X.slope_fit(r, sig))
    assert np.isfinite(F.apply(W, np.where(F.CENTRES < 0.01, np.nan, r))).all()


def test_ranges_are_the_documented_bin_edges():
    assert R.limits("N") == pytest.approx((0.0479, 0.3802), abs=1e-4)
    assert R.limits("U288") == pytest.approx((0.0479, 0.2884), abs=1e-4)
    assert F.bins_in(*R.limits("N")).sum() == 15
    # the nominal range equals the "0.05-0.4 by bin centre" of the earlier pages
    np.testing.assert_array_equal(F.bins_in(*R.limits("N")), F.bins_in(*X.FIT_RANGE))


def test_rows_take_the_larger_alternative_per_bin():
    r = np.ones((4, 50))
    alt = np.zeros((2, 4, 50))
    alt[0, :2], alt[1, :2] = 0.1, -0.3          # bins 0, 1: the second is larger
    alt[0, 2:], alt[1, 2:] = -0.2, 0.1          # bins 2, 3: the first
    rows = _unfolded(r, {"x": alt}).rows(F.value_matrix(0.05, 0.4))
    np.testing.assert_allclose(rows["x"], [-0.3, -0.3, -0.2, -0.2])


def test_bin_covariance_signed_and_same_sign():
    rows = {"x": np.array([1.0, -1, 0, 0]), F.RESPONSE_STAT: np.array([2.0, 0, 0, 0])}
    C = F.bin_covariance([0, 0, 0, 1.0], rows, signed=True)
    assert C[0, 0] == 5 and C[0, 1] == -1 and C[3, 3] == 1
    assert F.bin_covariance([0, 0, 0, 1.0], rows, signed=False)[0, 1] == 1


def test_coupling_difference_keeps_the_correlation():
    # ratio(a) = 1.3 + 2 (a - a0) (ln R_L - c): value and slope both linear in a
    al = np.array([0.11, 0.12, F.ALPHA0, 0.15])
    c = 1.0
    rng = np.random.default_rng(0)
    base = np.array([1.3 + 0.2 * LN + 2 * (a - F.ALPHA0) * (LN + c) for a in al])
    tr = base[:, None, None, :] * np.ones((1, 21, 4, 1))
    tr[:, 1:] += rng.normal(0, 1e-6, tr[:, 1:].shape)
    sig = np.ones((4, 50))
    Ws, Wv = F.slope_matrix(sig, 0.05, 0.4), F.value_matrix(0.05, 0.4)
    Cs, Cv = F.Coupling(Ws, al, tr), F.Coupling(Wv, al, tr)
    np.testing.assert_allclose(Cs.b, 2, rtol=1e-4)
    # data generated at a = 0.125: both functionals return it
    d = np.tile(1.3 + 0.2 * LN + 2 * (0.125 - F.ALPHA0) * (LN + c), (4, 1))
    # a systematic shift that is exactly a change of a by 0.004 cancels in the difference
    sh = np.tile(2 * 0.004 * (LN + c), (1, 4, 1))
    u = _unfolded(d, {"like a": sh})
    u.boot = u.resp = d + np.array([1, -1.0])[:, None, None] * 0.001 * 2 * (LN + c)
    one = F.coupling_result(u, Ws, Cs)
    np.testing.assert_allclose(one["a"], 0.125, atol=1e-5)
    np.testing.assert_allclose(one["rows"]["like a"], 0.004, rtol=1e-3)
    diff = F.coupling_difference(u, Ws, Cs, Wv, Cv)
    assert np.all(np.abs(diff["a"]) < 1e-5)
    assert np.all(diff["syst"] < 1e-5) and np.all(diff["stat"] < 1e-5)


def test_line_chi2_counts_a_known_deviation():
    lo, hi = R.limits("U166")
    m = F.bins_in(lo, hi)
    rng = np.random.default_rng(3)
    reps = rng.normal(0, 0.01, (4000, 50))
    y = 1 + 0.2 * LN
    assert R.line_chi2(y, reps, lo, hi)[0] == pytest.approx(0, abs=1e-9)
    # a parabola with orthogonal part of known norm: chi2 = |residual|^2 / 0.01^2
    x = LN[m]
    A = np.vstack([np.ones_like(x), x]).T
    res = x**2 - A @ np.linalg.lstsq(A, x**2, rcond=None)[0]
    chi2, ndf, _ = R.line_chi2(y + 0.1 * LN**2, reps, lo, hi)
    assert ndf == 7
    assert chi2 == pytest.approx(0.01 * res @ res / 1e-4, rel=0.15)


def test_verdict_rules():
    ok = {"pull_p6": [0.2, 1, 1, 1], "pull_p8": [-2.6, -2.3, -1.8, -1.4], "rel_error": [0.03] * 4,
          "coupling_combined": {"a": 0.127, "total": 0.004}}
    assert R.verdicts(ok) == {"pythia6_agrees_pythia8_above": "holds", "precision": "holds"}
    assert R.verdicts({**ok, "pull_p8": [-2.6, -1, -1, -1]})["pythia6_agrees_pythia8_above"] == "weakened"
    assert R.verdicts({**ok, "pull_p6": [2.1, 0, 0, 0]})["pythia6_agrees_pythia8_above"] == "fails"
    assert R.verdicts({**ok, "rel_error": [0.03, 0.03, 0.03, 0.06]})["precision"] == "fails"


def test_eta_bin():
    assert I.eta_bin(np.array([0.0, -0.49, 0.5, -1.2, 1.5, 1.9])).tolist() == [0, 0, 1, 2, 3, 3]


def test_mix_of_quark_and_gluon_sums():
    import e3c_qg_split as Q
    # one replica, one pT bin, one R_L bin: quarks 2 jets with sums 4 and 6, gluons 5 jets with 20, 50
    q = {"S2": np.array([[[4.0]]]), "S3": np.array([[[6.0]]]), "W": np.array([[2.0]])}
    g = {"S2": np.array([[[20.0]]]), "S3": np.array([[[50.0]]]), "W": np.array([[5.0]])}
    m = Q.mix(q, g, np.array([[0.75]]))
    assert m["S2"][0, 0, 0] == pytest.approx(0.75 * 2 + 0.25 * 4)
    assert m["S3"][0, 0, 0] == pytest.approx(0.75 * 3 + 0.25 * 10)
    # with the sample's own fraction 2/7 the mixture is the plain sum (up to the total weight)
    m = Q.mix(q, g, np.array([[2 / 7]]))
    assert m["S3"][0, 0, 0] / m["S2"][0, 0, 0] == pytest.approx(56 / 24)


def test_difference_rows_coherent_and_independent():
    import e3c_qg_split as Q
    trk = "tracking efficiency (3%)"
    a = {trk: np.array([[0.03]]), "model": np.array([[0.1], [-0.2]])}
    b = {trk: np.array([[0.02]]), "model": np.array([[0.1], [0.1]])}
    r = Q.difference_rows(a, b, independent=False)
    assert r[trk][0] == pytest.approx(0.01)
    assert r["model"][0] == pytest.approx(-0.3)        # alternatives stay paired: 0 and -0.3
    r = Q.difference_rows(a, b, independent=True)
    assert r[trk][0] == pytest.approx(np.hypot(0.03, 0.02))
    assert r["model"][0] == pytest.approx(-0.3)


def test_a_quad_is_nan_when_the_parabola_never_reaches_the_value():
    # templates q = 1 + 100 (a - a0)^2 in every pT bin: 1.01 is reached at a0 +- 0.01, 0.9 never
    al = np.array([0.1092, 0.12285, F.ALPHA0, 0.15015, 0.1638])
    ratios = np.ones((5, 4, 4, 50)) * (1 + 100 * (al - F.ALPHA0) ** 2)[:, None, None, None]
    ratios[:, 1:] *= np.array([0.999, 1.0, 1.001])[None, :, None, None]      # replicas give the errors
    C = F.Coupling(np.ones((4, 50)) / 50, al, ratios)
    got = C.a_quad(np.array([1.01, 0.9, 1.01, 0.9]))
    np.testing.assert_allclose(np.abs(got[[0, 2]] - F.ALPHA0), 0.01, rtol=1e-6)
    assert np.isnan(got[[1, 3]]).all()


def test_difference_of_two_unfoldings_keeps_the_shared_variations():
    def make(c):
        one = np.ones((4, 50))
        return F.Unfolded(c * one, c * one * np.array([0.9, 1.1])[:, None, None], one[None] * c,
                          {"s": c * 0.1 * one[None]}, {"t": c * one}, one, 3, {})
    d = F.difference(make(3.0), make(1.0))
    W = np.ones((4, 50)) / 50
    np.testing.assert_allclose(d.value(W), 2.0)
    np.testing.assert_allclose(d.replicas(W), [[1.8] * 4, [2.2] * 4])        # (3 - 1) * 0.9, 1.1
    np.testing.assert_allclose(d.rows(W)["s"], 0.2)
