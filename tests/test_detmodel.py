"""Hand-calculated tests for the simplified detector model src/jeteec/detmodel.py (docs/mod_unfolding_followups.md)."""

import pathlib
import sys

import awkward as ak
import numpy as np
import pytest

SRC = pathlib.Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))

from jeteec import detmodel as dm  # noqa: E402


def _parts(rows):
    """rows: list of jets, each a list of (pt, eta, phi, charge)."""
    return ak.Array([[{"pt": p, "eta": e, "phi": f, "charge": q} for p, e, f, q in jet]
                     for jet in rows])


# ---------------------------------------------------------------- detmodel
def test_nearest_neighbour_dr():
    p = _parts([[(5, 0.0, 0.0, 1), (5, 0.01, 0.0, -1), (5, 0.03, 0.0, 1)], [(3, 0.0, 0.0, 1)]])
    np.testing.assert_allclose(dm.nearest_neighbour_dr(p), [0.01, 0.01, 0.02, dm.NO_NEIGHBOUR])


def test_track_environment_density():
    # four particles on a line at eta 0, 0.004, 0.008, 0.05: within dR < 0.01 the first three
    # see each other (0.008 apart at most), the fourth sees nobody
    p = _parts([[(5, 0.0, 0.0, 1), (5, 0.004, 0.0, 1), (5, 0.008, 0.0, 1), (5, 0.05, 0.0, 1)]])
    nn, dens = dm.track_environment(p)
    np.testing.assert_allclose(nn, [0.004, 0.004, 0.004, 0.042])
    assert dens.tolist() == [2, 2, 2, 0]


def test_neighbour_direction_and_frame_round_trip():
    p = _parts([[(5, 0.0, 0.0, 1), (5, 0.003, 0.004, 1)], [(3, 1.0, 1.0, 1)]])
    _, _, u = dm.track_environment(p, with_direction=True)
    np.testing.assert_allclose(u, [[0.6, 0.8], [-0.6, -0.8], [1.0, 0.0]])
    # a shift of (0.003, 0.004) is +0.005 towards the neighbour for the first particle
    par, perp = dm.to_frame(np.array([0.003]), np.array([0.004]), u[:1])
    np.testing.assert_allclose([par[0], perp[0]], [0.005, 0.0], atol=1e-15)
    de, dp = dm.from_frame(np.array([0.001, -0.2]), np.array([0.002, 0.3]), u[:2])
    back = dm.to_frame(de, dp, u[:2])
    np.testing.assert_allclose(back, [[0.001, -0.2], [0.002, 0.3]], atol=1e-15)


def test_jet_axis_pt_weighted_and_phi_wrap():
    p = _parts([[(1, 0.0, 0.0, 1), (3, 0.4, 0.0, 1)],
                [(2, 0.0, np.pi - 0.1, 1), (2, 0.0, -np.pi + 0.1, 1)]])
    eta, phi = dm.jet_axis(p)
    np.testing.assert_allclose(eta, [0.3, 0.0], atol=1e-12)
    assert phi[0] == pytest.approx(0.0)
    assert abs(phi[1]) == pytest.approx(np.pi)


def _perfect_measurement():
    gen = _parts([[(10, 0.0, 0.0, 1), (5, 0.1, 0.1, -1), (2, -0.1, 0.05, 1)]] * 20)
    return gen, dm.measure(gen, gen, np.zeros(20, int), np.ones(20), 2,
                           np.random.default_rng(1))


def test_measure_identical_reco_gives_unit_efficiency_zero_residual_no_fake():
    _, m = _perfect_measurement()
    assert m["eff_num"].sum() == pytest.approx(60.0)
    np.testing.assert_allclose(m["eff_num"], m["eff_den"])
    np.testing.assert_allclose(m["pool_res"], 0.0)
    assert m["fake_n"].sum() == 0.0
    assert m["jet_sum"].tolist() == [20.0, 0.0]


def test_measure_counts_unmatched_reco_as_fake():
    gen = _parts([[(10, 0.0, 0.0, 1)]] * 4)
    reco = _parts([[(10, 0.0, 0.0, 1), (5, 0.3, 0.0, -1)]] * 4)     # one extra track per jet
    m = dm.measure(gen, reco, np.zeros(4, int), np.full(4, 0.5), 1, np.random.default_rng(1))
    assert m["fake_n"][0] / m["jet_sum"][0] == pytest.approx(1.0)
    # recorded fake: pT 5, host pT 10, offset (0.3, 0) from host and from the axis
    np.testing.assert_allclose(m["fake_rec"][0], [5, 10, 0.3, 0.0, 0.3, 0.3, 0.0])


def test_efficiency_table_fallback_to_coarser_cell():
    shape = (len(dm.PT_EDGES) - 1, len(dm.NN_EDGES) - 1, len(dm.DENS_EDGES) - 1, 2)
    num, den, cnt = np.zeros(shape), np.zeros(shape), np.zeros(shape)
    # pT bin 0, dR_nn bin 0: density 0 / jet 0 has 100 particles at eps 0.8; density 0 / jet 1
    # has 10 at eps 0.2 (too few, falls back to the jet-summed (100*0.8+10*0.2)/110)
    num[0, 0, 0, 0], den[0, 0, 0, 0], cnt[0, 0, 0, 0] = 80, 100, 100
    num[0, 0, 0, 1], den[0, 0, 0, 1], cnt[0, 0, 0, 1] = 2, 10, 10
    e = dm.efficiency_table({"eff_num": num, "eff_den": den, "eff_cnt": cnt}, min_count=30)
    assert e[0, 0, 0, 0] == pytest.approx(0.8)
    assert e[0, 0, 0, 1] == pytest.approx(82 / 110)
    # an empty density cell of the same (pT, dR_nn) takes the density- and jet-summed value
    assert e[0, 0, 3, 0] == pytest.approx(82 / 110)
    # an empty dR_nn cell takes the nearest filled dR_nn cell of the same pT bin
    assert e[0, 5, 0, 0] == pytest.approx(82 / 110)


def test_calibrate_step_scales_by_measured_ratio():
    gen, m = _perfect_measurement()
    model = dm.Model(m)
    model.eff[:] = 0.9
    sim = {k: v.copy() for k, v in m.items()}
    meas = {k: v.copy() for k, v in m.items()}
    meas["eff_num"] = meas["eff_num"] * 0.5          # model output "measures" 0.5, SIM 1.0
    sim["fake_n"] = np.array([10.0, 0.0])
    meas["fake_n"] = np.array([5.0, 0.0])
    model.fake_rate[:] = 0.3
    dm.calibrate_step(model, sim, meas, min_count=1)
    filled = m["eff_cnt"] >= 1
    np.testing.assert_allclose(model.eff[filled], 1.0)     # 0.9 * 2 clipped at 1
    np.testing.assert_allclose(model.eff[~filled], 0.9)
    assert model.fake_rate.tolist() == pytest.approx([0.6, 0.3])


def test_model_identity_and_zero_efficiency():
    gen, m = _perfect_measurement()
    model = dm.Model(m)
    out = model.apply(gen, np.zeros(20, int), np.random.default_rng(2))
    for f in ("pt", "eta", "phi", "charge"):
        np.testing.assert_allclose(ak.to_numpy(ak.flatten(out[f])),
                                   ak.to_numpy(ak.flatten(gen[f])), atol=1e-12)
    dead = dm.Model(m, eff_override=np.zeros_like(model.eff))
    assert ak.sum(ak.num(dead.apply(gen, np.zeros(20, int), np.random.default_rng(2)))) == 0


def test_model_drops_particles_below_gen_threshold():
    gen = _parts([[(10, 0.0, 0.0, 1), (0.4, 0.2, 0.0, 1)]])
    _, m = _perfect_measurement()
    out = dm.Model(m).apply(gen, np.zeros(1, int), np.random.default_rng(0))
    assert ak.to_list(out.pt) == [[10.0]]


def test_sample_residuals_follows_weights():
    _, m = _perfect_measurement()
    model = dm.Model(m)
    b = int(model.pool_bin[0])
    lo, hi = model.bin_lo[b], model.bin_hi[b]
    model.pool_res[lo:hi] = 0.0
    model.pool_res[lo] = [0.1, 0.2, 0.3]
    model.pool_w[lo:hi] = 0.0
    model.pool_w[lo] = 1.0
    r = model.sample_residuals(np.full(50, b), np.random.default_rng(3))
    np.testing.assert_allclose(r, np.tile([0.1, 0.2, 0.3], (50, 1)))


def test_model_fakes_follow_rate_and_far_offset():
    gen = _parts([[(10, 0.0, 0.0, 1)]] * 4)
    reco = _parts([[(10, 0.0, 0.0, 1), (5, 0.3, 0.0, -1)]] * 4)
    m = dm.measure(gen, reco, np.zeros(4, int), np.ones(4), 1, np.random.default_rng(1))
    model = dm.Model(m)
    model.fake_rate[:] = 0.0
    out = model.apply(gen, np.zeros(4, int), np.random.default_rng(5))
    assert ak.to_list(ak.num(out)) == [1, 1, 1, 1]
    # with a huge rate every jet gets fakes, all at the recorded offset (0.3, 0) from the
    # axis because the recorded host distance 0.3 > NEAR_DR
    model.fake_rate[:] = 50.0
    out = model.apply(gen, np.zeros(4, int), np.random.default_rng(5))
    fe = ak.to_numpy(ak.flatten(out.eta[out.pt == 5]))
    assert len(fe) > 100
    np.testing.assert_allclose(fe, 0.3)
    # jets outside the jet binning get no fakes
    out = model.apply(gen, np.full(4, -1), np.random.default_rng(5))
    assert ak.to_list(ak.num(out)) == [1, 1, 1, 1]
