"""The compiled E2C/E3C code (src/jeteec/fastresp.py) against hand values and jeteec.e3c."""

import pathlib
import sys

import awkward as ak
import numpy as np
import pytest

SRC = pathlib.Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))
sys.path.insert(0, str(pathlib.Path(__file__).parent))

pytest.importorskip("numba")
from jeteec import e3c, fastresp, matching  # noqa: E402
from test_e3c import _random_pair_of_levels  # noqa: E402

BINS = np.logspace(-3, 0, 51)


def _bin_of(r):
    return int(np.searchsorted(BINS, r, side="right") - 1)


def test_three_particles_by_hand():
    # z = 1/4, 1/2, 1/4 on a line at eta 0, 0.02, 0.1: distances 0.02, 0.1, 0.08
    jet = ak.Array([[{"pt": 1.0, "eta": 0.0, "phi": 0.0}, {"pt": 2.0, "eta": 0.02, "phi": 0.0},
                     {"pt": 1.0, "eta": 0.1, "phi": 0.0}]])
    e2, e3d, e3k = fastresp.per_jet_histograms(jet, BINS)
    exp2, expd, expk = np.zeros(50), np.zeros(50), np.zeros(50)
    expd[_bin_of(0.1)] = 6 / 32                                   # 6 z1 z2 z3 at the largest side
    for r, za, zb in ((0.02, 0.25, 0.5), (0.1, 0.25, 0.25), (0.08, 0.5, 0.25)):
        exp2[_bin_of(r)] += 2 * za * zb
        expk[_bin_of(r)] += 3 * za * zb * (za + zb)
    np.testing.assert_allclose(e2[0], exp2, atol=1e-15)
    np.testing.assert_allclose(e3d[0], expd, atol=1e-15)
    np.testing.assert_allclose(e3k[0], expk, atol=1e-15)
    assert e3d.sum() + e3k.sum() == pytest.approx(1 - (1 / 64 + 1 / 8 + 1 / 64))


def test_bin_codes_at_the_edges():
    e = np.array([0.1, 0.2, 0.4])
    assert [fastresp._code(x, e) for x in (0.05, 0.1, 0.2, 0.3, 0.4, 0.5)] == [-1, 0, 1, 1, 1, 2]


def test_equals_the_numpy_responses():
    g, r, _ = _random_pair_of_levels(11)
    n = len(g)
    rng = np.random.default_rng(1)
    gjb, rjb = rng.integers(-1, 3, n), rng.integers(-1, 2, n)
    w, grp, cat = rng.random(n), rng.integers(0, 4, n), rng.integers(0, 2, n)
    a2 = matching.pair_response(g[gjb >= 0], r[gjb >= 0], gjb[gjb >= 0], rjb[gjb >= 0],
                                w[gjb >= 0], grp[gjb >= 0], 4, BINS, 3, 2, 0.05)
    a3 = e3c.triplet_response(g[gjb >= 0], r[gjb >= 0], gjb[gjb >= 0], rjb[gjb >= 0],
                              w[gjb >= 0], grp[gjb >= 0], 4, BINS, 3, 2, 0.05)
    s = gjb >= 0
    f = fastresp.responses(g[s], r[s], gjb[s], rjb[s], w[s], grp[s], 4, BINS, 3, 2, 0.05, cat[s], 2)
    for k in ("T", "M", "R", "Mg"):
        tot = {o: f[o][k].reshape(2, 4, *f[o][k].shape[1:]).sum(0) for o in fastresp.OBS}
        np.testing.assert_allclose(tot["e2"], a2[k], atol=1e-13)
        np.testing.assert_allclose(tot["e3d"] + tot["e3c"], a3[k], atol=1e-13)
    assert a3["M"].sum() > 0
    # categories split the jets: category 1 alone gives its half
    c = cat[s] == 1
    one = fastresp.responses(g[s][c], r[s][c], gjb[s][c], rjb[s][c], w[s][c], grp[s][c], 4, BINS, 3, 2)
    np.testing.assert_allclose(f["e3d"]["M"][4:], one["e3d"]["M"], atol=1e-15)


def test_without_contact_equals_e3c_contact_false():
    g, _, _ = _random_pair_of_levels(5)
    e2, d, k = fastresp.per_jet_histograms(g, BINS)
    _, h3, h2 = e3c.per_jet_histograms(g, BINS, with_e2c=True)
    np.testing.assert_allclose(e2, h2, atol=1e-14)
    np.testing.assert_allclose(d + k, h3, atol=1e-14)
    np.testing.assert_allclose(d, e3c.per_jet_histograms(g, BINS, contact=False)[1], atol=1e-14)
