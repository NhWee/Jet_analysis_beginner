"""Hand-calculated tests for the projected E3C (src/jeteec/e3c.py, docs/e3c_feasibility.md)."""

import pathlib
import sys

import awkward as ak
import numpy as np
import pytest

SRC = pathlib.Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))

from jeteec import e3c  # noqa: E402
from jeteec import matching  # noqa: E402

BINS = np.logspace(-3, 0, 51)


def _parts(rows):
    return ak.Array([[{"pt": p, "eta": e, "phi": f} for p, e, f in jet] for jet in rows])


def _bin_of(r):
    return int(np.searchsorted(BINS, r, side="right") - 1)


def test_three_particle_jet_by_hand():
    # pT 1, 2, 1 (z = 1/4, 1/2, 1/4) at eta 0, 0.02, 0.1 on a line: distances 0.02, 0.1, 0.08
    jet = _parts([[(1.0, 0.0, 0.0), (2.0, 0.02, 0.0), (1.0, 0.1, 0.0)]])
    _, h = e3c.per_jet_histograms(jet, BINS)
    z = np.array([0.25, 0.5, 0.25])
    exp = np.zeros(50)
    # distinct triple: 6 z1 z2 z3 at R_L = max = 0.1
    exp[_bin_of(0.1)] += 6 * z.prod()
    # coincident pairs: 3 z_i z_j (z_i + z_j) at dR_ij
    for (a, b), r in (((0, 1), 0.02), ((0, 2), 0.1), ((1, 2), 0.08)):
        exp[_bin_of(r)] += 3 * z[a] * z[b] * (z[a] + z[b])
    np.testing.assert_allclose(h[0], exp, atol=1e-15)
    # in-bin total = 1 - sum z^3 (the (i,i,i) terms sit at R_L = 0)
    assert h.sum() == pytest.approx(1 - np.sum(z**3))
    # without contact terms only the distinct triple remains
    _, h0 = e3c.per_jet_histograms(jet, BINS, contact=False)
    assert h0.sum() == pytest.approx(6 * z.prod())
    assert h0[0, _bin_of(0.1)] == pytest.approx(6 * z.prod())


@pytest.mark.parametrize("contact", [True, False])
def test_matches_brute_force_on_random_jets(contact):
    rng = np.random.default_rng(7)
    rows = []
    for n in (1, 2, 3, 5, 8, 8, 13):
        rows.append([(rng.exponential(5) + 0.1, rng.normal(0, 0.15), rng.normal(3.1, 0.15))
                     for _ in range(n)])                      # phi near pi: wrap matters
    parts = _parts(rows)
    _, h = e3c.per_jet_histograms(parts, BINS, contact=contact, max_elements=50)
    for k, jet in enumerate(rows):
        pt, eta, phi = np.array(jet).T if jet else (np.zeros(0),) * 3
        ref = (e3c.brute_force(pt, eta, phi, BINS, contact=contact) if len(jet) else
               np.zeros(50))
        np.testing.assert_allclose(h[k], ref, atol=1e-13, err_msg=f"jet {k}")


def test_total_weight_and_e2c_consistency():
    rng = np.random.default_rng(3)
    rows = [[(rng.exponential(5) + 0.1, rng.normal(0, 0.2), rng.normal(0, 0.2))
             for _ in range(n)] for n in (4, 9, 17)]
    parts = _parts(rows)
    np.testing.assert_allclose(e3c.total_weight(parts), 1.0)
    _, h3, h2 = e3c.per_jet_histograms(parts, BINS, with_e2c=True)
    # E2C from the same pass equals the repository's E2C
    np.testing.assert_allclose(h2, matching.per_jet_hist(parts, BINS), atol=1e-15)
    # all distances lie inside the bins here, so in-bin totals are 1 - sum z^3 and 1 - sum z^2
    for k, jet in enumerate(rows):
        z = np.array([p for p, _, _ in jet])
        z = z / z.sum()
        assert h3[k].sum() == pytest.approx(1 - np.sum(z**3))
        assert h2[k].sum() == pytest.approx(1 - np.sum(z**2))
    # distinct-triple weight formula
    _, h3d = e3c.per_jet_histograms(parts, BINS, contact=False)
    np.testing.assert_allclose(h3d.sum(1), e3c.total_weight(parts, contact=False))


def test_jet_pt_normaliser_scales_by_f_cubed():
    rows = [[(1.0, 0.0, 0.0), (2.0, 0.02, 0.0), (1.0, 0.1, 0.0)],
            [(3.0, 0.0, 0.0), (1.0, 0.3, 0.1)]]
    parts = _parts(rows)
    jet_pt = np.array([8.0, 5.0])                     # sum pT 4 and 4
    _, a3, a2 = e3c.per_jet_histograms(parts, BINS, with_e2c=True)
    _, b3, b2 = e3c.per_jet_histograms(parts, BINS, norm="jet_pt", jet_pt=jet_pt, with_e2c=True)
    f = np.array([4 / 8, 4 / 5])
    np.testing.assert_allclose(b3, a3 * f[:, None] ** 3)
    np.testing.assert_allclose(b2, a2 * f[:, None] ** 2)
    with pytest.raises(ValueError):
        e3c.per_jet_histograms(parts, BINS, norm="jet_pt")


def test_two_particle_jet_has_only_contact_terms():
    jet = _parts([[(1.0, 0.0, 0.0), (3.0, 0.05, 0.0)]])
    _, h = e3c.per_jet_histograms(jet, BINS)
    z1, z2 = 0.25, 0.75
    assert h[0, _bin_of(0.05)] == pytest.approx(3 * z1 * z2 * (z1 + z2))
    assert h.sum() == pytest.approx(3 * z1 * z2)
    _, h0 = e3c.per_jet_histograms(jet, BINS, contact=False)
    assert h0.sum() == 0


# ---------------------------------------------------------------- event-level bootstrap
def test_event_bootstrap_shares_weights_within_an_event():
    import e3c_feasibility as E

    # four jets, events (7, 7, 9, 9): one bin, H = 1 per jet, all in pT bin 0
    nr = E.NR
    h = np.zeros((4, nr), np.float32)
    h[:, 10] = 1
    jb = np.zeros(4, int)
    lv = {"x": (h, h, np.ones(4), jb, np.ones(4))}
    ev = E.event_index(np.array([[1, 7], [1, 7], [1, 9], [1, 9]]))
    assert ev.tolist() == [0, 0, 1, 1]
    acc = E.accumulate(lv, np.ones(4), seed=5, n_boot=200, event=ev)["x"]
    # per replica the weight is 2*(p0 + p1): always even, so jets of one event move together
    assert np.all(acc["W"][:, 0] % 2 == 0)
    assert acc["W"][0, 0] == 4                         # replica 0 is nominal
    jet = E.accumulate(lv, np.ones(4), seed=5, n_boot=200)["x"]
    assert np.any(jet["W"][1:, 0] % 2 == 1)            # jet bootstrap: independent per jet
    # variance of the summed weight: event bootstrap 2 x 2^2 = 8, jet bootstrap 4
    assert acc["W"][1:, 0].var() > 1.4 * jet["W"][1:, 0].var()
