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


# ---------------------------------------------------------------- triplet response
def _random_pair_of_levels(seed, n_jets=40):
    """GEN jets and a 'reco' version: some particles dropped, small shifts, a few fakes."""
    rng = np.random.default_rng(seed)
    g_rows, r_rows = [], []
    for _ in range(n_jets):
        n = rng.integers(1, 12)
        g = [(rng.exponential(5) + 1, rng.normal(0, 0.15), rng.normal(0, 0.15),
              float(rng.choice([-1, 1]))) for _ in range(n)]
        r = [(p * np.exp(rng.normal(0, 0.05)), e + rng.normal(0, 0.003), f + rng.normal(0, 0.003), q)
             for p, e, f, q in g if rng.random() < 0.8]
        r += [(rng.exponential(2) + 1, rng.normal(0, 0.2), rng.normal(0, 0.2), 1.0)
              for _ in range(rng.poisson(0.5))]
        g_rows.append(g), r_rows.append(r)

    def arr(rows):
        return ak.Array([[{"pt": a, "eta": b, "phi": c, "charge": d} for a, b, c, d in j]
                         for j in rows])
    return arr(g_rows), arr(r_rows), rng


def test_triplet_response_perfect_detector_is_diagonal():
    gen, _, rng = _random_pair_of_levels(1)
    n = len(gen)
    gjb = rng.integers(0, 2, n)
    res = e3c.triplet_response(gen, gen, gjb, gjb, np.ones(n), np.zeros(n, int), 1, BINS, 2, 2)
    M = res["M"][0]
    np.testing.assert_allclose(M, np.diag(np.diag(M)), atol=1e-15)
    np.testing.assert_allclose(np.diag(M), res["T"][0], atol=1e-14)
    np.testing.assert_allclose(res["R"][0], res["T"][0], atol=1e-14)
    np.testing.assert_allclose(res["Mg"][0], res["T"][0], atol=1e-14)


def test_triplet_response_matches_brute_force():
    from jeteec import matching
    gen, reco, rng = _random_pair_of_levels(2)
    n = len(gen)
    gjb = rng.integers(-1, 2, n)       # -1: outside the gen bins
    rjb = rng.integers(-1, 2, n)
    w = rng.uniform(0.5, 2, n)
    grp = rng.integers(0, 2, n)
    res = e3c.triplet_response(gen, reco, gjb, rjb, w, grp, 2, BINS, 2, 2, max_elements=7)
    g2r, _ = matching.match_particles(gen, reco, 0.05)
    nR = 50
    T, Mx, R, Mg = (np.zeros((2, 100)), np.zeros((2, 100, 100)), np.zeros((2, 100)),
                    np.zeros((2, 100)))
    off = 0
    roff = 0
    for k in range(n):
        g = np.array([[p["pt"], p["eta"], p["phi"]] for p in gen[k].tolist()]).reshape(-1, 3)
        r = np.array([[p["pt"], p["eta"], p["phi"]] for p in reco[k].tolist()]).reshape(-1, 3)
        part = g2r[off:off + len(g)] - roff
        zg = g[:, 0] / g[:, 0].sum() if len(g) else g[:, 0]
        zr = r[:, 0] / r[:, 0].sum() if len(r) else r[:, 0]

        def d(x, a, b):
            dp = (x[a, 2] - x[b, 2] + np.pi) % (2 * np.pi) - np.pi
            return np.hypot(x[a, 1] - x[b, 1], dp)
        ix = list(range(len(g)))
        for a in ix:                                   # all ordered gen triples
            for b in ix:
                for c in ix:
                    Rg = max(d(g, a, b), d(g, a, c), d(g, b, c))
                    gb = int(np.searchsorted(BINS, Rg, side="right") - 1)
                    if gjb[k] < 0 or not 0 <= gb < nR:
                        continue
                    wg = zg[a] * zg[b] * zg[c]
                    T[grp[k], gjb[k] * nR + gb] += w[k] * wg
                    if min(part[a], part[b], part[c]) < 0:
                        continue
                    Mg[grp[k], gjb[k] * nR + gb] += w[k] * wg
                    pa, pb, pc = part[a], part[b], part[c]
                    Rr = max(d(r, pa, pb), d(r, pa, pc), d(r, pb, pc))
                    rb = int(np.searchsorted(BINS, Rr, side="right") - 1)
                    if rjb[k] >= 0 and 0 <= rb < nR:
                        Mx[grp[k], rjb[k] * nR + rb, gjb[k] * nR + gb] += w[k] * zr[pa] * zr[pb] * zr[pc]
        jr = list(range(len(r)))
        for a in jr:
            for b in jr:
                for c in jr:
                    Rr = max(d(r, a, b), d(r, a, c), d(r, b, c))
                    rb = int(np.searchsorted(BINS, Rr, side="right") - 1)
                    if rjb[k] >= 0 and 0 <= rb < nR:
                        R[grp[k], rjb[k] * nR + rb] += w[k] * zr[a] * zr[b] * zr[c]
        off += len(g)
        roff += len(r)
    for key, ref in (("T", T), ("M", Mx), ("R", R), ("Mg", Mg)):
        np.testing.assert_allclose(res[key], ref, atol=1e-13, err_msg=key)
