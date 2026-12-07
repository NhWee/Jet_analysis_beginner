"""Hand-calculated tests for the generator-level half-rise study: src/pythia_jets.py (flavour tag) and
src/halfrise_study.py (thresholds, quark/gluon mixture)."""

import pathlib
import sys

import numpy as np
import pytest

SRC = pathlib.Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))


# ---------------------------------------------------------------- pythia_jets / halfrise_study
def test_tag_flavour_closest_parton_within_dr():
    pytest.importorskip("fastjet")
    from pythia_jets import tag_flavour
    jet_eta = np.array([0.0, 1.0, 0.0])
    jet_phi = np.array([0.0, 0.0, 3.1])
    # partons: (21 at (0.1, 0)), (2 at (1.0, 0.2)) for every jet's event
    pe = np.array([[0.1, 1.0]] * 3)
    pp = np.array([[0.0, 0.2]] * 3)
    pid = np.array([[21, 2]] * 3)
    # jet 0: dR 0.1 to gluon, 1.02 to quark -> 21; jet 1: dR 0.9 / 0.2 -> 2;
    # jet 2 at phi 3.1: both partons > 0.5 away -> 0
    assert tag_flavour(jet_eta, jet_phi, pe, pp, pid, 0.5).tolist() == [21, 2, 0]


def test_tag_flavour_wraps_phi():
    pytest.importorskip("fastjet")
    from pythia_jets import tag_flavour
    # jet at phi = pi - 0.05, parton at -pi + 0.05: dR = 0.1 across the wrap
    out = tag_flavour([0.0], [np.pi - 0.05], [[0.0, 3.0]], [[-np.pi + 0.05, 0.0]], [[1, 21]])
    assert out.tolist() == [1]


def test_threshold_keep_fixed_and_proportional():
    from halfrise_study import threshold_keep
    pt = np.array([0.9, 1.1, 1.9, 2.1])
    jet = np.array([409.0, 409.0, 818.0, 818.0])
    assert threshold_keep(pt, jet, 1.0, 0.0).tolist() == [False, True, True, True]
    # pT > pT_jet/409: 1 GeV in the 409 GeV jet, 2 GeV in the 818 GeV jet
    assert threshold_keep(pt, jet, 0.0, 1 / 409).tolist() == [False, True, False, True]


def test_flavour_class():
    from halfrise_study import flavour_class
    assert flavour_class([1, -5, 6, 21, 0, 22]).tolist() == [0, 0, 0, 1, 2, 2]


def test_mixture_uses_mean_per_jet_histograms():
    from halfrise_study import mixture
    H = np.array([[2.0, 4.0], [6.0, 0.0], [100.0, 100.0]])     # quark, gluon, other (ignored)
    W = np.array([2.0, 3.0, 1.0])
    # means: quark (1, 2), gluon (2, 0); 25% quark: 0.25*(1,2) + 0.75*(2,0) = (1.75, 0.5)
    np.testing.assert_allclose(mixture(H, W, (0.25, 0.75)), [1.75, 0.5])


def test_half_rise_independent_of_normalisation():
    from halfrise_study import CENTRES, half_rise
    h = np.exp(-0.5 * (np.log(CENTRES / 0.01)) ** 2)
    assert half_rise(h, 400.0) == pytest.approx(half_rise(7.3 * h, 400.0))
    assert np.isnan(half_rise(np.zeros_like(h), 400.0))
