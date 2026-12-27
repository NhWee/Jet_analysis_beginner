"""Tests of the JEC variation used for the E3C/E2C slope (numbers and synthetic jets only)."""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import e3c_jecslope as J  # noqa: E402
import unfold_mod as U  # noqa: E402


def test_neutral_pt_raises_charged_jets_and_lowers_neutral_ones():
    k, share = 1.013, np.array([0.0, 0.4, 0.8])
    pt = J.neutral_pt(500.0, k, (1 - 1 / k) / 0.4, share)
    assert np.isclose(pt[0], 500 * k) and np.isclose(pt[1], 500) and pt[2] < 500


def test_data_hist_sees_the_scaled_pt():
    c = np.array([(a + b) / 2 for a, b in zip(U.RECO_JET_EDGES[:-1], U.RECO_JET_EDGES[1:])][:2])
    D = {"corr_pt": c, "weight": np.ones(2), "H_2": np.ones((2, U.NR))}
    a = U.data_hist(D, "2")
    b = U.data_hist({**D, "corr_pt": np.array([c[1], c[1]])}, "2").reshape(U.N_RECO_JET, U.NR)
    assert a.sum() == b.sum() and np.all(b[0] == 0) and np.all(b[1] == 2)
