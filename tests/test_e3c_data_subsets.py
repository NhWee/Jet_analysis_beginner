"""Hand-calculated tests of the paired data-subset bootstrap (src/e3c_data_subsets.py)."""

import pathlib
import sys

import numpy as np
import pytest

SRC = pathlib.Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC))


def test_subset_hists_by_hand():
    import e3c_data_subsets as DS
    import unfold_mod as U

    nr = U.NR
    # three jets: file 0 (pT 400, bin 0), file 1 (pT 500, bin 1) and file 1 (pT 400, bin 0);
    # jets 0 and 1 share event 0 (as MOD stores two jets per event), jet 2 is event 1
    H2 = np.zeros((3, nr)); H3 = np.zeros((3, nr))
    H2[:, 10] = [1.0, 2.0, 3.0]; H3[:, 10] = [10.0, 20.0, 30.0]
    D = {"corr_pt": np.array([400.0, 500.0, 400.0]), "weight": np.array([1.0, 2.0, 0.5]),
         "event": np.array([0, 0, 1]), "H_2": H2, "H_3": H3}
    fidx = np.array([0, 1, 1])
    h2, h3 = DS.subset_hists(D, fidx, [1])
    h2 = h2.reshape(U.N_RECO_JET, nr)
    assert h2[0, 10] == pytest.approx(0.5 * 3) and h2[1, 10] == pytest.approx(2 * 2)
    h2a, _ = DS.subset_hists(D, fidx, [0, 1])
    assert h2a.reshape(U.N_RECO_JET, nr)[0, 10] == pytest.approx(1 + 1.5)
    # replica weights per event: event 0 -> 2, event 1 -> 0. Jet 0 (file 0) gets 2 in every
    # subset that contains it: the replicas of nested subsets are paired
    pw = np.array([[2, 0]])
    b_all, _ = DS.subset_hists(D, fidx, [0, 1], pw)
    b_0, _ = DS.subset_hists(D, fidx, [0], pw)
    assert b_all.reshape(1, U.N_RECO_JET, nr)[0, 0, 10] == pytest.approx(2 * 1)
    assert b_all.reshape(1, U.N_RECO_JET, nr)[0, 1, 10] == pytest.approx(2 * 2 * 2)
    assert b_0.reshape(1, U.N_RECO_JET, nr)[0, 0, 10] == pytest.approx(2 * 1)


def test_paired_difference():
    import e3c_data_subsets as DS
    a = np.array([1.0, 2.0, 4.0, 3.0])
    b = np.array([0.5, 1.0, 3.0, 2.0])     # replicas move together: difference 1, 1, 1
    d, e = DS.paired_difference(a, b)
    assert d == 0.5 and e == pytest.approx(0.0)
