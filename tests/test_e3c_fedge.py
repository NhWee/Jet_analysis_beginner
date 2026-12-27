"""Tests of the data-SIM comparison at large f (synthetic jets only)."""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import e3c_fedge as K  # noqa: E402


def jets(n, seed, jec):
    g = np.random.default_rng(seed)
    d = {"jet_pt": g.uniform(460, 520, n), "jet_eta": g.uniform(-1.9, 1.9, n), "npv": g.integers(1, 15, n),
         "weight": g.uniform(0.5, 1.5, n), "jec": np.full(n, jec)}
    d["neutral"] = g.uniform(0, 0.8, n) * d["jet_pt"]
    d["ch"] = d["jet_pt"] - d["neutral"]
    d["corr"] = d["jet_pt"] * d["jec"]
    return d


def test_components_split_every_particle_once():
    pt, pid = np.array([2, 0.5, 3, 4, 5, 6.0]), np.array([211, -211, 211, 22, 130, 11])
    c = K.components(pt, pid, np.array([0, 0, 1, 0, 0, 0]), np.array([0, 0, 0, 0, 1, 1]), 2)
    assert np.allclose([c[k] for k in ("ch", "soft", "pu", "photon", "nh")], [[2, 6], [.5, 0], [3, 0], [4, 0], [0, 5]])


def test_transplant_uses_the_jec_ratio_and_keeps_the_mean_pt():
    data, sim = jets(200000, 1, 1.06), jets(200000, 2, 1.04)
    k, dl = K.transplant(data, sim)
    assert np.allclose(k, 1.06 / 1.04)
    pt = sim["corr"] * k * (1 - dl * sim["neutral"] / sim["jet_pt"])
    assert abs(np.average(pt / sim["corr"], weights=sim["weight"]) - 1) < 1e-10


def test_npv_weight_gives_the_data_distribution():
    data, sim = jets(50000, 3, 1.04), jets(50000, 4, 1.04)
    sim["npv"] = np.minimum(sim["npv"] + 1, 14)
    keep = data["npv"] > 1
    data = {k: v[keep] for k, v in data.items()}
    w = K.npv_weight(data, sim)
    assert abs(np.average(sim["npv"], weights=w) - np.average(data["npv"], weights=data["weight"])) < 0.03


def test_edge_ratio_follows_the_jec():
    data, sim = jets(200000, 5, 1.06), jets(200000, 6, 1.0)
    data["corr"], sim["corr"] = data["jet_pt"] * 1.06, sim["jet_pt"] * 1.0
    raw, e = K.edge_ratio(data, sim, sim["corr"], sim["weight"], (0, 1.9), raw=True)
    assert abs(raw - 1) < 4 * e
    assert K.edge_ratio(data, sim, sim["corr"], sim["weight"], (0, 1.9))[0] < 0.5
    r, e = K.edge_ratio(data, sim, sim["jet_pt"] * 1.06, sim["weight"], (0, 1.9))
    assert abs(r - 1) < 4 * e
