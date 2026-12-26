"""Hand-made input for src/herwig_jets.py; Herwig itself is not needed."""

import pathlib
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

pytest.importorskip("fastjet")
import herwig_jets as H  # noqa: E402
from pythia_jets import select_jets  # noqa: E402
from validate_eec_pythia import PRESETS  # noqa: E402


def _event(f, w, hard, rows):
    f.write(np.array([w, *hard, len(rows)], np.float64).tobytes())
    f.write(np.array(rows, np.float32).tobytes())


def test_dump_is_read_and_clustered(tmp_path):
    # event 1: a 400 GeV jet of a charged (300) and a neutral (100) particle at phi = 0, gluon,
    # and a 350 GeV jet at phi = 3, up quark; event 2 is empty of particles
    p = tmp_path / "x.jets"
    with open(p, "wb") as f:
        _event(f, 0.5, [0.1, 0.0, 21, -0.1, 3.0, 2],
               [[300, 0, 0, 0, 1, 211], [100, 0, 0, 0, 0, 22], [350, 0, 3, 0, -1, -211]])
        _event(f, 2.0, [0, 0, 1, 0, 3, 1], [])
    parts, w, hard = H.read_dump(p)
    assert [len(x) for x in parts] == [3, 0]
    assert w.tolist() == [0.5, 2.0]
    assert hard[0].tolist() == [[0.1, 0.0, 21], [-0.1, 3.0, 2]]
    jpt, _, _, jw, ev, flav, const = select_jets(H.to_particles(parts), w, hard, PRESETS["mod2011"], 300.0, 0.5)
    assert jpt == pytest.approx([400, 350])
    assert jw.tolist() == [0.5, 0.5] and ev.tolist() == [0, 0]
    assert flav.tolist() == [21, 2]
    assert sorted(const[0].charge.to_list()) == [0, 1]
