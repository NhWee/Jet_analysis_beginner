"""Extract the charged particles of every MOD SIM jet once, for the generator/detector studies.

``unfold_mod.py`` turns each SIM file into histograms straight away. The studies of
docs/mod_unfolding_followups.md need the particles themselves (other thresholds, quark/gluon tags,
a detector model fitted to gen <-> reco), so this script stores, per SIM file:

* per jet: reco JEC-corrected pT, matched GEN-jet pT, weight, hard-parton PDG id (``hard_pid``,
  0 = no parton associated), the same random sub-sample index as ``unfold_mod.py``, and the
  event key (fn, rn, lbn, evn) for event-level resampling;
* per jet, for the quark/gluon splits of docs/e3c_followups.md: the jet pseudorapidity (reco
  ``jet_eta``, GEN ``gen_eta``) and ``rank`` (0 = highest corrected pT of the event's stored jets,
  1 = second), from all jets of the file, before the selection;
* charged GEN particles of the matched GEN jet, all pT (pT, eta, phi, charge, flat);
* charged reco PFCs after CHS, all pT (pT, eta, phi, charge, flat).

With ``--data-files N`` the first N data files are stored too (reco JEC-corrected pT, weight,
charged PFCs after CHS; docs/e3c_feasibility.md needs the particles for the E3C).

Rapidity is converted to pseudorapidity exactly as in ``unfold_mod.mod_to_particles``.
Only jets with a matched GEN jet are kept (as in the response of unfold_mod.py).

Usage:
  python src/sim_particles.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
      SIM1400:2 SIM1800:2 --workers 4
Output: data/interim/sim_particles/<file>.npz (not committed).
"""

from __future__ import annotations

import argparse
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import awkward as ak
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

from analyze_mod import SELECTION  # noqa: E402
from analyze_mod_sim import _sim_files  # noqa: E402
from unfold_mod import N_GROUPS, _seed, mod_to_particles  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
CACHE = REPO / "data" / "interim" / "sim_particles"


def _flat(p, prefix):
    return {f"{prefix}_n": ak.to_numpy(ak.num(p)).astype(np.int32),
            **{f"{prefix}_{k}": ak.to_numpy(ak.flatten(p[k])).astype(np.float32)
               for k in ("pt", "eta", "phi", "charge")}}


def event_key(ds):
    """Per-jet event identifier (fn, rn, lbn, evn) of a MODDataset, int64 (n_jets, 4).

    Jets with the same key come from the same event (MOD stores up to two jets per event);
    the event-level bootstrap of e3c_feasibility.py resamples events with this key.
    """
    cols = list(ds.jets_i_cols)
    return np.asarray(ds.jets_i[:, [cols.index(c) for c in ("fn", "rn", "lbn", "evn")]], np.int64)


def jet_rank(key, pt):
    """0 for the highest-pT jet of each event, 1 for the next, ... (ties: input order).

    ``key``: event key per jet, (n,) or (n, k); ``pt``: the pT that orders the jets.
    """
    key = np.asarray(key)
    key = key[:, None] if key.ndim == 1 else key
    ev = np.unique(key, axis=0, return_inverse=True)[1].ravel()
    order = np.lexsort((np.arange(len(ev)), -np.asarray(pt, float), ev))
    first = np.r_[True, ev[order][1:] != ev[order][:-1]] if len(ev) else np.zeros(0, bool)
    start = np.maximum.accumulate(np.where(first, np.arange(len(ev)), 0))
    out = np.empty(len(ev), np.int64)
    out[order] = np.arange(len(ev)) - start
    return out


def selected_rank(path, ds):
    """Rank of the selected jets of ``ds`` among all jets of the same event in the file.

    MOD stores the two hardest jets of an event above 375 GeV. A jet whose partner is missing or
    fails the selection keeps the rank it has in the file (a lone jet is rank 0).
    """
    import energyflow as ef

    full = ef.mod.MODDataset(str(path), store_pfcs=False, store_gens=False)
    kf, pf = event_key(full), np.asarray(full.corr_jet_pts, float)
    table = {(*k, p): r for k, p, r in zip(map(tuple, kf.tolist()), pf.tolist(),
                                           jet_rank(kf, pf).tolist())}
    return np.array([table[(*k, p)] for k, p in zip(map(tuple, event_key(ds).tolist()),
                                                    np.asarray(ds.corr_jet_pts, float).tolist())],
                    np.int8)


def process(path: str) -> str:
    import energyflow as ef

    path = pathlib.Path(path)
    out = CACHE / (path.stem + ".npz")
    if out.exists():
        return str(out)
    CACHE.mkdir(parents=True, exist_ok=True)
    ds = ef.mod.MODDataset(str(path), SELECTION, store_gens=True)
    gen_pt = np.asarray(ds.gen_jet_pts, float)
    gens = list(ds.gens)
    matched = (gen_pt > 0) & np.array([len(g) > 0 for g in gens])
    # same sub-sample assignment as unfold_mod.process_file (drawn over all selected jets)
    grp = np.random.default_rng(_seed(path, "groups")).integers(0, N_GROUPS, len(gen_pt))
    cols = list(ds.jets_i_cols)
    hard = np.asarray(ds.jets_i[:, cols.index("hard_pid")], np.int64)
    idx = np.nonzero(matched)[0]
    pfcs = list(ds.pfcs)
    g = mod_to_particles([gens[i] for i in idx], chs=False, charged_only=True)
    r = mod_to_particles([pfcs[i] for i in idx], charged_only=True)
    np.savez(out, orig_total_weight=float(ds._orig_total_weight),
             corr_pt=np.asarray(ds.corr_jet_pts, float)[idx], gen_pt=gen_pt[idx],
             weight=np.asarray(ds.weights, float)[idx], group=grp[idx], hard_pid=hard[idx],
             event_key=event_key(ds)[idx], rank=selected_rank(path, ds)[idx],
             jet_eta=np.asarray(ds.jet_etas, float)[idx],
             gen_eta=np.asarray(ds.gen_jet_etas, float)[idx],
             **_flat(g, "g"), **_flat(r, "r"))
    return str(out)


def process_data(path: str) -> str:
    """Data file: reco JEC-corrected jet pT, weight and charged PFCs after CHS (all pT)."""
    import energyflow as ef

    path = pathlib.Path(path)
    out = CACHE / (path.stem + ".npz")
    if out.exists():
        return str(out)
    CACHE.mkdir(parents=True, exist_ok=True)
    ds = ef.mod.MODDataset(str(path), SELECTION, store_gens=False)
    r = mod_to_particles(list(ds.pfcs), charged_only=True)
    np.savez(out, corr_pt=np.asarray(ds.corr_jet_pts, float), event_key=event_key(ds),
             rank=selected_rank(path, ds), jet_eta=np.asarray(ds.jet_etas, float),
             weight=np.asarray(ds.weights, float), **_flat(r, "r"))
    return str(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", nargs="*", default=[])
    ap.add_argument("--data-files", type=int, default=0,
                    help="also extract the first N data files (reco only)")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    from unfold_mod import _data_files
    files = [str(f) for _, f in _sim_files(args.files)]
    data = [str(f) for f in _data_files(args.data_files)] if args.data_files else []
    with ProcessPoolExecutor(args.workers) as ex:
        for c in ex.map(process, files):
            print(c, flush=True)
        for c in ex.map(process_data, data):
            print(c, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
