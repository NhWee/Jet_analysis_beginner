"""Pythia 8 jets for generator-level studies: charged constituents + hard-parton flavour, saved.

``validate_eec_pythia.py`` produces EEC tables. The follow-up studies of
docs/mod_unfolding_followups.md need the *particles* instead, so that the particle threshold, the
quark/gluon tag and a detector model can be applied afterwards without generating again:

* every selected jet is stored with its pT, eta, phi, event weight and a hard-parton tag;
* its **charged** constituents (pT, eta, phi, charge) with pT > ``--store-pt-min``
  (with ``--all-particles``: all visible constituents, neutral ones with charge 0. Needed at
  parton level, ``--set "HadronLevel:all = off"``, where gluons carry no charge; the counter
  ``n_ch`` then counts all stored constituents).

Generation and jet selection are those of the ``mod2011`` preset of validate_eec_pythia.py
(7 TeV, HardQCD:all, pTHatMin 150 GeV with bias power 4, the two hardest anti-kT R = 0.5 jets
of the visible final state with |eta| < 4, particle pT > 0.2 GeV; |eta_jet| < 1.9). The jet pT
threshold is lower (``--jet-pt-min``, default 300 GeV) so that jets which a detector moves
across 375 GeV are present.

Flavour: the outgoing partons of the 2 -> 2 hard process (``pythia.process`` entries 5 and 6).
A jet takes the PDG id of the closer one if it is within dR < ``--tag-dr`` (0.5), else 0.
21 = gluon jet, |id| 1-5 = quark jet. This is the usual "hard parton" definition; it is
ambiguous beyond leading order (radiation can swap which parton carries the jet).

Extra Pythia settings (tune variations) go in ``--set "Key = value" ...``.

Usage:
  python src/pythia_jets.py --n-events 50000 --seed 22345 --tag nominal_s22345
  python src/pythia_jets.py --n-events 50000 --seed 32345 --tag cr_off_s32345 \
      --set "ColourReconnection:reconnect = off"
Output: data/interim/pythia_jets/<tag>.npz (not committed).
"""

from __future__ import annotations

import argparse
import pathlib
import sys
import time

import awkward as ak
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

from jeteec import jets as jets_mod  # noqa: E402
from validate_eec_pythia import PRESETS, _import_pythia, _info  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
OUT = REPO / "data" / "interim" / "pythia_jets"


def tag_flavour(jet_eta, jet_phi, parton_eta, parton_phi, parton_id, max_dr=0.5):
    """PDG id of the closest hard parton within ``max_dr`` of each jet, else 0.

    All inputs are per-jet numpy arrays; ``parton_*`` have shape (n_jets, 2) (the two
    outgoing partons of the jet's event).
    """
    jet_eta, jet_phi = np.asarray(jet_eta, float), np.asarray(jet_phi, float)
    pe, pp, pid = (np.asarray(a) for a in (parton_eta, parton_phi, parton_id))
    dphi = (pp - jet_phi[:, None] + np.pi) % (2 * np.pi) - np.pi
    dr = np.hypot(pe - jet_eta[:, None], dphi)
    k = np.argmin(dr, axis=1)
    best = dr[np.arange(len(k)), k]
    return np.where(best < max_dr, pid[np.arange(len(k)), k], 0).astype(np.int64)


def generate(n_events, seed, cfg, settings=()):
    """Events -> (particles per event, event weights (mean 1), hard partons (n, 2, 3))."""
    pythia8 = _import_pythia()
    py = pythia8.Pythia("", False)
    for s in ("HardQCD:all = on", f"PhaseSpace:pTHatMin = {cfg['pthat_min']}",
              f"Beams:eCM = {cfg['ecm']}", "Random:setSeed = on", f"Random:seed = {seed}",
              "Print:quiet = on", "PhaseSpace:bias2Selection = on",
              f"PhaseSpace:bias2SelectionPow = {cfg['bias_pow']}",
              f"PhaseSpace:bias2SelectionRef = {cfg['bias_ref']}", *settings):
        if not py.readString(s):
            raise ValueError(f"Pythia did not accept {s!r}")
    if not py.init():
        raise RuntimeError("Pythia initialisation failed")
    events, weights, partons = [], [], []
    for _ in range(n_events):
        if not py.next():
            continue
        weights.append(_info(py).weight())
        partons.append([[py.process[i].eta(), py.process[i].phi(), py.process[i].id()]
                        for i in (5, 6)])
        pt, eta, phi, m, q = [], [], [], [], []
        for p in py.event:       # identical particle selection to validate_eec_pythia.generate
            if not p.isFinal() or not p.isVisible():
                continue
            if abs(p.eta()) > 4.0 or p.pT() < 0.2:
                continue
            pt.append(p.pT()), eta.append(p.eta()), phi.append(p.phi())
            m.append(p.m()), q.append(p.charge())
        events.append({"pt": pt, "eta": eta, "phi": phi, "mass": m, "charge": q})
    arr = ak.Array(events)
    w = np.asarray(weights, float)
    parts = jets_mod.as_particles(arr.pt, arr.eta, arr.phi, mass=arr.mass)
    parts = ak.with_field(parts, arr.charge, "charge")
    return parts, w / w.mean(), np.asarray(partons, float)


def select_jets(parts, w, partons, cfg, jet_pt_min, tag_dr):
    """Two hardest anti-kT jets per event, then pT > jet_pt_min and |eta| < max_abs_eta."""
    loose = jets_mod.JetConfig(algorithm="antikt", R=cfg["R"], min_pt=20.0, max_abs_eta=99.0)
    jets, const = jets_mod.cluster(parts, loose)
    jets, const = jets_mod.leading(jets, const, cfg["leading"])
    keep = (jets.pt > jet_pt_min) & (abs(jets.eta) < cfg["max_abs_eta"])
    jets, const = jets[keep], const[keep]
    nj = ak.to_numpy(ak.num(jets))
    ev = np.repeat(np.arange(len(nj)), nj)
    jf, cf = ak.flatten(jets), ak.flatten(const, axis=1)
    jpt, jeta, jphi = (ak.to_numpy(getattr(jf, k)).astype(float) for k in ("pt", "eta", "phi"))
    flav = tag_flavour(jeta, jphi, partons[ev, :, 0], partons[ev, :, 1], partons[ev, :, 2],
                       tag_dr)
    return jpt, jeta, jphi, w[ev], ev, flav, cf


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-events", type=int, default=50000)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--jet-pt-min", type=float, default=300.0)
    ap.add_argument("--store-pt-min", type=float, default=0.0,
                    help="store charged constituents above this pT [GeV]")
    ap.add_argument("--tag-dr", type=float, default=0.5)
    ap.add_argument("--all-particles", action="store_true",
                    help="store neutral constituents too (charge 0), e.g. for parton level")
    ap.add_argument("--set", nargs="*", default=[], help="extra Pythia settings")
    ap.add_argument("--block", type=int, default=10000, help="events per generation block")
    args = ap.parse_args()
    cfg = PRESETS["mod2011"]
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    cols: dict = {k: [] for k in ("jet_pt", "jet_eta", "jet_phi", "jet_w", "jet_event", "flavour",
                                   "n_ch", "pt", "eta", "phi", "charge")}
    n_done, ev_off = 0, 0
    # blocks with seeds seed, seed+1, ... bound the memory; weights are normalised per block
    # (mean 1), which is harmless because every block has the same size and settings
    for b in range(0, args.n_events, args.block):
        n = min(args.block, args.n_events - b)
        parts, w, partons = generate(n, args.seed + b // args.block, cfg, args.set)
        jpt, jeta, jphi, jw, ev, flav, cf = select_jets(parts, w, partons, cfg, args.jet_pt_min,
                                                         args.tag_dr)
        keep = cf.pt > args.store_pt_min
        if not args.all_particles:
            keep = keep & (cf.charge != 0)
        ch = cf[keep]
        cols["jet_pt"].append(jpt), cols["jet_eta"].append(jeta), cols["jet_phi"].append(jphi)
        cols["jet_w"].append(jw), cols["jet_event"].append(ev + ev_off)
        cols["flavour"].append(flav), cols["n_ch"].append(ak.to_numpy(ak.num(ch)))
        for k in ("pt", "eta", "phi", "charge"):
            cols[k].append(ak.to_numpy(ak.flatten(getattr(ch, k))).astype(np.float32))
        ev_off += len(parts)
        n_done += n
        print(f"  {n_done} events, {sum(len(x) for x in cols['jet_pt'])} jets "
              f"({time.time() - t0:.0f} s)", flush=True)
    out = OUT / f"{args.tag}.npz"
    np.savez(out, settings=np.array(args.set, dtype=str), seed=args.seed,
             n_events=args.n_events, jet_pt_min=args.jet_pt_min,
             all_particles=args.all_particles,
             **{k: np.concatenate(v) for k, v in cols.items()})
    fl = np.concatenate(cols["flavour"])
    jw = np.concatenate(cols["jet_w"])
    print(f"-> {out.relative_to(REPO)}; gluon-tagged weight fraction "
          f"{jw[fl == 21].sum() / jw.sum():.3f}, untagged {jw[fl == 0].sum() / jw.sum():.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
