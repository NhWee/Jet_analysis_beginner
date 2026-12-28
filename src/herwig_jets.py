"""Herwig 7 jets in the format of pythia_jets.py (docs/e3c_followups.md, part D: a cluster-hadronisation test).

Same process, beam energy, bias, particle selection, jet clustering, jet selection and flavour tag as
pythia_jets.py; the jet selection is that module's own function. Everything else is the default tune of
Herwig (angular-ordered shower, cluster hadronisation, its own underlying event and PDF sets). Extra lines
for the Herwig input file go in ``--set`` (e.g. "set /Herwig/Shower/AlphaQCDFSR:AlphaIn 0.1").

Herwig is a separate installation (conda-forge, prefix in ``--herwig`` or $HERWIG_PREFIX), with the LHAPDF
sets CT14lo and CT14nlo in <prefix>/share/LHAPDF. See docs/e3c_followups.md, Reproduction.

Usage:
  python src/herwig_jets.py --herwig ~/hw --build                    # once per set of --set lines
  python src/herwig_jets.py --herwig ~/hw --n-events 50000 --seed 410000 --tag herwig_s410000
Parton level (no hadronisation, decays or MPI) is a build of its own, see docs/alphas_extraction.md, Reproduction.
Output: data/interim/pythia_jets/<tag>.npz (not committed).
"""

from __future__ import annotations

import argparse
import os
import pathlib
import subprocess
import sys
import tempfile
import time

import awkward as ak
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

from jeteec import jets as jets_mod  # noqa: E402
from pythia_jets import OUT, REPO, select_jets  # noqa: E402
from validate_eec_pythia import PRESETS  # noqa: E402

CARDS = pathlib.Path(__file__).parent / "herwig"
BUILD = REPO / "data" / "interim" / "herwig_build"
COLS = ("pt", "eta", "phi", "mass", "charge", "id")


def read_dump(path):
    """File of JetDump.cc -> (list of (n, 6) float arrays, weights, hard partons (events, 2, 3))."""
    raw = np.fromfile(path, dtype=np.uint8)
    pos, parts, w, hard = 0, [], [], []
    while pos < len(raw):
        head = np.frombuffer(raw, np.float64, 8, pos)
        pos += 64
        n = int(head[7])
        parts.append(np.frombuffer(raw, np.float32, 6 * n, pos).reshape(n, 6))
        pos += 24 * n
        w.append(head[0])
        hard.append(head[1:7].reshape(2, 3))
    return parts, np.array(w), np.array(hard)


def to_particles(parts):
    n = [len(p) for p in parts]
    a = np.concatenate(parts).astype(np.float64)
    c = {k: ak.unflatten(a[:, i], n) for i, k in enumerate(COLS)}
    p = jets_mod.as_particles(c["pt"], c["eta"], c["phi"], mass=c["mass"])
    return ak.with_field(p, c["charge"], "charge")


def _env(prefix):
    return {**os.environ, "PATH": f"{prefix / 'bin'}:{os.environ['PATH']}"}


def build(prefix, name, settings):
    """Compile JetDump.so and write <name>/qcd_jets.run."""
    d = BUILD / name
    d.mkdir(parents=True, exist_ok=True)
    subprocess.run(["x86_64-conda-linux-gnu-g++", "-shared", "-fPIC", "-O2", f"-I{prefix / 'include'}",
                    str(CARDS / "JetDump.cc"), "-o", str(d / "JetDump.so")], check=True, env=_env(prefix))
    card = (CARDS / "qcd_jets.in").read_text().replace("# EXTRA", "\n".join(settings))
    (d / "qcd_jets.in").write_text(card)
    r = subprocess.run(["Herwig", "read", "-L", str(d), "-I", str(prefix / "share" / "Herwig"), "qcd_jets.in"],
                       cwd=d, env=_env(prefix), capture_output=True, text=True)
    if r.returncode or "Error" in r.stdout + r.stderr or not (d / "qcd_jets.run").exists():
        raise SystemExit(f"Herwig read failed:\n{r.stdout}\n{r.stderr}")
    (d / "settings.txt").write_text("\n".join(settings))
    return d


def generate(prefix, name, n_events, seed):
    d = BUILD / name
    with tempfile.TemporaryDirectory(dir=d) as t:
        r = subprocess.run(["Herwig", "run", "-L", str(d), "-N", str(n_events), "-s", str(seed),
                            str(d / "qcd_jets.run")], cwd=t, env=_env(prefix), capture_output=True, text=True)
        files = list(pathlib.Path(t).glob("*.jets"))
        if r.returncode or len(files) != 1:
            raise SystemExit(f"Herwig run failed:\n{r.stdout[-3000:]}\n{r.stderr[-3000:]}")
        parts, w, hard = read_dump(files[0])
    if len(parts) != n_events:
        print(f"  warning: {len(parts)} of {n_events} events written", flush=True)
    return to_particles(parts), w / w.mean(), hard


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--herwig", type=pathlib.Path, default=os.environ.get("HERWIG_PREFIX"))
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--name", default="default", help="name of the build")
    ap.add_argument("--set", nargs="*", default=[], help="extra Herwig input lines (with --build)")
    ap.add_argument("--n-events", type=int, default=50000)
    ap.add_argument("--seed", type=int)
    ap.add_argument("--tag")
    ap.add_argument("--block", type=int, default=10000)
    ap.add_argument("--jet-pt-min", type=float, default=300.0)
    ap.add_argument("--all-particles", action="store_true", help="store neutral constituents too, as pythia_jets.py")
    args = ap.parse_args()
    if not args.herwig:
        ap.error("--herwig or $HERWIG_PREFIX is needed")
    prefix = pathlib.Path(args.herwig).resolve()
    if args.build:
        print("->", build(prefix, args.name, args.set))
        return 0
    if args.seed is None or not args.tag:
        ap.error("--seed and --tag are needed")
    cfg, t0 = PRESETS["mod2011"], time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    cols: dict = {}
    off = 0
    for b in range(0, args.n_events, args.block):       # seeds and weight normalisation per block as in pythia_jets.py
        parts, w, hard = generate(prefix, args.name, min(args.block, args.n_events - b), args.seed + b // args.block)
        jpt, jeta, jphi, jw, ev, flav, cf = select_jets(parts, w, hard, cfg, args.jet_pt_min, 0.5)
        ch = cf if args.all_particles else cf[cf.charge != 0]
        new = {"jet_pt": jpt, "jet_eta": jeta, "jet_phi": jphi, "jet_w": jw, "jet_event": ev + off, "flavour": flav,
               "n_ch": ak.to_numpy(ak.num(ch)),
               **{k: ak.to_numpy(ak.flatten(getattr(ch, k))).astype(np.float32) for k in ("pt", "eta", "phi", "charge")}}
        for k, v in new.items():
            cols.setdefault(k, []).append(v)
        off += len(parts)
        print(f"  {off} events, {sum(map(len, cols['jet_pt']))} jets ({time.time() - t0:.0f} s)", flush=True)
    settings = ["generator = Herwig", *(BUILD / args.name / "settings.txt").read_text().splitlines()]
    out = OUT / f"{args.tag}.npz"
    np.savez(out, settings=np.array(settings, dtype=str), seed=args.seed, n_events=off, jet_pt_min=args.jet_pt_min,
             all_particles=args.all_particles, **{k: np.concatenate(v) for k, v in cols.items()})
    print("->", out.relative_to(REPO))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
