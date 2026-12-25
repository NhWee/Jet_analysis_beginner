"""All per-file inputs of docs/e3c_followups.md in one pass (compiled, :mod:`jeteec.fastresp`).

For every MOD SIM file, Pythia 8 run and data file this script stores what the follow-up studies need,
with the coincident (i, i, j) terms kept apart ("e3d" distinct triples, "e3c" coincident ones) and
the jets split by |eta_jet| (``ETA_EDGES``):

  resp_<variant>_<sim file>    2D (jet pT x R_L) responses; variants as unfold_e3c.py (geant, p6m) and
                               unfold_e3c_syst.py (trk, dense, jer), same random numbers;
  resp_p8m_ / resp_p8cr_<run>  Pythia 8 + simplified detector model;
  gen_<file or run>            bootstrap sums at generator level (e3c_feasibility.accumulate), all
                               jets, quark / gluon jets, |eta| intervals, leading / second jet;
  data_<file>                  per-jet reco histograms.
Responses have a leading axis ``eta bin * N_GROUPS + sub-sample``. SIM jets are put in |eta| bins by
their reco axis, Pythia 8 jets by their generated axis.

``--legacy`` also writes the caches of unfold_e3c.py and unfold_e3c_syst.py (contact terms included,
summed over |eta|), so that these scripts run unchanged and must give their documented numbers.

Usage (after sim_particles.py and response_model.py --stage model):
  python src/e3c_inputs.py --files SIM170:1 SIM300:6 SIM470:6 SIM600:5 SIM800:3 SIM1000:2 \
      SIM1400:2 SIM1800:2 --data-files 18 --p8 data/interim/pythia_jets/nominal_s22*.npz \
      --p8cr data/interim/pythia_jets/croff_s32*.npz --gen data/interim/pythia_jets/*.npz \
      --legacy --workers 3
Output: data/interim/e3c_followups/*.npz (not committed)
"""

from __future__ import annotations

import argparse
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import unfold_e3c as X  # noqa: E402
import unfold_e3c_syst as Y  # noqa: E402
import unfold_mod as U  # noqa: E402
from halfrise_study import flavour_class  # noqa: E402
from jeteec import fastresp  # noqa: E402

REPO = pathlib.Path(__file__).resolve().parents[1]
CACHE = REPO / "data" / "interim" / "e3c_followups"
ETA_EDGES = np.array([0.0, 0.5, 1.0, 1.5, 1.9])
N_ETA = len(ETA_EDGES) - 1
SIM_VARIANTS = ("geant", "p6m", "trk", "dense", "jer")
CHUNK = 10000


def eta_bin(eta):
    """|eta| interval of each jet (the last edge belongs to the last interval)."""
    b = np.searchsorted(ETA_EDGES, np.abs(eta), side="right") - 1
    return np.clip(b, 0, N_ETA - 1)


def _resp(g, r, gjb, rjb, w, grp, cat, prefix):
    acc: dict = {}
    g, r = g[g.pt > U.PT_MIN], r[r.pt > U.PT_MIN]
    for lo in range(0, len(gjb), CHUNK):
        s = slice(lo, lo + CHUNK)
        res = fastresp.responses(g[s], r[s], gjb[s], rjb[s], w[s], grp[s], U.N_GROUPS, U.BINS,
                                 U.N_GEN_JET, U.N_RECO_JET, U.MAX_DR, cat[s], N_ETA)
        X._add(acc, {f"{o}_{prefix}_{k}": a for o, d in res.items() for k, a in d.items()})
    return acc


def _save(path, **kw):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name("tmp_" + path.name)
    np.savez_compressed(tmp, **kw)
    tmp.rename(path)


def no_eta(a):
    """(n_eta * N_GROUPS, ...) -> (N_GROUPS, ...)."""
    return a.reshape(N_ETA, U.N_GROUPS, *a.shape[1:]).sum(0)


def legacy(acc):
    """Keys and sums of unfold_e3c.py: e3 = e3d + e3c, no |eta| split."""
    out = {k: no_eta(a) for k, a in acc.items() if k.startswith("e2_")}
    for k in acc:
        if k.startswith("e3d_"):
            out["e3_" + k[4:]] = no_eta(acc[k] + acc["e3c_" + k[4:]])
    return out


def sim_file(args):
    path, want_legacy = args
    name = pathlib.Path(path).name
    paths = {v: CACHE / f"resp_{v}_{name}" for v in SIM_VARIANTS}
    leg = {k: X.CACHE / f"{k}_{name}" for k in ("sim", "syst")}
    if all(p.exists() for p in paths.values()) and (not want_legacy
                                                    or all(p.exists() for p in leg.values())):
        return name
    d = np.load(path)
    g = E._parts(d["g_n"], d["g_pt"], d["g_eta"], d["g_phi"], d["g_charge"])
    r = E._parts(d["r_n"], d["r_pt"], d["r_eta"], d["r_phi"], d["r_charge"])
    gpt, cpt, w, grp = d["gen_pt"], d["corr_pt"], d["weight"], d["group"]
    otw = float(d["orig_total_weight"])
    cat = eta_bin(d["jet_eta"])
    gjb, rjb = U.jet_bin(gpt, U.GEN_JET_EDGES), U.jet_bin(cpt, U.RECO_JET_EDGES)
    _, model = E.load_model()
    r1 = r[r.pt > U.PT_MIN]
    L: dict = {"sim": {}, "syst": {}}
    for v in SIM_VARIANTS:                      # random numbers exactly as in the legacy scripts
        rj = rjb
        if v == "geant":
            rr = r
        elif v == "p6m":
            rr = E._apply_model(model, g, gjb, np.random.default_rng(E._seed(name, "e3c-model")))
        elif v == "trk":
            rr = Y.drop_tracks(r1, Y.TRACK_DROP, np.random.default_rng(E._seed(name, "e3c-trk")))
        elif v == "dense":
            rr = Y.drop_tracks(r1, Y.TRACK_DROP, np.random.default_rng(E._seed(name, "e3c-dense")),
                               dense_dr=Y.DENSE_DR)
        else:
            rr, rj = r, U.jet_bin(gpt + U.JER_WIDEN * (cpt - gpt), U.RECO_JET_EDGES)
        acc = _resp(g, rr, gjb, rj, w, grp, cat, v)
        if v == "geant":                        # GEN histograms by (|eta|, reco bin, gen bin)
            ok = (gjb >= 0) & (rjb >= 0)
            for o, h in zip(fastresp.OBS, fastresp.per_jet_histograms(g[g.pt > U.PT_MIN], U.BINS)):
                t = np.zeros((N_ETA * U.N_RECO_JET * U.N_GEN_JET, U.NR))
                np.add.at(t, ((cat * U.N_RECO_JET + rjb) * U.N_GEN_JET + gjb)[ok], h[ok] * w[ok, None])
                acc[f"{o}_T_by_reco"] = t.reshape(N_ETA, U.N_RECO_JET, U.N_GEN_JET * U.NR)
        _save(paths[v], orig_total_weight=otw, **acc)
        if want_legacy:
            tb = {k: acc.pop(k) for k in list(acc) if k.endswith("T_by_reco")}
            L["sim" if v in ("geant", "p6m") else "syst"].update(legacy(acc))
            if tb:
                L["syst"]["e2_T_by_reco"] = tb["e2_T_by_reco"].sum(0)
                L["syst"]["e3_T_by_reco"] = (tb["e3d_T_by_reco"] + tb["e3c_T_by_reco"]).sum(0)
    if want_legacy:
        X.CACHE.mkdir(parents=True, exist_ok=True)
        for k, p in leg.items():
            np.savez(p, orig_total_weight=otw, **L[k])
    return name


def p8_file(args):
    import response_model as RM
    path, label, want_legacy = args
    name = pathlib.Path(path).name
    out, leg = CACHE / f"resp_{label}_{name}", X.CACHE / f"{label}_{name}"
    if out.exists() and (leg.exists() or not want_legacy):
        return name
    merged, model = E.load_model()
    d = np.load(path)
    g = E._parts(d["n_ch"], d["pt"], d["eta"], d["phi"], d["charge"])
    jpt = d["jet_pt"]
    rng = np.random.default_rng(E._seed(name, "e3c-model"))
    reco_pt = jpt * RM.sample_jet_ratio(merged, jpt, rng)
    gjb = U.jet_bin(jpt, U.GEN_JET_EDGES)
    mr = E._apply_model(model, g, gjb, rng)
    grp = np.random.default_rng(E._seed(name, "unfold-e3c-groups")).integers(0, U.N_GROUPS, len(jpt))
    acc = _resp(g, mr, gjb, U.jet_bin(reco_pt, U.RECO_JET_EDGES), d["jet_w"], grp,
                eta_bin(d["jet_eta"]), label)
    _save(out, **acc)
    if want_legacy:
        X.CACHE.mkdir(parents=True, exist_ok=True)
        np.savez(leg, **legacy(acc))
    return name


def data_file(args):
    path, want_legacy = args
    name = pathlib.Path(path).name
    out, leg = CACHE / f"data_{name}", X.CACHE / f"data_{name}"
    if out.exists() and (leg.exists() or not want_legacy):
        return name
    d = np.load(path)
    r = E._parts(d["r_n"], d["r_pt"], d["r_eta"], d["r_phi"], d["r_charge"])
    r = r[r.pt > U.PT_MIN]
    h2, h3d, h3c = (h.astype(np.float32) for h in fastresp.per_jet_histograms(r, U.BINS))
    ev = E.event_index(d["event_key"])
    _save(out, H_e2=h2, H_e3d=h3d, H_e3c=h3c, corr_pt=d["corr_pt"], weight=d["weight"], event=ev,
          eta=d["jet_eta"], rank=d["rank"],
          sum_pt=np.bincount(np.repeat(np.arange(len(r)), E.ak.to_numpy(E.ak.num(r))),
                             weights=E.ak.to_numpy(E.ak.flatten(r.pt)), minlength=len(r)))
    if want_legacy:
        X.CACHE.mkdir(parents=True, exist_ok=True)
        np.savez(leg, H2=h2, H3=h3d + h3c, corr_pt=d["corr_pt"], weight=d["weight"], event=ev)
    return name


def gen_levels(hists, spt, jpt, flav, eta, rank):
    """Levels for e3c_feasibility.accumulate: name -> (E2C, E3C, sum pT, pT bin, jet pT).

    ``_nc``: without coincident terms. Splits: quark / gluon (hard-parton tag), eta<i>, rank<i>,
    each also for quark and gluon jets.
    """
    h2, h3d, h3c = hists
    jb = E.pt_bin(jpt)
    fc = flavour_class(flav)
    out = {}
    flavs = {"all": np.ones(len(jb), bool), "quark": fc == 0, "gluon": fc == 1}
    for f, m in flavs.items():
        b = np.where(m, jb, -1)
        out[f] = (h2, h3d + h3c, spt, b, jpt)
        out[f + "_nc"] = (h2, h3d, spt, b, jpt)
        for i in range(N_ETA):
            out[f"{f}_eta{i}"] = (h2, h3d + h3c, spt, np.where(eta_bin(eta) == i, b, -1), jpt)
        for i in range(2):
            out[f"{f}_rank{i}"] = (h2, h3d + h3c, spt, np.where(rank == i, b, -1), jpt)
    return out


def gen_file(path):
    from sim_particles import jet_rank
    path = pathlib.Path(path)
    out = CACHE / f"gen_{path.name}"
    if out.exists():
        return path.name
    d = np.load(path)
    if "g_n" in d.files:                        # MOD SIM, GEN level
        g = E._parts(d["g_n"], d["g_pt"], d["g_eta"], d["g_phi"], d["g_charge"])
        jpt, w, flav, eta, rank = (d[k] for k in ("gen_pt", "weight", "hard_pid", "gen_eta", "rank"))
        ev, seed = E.event_index(d["event_key"]), E._seed(path.name, "e3c-boot")
        extra = {"orig_total_weight": float(d["orig_total_weight"])}
    else:
        g = E._parts(d["n_ch"], d["pt"], d["eta"], d["phi"], d["charge"])
        jpt, w, flav, eta = (d[k] for k in ("jet_pt", "jet_w", "flavour", "jet_eta"))
        ev, seed = E.event_index(d["jet_event"]), E._seed(path.name, "alphas-boot")
        rank = jet_rank(d["jet_event"], jpt)
        extra = {"settings": d["settings"], "all_particles": d["all_particles"]}
    g = g[g.pt > U.PT_MIN]
    spt = E.ak.to_numpy(E.ak.sum(g.pt, axis=1)).astype(float)
    acc = E.accumulate(gen_levels(fastresp.per_jet_histograms(g, U.BINS), spt, jpt, flav, eta, rank),
                       w, seed, event=ev)
    _save(out, **{f"{lv}__{k}": v for lv, x in acc.items() for k, v in x.items()}, **extra)
    return path.name


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--files", nargs="*", default=[])
    ap.add_argument("--p8", nargs="*", default=[])
    ap.add_argument("--p8cr", nargs="*", default=[])
    ap.add_argument("--gen", nargs="*", default=[], help="Pythia 8 runs for the generator level")
    ap.add_argument("--data-files", type=int, default=0)
    ap.add_argument("--legacy", action="store_true")
    ap.add_argument("--only", choices=("resp", "gen", "data"), nargs="*",
                    default=["resp", "gen", "data"])
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    from analyze_mod_sim import _sim_files
    from response_model import _sim_path
    from sim_particles import CACHE as SC

    CACHE.mkdir(parents=True, exist_ok=True)
    sim = [_sim_path(f) for _, f in _sim_files(args.files)] if args.files else []
    jobs = []
    if "data" in args.only and args.data_files:
        jobs += [(data_file, (str(SC / (p.stem + ".npz")), args.legacy))
                 for p in U._data_files(args.data_files)]
    if "gen" in args.only:
        jobs += [(gen_file, p) for p in sim + args.gen]
    if "resp" in args.only:
        jobs += [(sim_file, (p, args.legacy)) for p in sim]
        jobs += [(p8_file, (p, "p8m", args.legacy)) for p in args.p8]
        jobs += [(p8_file, (p, "p8cr", args.legacy)) for p in args.p8cr]
    with ProcessPoolExecutor(args.workers) as ex:
        for f in [ex.submit(fn, a) for fn, a in jobs]:
            print("done", f.result(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
