"""Why do data and SIM differ at f = sum pT / jet pT > 0.9? (docs/e3c_followups.md, part F)

A detector study: the reconstructed jets are split into their particle-flow components, and the jet energy
correction (JEC), the pileup and the neutral components are exchanged between data and SIM one at a time.

Stages:
  inputs   per file and jet: raw pT, JEC, eta, area, number of vertices, and the pT sums of the components;
  study    tables and figure.

Usage:  python src/e3c_fedge.py --stage inputs study --workers 4
"""

from __future__ import annotations

import argparse
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import e3c_followups as F  # noqa: E402
import unfold_mod as U  # noqa: E402

CACHE = E.REPO / "data" / "interim" / "e3c_fedge"
PT_BINS = ((450, 550), (550, 700), (700, 1000))
EDGE = 0.92                                          # the bins of part E where data are half of the prediction


def components(pt, pid, vertex, jet, n):
    """pT sums per jet: charged of the hard vertex (> 1 GeV, <= 1 GeV), charged of pileup vertices, photons, neutral hadrons."""
    a = np.abs(pid)
    ph, nh = a == 22, a == 130
    ch = ~(ph | nh)
    pv = vertex <= 0
    masks = {"ch": ch & pv & (pt > U.PT_MIN), "soft": ch & pv & (pt <= U.PT_MIN), "pu": ch & ~pv, "photon": ph, "nh": nh}
    return {k: np.bincount(jet[m], weights=pt[m], minlength=n) for k, m in masks.items()}


def input_file(path):
    import energyflow as ef
    from analyze_mod import SELECTION
    path = pathlib.Path(path)
    out = CACHE / f"c_{path.stem}.npz"
    if out.exists():
        return path.name
    ds = ef.mod.MODDataset(str(path), SELECTION, store_gens=False)
    fc, ic, pc = (list(getattr(ds, f"{k}_cols")) for k in ("jets_f", "jets_i", "pfcs"))
    n = np.array([len(x) for x in ds.pfcs])
    p = np.concatenate(list(ds.pfcs))
    jet = np.repeat(np.arange(len(n)), n)
    pt, phi = p[:, pc.index("pt")], p[:, pc.index("phi")]
    c = components(pt, p[:, pc.index("pid")], p[:, pc.index("vertex")], jet, len(n))
    vec = np.hypot(*(np.bincount(jet, weights=pt * g(phi), minlength=len(n)) for g in (np.cos, np.sin)))
    J = ds.jets_f
    res = {k: J[:, fc.index(k)] for k in ("jet_pt", "jec", "jet_eta", "jet_area", "jet_max_nef", "weight")}
    if "gen_jet_pt" in fc:
        res["gen_pt"] = J[:, fc.index("gen_jet_pt")]
    CACHE.mkdir(parents=True, exist_ok=True)
    np.savez(out, npv=ds.jets_i[:, ic.index("npv")], run=ds.jets_i[:, ic.index("rn")], vec=vec, **c, **res)
    return path.name


def load(sim_jets):
    """(data, SIM) as dictionaries of per-jet arrays. SIM: matched jets in the order of e3c_fspread.load_sim."""
    from analyze_mod_sim import _sim_files
    fs = [CACHE / f"c_{pathlib.Path(f).stem}.npz" for _, f in _sim_files(list(F.SIM_FILES))]

    def cat(ps):
        D = [dict(np.load(p)) for p in ps]
        return {k: np.concatenate([d[k] for d in D]) for k in D[0]}
    data, sim = cat([CACHE / f"c_{p.stem}.npz" for p in U._data_files(18)]), cat(fs)
    sim = {k: v[sim["gen_pt"] > 0] for k, v in sim.items()}
    for d in (data, sim):
        d["corr"] = d["jet_pt"] * d["jec"]
        d["neutral"] = d["photon"] + d["nh"]
    if len(sim["corr"]) != len(sim_jets["r_pt"]) or not np.allclose(sim["corr"], sim_jets["r_pt"], rtol=1e-6):
        raise RuntimeError("SIM jets are not in the order of the f inputs")
    if not np.allclose(sim["ch"], sim_jets["r_s"], rtol=1e-4, atol=1e-2):
        raise RuntimeError("charged sums differ from the f inputs")
    sim["weight"] = sim_jets["w"]                    # with the slice scales
    return data, sim


ETA_EDGES = np.linspace(-1.9, 1.9, 20)
NPV_EDGES = np.array([0, 4, 6, 8, 11, 1000])
PT_EDGES = np.array([375, 450, 550, 700, 1e5])


def jec_cell(d):
    i, j, k = (np.clip(np.digitize(d[a], e) - 1, 0, len(e) - 2)
               for a, e in (("jet_eta", ETA_EDGES), ("npv", NPV_EDGES), ("corr", PT_EDGES)))
    return (i * (len(NPV_EDGES) - 1) + j) * (len(PT_EDGES) - 1) + k


def cell_mean(d, x):
    n = (len(ETA_EDGES) - 1) * (len(NPV_EDGES) - 1) * (len(PT_EDGES) - 1)
    c = jec_cell(d)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.bincount(c, d["weight"] * x, n) / np.bincount(c, d["weight"], n)


def transplant(data, sim):
    """(k, delta) per SIM jet: ratio of the mean JEC data / SIM at the same (eta, npv, pT), and the relative loss
    of the neutral response that keeps the mean corrected pT: k (1 - delta <neutral / raw>) = 1."""
    k = cell_mean(data, data["jec"]) / cell_mean(sim, sim["jec"])
    k = np.where(np.isfinite(k), k, 1.0)
    fn = cell_mean(sim, sim["neutral"] / sim["jet_pt"])
    c = jec_cell(sim)
    return k[c], ((1 - 1 / k) / fn)[c]


def npv_weight(data, sim):
    """SIM weights that give the npv distribution of the data in each jet pT bin."""
    c = [np.minimum(d["npv"], 24).astype(int) * 4 + np.clip(np.digitize(d["corr"], PT_EDGES) - 1, 0, 3) for d in (data, sim)]
    h = [np.bincount(x, d["weight"], 100).reshape(25, 4) for x, d in zip(c, (data, sim))]
    h = [x / x.sum(0) for x in h]
    r = np.divide(h[0], h[1], out=np.zeros((25, 4)), where=h[1] > 0)
    return sim["weight"] * r.ravel()[c[1]]


def variants(data, sim):
    """{name: (corrected pT, weight)} of SIM; the charged sum is not changed."""
    k, dl = transplant(data, sim)
    w, wn = sim["weight"], npv_weight(data, sim)
    neutral = sim["corr"] * k * (1 - dl * sim["neutral"] / sim["jet_pt"])
    return {"SIM as it is": (sim["corr"], w), "npv of the data": (sim["corr"], wn),
            "JEC of the data": (sim["corr"] * k, w),
            "JEC of the data, neutral response lowered": (neutral, w),
            "JEC, neutral response and npv": (neutral, wn)}


ETA_BINS = ((0, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 1.9))


def edge_ratio(data, sim, pt, w, eta, raw=False):
    """(ratio, stat error) data / SIM of P(f > EDGE) for 450-1000 GeV; the SIM pT bins get the shares of the data."""
    hi, share = [], None
    for d, c, v in ((data, data["corr"], data["weight"]), (sim, pt, w)):
        m = (np.abs(d["jet_eta"]) >= eta[0]) & (np.abs(d["jet_eta"]) < eta[1]) & (c >= 450) & (c < 1000)
        b, v = np.digitize(c[m], [550, 700]), v[m]
        h = np.bincount(b, v, 3)
        share = h / h.sum() if share is None else share
        v = v * np.divide(share, h, out=np.zeros(3), where=h > 0)[b]
        x = d["ch"][m] / (d["jet_pt"] if raw else c)[m] > EDGE
        q = np.sum(v * x) / np.sum(v)
        hi.append((q, np.sqrt(np.sum(v**2 * (x - q) ** 2)) / np.sum(v)))
    (a, ea), (b, eb) = hi
    return a / b, a / b * np.hypot(ea / a, eb / b)


def plot(eta, spectra, y, var):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import e3c_fspread as S
    fig, ax = plt.subplots(1, 2, figsize=(15, 5.6))
    lab = [f"{a:g}–{b:g}\nJEC ratio {k:.3f}" for (a, b), k in zip(ETA_BINS, eta["k"])]
    for i, (n, l, c) in enumerate((("raw", "before the JEC", "#008f82"), ("SIM as it is", "after the JEC", "#c2571a"),
                                   ("JEC of the data", "SIM with the JEC of the data", "#3a6fd8"))):
        v = np.array(eta[n])
        ax[0].errorbar(np.arange(4) + 0.12 * (i - 1), v[:, 0], v[:, 1], fmt="o", ms=8, lw=2, color=c, label=l)
    ax[0].set_xticks(range(4), lab)
    ax[0].set_xlabel("jet |eta|   (JEC ratio: data / SIM)")
    ax[0].set_ylabel(f"data / SIM: fraction of jets with f > {EDGE}")
    ax[0].set_ylim(0, 1.4)
    c = (S.F_EDGES[1:] + S.F_EDGES[:-1]) / 2
    m = (c > 0.1) & (c < 0.96)
    for n, l, col in (("SIM as it is", "SIM as it is", "#c2571a"), ("JEC of the data", "SIM with the JEC of the data", "#3a6fd8")):
        t = spectra[n]["Pythia 6"][0]
        ax[1].errorbar(c[m], (y[0] / t)[m], (np.sqrt(var[0]) / t)[m], marker="o", ms=6, lw=2, color=col, label=l)
    ax[1].set_xlabel("f = sum pT(charged, > 1 GeV) / jet pT, reconstructed")
    ax[1].set_ylabel("data / Pythia 6 SIM, 450-550 GeV, no fit")
    ax[1].set_ylim(0.4, 1.3)
    for a in ax:
        a.axhline(1, color="0.5", lw=0.8)
        a.grid(alpha=0.25, lw=0.6)
        a.legend(frameon=False, loc="upper right" if a is ax[0] else "lower left")
    out = E.REPO / "results" / "figures" / "eec_e3c_fedge.png"
    fig.savefig(out, dpi=110, bbox_inches="tight")
    print("->", out)


def study():
    import e3c_fspread as S
    import unfold_e3c as X
    from scipy.stats import chi2
    base = S.load_sim()
    data, sim = load(base)
    out: dict = {"bins": {}, "variants": {}, "fit": {}}

    def av(x, w):
        return float(np.sum(x * w) / np.sum(w))
    for lo, hi in PT_BINS:
        t = {}
        for n, d in (("data", data), ("SIM", sim)):
            m = (d["corr"] >= lo) & (d["corr"] < hi)
            g, w = {a: b[m] for a, b in d.items()}, d["weight"][m]
            t[n] = {"JEC": av(g["jec"], w), "npv": av(g["npv"], w), "P(f > 0.92)": av(g["ch"] / g["corr"] > EDGE, w),
                    "P(raw f > 0.92)": av(g["ch"] / g["jet_pt"] > EDGE, w),
                    **{f"share {a}": av(g[a] / g["jet_pt"], w) for a in ("ch", "soft", "pu", "photon", "nh")},
                    "JEC by |eta|": [av(g["jec"][q], w[q]) for q in ((np.abs(g["jet_eta"]) >= a) & (np.abs(g["jet_eta"]) < b)
                                                                    for a, b in ((0, .5), (.5, 1), (1, 1.5), (1.5, 1.9)))],
                    "P(f > 0.92) by npv": [av(g["ch"][q] / g["corr"][q] > EDGE, w[q]) for q in
                                          ((g["npv"] >= a) & (g["npv"] < b) for a, b in ((0, 5), (5, 9), (9, 99)))]}
        out["bins"][f"{lo}-{hi}"] = t
        print(f"== {lo}-{hi} GeV")
        for a in t["data"]:
            x, y = np.array(t["data"][a]), np.array(t["SIM"][a])
            print(f"  {a:20s} data {np.round(x, 4)} SIM {np.round(y, 4)} ratio {np.round(x / y, 3)}")
    V = variants(data, sim)
    k, dl = transplant(data, sim)
    m = (sim["corr"] >= 450) & (sim["corr"] < 1000)
    print("mean k", av(k[m], sim["weight"][m]), "mean neutral loss", av(dl[m], sim["weight"][m]))
    out["k"], out["neutral loss"] = av(k[m], sim["weight"][m]), av(dl[m], sim["weight"][m])
    eta = {"k": [av(k[q], sim["weight"][q]) for q in (m & (np.abs(sim["jet_eta"]) >= a) & (np.abs(sim["jet_eta"]) < b)
                                                      for a, b in ETA_BINS)],
           "raw": [edge_ratio(data, sim, *V["SIM as it is"], b, raw=True) for b in ETA_BINS],
           **{n: [edge_ratio(data, sim, *v, b) for b in ETA_BINS] for n, v in V.items()}}
    out["eta"] = eta
    for n, v in eta.items():
        print(f"  by |eta| {ETA_BINS}: {n:42s}", [f"{x:.4f}" if n == "k" else f"{x[0]:.2f}±{x[1]:.2f}" for x in v])
    h, h2 = (S.ForwardFit.counts(data["corr"], data["ch"], data["weight"] ** a) for a in (1, 2))
    y, var = h / h.sum(1, keepdims=True), h2 / h.sum(1, keepdims=True) ** 2
    gens = {g: S.load_gen(g) for g in ("Pythia 8", "Herwig 7")}
    spectra = {}
    for name, (pt, w) in V.items():
        q = {**base, "r_pt": pt, "w": w}
        ff = S.ForwardFit(q, gens)
        spectra[name] = ff.T
        hi = np.array([[x[b][S.F_EDGES[:-1] >= EDGE - 1e-9].sum() for b in range(3)] for x in (y, ff.T["Pythia 6"])])
        n_hi = hi[0] / hi[1]
        r = {c: ff.fit(y, var, cfg) for c, cfg in S.CONFIGS.items()}
        out["variants"][name] = {"edge ratio": n_hi, "fit": r}
        print(f"\n[{name}] data / Pythia 6 SIM at f > {EDGE}:", n_hi.round(3))
        for c, z in r.items():
            z["p"] = {a: float(chi2.sf(b, z["n_bins"])) for a, b in z["chi2"].items()}
            print(f"    {c:27s} bins {z['n_bins']} chi2", {a: round(b, 1) for a, b in z["chi2"].items()},
                  "p", {a: f"{b:.2g}" for a, b in z["p"].items()}, "x",
                  {a: f"{b[0]:.2f}±{b[1]:.2f}" for a, b in z["x"].items()})
        print("    pulls P8", {a[:22]: round(float(b), 2) for a, b in r["nominal"]["pulls"]["Pythia 8"].items()})
    X._dump(out, "e3c_fedge.json")
    plot(eta, spectra, y, var)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", nargs="+", choices=("inputs", "study"), default=["study"])
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    if "inputs" in args.stage:
        from analyze_mod_sim import _sim_files
        ps = [str(f) for _, f in _sim_files(list(F.SIM_FILES))] + [str(p) for p in U._data_files(18)]
        with ProcessPoolExecutor(args.workers) as ex:
            print(len(list(ex.map(input_file, ps))), "files")
    if "study" in args.stage:
        study()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
