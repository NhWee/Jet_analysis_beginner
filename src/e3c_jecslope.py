"""Effect of the data-SIM difference of the jet energy correction (JEC) on the E3C/E2C slope
(docs/e3c_followups.md, part G; the difference itself: part F, e3c_fedge.py).

Two cases, both compared with the nominal unfolding (GEANT4 response, 18 data files, n = 3):
  A  the response of the data is different and the JEC corrects it on average: the SIM jets get a lower neutral
     response and the JEC of the data, reco pT -> pT k (1 - delta neutral / raw), and the data are unfolded with
     that response. k and delta per (eta, npv, pT) cell from e3c_fedge.transplant; the mean pT does not change.
  B  the extra correction of the data is entirely wrong (worst case): data jet pT -> pT / k.
Errors of the shifts: A paired resampling of the response sub-samples, B paired event bootstrap.

Criterion, fixed before the first run: case A is NEGLIGIBLE if |shift| + its error is below 1/3 of the documented total
systematic error of the slope (docs/e3c_feasibility.md, 18 files) in every jet pT bin. Case B is COVERED if |shift|
is below the documented total systematic error in every bin. B is no additional error: +-3% JES is already included.

Usage:  python src/e3c_jecslope.py --stage responses unfold --workers 3
"""

from __future__ import annotations

import argparse
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).parent))

import e3c_feasibility as E  # noqa: E402
import e3c_fedge as K  # noqa: E402
import e3c_followups as F  # noqa: E402
import e3c_inputs as I  # noqa: E402
import unfold_e3c as X  # noqa: E402
import unfold_mod as U  # noqa: E402

CACHE = E.REPO / "data" / "interim" / "e3c_jecslope"
N_ITER = 3
DOC_SLOPE_SYST = np.array([0.0052, 0.0037, 0.0054, 0.0064])
DOC_JES = np.array([-0.0016, -0.0009, 0.0012, 0.0008])
WEIGHTS = np.array([0.26, 0.46, 0.19, 0.09])


def sim_names():
    from analyze_mod_sim import _sim_files
    fs = _sim_files(list(F.SIM_FILES))
    return fs, [pathlib.Path(f).stem + ".npz" for _, f in fs]


def neutral_pt(corr, k, delta, neutral_share):
    return corr * k * (1 - delta * neutral_share)


def factors():
    """Case A pT of every SIM jet, one file each, and k of every data jet."""
    import e3c_fspread as S
    base = S.load_sim()
    data, sim = K.load(base)
    k, dl = K.transplant(data, sim)
    pt = neutral_pt(sim["corr"], k, dl, sim["neutral"] / sim["jet_pt"])
    CACHE.mkdir(parents=True, exist_ok=True)
    off = 0
    for n in sim_names()[1]:
        m = int((np.load(K.CACHE / f"c_{n}")["gen_pt"] > 0).sum())
        np.savez(CACHE / f"pt_{n}", corr=sim["corr"][off:off + m], pt=pt[off:off + m])
        off += m
    if off != len(pt):
        raise RuntimeError("SIM jet count")
    ratio = K.cell_mean(data, data["jec"]) / K.cell_mean(sim, sim["jec"])
    kd = np.where(np.isfinite(ratio), ratio, 1.0)[K.jec_cell(data)]
    np.savez(CACHE / "k_data.npz", k=kd, corr=data["corr"])


def response_file(name):
    from sim_particles import CACHE as SC
    out = CACHE / f"resp_{name}"
    if out.exists():
        return name
    d, q = np.load(SC / name), np.load(CACHE / f"pt_{name}")
    use = d["gen_pt"] > 0
    if use.sum() != len(q["pt"]) or not np.allclose(d["corr_pt"][use], q["corr"], rtol=1e-6):
        raise RuntimeError(f"jet order of {name}")
    new = d["corr_pt"].astype(float)
    new[use] = q["pt"]
    g = E._parts(d["g_n"], d["g_pt"], d["g_eta"], d["g_phi"], d["g_charge"])
    r = E._parts(d["r_n"], d["r_pt"], d["r_eta"], d["r_phi"], d["r_charge"])
    gjb, cat, acc = U.jet_bin(d["gen_pt"], U.GEN_JET_EDGES), I.eta_bin(d["jet_eta"]), {}
    for v, pt in (("geant", d["corr_pt"]), ("neutral", new)):
        acc.update(I._resp(g, r, gjb, U.jet_bin(pt, U.RECO_JET_EDGES), d["weight"], d["group"], cat, v))
    I._save(out, orig_total_weight=float(d["orig_total_weight"]), **acc)
    return name


def load_responses():
    from response_model import slice_scales
    fs, names = sim_names()
    ps = [CACHE / f"resp_{n}" for n in names]
    S = F._load_sum(ps, slice_scales(fs, [float(np.load(p)["orig_total_weight"]) for p in ps]), range(I.N_ETA))
    return {**{k: v for k, v in S.items() if k.startswith("e2_")},
            **{"e3_" + k[4:]: S[k] + S["e3c_" + k[4:]] for k in S if k.startswith("e3d_")}}


def unfold():
    S, D = load_responses(), F.load_data()
    q = np.load(CACHE / "k_data.npz")
    if not np.allclose(D["corr_pt"], q["corr"], rtol=1e-6):
        raise RuntimeError("order of the data jets")
    DB = {**D, "corr_pt": D["corr_pt"] / q["k"]}
    T = (S["e2_geant_T"].sum(0), S["e3_geant_T"].sum(0))

    def ratio(d2, d3, v="geant", groups=None):
        a, b = X.Pair(S, v, groups).unfold(d2, d3, N_ITER, prior2=T[0], prior3=T[1])
        return X.ratio_of(b, a)
    d, dB = ([U.data_hist(x, o) for o in "23"] for x in (D, DB))
    boot = {}
    for n, x in (("nominal", D), ("B", DB)):          # the same event weights
        boot[n] = np.array([ratio(p, r) for p, r in zip(*X.event_boot(x, X.N_BOOT_DATA, np.random.default_rng(X.SEED)))])
    sig = np.nanstd(boot["nominal"], 0, ddof=1)
    rng = np.random.default_rng(X.SEED + 1)
    gs = [rng.choice(U.N_GROUPS, size=U.N_GROUPS) for _ in range(X.N_BOOT_RESP)]
    pair = np.array([[ratio(*d, v, g) for v in ("geant", "neutral")] for g in gs])
    R = {"nominal": ratio(*d), "A": ratio(*d, "neutral"), "B": ratio(*dB)}
    reg = (CENTRES := X.CENTRES) >= X.FIT_RANGE[0]
    reg &= CENTRES < X.FIT_RANGE[1]
    out: dict = {}
    for name, fun in (("slope", lambda r: X.slope_fit(r, sig)), ("value", lambda r: np.nanmean(r[..., reg], -1))):
        s = {n: fun(r) for n, r in R.items()}
        e = {"A": fun(pair[:, 1]) - fun(pair[:, 0]), "B": fun(boot["B"]) - fun(boot["nominal"])}
        o = out[name] = {"nominal": s["nominal"], "stat": fun(boot["nominal"]).std(0, ddof=1)}
        print(f"{name}: nominal", s["nominal"].round(4), "stat", o["stat"].round(4))
        for n in "AB":
            sh = s[n] - s["nominal"]
            er = e[n].std(0, ddof=1)
            c, ce = float(sh @ WEIGHTS), float((e[n] @ WEIGHTS).std(ddof=1))
            o[n] = {"shift": sh, "error": er, "relative": sh / s["nominal"], "combined": [c, ce, c / float(s["nominal"] @ WEIGHTS)]}
            print(f"  {n}: shift", sh.round(5), "+-", er.round(5), "%", (100 * sh / s["nominal"]).round(2),
                  f"| combined {c:+.5f} +- {ce:.5f} ({100 * o[n]['combined'][2]:+.2f}%)")
    a, b = out["slope"]["A"], out["slope"]["B"]
    out["A negligible"] = bool(np.all(np.abs(a["shift"]) + a["error"] < DOC_SLOPE_SYST / 3))
    out["B covered"] = bool(np.all(np.abs(b["shift"]) < DOC_SLOPE_SYST))
    n = [np.bincount(np.maximum(U.jet_bin(x["corr_pt"], U.RECO_JET_EDGES), 0), x["weight"], U.N_RECO_JET) for x in (D, DB)]
    out["jets B / nominal"] = n[1] / n[0]
    print("A NEGLIGIBLE:", out["A negligible"], "| B COVERED:", out["B covered"], "| documented total", DOC_SLOPE_SYST, "JES row", DOC_JES)
    print("jets per reco bin, B / nominal", out["jets B / nominal"].round(3), "mean k of the data", q["k"].mean().round(4))
    X._dump(out, "e3c_jecslope.json")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", nargs="+", choices=("responses", "unfold"), default=["unfold"])
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    if "responses" in args.stage:
        factors()
        with ProcessPoolExecutor(args.workers) as ex:
            print(len(list(ex.map(response_file, sim_names()[1]))), "files")
    if "unfold" in args.stage:
        unfold()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
