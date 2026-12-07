"""A simplified (parametrised) detector model for charged particles inside jets.

Measured on MOD SIM jets (Pythia 6 + CMS GEANT4, the same jet seen as GEN particles and as
reconstructed charged PFCs after CHS), then applied to any generator-level jet to make a
second, independent response (docs/mod_unfolding_followups.md). Four ingredients, all empirical:

1. **Efficiency** eps(pT_gen, dR_nn, n_0.01, GEN-jet pT bin): the probability that a charged GEN particle has
   a reco partner, with dR_nn the distance to its nearest other charged GEN particle
   (pT > 0.5 GeV) in the jet and n_0.01 the number of such particles within dR < 0.01 (local
   track density). Two-track separation is what removes small-angle pairs, so dR_nn is the key
   variable; at fixed dR_nn the efficiency still falls with the density (dense high-pT cores),
   which a first version without n_0.01 missed (docs). A residual jet-pT dependence at fixed
   (pT, dR_nn, n_0.01) is kept as a fourth dimension. The table is then **calibrated**
   (:func:`calibrate_step`): measured on the model's own output with the same matching, it must
   reproduce the SIM table (the measured efficiency contains accidental matches, so using it
   directly as a true efficiency double counts them). "Has a partner" uses the matching of :mod:`jeteec.matching` (same charge,
   dR < 0.05, closest pT), on GEN pT > ``GEN_PT_MIN`` and reco pT > ``RECO_PT_MIN`` so that
   particles near the analysis threshold (1 GeV) can migrate across it.
2. **Resolution**: joint residuals (ln(pT_reco/pT_gen), angular shift towards / across the
   direction of the nearest neighbour) of matched particles to their angularly closest reco
   partner,
   resampled from the measured ones in the same (pT_gen, dR_nn, coarse n_0.01) bin
   (correlations and tails kept, no Gaussian assumption).
3. **Fakes**: reco particles with pT > 1 GeV without a GEN partner. Their number per jet is
   Poisson with the measured mean per GEN-jet pT bin. Each is drawn from the measured fakes
   (pT, offset to the nearest other reco particle and that particle's pT, offset to the jet
   axis): a fake that had a reco neighbour within ``NEAR_DR`` is put at the same offset from a
   modelled particle of similar pT, otherwise at its offset from the jet axis.
4. Charge is kept for matched particles; fakes get a random sign.

What it does not model is listed in the docs (e.g. dependence on eta, on the neighbour's pT,
on pileup, and correlations between the losses of neighbouring tracks beyond what dR_nn and
n_0.01 capture; for pairs at dR < 0.002 in SIM1000 the joint survival is 0.27 against 0.25
for independent losses with the same marginals).
Weights: every quantity is filled with the jet weight, so the model describes the
cross-section-weighted jet population of the SIM files it was measured on.
"""

from __future__ import annotations

import awkward as ak
import numpy as np

from . import matching

GEN_PT_MIN = 0.5           # GeV, GEN particles the model acts on
RECO_PT_MIN = 0.3          # GeV, reco particles used for the measurement matching
FAKE_PT_MIN = 1.0          # GeV, fakes are counted above the analysis threshold
NEAR_DR = 0.05             # fakes closer than this to another reco particle are "near"
PT_EDGES = np.array([0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0, 48.0,
                     1e5])
NN_EDGES = np.array([0.0, 0.001, 0.002, 0.003, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05,
                     0.1, 1e3])
RES_NN_EDGES = np.array([0.0, 0.001, 0.002, 0.003, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03,
                         0.05, 1e3])                     # dR_nn bins for residuals
DENS_DR = 0.01             # local density: other GEN particles (pT > GEN_PT_MIN) within this dR
DENS_EDGES = np.array([0, 1, 2, 3, 4, 6, 10**6])
RES_DENS_EDGES = np.array([0, 2, 4, 10**6])              # coarse density bins for residuals
HOST_PT_EDGES = np.array([0.0, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 1e5])
NO_NEIGHBOUR = 9.0
MIN_CELL_COUNT = 30        # particles per efficiency cell before falling back to a coarser cell


def _digit(x, edges):
    return np.clip(np.searchsorted(edges, x, side="right") - 1, 0, len(edges) - 2)


def select(parts: ak.Array, pt_min: float) -> ak.Array:
    return parts[parts.pt > pt_min]


def nearest_neighbour_dr(parts: ak.Array) -> np.ndarray:
    """Flat array: dR from each particle to the nearest other particle of its jet.

    ``NO_NEIGHBOUR`` (9) for a particle alone in its jet.
    """
    return track_environment(parts)[0]


def track_environment(parts: ak.Array, dr=DENS_DR, with_direction=False):
    """Flat arrays (dR to the nearest other particle, number of other particles within ``dr``).

    With ``with_direction`` also the unit vector (d eta, d phi) towards the nearest other
    particle, shape (n, 2); (1, 0) for a particle alone in its jet.
    """
    n = int(ak.sum(ak.num(parts)))
    nn = np.full(n, NO_NEIGHBOUR)
    dens = np.zeros(n, np.int64)
    u = np.tile([1.0, 0.0], (n, 1))
    if n == 0:
        return (nn, dens, u) if with_direction else (nn, dens)
    _, i, j, R, _, (_, eta, phi, _) = matching._pairs(parts)
    np.minimum.at(nn, i, R)
    np.minimum.at(nn, j, R)
    c = R < dr
    dens += np.bincount(i[c], minlength=n) + np.bincount(j[c], minlength=n)
    if with_direction:
        for a, b in ((i, j), (j, i)):
            hit = (R == nn[a]) & (R > 0)
            d = np.stack([eta[b[hit]] - eta[a[hit]], _wrap(phi[b[hit]] - phi[a[hit]])], 1)
            u[a[hit]] = d / R[hit][:, None]
        return nn, dens, u
    return nn, dens


def to_frame(d_eta, d_phi, u):
    """Components of (d_eta, d_phi) along u and perpendicular to it (u rotated by +90 deg)."""
    return d_eta * u[:, 0] + d_phi * u[:, 1], -d_eta * u[:, 1] + d_phi * u[:, 0]


def from_frame(par, perp, u):
    """Inverse of :func:`to_frame`."""
    return par * u[:, 0] - perp * u[:, 1], par * u[:, 1] + perp * u[:, 0]


def _eff_cell(pt, nn, dens):
    return _digit(pt, PT_EDGES), _digit(nn, NN_EDGES), _digit(dens, DENS_EDGES)


def _res_bin(pt, nn, dens):
    nrn, nrd = len(RES_NN_EDGES) - 1, len(RES_DENS_EDGES) - 1
    return ((_digit(pt, PT_EDGES) * nrn + _digit(nn, RES_NN_EDGES)) * nrd
            + _digit(dens, RES_DENS_EDGES))


def jet_axis(parts: ak.Array):
    """pT-weighted centroid (eta, phi) of each jet's particles (phi averaged as a vector)."""
    w = parts.pt
    sw = ak.to_numpy(ak.sum(w, axis=1))
    sw = np.where(sw > 0, sw, 1.0)
    eta = ak.to_numpy(ak.sum(w * parts.eta, axis=1)) / sw
    phi = np.arctan2(ak.to_numpy(ak.sum(w * np.sin(parts.phi), axis=1)),
                     ak.to_numpy(ak.sum(w * np.cos(parts.phi), axis=1)))
    return eta, phi


def _wrap(phi):
    return (phi + np.pi) % (2 * np.pi) - np.pi


def _subsample(n, k, rng):
    return np.arange(n) if n <= k else rng.choice(n, size=k, replace=False)


def measure(gen: ak.Array, reco: ak.Array, gen_jet_bin, jet_w, n_jet_bins, rng, pool_size=4000):
    """Model ingredients of one set of jets (sums, to be added over files with :func:`merge`).

    ``gen``/``reco``: charged particles per jet (fields pt, eta, phi, charge), any pT.
    ``gen_jet_bin``: GEN-jet pT bin per jet (0 .. n_jet_bins-1). ``jet_w``: jet weights.
    Pools are random subsamples of at most ``pool_size`` entries per bin, each entry carrying
    the weight it stands for (jet weight x (bin total / subsample size)).
    """
    g = select(gen, GEN_PT_MIN)
    r = select(reco, RECO_PT_MIN)
    jw = np.asarray(jet_w, float)
    jb = np.asarray(gen_jet_bin, np.int64)
    g2r, rm = matching.match_particles(g, r, 0.05)
    ng, nrc = ak.to_numpy(ak.num(g)), ak.to_numpy(ak.num(r))
    gjet, rjet = np.repeat(np.arange(len(ng)), ng), np.repeat(np.arange(len(nrc)), nrc)
    gpt, geta, gphi = (matching._flat(g, k) for k in ("pt", "eta", "phi"))
    rpt, reta, rphi = (matching._flat(r, k) for k in ("pt", "eta", "phi"))
    nn, dens, u = track_environment(g, with_direction=True)
    pb, nb, db = _eff_cell(gpt, nn, dens)
    shape = (len(PT_EDGES) - 1, len(NN_EDGES) - 1, len(DENS_EDGES) - 1, n_jet_bins)
    cell = ((pb * shape[1] + nb) * shape[2] + db) * shape[3] + np.clip(jb[gjet], 0, n_jet_bins - 1)
    wg = jw[gjet]
    m = g2r >= 0
    size = int(np.prod(shape))
    den = np.bincount(cell, weights=wg, minlength=size).reshape(shape)
    num = np.bincount(cell[m], weights=wg[m], minlength=size).reshape(shape)
    cnt = np.bincount(cell, minlength=size).reshape(shape).astype(float)

    # residual pools per (pT bin, coarse dR_nn bin, coarse density bin). Residuals are taken
    # to the *angularly* closest reco partner of every particle that has a (pT-closest) match:
    # two close tracks matched crosswise by the pT rule would otherwise give residuals of the
    # size of their separation, and resampling those independently destroys close pairs
    # (a dip of 20% at R_L ~ 0.005-0.01 in the first version, docs). Rerunning the pT
    # matching on the model output recreates the crosswise matches by itself.
    g2r_dr, _ = matching.match_particles(g, r, 0.05, metric="dr")
    rb = _res_bin(gpt, nn, dens)
    mr_ = m & (g2r_dr >= 0)
    # angular residual in the frame of the nearest neighbour: (towards it, perpendicular)
    par, perp = to_frame(reta[g2r_dr[mr_]] - geta[mr_], _wrap(rphi[g2r_dr[mr_]] - gphi[mr_]),
                         u[mr_])
    res = np.stack([np.log(rpt[g2r_dr[mr_]] / gpt[mr_]), par, perp], axis=1)
    rbm, wm = rb[mr_], wg[mr_]
    pool_bin, pool_res, pool_w = [], [], []
    for b in np.unique(rbm):
        idx = np.nonzero(rbm == b)[0]
        k = _subsample(len(idx), pool_size, rng)
        tot = wm[idx].sum()
        sub = idx[k]
        pool_bin.append(np.full(len(sub), b)), pool_res.append(res[sub])
        pool_w.append(wm[sub] * tot / wm[sub].sum())

    # fakes: reco pT > FAKE_PT_MIN without a GEN partner
    fk = (~rm) & (rpt > FAKE_PT_MIN)
    _, i, j, R, _, _ = matching._pairs(r)
    host = np.full(len(rpt), -1)
    best = np.full(len(rpt), NO_NEIGHBOUR)
    for a, b in ((i, j), (j, i)):                      # nearest other reco particle
        o = np.lexsort((R, a))
        first = np.ones(len(o), bool)
        first[1:] = a[o][1:] != a[o][:-1]
        sel = o[first]
        better = R[sel] < best[a[sel]]
        best[a[sel][better]] = R[sel][better]
        host[a[sel][better]] = b[sel][better]
    ax_eta, ax_phi = jet_axis(g)
    f = np.nonzero(fk)[0]
    fj = rjet[f]
    hf = host[f]
    has = hf >= 0
    fake_rec = np.stack([
        rpt[f],
        np.where(has, rpt[np.maximum(hf, 0)], 0.0),
        np.where(has, reta[f] - reta[np.maximum(hf, 0)], 0.0),
        np.where(has, _wrap(rphi[f] - rphi[np.maximum(hf, 0)]), 0.0),
        np.where(has, best[f], NO_NEIGHBOUR),
        reta[f] - ax_eta[fj], _wrap(rphi[f] - ax_phi[fj])], axis=1)
    fake_n = np.bincount(jb[fj], weights=jw[fj], minlength=n_jet_bins)
    jet_sum = np.bincount(jb, weights=jw, minlength=n_jet_bins)
    k = _subsample(len(f), pool_size * 4, rng)
    fake_w = jw[fj][k] * (jw[fj].sum() / max(jw[fj][k].sum(), 1e-300))
    return {"eff_num": num, "eff_den": den, "eff_cnt": cnt, "fake_n": fake_n, "jet_sum": jet_sum,
            "pool_bin": np.concatenate(pool_bin) if pool_bin else np.zeros(0, np.int64),
            "pool_res": np.concatenate(pool_res) if pool_res else np.zeros((0, 3)),
            "pool_w": np.concatenate(pool_w) if pool_w else np.zeros(0),
            "fake_rec": fake_rec[k], "fake_w": fake_w}


def merge(parts, scales=None):
    """Add :func:`measure` outputs of several files (each scaled by its slice weight factor)."""
    scales = [1.0] * len(parts) if scales is None else scales
    out = {}
    for k in ("eff_num", "eff_den", "fake_n", "jet_sum"):
        out[k] = sum(p[k] * s for p, s in zip(parts, scales))
    out["eff_cnt"] = sum(p["eff_cnt"] for p in parts)
    for k in ("pool_bin", "pool_res", "fake_rec"):
        out[k] = np.concatenate([p[k] for p in parts])
    out["pool_w"] = np.concatenate([p["pool_w"] * s for p, s in zip(parts, scales)])
    out["fake_w"] = np.concatenate([p["fake_w"] * s for p, s in zip(parts, scales)])
    return out


def efficiency_table(m, min_count=MIN_CELL_COUNT):
    """eps per (pT, dR_nn, density, GEN-jet bin) cell from :func:`measure` sums.

    A cell with fewer than ``min_count`` particles (unweighted) takes the value of the same
    cell summed over jet bins, then over density too, then the nearest filled dR_nn cell of
    the same pT bin.
    """
    num, den, cnt = m["eff_num"], m["eff_den"], m["eff_cnt"]
    with np.errstate(divide="ignore", invalid="ignore"):
        e4 = np.where(cnt >= min_count, num / den, np.nan)
        e3 = np.where(cnt.sum(3) >= min_count, num.sum(3) / den.sum(3), np.nan)
        e2 = np.where(cnt.sum((2, 3)) >= min_count, num.sum((2, 3)) / den.sum((2, 3)), np.nan)
        e2 = np.where(np.isfinite(e2), e2, num.sum((2, 3)) / den.sum((2, 3)))   # any count
    for p in range(e2.shape[0]):
        row = e2[p]
        ok = np.isfinite(row)
        if ok.any() and not ok.all():
            idx = np.arange(len(row))
            row[~ok] = row[ok][np.abs(idx[~ok, None] - idx[None, ok]).argmin(1)]
    e3 = np.where(np.isfinite(e3), e3, e2[:, :, None])
    e4 = np.where(np.isfinite(e4), e4, e3[..., None])
    return np.clip(np.nan_to_num(e4, nan=0.0), 0.0, 1.0)


def calibrate_step(model, measured_sim, measured_model, min_count=MIN_CELL_COUNT):
    """One closure iteration: scale eps and the fake rate by (SIM measured / model measured).

    The measured efficiency counts accidental matches to nearby reco particles and the
    measured fake rate misses fakes that are accidentally matched. Applying the measured
    numbers as true ones double counts both, so the model is tuned until measuring its own
    output with the same procedure gives the SIM values (cells with >= ``min_count`` particles
    on both sides; the others keep their value).
    """
    es, em = efficiency_table(measured_sim, min_count), efficiency_table(measured_model, min_count)
    ok = (measured_sim["eff_cnt"] >= min_count) & (measured_model["eff_cnt"] >= min_count) & (em > 0)
    f = np.ones_like(model.eff)
    f[ok] = es[ok] / em[ok]
    model.eff = np.clip(model.eff * f, 0.0, 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        fs = measured_sim["fake_n"] / measured_sim["jet_sum"]
        fm = measured_model["fake_n"] / measured_model["jet_sum"]
    good = np.isfinite(fs) & np.isfinite(fm) & (fm > 0)
    model.fake_rate[good] *= fs[good] / fm[good]
    return model


class Model:
    """The finished model: efficiency table, residual and fake pools, fake rate per jet bin."""

    def __init__(self, m, eff_override=None, fake_rate=None):
        self.eff = efficiency_table(m) if eff_override is None else np.asarray(eff_override,
                                                                                 float)
        with np.errstate(divide="ignore", invalid="ignore"):
            self.fake_rate = np.where(m["jet_sum"] > 0, m["fake_n"] / m["jet_sum"], 0.0)
        if fake_rate is not None:
            self.fake_rate = np.asarray(fake_rate, float).copy()
        o = np.argsort(m["pool_bin"], kind="stable")
        self.pool_bin, self.pool_res, self.pool_w = (m["pool_bin"][o], m["pool_res"][o],
                                                     m["pool_w"][o])
        self.fake_rec, self.fake_w = m["fake_rec"], m["fake_w"]
        nres = (len(PT_EDGES) - 1) * (len(RES_NN_EDGES) - 1) * (len(RES_DENS_EDGES) - 1)
        self.bin_lo = np.searchsorted(self.pool_bin, np.arange(nres), side="left")
        self.bin_hi = np.searchsorted(self.pool_bin, np.arange(nres), side="right")

    def sample_residuals(self, res_bin, rng):
        """One residual row per entry of ``res_bin``, drawn with the pool weights of its bin.

        A bin without entries falls back to the nearest lower-pT bin with the same dR_nn and
        density columns, then to any filled bin.
        """
        out = np.zeros((len(res_bin), 3))
        nc = (len(RES_NN_EDGES) - 1) * (len(RES_DENS_EDGES) - 1)
        for b in np.unique(res_bin):
            bb = b
            while self.bin_hi[bb] == self.bin_lo[bb] and bb - nc >= 0:
                bb -= nc
            if self.bin_hi[bb] == self.bin_lo[bb]:
                bb = int(np.argmax(self.bin_hi - self.bin_lo))
            lo, hi = self.bin_lo[bb], self.bin_hi[bb]
            idx = np.nonzero(res_bin == b)[0]
            cw = np.cumsum(self.pool_w[lo:hi])
            pick = np.searchsorted(cw, rng.random(len(idx)) * cw[-1], side="right")
            out[idx] = self.pool_res[lo + np.minimum(pick, hi - lo - 1)]
        return out

    def apply(self, gen: ak.Array, gen_jet_bin, rng, fakes=True, smear=True):
        """Modelled reco charged particles for GEN jets (awkward, fields pt, eta, phi, charge)."""
        g = select(gen, GEN_PT_MIN)
        ng = ak.to_numpy(ak.num(g))
        gjet = np.repeat(np.arange(len(ng)), ng)
        gpt, geta, gphi, gq = (matching._flat(g, k) for k in ("pt", "eta", "phi", "charge"))
        nn, dens, u = track_environment(g, with_direction=True)
        jb = np.clip(np.asarray(gen_jet_bin, np.int64), 0, self.eff.shape[3] - 1)[gjet]
        keep = rng.random(len(gpt)) < self.eff[(*_eff_cell(gpt, nn, dens), jb)]
        if smear:
            res = self.sample_residuals(_res_bin(gpt, nn, dens)[keep], rng)
        else:
            res = np.zeros((int(keep.sum()), 3))
        pt = gpt[keep] * np.exp(res[:, 0])
        de, dp = from_frame(res[:, 1], res[:, 2], u[keep])
        eta = geta[keep] + de
        phi = _wrap(gphi[keep] + dp)
        q = gq[keep]
        jet = gjet[keep]
        if fakes:
            fpt, feta, fphi, fq, fjet = self._fakes(g, ng, jet, pt, eta, phi,
                                                    np.asarray(gen_jet_bin, np.int64), rng)
            pt, eta, phi = (np.concatenate(x) for x in ((pt, fpt), (eta, feta), (phi, fphi)))
            q, jet = np.concatenate([q, fq]), np.concatenate([jet, fjet])
        o = np.argsort(jet, kind="stable")
        cnt = np.bincount(jet, minlength=len(ng))
        return ak.zip({k: ak.unflatten(v[o], cnt) for k, v in
                       (("pt", pt), ("eta", eta), ("phi", phi), ("charge", q))})

    def _fakes(self, g, ng, jet, pt, eta, phi, jb, rng):
        n_jets = len(ng)
        nf = rng.poisson(self.fake_rate[np.clip(jb, 0, len(self.fake_rate) - 1)])
        nf[jb < 0] = 0
        fjet = np.repeat(np.arange(n_jets), nf)
        if len(fjet) == 0:
            z = np.zeros(0)
            return z, z, z, z, np.zeros(0, np.int64)
        cw = np.cumsum(self.fake_w)
        rec = self.fake_rec[np.minimum(np.searchsorted(cw, rng.random(len(fjet)) * cw[-1],
                                                       side="right"), len(cw) - 1)]
        ax_eta, ax_phi = jet_axis(g)
        feta = ax_eta[fjet] + rec[:, 5]
        fphi = ax_phi[fjet] + rec[:, 6]
        near = rec[:, 4] < NEAR_DR
        # near fakes: host = a modelled particle of the same jet in the recorded host-pT bin
        if near.any() and len(jet):
            L = len(HOST_PT_EDGES)
            key = jet * L + _digit(pt, HOST_PT_EDGES)
            o = np.argsort(key, kind="stable")
            ks = key[o]
            t = np.nonzero(near)[0]
            want = fjet[t] * L + _digit(rec[t, 1], HOST_PT_EDGES)
            lo, hi = np.searchsorted(ks, want), np.searchsorted(ks, want, side="right")
            # no modelled particle in that host-pT bin: any particle of the jet
            alo = np.searchsorted(ks, fjet[t] * L)
            ahi = np.searchsorted(ks, (fjet[t] + 1) * L)
            empty = hi == lo
            lo, hi = np.where(empty, alo, lo), np.where(empty, ahi, hi)
            ok = hi > lo                   # jets with no modelled particle: keep axis offset
            t, lo, hi = t[ok], lo[ok], hi[ok]
            h = o[lo + (rng.random(len(t)) * (hi - lo)).astype(np.int64)]
            feta[t] = eta[h] + rec[t, 2]
            fphi[t] = phi[h] + rec[t, 3]
        return (rec[:, 0], feta, _wrap(fphi), rng.choice([-1.0, 1.0], size=len(fjet)), fjet)
