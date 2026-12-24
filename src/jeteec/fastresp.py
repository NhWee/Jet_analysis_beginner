"""Compiled E2C / E3C histograms and responses, with the coincident (i, i, j) terms kept apart.

Same definitions and same results as :mod:`jeteec.e3c` and :func:`jeteec.matching.pair_response`
(tests/test_fastresp.py compares them), but

* one pass over the jets gives three observables: ``e2`` (pairs, 2 z_i z_j), ``e3d`` (distinct
  triples, 6 z_i z_j z_k) and ``e3c`` (coincident triples, 3 z_i z_j (z_i + z_j) at dR_ij). The
  E3C with contact terms is ``e3d + e3c``; without them it is ``e3d``;
* the particle matching is done once for all three;
* a jet *category* (for example an |eta| interval) can be given: the outputs have
  ``n_cat * n_groups`` leading entries, category first.

It needs numba. The loop is short because the bin of a triple is the largest of its three pair bins
(the bin index never decreases with the distance), so each distance is binned only once.
"""

from __future__ import annotations

import awkward as ak
import numba as nb
import numpy as np

from . import matching

OBS = ("e2", "e3d", "e3c")


@nb.njit(cache=True)
def _code(R, edges):
    """Bin index of R; -1 below the first edge, n_bins above the last (upper edge inclusive)."""
    n = len(edges) - 1
    if R < edges[0]:
        return -1
    if R > edges[n]:
        return n
    if R == edges[n]:
        return n - 1
    return np.searchsorted(edges, R, side="right") - 1


@nb.njit(cache=True)
def _pair_codes(eta, phi, edges, C):
    n = len(eta)
    for a in range(n):
        for b in range(a + 1, n):
            dp = (phi[a] - phi[b] + np.pi) % (2 * np.pi) - np.pi
            c = _code(np.hypot(eta[a] - eta[b], dp), edges)
            C[a, b] = c
            C[b, a] = c


@nb.njit(cache=True)
def _hists(off, pt, eta, phi, edges):
    nj, nR = len(off) - 1, len(edges) - 1
    H = np.zeros((3, nj, nR))
    nmax = 0
    for j in range(nj):
        nmax = max(nmax, off[j + 1] - off[j])
    C = np.zeros((nmax, nmax), np.int64)
    for j in range(nj):
        lo, hi = off[j], off[j + 1]
        n = hi - lo
        if n < 2:
            continue
        z = pt[lo:hi] / pt[lo:hi].sum()
        _pair_codes(eta[lo:hi], phi[lo:hi], edges, C)
        for a in range(n):
            for b in range(a + 1, n):
                c = C[a, b]
                zz = z[a] * z[b]
                if 0 <= c < nR:
                    H[0, j, c] += 2 * zz
                    H[2, j, c] += 3 * zz * (z[a] + z[b])
                for k in range(b + 1, n):
                    t = max(c, C[a, k], C[b, k])
                    if 0 <= t < nR:
                        H[1, j, t] += 6 * zz * z[k]
    return H


@nb.njit(cache=True)
def _matched(goff, gpt, geta, gphi, roff, rpt, reta, rphi, g2r, gjb, rjb, w, slot, edges, nRc,
             M, Mg):
    nR = len(edges) - 1
    nmax = 0
    for j in range(len(goff) - 1):
        nmax = max(nmax, goff[j + 1] - goff[j])
    G = np.zeros((nmax, nmax), np.int64)
    Q = np.zeros((nmax, nmax), np.int64)
    for j in range(len(goff) - 1):
        lo, hi = goff[j], goff[j + 1]
        if hi - lo < 2 or gjb[j] < 0 or roff[j + 1] == roff[j]:
            continue
        sg, sr = gpt[lo:hi].sum(), rpt[roff[j]:roff[j + 1]].sum()
        idx = np.array([i for i in range(lo, hi) if g2r[i] >= 0], dtype=np.int64)
        n = len(idx)
        if n < 2:
            continue
        r = g2r[idx]
        zg, zr = gpt[idx] / sg, rpt[r] / sr
        _pair_codes(geta[idx], gphi[idx], edges, G)
        _pair_codes(reta[r], rphi[r], edges, Q)
        g0, r0, s = gjb[j] * nR, rjb[j] * nR, slot[j]
        reco = rjb[j] >= 0
        for a in range(n):
            for b in range(a + 1, n):
                g, q = G[a, b], Q[a, b]
                pg, pr = zg[a] * zg[b], zr[a] * zr[b]
                if 0 <= g < nR:
                    cg, cr = 3 * pg * (zg[a] + zg[b]), 3 * pr * (zr[a] + zr[b])
                    Mg[0, s, g0 + g] += w[j] * 2 * pg
                    Mg[2, s, g0 + g] += w[j] * cg
                    if reco and 0 <= q < nR:
                        M[0, s, r0 + q, g0 + g] += w[j] * 2 * pr
                        M[2, s, r0 + q, g0 + g] += w[j] * cr
                for k in range(b + 1, n):
                    t = max(g, G[a, k], G[b, k])
                    if 0 <= t < nR:
                        Mg[1, s, g0 + t] += w[j] * 6 * pg * zg[k]
                        u = max(q, Q[a, k], Q[b, k])
                        if reco and 0 <= u < nR:
                            M[1, s, r0 + u, g0 + t] += w[j] * 6 * pr * zr[k]


def _flat(parts):
    n = ak.to_numpy(ak.num(parts)).astype(np.int64)
    return (np.concatenate([[0], np.cumsum(n)]),
            *(ak.to_numpy(ak.flatten(parts[f])).astype(np.float64) for f in ("pt", "eta", "phi")))


def per_jet_histograms(parts, edges):
    """Per-jet (e2, e3d, e3c) histograms, each (n_jets, n_bins); z = pT / sum pT of ``parts``."""
    H = _hists(*_flat(parts), np.asarray(edges, float))
    return H[0], H[1], H[2]


def _scatter(H, jb, w, slot, n_slots, n_jb):
    nR = H.shape[1]
    out = np.zeros((n_slots * n_jb, nR))
    ok = jb >= 0
    np.add.at(out, slot[ok] * n_jb + jb[ok], H[ok] * w[ok, None])
    return out.reshape(n_slots, n_jb * nR)


def responses(gen, reco, gen_jet_bin, reco_jet_bin, jet_weight, group, n_groups, edges, n_gen_jet,
              n_reco_jet, max_dr=0.05, category=None, n_cat=1):
    """{obs: {"T", "M", "R", "Mg"}} for ``OBS``, as :func:`jeteec.e3c.triplet_response`.

    The leading axis is ``category * n_groups + group``. ``max_dr`` as in the matching.
    """
    edges = np.asarray(edges, float)
    nR = len(edges) - 1
    w = np.asarray(jet_weight, float)
    gjb, rjb = (np.asarray(x, np.int64) for x in (gen_jet_bin, reco_jet_bin))
    cat = np.zeros(len(w), np.int64) if category is None else np.asarray(category, np.int64)
    if len(cat) and (cat.min() < 0 or cat.max() >= n_cat):
        raise ValueError("category outside 0 .. n_cat-1")
    slot = cat * n_groups + np.asarray(group, np.int64)
    ns = n_cat * n_groups
    G, Rr = _flat(gen), _flat(reco)
    g2r, _ = matching.match_particles(gen, reco, max_dr)
    M = np.zeros((3, ns, n_reco_jet * nR, n_gen_jet * nR))
    Mg = np.zeros((3, ns, n_gen_jet * nR))
    _matched(*G, *Rr, g2r, gjb, rjb, w, slot, edges, n_reco_jet, M, Mg)
    hg, hr = _hists(*G, edges), _hists(*Rr, edges)
    return {o: {"T": _scatter(hg[i], gjb, w, slot, ns, n_gen_jet),
                "R": _scatter(hr[i], rjb, w, slot, ns, n_reco_jet), "M": M[i], "Mg": Mg[i]}
            for i, o in enumerate(OBS)}
