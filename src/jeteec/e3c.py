"""Projected three-point energy correlator (E3C) and its ratio to the EEC (E2C).

Definition (the projected N-point correlator, arXiv:2201.07800 Eq. 2 and arXiv:2402.13864;
sources and the exact wording are in docs/e3c_feasibility.md):

    E3C(R_L) = sum_{i,j,k}  z_i z_j z_k  delta(R_L - max(dR_ij, dR_ik, dR_jk)),
    z_i = pT_i / normaliser

* **The sum runs over all ordered triples, including coincident indices** (``contact=True``,
  the default). Then ``sum w = (sum z)^3 = 1`` exactly for ``norm="sum_pt"``. Coincident
  triples are not all at R_L = 0, unlike the self-pairs of the E2C:

  - (i, i, i) sits at R_L = 0 (outside any log binning), weight z_i^3;
  - (i, i, j) and its permutations sit at R_L = dR_ij, total weight 3 z_i z_j (z_i + z_j)
    per unordered pair i < j. **These terms are inside the bins** and change the E3C;
  - distinct i < j < k: weight 6 z_i z_j z_k at the largest of the three distances.

  ``contact=False`` keeps distinct triples only (then the weights no longer sum to 1).
* **E2C with the same convention**: all ordered pairs, i.e. 2 z_i z_j at dR_ij for i < j plus
  z_i^2 at 0. This is exactly :func:`jeteec.matching.per_jet_hist` /
  :func:`jeteec.eec.per_jet_histograms`, so the existing E2C needs no change.
* **Normaliser**: ``norm="sum_pt"`` (default, the convention of this repository: the scalar pT
  sum of the particles passed in) or ``norm="jet_pt"`` (divide by the clustered jet pT, as
  arXiv:2201.07800 and arXiv:2402.13864 do). For a jet, the two differ by the factor
  ``f = sum pT / pT_jet`` per power: E2C x f^2, E3C x f^3, so **the ratio E3C/E2C of one jet
  changes by f**, and the jet-averaged ratio by a jet-by-jet reweighting. State the
  normaliser with every ratio.
* **Angle**: dR = sqrt(d eta^2 + d phi^2), phi wrapped, as in :mod:`jeteec.kinematics`.

Implementation: jets are grouped by multiplicity n; for each n the C(n, 3) index triples are
fixed, so a whole group is evaluated with array operations, in blocks that hold at most
``max_elements`` triples (peak memory roughly 100 bytes per triple, 0.5 GB by default). Cost is sum_jets C(n, 3): about 800
per charged pT > 1 GeV jet (n ~ 18), 10^4 for n ~ 40.
"""

from __future__ import annotations

from functools import lru_cache

import awkward as ak
import numpy as np

DEFAULT_BINS = np.logspace(-3, 0, 51)


@lru_cache(maxsize=256)
def _triples(n: int):
    """All index triples a < b < c of n particles, as three arrays."""
    from itertools import chain, combinations
    idx = np.fromiter(chain.from_iterable(combinations(range(n), 3)), dtype=np.int64)
    idx = idx.reshape(-1, 3)
    return idx[:, 0].copy(), idx[:, 1].copy(), idx[:, 2].copy()


@lru_cache(maxsize=256)
def _pairs(n: int):
    a, b = np.triu_indices(n, 1)
    return a.astype(np.int64), b.astype(np.int64)


def _flat(parts, field):
    return ak.to_numpy(ak.flatten(parts[field], axis=None)).astype(float)


def _bin(R, edges):
    nb = len(edges) - 1
    b = np.searchsorted(edges, R, side="right") - 1
    b[R == edges[-1]] = nb - 1
    b[(b < 0) | (b >= nb)] = -1
    return b


def _normaliser(pt_jets, n, norm, jet_pt):
    if norm == "sum_pt":
        jet_of = np.repeat(np.arange(len(n)), n)
        s = np.bincount(jet_of, weights=pt_jets, minlength=len(n))
        return np.where(s > 0, s, 1.0)
    if norm == "jet_pt":
        if jet_pt is None:
            raise ValueError('norm="jet_pt" needs jet_pt (one value per jet)')
        jet_pt = np.asarray(ak.to_numpy(jet_pt) if isinstance(jet_pt, ak.Array) else jet_pt,
                            float)
        if len(jet_pt) != len(n):
            raise ValueError("jet_pt must have one entry per jet")
        return jet_pt
    raise ValueError(f'unknown norm {norm!r}; choose "sum_pt" or "jet_pt"')


def per_jet_histograms(parts: ak.Array, bins=None, contact: bool = True, norm: str = "sum_pt",
                       jet_pt=None, max_elements: int = 5_000_000, dtype=np.float64,
                       with_e2c: bool = False):
    """Per-jet E3C bin contents ``(edges, H3)``, ``H3`` of shape (n_jets, n_bins).

    Not divided by the bin width (like :func:`jeteec.eec.per_jet_histograms`). With
    ``with_e2c=True`` returns ``(edges, H3, H2)``, the E2C of the same particles and
    normaliser (pairs i < j, weight 2 z_i z_j), so that both come from one pass.
    ``parts`` needs fields pt, eta, phi, one sublist per jet.
    """
    edges = DEFAULT_BINS if bins is None else np.asarray(bins, dtype=float)
    nb = len(edges) - 1
    n = ak.to_numpy(ak.num(parts)).astype(np.int64)
    n_jets = len(n)
    H3 = np.zeros((n_jets, nb), dtype=dtype)
    H2 = np.zeros((n_jets, nb), dtype=dtype) if with_e2c else None
    if n_jets == 0:
        return (edges, H3, H2) if with_e2c else (edges, H3)
    pt, eta, phi = (_flat(parts, f) for f in ("pt", "eta", "phi"))
    off = np.concatenate([[0], np.cumsum(n)])
    z = pt / np.repeat(_normaliser(pt, n, norm, jet_pt), n)
    for m in np.unique(n):
        if m < 2:
            continue
        jets = np.nonzero(n == m)[0]
        a2, b2 = _pairs(int(m))
        t = _triples(int(m)) if m >= 3 else None
        per_jet = max(len(a2), 0 if t is None else len(t[0]))
        step = max(1, int(max_elements // max(per_jet, 1)))
        for lo in range(0, len(jets), step):
            js = jets[lo:lo + step]
            base = off[js][:, None]                         # (B, 1) flat offset of each jet
            e, p, zz = (x[base + np.arange(m)[None, :]] for x in (eta, phi, z))   # (B, m)
            de = e[:, a2] - e[:, b2]
            dp = (p[:, a2] - p[:, b2] + np.pi) % (2 * np.pi) - np.pi
            D = np.hypot(de, dp)                            # (B, n_pairs), pair index order
            za, zb = zz[:, a2], zz[:, b2]
            local = np.arange(len(js))[:, None]
            # pairs: E2C weight and the coincident-index E3C terms
            bp = _bin(D.ravel(), edges).reshape(D.shape)
            okp = bp >= 0
            rows = np.broadcast_to(local, D.shape)[okp]
            if with_e2c:
                H2[js] += np.bincount(rows * nb + bp[okp], weights=(2 * za * zb)[okp],
                                      minlength=len(js) * nb).reshape(len(js), nb)
            if contact:
                w = 3 * za * zb * (za + zb)
                H3[js] += np.bincount(rows * nb + bp[okp], weights=w[okp],
                                      minlength=len(js) * nb).reshape(len(js), nb)
            if t is None:
                continue
            ti, tj, tk = t
            # position of pair (x, y), x < y, in the triu order of _pairs(m)
            pidx = _pair_index(int(m))
            R = np.maximum(np.maximum(D[:, pidx[ti, tj]], D[:, pidx[ti, tk]]), D[:, pidx[tj, tk]])
            w = 6 * zz[:, ti] * zz[:, tj] * zz[:, tk]
            bt = _bin(R.ravel(), edges).reshape(R.shape)
            okt = bt >= 0
            rows = np.broadcast_to(local, R.shape)[okt]
            H3[js] += np.bincount(rows * nb + bt[okt], weights=w[okt],
                                  minlength=len(js) * nb).reshape(len(js), nb)
    return (edges, H3, H2) if with_e2c else (edges, H3)


@lru_cache(maxsize=256)
def _pair_index(n: int):
    a, b = _pairs(n)
    out = np.full((n, n), -1, dtype=np.int64)
    out[a, b] = np.arange(len(a))
    out[b, a] = np.arange(len(a))
    return out


def total_weight(parts: ak.Array, contact: bool = True) -> np.ndarray:
    """Per-jet total E3C weight including R_L = 0 (``norm="sum_pt"``): 1 with contact terms.

    With ``contact=False`` it is ``1 - 3 sum z^2 + 2 sum z^3`` (the distinct-triple part of
    (sum z)^3). A check on any new sample, like :func:`jeteec.eec.normalisation_check`.
    """
    pt = ak.Array(parts.pt)
    z = pt / ak.sum(pt, axis=1)
    if contact:
        return ak.to_numpy(ak.sum(z, axis=1) ** 3)
    s1, s2, s3 = (ak.to_numpy(ak.sum(z**k, axis=1)) for k in (1, 2, 3))
    return s1**3 - 3 * s1 * s2 + 2 * s3


def brute_force(pt, eta, phi, bins=None, contact=True):
    """Reference E3C of one jet by explicit loops over ordered triples (for tests only)."""
    edges = DEFAULT_BINS if bins is None else np.asarray(bins, dtype=float)
    pt, eta, phi = (np.asarray(x, float) for x in (pt, eta, phi))
    z = pt / pt.sum()
    n = len(z)

    def dr(a, b):
        dp = (phi[a] - phi[b] + np.pi) % (2 * np.pi) - np.pi
        return float(np.hypot(eta[a] - eta[b], dp))

    h = np.zeros(len(edges) - 1)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if not contact and len({i, j, k}) < 3:
                    continue
                R = max(dr(i, j), dr(i, k), dr(j, k))
                b = _bin(np.array([R]), edges)[0]
                if b >= 0:
                    h[b] += z[i] * z[j] * z[k]
    return h
