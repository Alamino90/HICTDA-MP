# SPDX-License-Identifier: Apache-2.0
"""Distances, filtrations and persistence summaries."""
import numpy as np
from ripser import ripser

EPS = 1e-5
MODES = ("inverse", "linear")
LOG_MODES = ("inverse",)             # H1/H2 bar length = log(death / birth)
EMPTY = np.zeros((0, 2))


def contact_to_distance(values, mode):
    """Contacts -> distances."""
    if mode == "inverse":
        D = 1.0 / (values + EPS)
    elif mode == "linear":
        off = values[~np.eye(len(values), dtype=bool)]
        top = np.percentile(off, 99) or off.max()
        if top <= 0:
            raise ValueError("No contacts between different bins.")
        D = 1.0 - np.clip(values / top, 0, 1)
    else:
        raise ValueError(f"mode must be one of {MODES}")
    D = 0.5 * (D + D.T)
    np.fill_diagonal(D, 0)
    return D


def max_scale(D, contacts, q):
    """Quantile of distances, never beyond the largest observed-contact distance."""
    iu = np.triu_indices(len(D), 1)
    seen = D[iu][contacts[iu] > 0]
    if seen.size == 0:
        raise ValueError("No contacts between different bins.")
    t, top = float(np.quantile(D[iu], q)), float(seen.max())
    return min(t, top), t > top


def codensity(D, k):
    return np.partition(D, k, axis=1)[:, k]


def delta_grid(D, thresh, mode, n):
    """Log-spaced in inverse mode, so that strong contacts are resolved."""
    if mode not in LOG_MODES:
        return np.linspace(0, thresh, n)
    low = float(D[np.triu_indices(len(D), 1)].min())
    return np.geomspace(min(low, thresh), thresh, n)


def _rips(D, thresh, maxdim):
    dgms = list(ripser(D, distance_matrix=True, maxdim=maxdim, thresh=thresh)["dgms"])
    return dgms + [EMPTY] * (3 - len(dgms))


def _h2_plan(n, maxdim, h2_max_bins):
    if maxdim < 2:
        return "off", 1
    return ("ok", 2) if 3 <= n <= h2_max_bins else ("skipped", 1)


def slice_ph(D, c, keep, thresh, maxdim=1, h2_max_bins=300):
    """Rips persistence of the `keep` fraction of densest bins."""
    rho = float(np.quantile(c, keep))
    idx = np.where(c <= rho)[0]
    status, md = _h2_plan(len(idx), maxdim, h2_max_bins)
    return idx, rho, _rips(D[np.ix_(idx, idx)], thresh, md), status


def degree_rips_matrix(D, c):
    """Edge (i, j) enters at max(d_ij, c_i, c_j): the diagonal rho = delta at fixed k."""
    Dm = np.maximum(D, np.maximum.outer(c, c))
    np.fill_diagonal(Dm, 0.0)
    return Dm


def degree_rips_h0(Dm, births, thresh):
    """H0 with node birth times: minimum spanning tree and the elder rule."""
    n = len(births)
    if n == 0:
        return EMPTY
    in_tree, best, par = np.zeros(n, bool), np.full(n, np.inf), np.full(n, -1)
    best[0] = 0.0
    edges = []
    for _ in range(n):
        j = int(np.argmin(np.where(in_tree, np.inf, best)))
        in_tree[j] = True
        if par[j] >= 0:
            edges.append((float(Dm[j, par[j]]), j, int(par[j])))
        upd = (~in_tree) & (Dm[j] < best)
        best[upd] = Dm[j][upd]
        par[upd] = j
    root, birth = list(range(n)), [float(b) for b in births]

    def find(x):
        while root[x] != x:
            root[x] = root[root[x]]
            x = root[x]
        return x

    bars = []
    for w, u, v in sorted(edges):
        if w > thresh:
            break
        ru, rv = find(u), find(v)
        if ru == rv:
            continue
        if birth[ru] > birth[rv]:
            ru, rv = rv, ru
        if w > birth[rv]:
            bars.append((birth[rv], w))
        root[rv] = ru
    bars += [(birth[i], np.inf) for i in range(n) if find(i) == i]
    return np.array(bars, float).reshape(-1, 2)


def degree_rips_ph(D, c, thresh, maxdim=1, h2_max_bins=300):
    idx = np.where(c <= thresh)[0]
    status, md = _h2_plan(len(idx), maxdim, h2_max_bins)
    dgms = [EMPTY, EMPTY, EMPTY]
    if len(idx):
        cs = c[idx]
        Dm = degree_rips_matrix(D[np.ix_(idx, idx)], cs)
        if len(idx) >= 3:
            dgms = _rips(Dm, thresh, md)
        dgms[0] = degree_rips_h0(Dm, cs, thresh)
    return idx, dgms, status


def bar_lengths(dgm, cap, log=False):
    """Bar lengths, with bars cut at `cap`. log=True gives log(death / birth)."""
    if len(dgm) == 0:
        return np.zeros(0)
    b, d = dgm[:, 0], np.minimum(dgm[:, 1], cap)
    if log:
        b = np.maximum(b, np.finfo(float).tiny)
        return np.log(np.maximum(d, b) / b)
    return np.maximum(d - b, 0.0)


def diagram_stats(dgm, cap, cutoff, log=False):
    L = bar_lengths(dgm, cap, log)
    p = L[L > 0]
    ent = float(-(p / p.sum() * np.log(p / p.sum())).sum()) if p.size else 0.0
    return dict(n_total=len(L), n_sig=int((L >= cutoff).sum()),
                n_alive=int(np.isinf(dgm[:, 1]).sum()) if len(dgm) else 0,
                max_length=float(L.max()) if L.size else 0.0,
                total_length=float(L.sum()), entropy=ent)


def betti_curve(dgm, deltas):
    if len(dgm) == 0:
        return np.zeros(len(deltas), int)
    return ((dgm[:, :1] <= deltas[None, :]) & (dgm[:, 1:] > deltas[None, :])).sum(0)


def self_check():
    """Known answers: a square has exactly one loop."""
    p = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    h1 = ripser(np.linalg.norm(p[:, None] - p[None], axis=2), distance_matrix=True, maxdim=1)["dgms"][1]
    h0 = degree_rips_h0(np.array([[0.0, 1.0], [1.0, 0.0]]), np.array([0.1, 0.2]), 2.0)
    if not (len(h1) == 1 and np.allclose(h1[0], [1, 2 ** 0.5], atol=1e-5)
            and sorted(map(tuple, h0.tolist())) == [(0.1, np.inf), (0.2, 1.0)]):
        raise RuntimeError("Self-check failed: reinstall ripser.")
    return True
