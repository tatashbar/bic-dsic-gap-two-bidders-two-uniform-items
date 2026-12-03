# Triangulations of [0,1]^2 that contain given straight feature segments as (unions of) edges.
# Method: background grid of spacing h; delete background points closer than 0.5 h to a feature segment;
# put points on each segment at spacing <= 0.7 h (end points included) and on the boundary; Delaunay.
# Then check that every consecutive pair of feature points is an edge of the triangulation (reported).
import numpy as np
from scipy.spatial import Delaunay


def seg_dist(P, a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    d = b - a; L2 = d @ d
    t = np.clip(((P - a) @ d) / L2, 0, 1)
    Q = a + t[:, None] * d
    return np.linalg.norm(P - Q, axis=1)


def build(h, segments, sub=0.7, keep=0.5):
    n = int(round(1 / h))
    xs = np.linspace(0, 1, n + 1)
    P = np.array([(x, y) for y in xs for x in xs])
    mask = np.ones(len(P), bool)
    for a, b in segments:
        mask &= seg_dist(P, a, b) > keep * h
    # keep the corners and boundary points unless very close to a feature point on the boundary
    P = P[mask]
    feat = []
    chains = []
    for a, b in segments:
        a = np.asarray(a, float); b = np.asarray(b, float)
        m = max(1, int(np.ceil(np.linalg.norm(b - a) / (sub * h))))
        pts = [a + (b - a) * k / m for k in range(m + 1)]
        chains.append(pts)
        feat += pts
    feat = np.array(feat)
    allp = np.vstack([P, feat, [[0, 0], [1, 0], [0, 1], [1, 1]]])
    # merge duplicates
    key = np.round(allp * 1e9).astype(np.int64)
    _, ui = np.unique(key, axis=0, return_index=True)
    allp = allp[np.sort(ui)]
    tri = Delaunay(allp)
    T = tri.simplices
    # edge check
    edges = set()
    for t in T:
        for i in range(3):
            edges.add(tuple(sorted((t[i], t[(i + 1) % 3]))))
    key = {tuple(np.round(p * 1e9).astype(np.int64)): i for i, p in enumerate(allp)}
    missing = 0
    for pts in chains:
        for p, q in zip(pts[:-1], pts[1:]):
            i = key[tuple(np.round(p * 1e9).astype(np.int64))]; j = key[tuple(np.round(q * 1e9).astype(np.int64))]
            if tuple(sorted((i, j))) not in edges:
                missing += 1
    return allp, T, missing


def mv_segments(p, c, extra=()):
    """Feature lines suggested by the N = 32 solution: x1 = p for x2 in [0, c - p], x2 = p for x1 in [0, c - p],
    and the bundle line x1 + x2 = c between (p, c - p) and (c - p, p)."""
    segs = [((p, 0.0), (p, c - p)), ((0.0, p), (c - p, p)), ((p, c - p), (c - p, p))]
    return segs + list(extra)


def guess_from_grid(npz='primalwin_N32_K128.npz'):
    """q(x) guess from a uniform primal_window solution: q1 at x from the nearest horizontal edge, q2 by symmetry."""
    d = np.load(npz); Pe = d['P']; N = int(round(np.sqrt(len(Pe) + 0.25) - 0.5))
    while N * (N + 1) != len(Pe):
        N += 1
    G = Pe.reshape(N, N + 1)            # edges (i, j) in order i-major, j = 0..N
    def g0(X):
        i1 = np.clip((X[:, 0] * N).astype(int), 0, N - 1); j1 = np.clip(np.rint(X[:, 1] * N).astype(int), 0, N)
        i2 = np.clip((X[:, 1] * N).astype(int), 0, N - 1); j2 = np.clip(np.rint(X[:, 0] * N).astype(int), 0, N)
        return np.vstack([G[i1, j1], G[i2, j2]])
    return g0


def mv_nodes(h, p, c):
    """1-D nodes containing 0, c - p, p, c, 1, reflection-symmetric under x -> c - x on [0, c], spacing <= h.
    In the tensor grid with anti-diagonal cuts, the line x1 + x2 = c is then a union of mesh edges, and
    x1 = p, x2 = p are grid lines."""
    a, b = sorted((c - p, p))
    def piece(l, r):
        m = max(1, int(np.ceil((r - l) / h - 1e-12)))
        return list(l + (r - l) * np.arange(m) / m)
    left = piece(0.0, a)                       # [0, a)
    mid = piece(a, b)                          # [a, b), b - a symmetric about c/2 by construction
    mid_full = mid + [b]
    # make the middle piece reflection symmetric: equal spacing already is
    right = [c - x for x in reversed(left)]    # (b, c] reflected from [0, a)
    nodes = left + mid_full[:] + right[:-1] if False else left + mid + [b] + [c - x for x in reversed(left[1:])] + [c]
    tail = piece(c, 1.0)[1:] + [1.0]
    xs = np.array(sorted(set(np.round(np.array(nodes + tail), 15))))
    return xs


def tensor_antidiag(xs):
    n = len(xs) - 1
    P = np.array([(x, y) for y in xs for x in xs])
    idx = lambda i, j: j * (n + 1) + i
    T = []
    for i in range(n):
        for j in range(n):
            T.append((idx(i, j), idx(i + 1, j), idx(i, j + 1)))
            T.append((idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)))
    return P, np.array(T)


def tensor_crisscross(xs):
    """each tensor cell split by both diagonals into 4 triangles around its centre"""
    n = len(xs) - 1
    P = [(x, y) for y in xs for x in xs]
    idx = lambda i, j: j * (n + 1) + i
    T = []
    for i in range(n):
        for j in range(n):
            cidx = len(P); P.append(((xs[i] + xs[i + 1]) / 2, (xs[j] + xs[j + 1]) / 2))
            a, b, c_, d = idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)
            T += [(a, b, cidx), (b, c_, cidx), (c_, d, cidx), (d, a, cidx)]
    return np.array(P), np.array(T)


def guess_from_tri(npz):
    """q(x) guess from a saved triangulated solution (P, T, g): gradient of the triangle with nearest centroid"""
    from scipy.spatial import cKDTree
    d = np.load(npz); P, T, g = d['P'], d['T'], d['g']
    cent = (P[T[:, 0]] + P[T[:, 1]] + P[T[:, 2]]) / 3
    tree = cKDTree(cent)
    def g0(X):
        _, i = tree.query(X)
        return g[i].T
    return g0
