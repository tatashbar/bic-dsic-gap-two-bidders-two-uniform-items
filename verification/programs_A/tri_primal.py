# Primal LP for the Bayesian problem on an ARBITRARY triangulation of [0,1]^2 (no item symmetry imposed).
# u piecewise linear on the triangles (nodal values), gradient g_T in [0,1]^2 on each triangle, convexity across
# every interior edge (local convexity of a PL function on a convex domain gives global convexity), u >= 0,
# revenue 2 sum_T |T| (g_T . centroid_T - mean of u at the vertices of T)   (exact for PL u),
# supply for each item i and t_k = k/K:  sum_T |T| (g_{T,i} - t_k)^+ <= (1 - t_k)^2/2 - 1/(8K^2),
# with the threshold-window restriction of primal_window.py (a restriction of the full LP for any windows).
# Output: menu pieces (g_T, pi_T) with pi_T = g_T . v - u(v) for a vertex v of T.
import time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def mesh_data(P, T):
    P = np.asarray(P, float); T = np.asarray(T, int)
    # orient counter-clockwise
    v0, v1, v2 = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    det = (v1[:, 0] - v0[:, 0]) * (v2[:, 1] - v0[:, 1]) - (v1[:, 1] - v0[:, 1]) * (v2[:, 0] - v0[:, 0])
    T = T.copy(); flip = det < 0
    T[flip, 1], T[flip, 2] = T[flip, 2].copy(), T[flip, 1].copy()
    keep = np.abs(det) > 1e-14
    T = T[keep]
    v0, v1, v2 = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    area = 0.5 * np.abs((v1[:, 0] - v0[:, 0]) * (v2[:, 1] - v0[:, 1]) - (v1[:, 1] - v0[:, 1]) * (v2[:, 0] - v0[:, 0]))
    # gradient operator: g_T = G_T @ (u0, u1, u2)
    G = np.zeros((len(T), 2, 3))
    for t in range(len(T)):
        M = np.array([P[T[t, 1]] - P[T[t, 0]], P[T[t, 2]] - P[T[t, 0]]])   # rows: edge vectors
        Minv = np.linalg.inv(M)                                            # g = Minv @ (u1 - u0, u2 - u0)
        G[t, :, 0] = -Minv[:, 0] - Minv[:, 1]
        G[t, :, 1] = Minv[:, 0]
        G[t, :, 2] = Minv[:, 1]
    # interior edges
    emap = {}
    for t in range(len(T)):
        for a in range(3):
            e = tuple(sorted((T[t, a], T[t, (a + 1) % 3])))
            emap.setdefault(e, []).append(t)
    inner = [(e, ts) for e, ts in emap.items() if len(ts) == 2]
    return P, T, area, G, inner


def solve(P, T, K, lo=None, hi=None, method='highs-ipm', md=None, convex=True, pmax=1.0):
    P, T, area, G, inner = md if md is not None else mesh_data(P, T)
    nT = len(T); nP = len(P)
    if lo is None:
        lo = np.zeros((2, nT), int); hi = np.full((2, nT), K, int)
    aux = {}
    for i in range(2):
        for t in range(nT):
            for k in range(lo[i, t], hi[i, t]):
                aux[(i, t, k)] = nP + len(aux)
    nv = nP + len(aux)
    cent = (P[T[:, 0]] + P[T[:, 1]] + P[T[:, 2]]) / 3
    cost = np.zeros(nv)
    for t in range(nT):
        for a in range(3):
            # g_T . centroid contributes G[t,:,a] . cent  times u_{T[t,a]}; minus mean of u: -1/3
            cost[T[t, a]] -= 2 * area[t] * (G[t, 0, a] * cent[t, 0] + G[t, 1, a] * cent[t, 1] - 1.0 / 3)
    R, C, V, B = [], [], [], []
    r = [0]

    def row(cols, vals, rhs):
        R.extend([r[0]] * len(cols)); C.extend(cols); V.extend(vals); B.append(rhs); r[0] += 1
    for t in range(nT):
        cols = list(T[t])
        for i in range(2):
            lowl = (lo[i, t] - 1) / K if lo[i, t] >= 1 else 0.0
            upl = min(pmax, hi[i, t] / K) if hi[i, t] < K else pmax
            row(cols, list(-G[t, i]), -lowl)          # g_i >= lowl
            row(cols, list(G[t, i]), upl)             # g_i <= upl
            for k in range(lo[i, t], hi[i, t]):
                row(cols + [aux[(i, t, k)]], list(G[t, i]) + [-1.0], k / K)
    for (e, (t1, t2)) in (inner if convex else []):
        # normal of edge e pointing from t1 to t2
        p, q = P[e[0]], P[e[1]]
        n = np.array([q[1] - p[1], -(q[0] - p[0])])
        third = [v for v in T[t2] if v not in e][0]
        if np.dot(P[third] - p, n) < 0:
            n = -n
        # convexity: (g_t2 - g_t1) . n >= 0   ->  (g_t1 - g_t2) . n <= 0
        cols = list(T[t1]) + list(T[t2])
        vals = list(G[t1].T @ n) + list(-(G[t2].T @ n))
        row(cols, vals, 0.0)
    for i in range(2):
        for k in range(K):
            tk = k / K
            rhs = (1 - tk) ** 2 / 2 - 1.0 / (8 * K * K)
            cols, vals = [], []
            for t in range(nT):
                if k < lo[i, t]:
                    cols += list(T[t]); vals += list(area[t] * G[t, i]); rhs += area[t] * tk
                elif k < hi[i, t]:
                    cols.append(aux[(i, t, k)]); vals.append(area[t])
            row(cols, vals, rhs)
    A = coo_matrix((V, (R, C)), shape=(r[0], nv)).tocsr()
    A.sum_duplicates()
    res = linprog(cost, A_ub=A, b_ub=np.array(B), bounds=[(0.0, None)] * nv, method=method)
    if res.status != 0:
        return None, None, res
    u = res.x[:nP]
    g = np.einsum('tia,ta->ti', G, u[T])
    return -res.fun, (u, g), res


def run(P, T, K, width=4, maxit=40, verbose=True, g0=None, method='highs-ds', convex=True, pmax=1.0):
    md = mesh_data(P, T)
    P, T, area, G, inner = md
    nT = len(T)
    lo = np.zeros((2, nT), int); hi = np.full((2, nT), K, int)
    first = True
    if g0 is not None:
        cent = (P[T[:, 0]] + P[T[:, 1]] + P[T[:, 2]]) / 3
        gg = g0(cent)                       # shape (2, nT)
        kc = np.floor(gg * K).astype(int)
        lo = np.where(gg <= 1e-9, 0, np.maximum(kc - 2 * width, 0)); hi = np.minimum(kc + 2 * width + 1, K)
        first = False
    t0 = time.time(); best = None
    for it in range(1, maxit + 1):
        if first:
            # first pass: coarse full LP with K0 thresholds to get a starting point cheaply
            val, sol, res = solve(P, T, K, lo, hi, md=md, method=method, convex=convex, pmax=pmax) if K <= 32 else (None, None, None)
            if val is None:
                K0 = 32
                v0, sol0, _ = solve(P, T, K0, md=md, method=method, convex=convex, pmax=pmax)
                g = sol0[1]
                kc = np.floor(g.T * K).astype(int)
                lo = np.maximum(kc - 3 * width, 0); hi = np.minimum(kc + 3 * width + 1, K)
                lo = np.where(g.T <= 1e-9, 0, lo)
                first = False
                continue
            first = False
        else:
            val, sol, res = solve(P, T, K, lo, hi, md=md, method=method, convex=convex, pmax=pmax)
        if val is None:
            print('  it', it, 'window LP failed (%s); widening all windows' % res.message[:40], flush=True)
            if lo.max() > 0:
                lo = np.zeros_like(lo)                 # first drop every lower window limit
            else:
                hi = np.minimum(hi + 4 * width, K)     # then widen the upper limits
            continue
        u, g = sol
        gt = g.T
        tl = (lo >= 1) & (gt <= (lo - 1) / K + 1e-9)
        th = (hi < K) & (gt >= hi / K - 1e-9)
        nt = int(tl.sum() + th.sum())
        if verbose:
            print('  it %d value %.9f aux %d tight %d time %.0fs' % (it, val, int((hi - lo).sum()), nt, time.time() - t0), flush=True)
        best = (val, u, g)
        if nt == 0:
            break
        kc = np.floor(gt * K).astype(int)
        lo_n = np.where(gt <= 1e-9, 0, np.maximum(kc - width, 0)); hi_n = np.minimum(kc + width + 1, K)
        lo = np.where(tl, np.maximum(lo - 2 * width, 0), lo_n)
        hi = np.where(th, np.minimum(hi + 2 * width, K), hi_n)
    val, u, g = best
    pi = np.einsum('ti,ti->t', g, P[T[:, 0]]) - u[T[:, 0]]
    return val, u, g, pi, md


def uniform_mesh(N):
    xs = np.linspace(0, 1, N + 1)
    P = np.array([(x, y) for y in xs for x in xs])
    idx = lambda i, j: j * (N + 1) + i
    T = []
    for i in range(N):
        for j in range(N):
            # cut by the anti-diagonal, as in primal_pl_lp.py
            T.append((idx(i, j), idx(i + 1, j), idx(i, j + 1)))
            T.append((idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)))
    return P, np.array(T)


if __name__ == '__main__':
    import sys
    N, K = int(sys.argv[1]), int(sys.argv[2])
    P, T = uniform_mesh(N)
    out = run(P, T, K)
    print('uniform N %d K %d value %.9f' % (N, K, out[0]))
