# Primal piecewise-linear LP of primal_pl_lp.py (same triangulation, same objective, same local convexity,
# same supply rows with margin 1/(8K^2)), made small by threshold windows.
#
# For an edge e and a threshold t_k the supply term (P_e - t_k)^+ is handled in one of three ways:
#   k <  lo(e):  replaced by (P_e - t_k)           (>= (P_e - t_k)^+ only if P_e >= t_k; we impose P_e >= t_{lo(e)-1}... see below)
#   lo(e) <= k < hi(e): auxiliary variable W >= P_e - t_k, W >= 0 (exact)
#   k >= hi(e):  replaced by 0, with the constraint P_e <= t_{hi(e)}
# Replacing (P - t)^+ by (P - t) is an over-estimate whenever P < t, and replacing it by 0 under P <= t is exact.
# Hence for ANY windows the LP is a restriction of the full LP (its value is <= the full value, and its solution
# satisfies the full supply rows). Windows are re-centred on the current P_e until no P_e sits on a window edge
# where moving the edge could help; at that point the value equals the full LP value.
# Usage: python primal_window.py N K [width] [pmax]
import sys, time, os
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def geometry(N):
    h = 1.0 / N
    idx = {}

    def U(i, j):
        key = (min(i, j), max(i, j))
        if key not in idx:
            idx[key] = len(idx)
        return idx[key]
    for i in range(N + 1):
        for j in range(i, N + 1):
            U(i, j)
    edges = [(i, j) for i in range(N) for j in range(N + 1)]
    wgt = np.array([h * h / 2 if j in (0, N) else h * h for (i, j) in edges])
    node_w = np.zeros((N + 1, N + 1))
    for j in range(N + 1):
        tw = h / 2 if j in (0, N) else h
        node_w[N, j] += tw
        node_w[j, N] += tw
    for i in range(N):
        for j in range(N):
            for (a, b) in ((i, j), (i + 1, j), (i, j + 1)):
                node_w[a, b] -= h * h / 2
            for (a, b) in ((i + 1, j), (i, j + 1), (i + 1, j + 1)):
                node_w[a, b] -= h * h / 2
    return h, idx, U, edges, wgt, node_w


def solve_window(N, K, lo, hi, pmax=1.0, geo=None, method='highs-ipm'):
    h, idx, U, edges, wgt, node_w = geo
    nU = len(idx)
    nE = len(edges)
    # auxiliary variables
    aux = {}
    for e in range(nE):
        for k in range(lo[e], hi[e]):
            aux[(e, k)] = nU + len(aux)
    nv = nU + len(aux)
    cost = np.zeros(nv)
    for i in range(N + 1):
        for j in range(N + 1):
            cost[U(i, j)] -= 2 * node_w[i, j]
    R, C, V, B = [], [], [], []
    r = [0]

    def row(terms, rhs):
        for c, v in terms:
            R.append(r[0]); C.append(c); V.append(v)
        B.append(rhs); r[0] += 1
    for e, (i, j) in enumerate(edges):
        a, b = U(i + 1, j), U(i, j)
        # P_e = (u_a - u_b)/h ; lower limit: P_e >= t_{lo-1} if lo >= 1 (so that the linear replacement is exact
        # for k <= lo-1);  P_e >= 0 always
        lowlim = (lo[e] - 1) / K if lo[e] >= 1 else 0.0
        row([(a, -1.0), (b, 1.0)], -lowlim * h)
        uplim = min(pmax, hi[e] / K) if hi[e] < K else pmax
        row([(a, 1.0), (b, -1.0)], uplim * h)
        for k in range(lo[e], hi[e]):
            row([(a, 1.0 / h), (b, -1.0 / h), (aux[(e, k)], -1.0)], k / K)
    for i in range(N):
        for j in range(N):
            row([(U(i + 1, j), 1.0), (U(i, j + 1), 1.0), (U(i, j), -1.0), (U(i + 1, j + 1), -1.0)], 0.0)
    for i in range(N - 1):
        for j in range(N):
            row([(U(i + 1, j + 1), 1.0), (U(i, j + 1), -1.0), (U(i + 2, j), -1.0), (U(i + 1, j), 1.0)], 0.0)
    # supply rows, k = 0..K-1:  sum_{e: k < lo(e)} w_e (P_e - t_k) + sum_{e: lo<=k<hi} w_e W_ek <= (1-t_k)^2/2 - 1/(8K^2)
    for k in range(K):
        t = k / K
        terms = {}
        rhs = (1 - t) ** 2 / 2 - 1.0 / (8 * K * K)
        for e, (i, j) in enumerate(edges):
            if k < lo[e]:
                a, b = U(i + 1, j), U(i, j)
                terms[a] = terms.get(a, 0.0) + wgt[e] / h
                terms[b] = terms.get(b, 0.0) - wgt[e] / h
                rhs += wgt[e] * t
            elif k < hi[e]:
                terms[aux[(e, k)]] = wgt[e]
        row(list(terms.items()), rhs)
    A = coo_matrix((V, (R, C)), shape=(r[0], nv)).tocsr()
    bounds = [(0.0, None)] * nv
    res = linprog(cost, A_ub=A, b_ub=np.array(B), bounds=bounds, method=method)
    if res.status != 0:
        return None, None, res
    u = np.zeros((N + 1, N + 1))
    for (i, j), k in idx.items():
        u[i, j] = u[j, i] = res.x[k]
    P = np.array([(u[i + 1, j] - u[i, j]) / h for (i, j) in edges])
    return -res.fun, (u, P), res


def run(N, K, width=6, pmax=1.0, maxit=30):
    geo = geometry(N)
    edges = geo[3]
    nE = len(edges)
    # start: windows from a coarse guess P(x) = x1 above 1/2 (separate selling), wide
    i_arr = np.array([e[0] for e in edges])
    P0 = np.where((i_arr + 0.5) / N > 0.5, (i_arr + 0.5) / N, 0.0)
    lo = np.zeros(nE, dtype=int); hi = np.zeros(nE, dtype=int)

    def centre(P, w):
        kc = np.floor(P * K).astype(int)
        l = np.maximum(kc - w, 0)
        hh = np.minimum(kc + w + 1, K)
        l = np.where(P <= 1e-12, 0, l)              # an edge at P = 0 keeps its window at the bottom
        return l, hh
    lo, hi = centre(P0, 3 * width)
    t0 = time.time()
    best = None
    for it in range(1, maxit + 1):
        val, sol, res = solve_window(N, K, lo, hi, pmax, geo)
        if val is None:
            print('it', it, 'infeasible or failed:', res.message, flush=True)
            lo, hi = centre(P0, 3 * width)
            lo = np.zeros(nE, dtype=int)
            continue
        u, P = sol
        # an edge is "tight" if its P sits within 1e-9 of a window limit that is not a natural limit (0 or pmax)
        tl = (lo >= 1) & (P <= (lo - 1) / K + 1e-9)
        th = (hi < K) & (P >= hi / K - 1e-9)
        ntight = int(tl.sum() + th.sum())
        print('it %d value %.9f aux %d tight edges %d time %.0fs' %
              (it, val, int((hi - lo).sum()), ntight, time.time() - t0), flush=True)
        best = (val, u, P)
        if ntight == 0:
            break
        lo_new, hi_new = centre(P, width)
        # widen where tight, never shrink a window that was tight
        lo = np.where(tl, np.maximum(lo - 2 * width, 0), lo_new)
        hi = np.where(th, np.minimum(hi + 2 * width, K), hi_new)
        P0 = P
    val, u, P = best
    print('N %d K %d FINAL primal value %.9f time %.0fs' % (N, K, val, time.time() - t0), flush=True)
    np.savez('primalwin_N%d_K%d.npz' % (N, K), u=u, P=P, value=val)
    return val


if __name__ == '__main__':
    N, K = int(sys.argv[1]), int(sys.argv[2])
    width = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    pmax = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
    run(N, K, width, pmax)
