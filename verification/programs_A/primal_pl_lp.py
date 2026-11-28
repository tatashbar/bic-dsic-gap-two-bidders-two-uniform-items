# Programs A: primal linear programme for the Bayesian problem, restricted to interim
# utilities u that are piecewise linear on a fixed triangulation of [0,1]^2 (N x N cells, each cut by the
# anti-diagonal), symmetric in the two items. Floating point; the output is a menu for certify_lower.py.
#
#   maximise  2 * int (x . grad u - u) dx  =  2 * [ int_{x1=1} u + int_{x2=1} u - 3 int u ]
#   subject to  u >= 0 at the nodes, gradient in [0,1]^2 on every triangle,
#               local convexity across every interior edge (hence u convex),
#               supply:  sum_e w_e (P_e - t_k)^+  <=  (1 - t_k)^2 / 2 - 1/(8 K^2)   for t_k = k/K, k = 0..K-1,
#   where P_e are the values of d u / d x1 (one per horizontal mesh edge e, weight h^2, or h^2/2 on the bottom
#   and top rows). The left side is convex in t and the bound is a quadratic with second derivative 1, so the
#   margin 1/(8 K^2) makes the condition hold for EVERY t in [0, 1 - 1/K]; on the last interval P <= 1 - 1/K is
#   imposed... (not needed: see the bound P_e <= pmax below).
# Usage: python primal_pl_lp.py N K [pmax]
import sys, time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def build(N, K, pmax=1.0):
    h = 1.0 / N
    idx = {}

    def U(i, j):                       # node variable with symmetry u(i, j) = u(j, i)
        key = (min(i, j), max(i, j))
        if key not in idx:
            idx[key] = len(idx)
        return idx[key]
    for i in range(N + 1):
        for j in range(i, N + 1):
            U(i, j)
    nU = len(idx)
    # horizontal edges e = (i, j): from node (i, j) to (i+1, j); P_e = (u(i+1, j) - u(i, j)) / h
    edges = [(i, j) for i in range(N) for j in range(N + 1)]
    wgt = {e: (h * h / 2 if e[1] in (0, N) else h * h) for e in edges}
    nE = len(edges)
    eid = {e: k for k, e in enumerate(edges)}

    def W(e, k):                       # aux variable >= (P_e - t_k)^+, k = 0..K-1
        return nU + eid[e] * K + k
    nv = nU + nE * K
    # objective (minimise the negative)
    cost = np.zeros(nv)
    node_w = np.zeros((N + 1, N + 1))  # coefficient of u(i, j) in  int_{x1=1} u + int_{x2=1} u - 3 int u
    for j in range(N + 1):
        tw = h / 2 if j in (0, N) else h
        node_w[N, j] += tw
        node_w[j, N] += tw
    for i in range(N):
        for j in range(N):
            # lower triangle (i,j),(i+1,j),(i,j+1); upper triangle (i+1,j),(i,j+1),(i+1,j+1); each area h^2/2
            for (a, b) in ((i, j), (i + 1, j), (i, j + 1)):
                node_w[a, b] -= 3 * (h * h / 2) / 3
            for (a, b) in ((i + 1, j), (i, j + 1), (i + 1, j + 1)):
                node_w[a, b] -= 3 * (h * h / 2) / 3
    for i in range(N + 1):
        for j in range(N + 1):
            cost[U(i, j)] -= 2 * node_w[i, j]
    R, C, V, b = [], [], [], []
    r = 0

    def row(terms, rhs):
        nonlocal r
        for c, v in terms:
            R.append(r); C.append(c); V.append(v)
        b.append(rhs)
        r += 1
    for (i, j) in edges:
        row([(U(i + 1, j), -1.0), (U(i, j), 1.0)], 0.0)                     # P_e >= 0
        row([(U(i + 1, j), 1.0), (U(i, j), -1.0)], pmax * h)                # P_e <= pmax
    for i in range(N):
        for j in range(N):
            # across the anti-diagonal of the cell: u(i,j) + u(i+1,j+1) >= u(i+1,j) + u(i,j+1)
            row([(U(i + 1, j), 1.0), (U(i, j + 1), 1.0), (U(i, j), -1.0), (U(i + 1, j + 1), -1.0)], 0.0)
    for i in range(N - 1):
        for j in range(N):
            # across the vertical mesh edge x1 = (i+1)h: P on lower triangle of cell (i+1, j) >= P on upper of (i, j)
            row([(U(i + 1, j + 1), 1.0), (U(i, j + 1), -1.0), (U(i + 2, j), -1.0), (U(i + 1, j), 1.0)], 0.0)
    # (the conditions across horizontal mesh edges are the mirror images and hold by symmetry)
    for e in edges:
        i, j = e
        for k in range(K):
            # W >= P_e - t_k  <=>  (u(i+1,j) - u(i,j))/h - W <= t_k
            row([(U(i + 1, j), 1.0 / h), (U(i, j), -1.0 / h), (W(e, k), -1.0)], k / K)
    for k in range(K):
        t = k / K
        row([(W(e, k), wgt[e]) for e in edges], (1 - t) ** 2 / 2 - 1.0 / (8 * K * K))
    A = coo_matrix((V, (R, C)), shape=(r, nv)).tocsr()
    bounds = [(0.0, None)] * nv
    return cost, A, np.array(b), bounds, idx, nU, h


def solve(N, K, pmax=1.0):
    cost, A, b, bounds, idx, nU, h = build(N, K, pmax)
    t0 = time.time()
    res = linprog(cost, A_ub=A, b_ub=b, bounds=bounds, method='highs')
    print('N', N, 'K', K, 'pmax', pmax, 'vars', len(cost), 'rows', len(b), 'status', res.status,
          'revenue of the piecewise-linear optimum %.6f' % (-res.fun), 'time %.0fs' % (time.time() - t0), flush=True)
    u = np.zeros((N + 1, N + 1))
    for (i, j), k in idx.items():
        u[i, j] = u[j, i] = res.x[k]
    # menu: one piece per triangle
    Q, T = [[0.0, 0.0]], [0.0]
    for i in range(N):
        for j in range(N):
            q = ((u[i + 1, j] - u[i, j]) / h, (u[i, j + 1] - u[i, j]) / h)          # lower triangle
            Q.append(q); T.append(q[0] * i * h + q[1] * j * h - u[i, j])
            q = ((u[i + 1, j + 1] - u[i, j + 1]) / h, (u[i + 1, j + 1] - u[i + 1, j]) / h)   # upper triangle
            Q.append(q); T.append(q[0] * (i + 1) * h + q[1] * (j + 1) * h - u[i + 1, j + 1])
    Q = np.clip(np.array(Q), 0.0, 1.0)
    T = np.array(T)
    np.savez('plmenu_N%d_K%d.npz' % (N, K), Q=Q, T=T, u=u)
    return -res.fun


if __name__ == '__main__':
    N, K = int(sys.argv[1]), int(sys.argv[2])
    pmax = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    solve(N, K, pmax)
