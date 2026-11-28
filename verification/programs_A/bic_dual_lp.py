# Programs A: floating-point prototype of the dual LP that bounds the
# revenue of any Bayesian incentive compatible, interim rational auction for 2 bidders, 2 items, U[0,1] values
# (hence also of any DSIC, ex-post IR auction).
#
# Bound (see the paper): for a convex nondecreasing phi on [0,1] with phi(0) = 0 and a vector field
# c = (c1, c2) on [0,1]^2 with  div c <= 3,  c1 <= 0 on x1 = 0,  c1 >= 1 on x1 = 1,  c2 <= 0 on x2 = 0,
# c2 >= 1 on x2 = 1:
#     Rev <= 2 * [ int ( phi*(c1) + phi*(c2) ) dx + 2 * int_0^1 phi ],   phi*(c) = max_{p in [0,1]} (c p - phi(p)).
# Discretisation: N x N cells; c1 lives on vertical edges, a[i][j] at x1 = i/N in row j, linear in x1 inside a
# cell; by symmetry c2(x1, x2) = c1(x2, x1). phi is piecewise linear with values f[k] at k/K. Trapezoid rule in
# x1 is an upper bound because phi* is convex.
import sys, time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def solve(N, K, dirs=(), verbose=True, div_slack=0.0, eta_M=None):
    h = 1.0 / N
    nA = (N + 1) * N

    def ia(i, j):            # a[i][j], i = 0..N (vertical edge), j = 0..N-1 (row)
        return i * N + j

    def iz(i, j):
        return nA + i * N + j

    def jf(k):               # f[k], k = 1..K (f[0] = 0 is not a variable)
        return 2 * nA + (k - 1)
    # convexity multipliers: for each cell y and direction d with y-d, y, y+d inside the grid, a weight
    # L[d][y] >= 0 on the move  1_{cell y} - (1/2) 1_{cell y-d} - (1/2) 1_{cell y+d}  (non-positive on convex u)
    lam = {}
    nv = 2 * nA + K
    for d in dirs:
        for i in range(N):
            for j in range(N):
                if 0 <= i - d[0] < N and 0 <= i + d[0] < N and 0 <= j - d[1] < N and 0 <= j + d[1] < N:
                    lam[(d, i, j)] = nv
                    nv += 1
    cost = np.zeros(nv)
    for i in range(N + 1):
        w = 0.5 if i in (0, N) else 1.0
        for j in range(N):
            cost[iz(i, j)] = 2 * 2 * h * h * w            # two items (symmetry), times 2 bidders
    for k in range(1, K + 1):
        cost[jf(k)] = 2 * 2 * (1.0 / K) * (0.5 if k == K else 1.0)
    if eta_M:
        # majorising measure replaced by its M-bucket discretisation (atoms at the bucket means (m - 1/2)/M,
        # weights 1/M), as in Appendix E.2 of arXiv 2203.06837: int phi d(eta_M) = (1/M) sum_m phi((m - 1/2)/M)
        assert K % (2 * eta_M) == 0
        for k in range(1, K + 1):
            cost[jf(k)] = 0.0
        for mm in range(1, eta_M + 1):
            cost[jf((2 * mm - 1) * K // (2 * eta_M))] += 2 * 2 * (1.0 / eta_M)
    rows, cols, vals, rhs = [], [], [], []
    r = 0
    # z >= a * t_k - f_k  for k = 1..K   (k = 0 is z >= 0, a bound)
    for i in range(N + 1):
        for j in range(N):
            for k in range(1, K + 1):
                rows += [r, r, r]
                cols += [ia(i, j), iz(i, j), jf(k)]
                vals += [k / K, -1.0, -1.0]
                rhs.append(0.0)
                r += 1
    # divergence with convexity moves, for every cell (i, j):
    #   (a[i+1][j] - a[i][j]) + (a[j+1][i] - a[j][i]) - gamma(i, j) <= 3h,
    #   gamma(y) = sum_d [ L_d(y) - (1/2) L_d(y - d) - (1/2) L_d(y + d) ]   (L already multiplied by h)
    for i in range(N):
        for j in range(N):
            rr = [r, r, r, r]
            cc = [ia(i + 1, j), ia(i, j), ia(j + 1, i), ia(j, i)]
            vv = [1.0, -1.0, 1.0, -1.0]
            for d in dirs:
                if (d, i, j) in lam:
                    rr.append(r); cc.append(lam[(d, i, j)]); vv.append(-1.0)
                for sgn in (1, -1):
                    key = (d, i + sgn * d[0], j + sgn * d[1])
                    if key in lam:
                        rr.append(r); cc.append(lam[key]); vv.append(0.5)
            rows += rr; cols += cc; vals += vv
            rhs.append(3 * h - div_slack)
            r += 1
    # convexity of f: -(f[k+1] - 2 f[k] + f[k-1]) <= 0, with f[0] = 0
    for k in range(1, K):
        rr, cc, vv = [r, r], [jf(k + 1), jf(k)], [-1.0, 2.0]
        if k >= 2:
            rr.append(r)
            cc.append(jf(k - 1))
            vv.append(-1.0)
        rows += rr
        cols += cc
        vals += vv
        rhs.append(0.0)
        r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nv)).tocsr()
    bounds = []
    for i in range(N + 1):
        for j in range(N):
            if i == 0:
                bounds.append((None, 0.0))
            elif i == N:
                bounds.append((1.0, None))
            else:
                bounds.append((None, None))
    bounds += [(0.0, None)] * nA          # z >= 0
    bounds += [(0.0, None)] * K           # f >= 0 (nondecreasing follows from convexity and f[1] >= 0)
    bounds += [(0.0, None)] * len(lam)
    t0 = time.time()
    res = linprog(cost, A_ub=A, b_ub=np.array(rhs), bounds=bounds, method='highs')
    if verbose:
        print('N', N, 'K', K, 'dirs', len(dirs), 'rows', r, 'vars', nv, 'status', res.status, 'bound %.6f' % res.fun,
              'time %.1fs' % (time.time() - t0), flush=True)
    return res, (N, K)


if __name__ == '__main__':
    D1 = ((1, 0), (0, 1), (1, 1), (1, -1))
    D2 = D1 + ((2, 1), (1, 2), (2, -1), (1, -2))
    D3 = D2 + ((3, 1), (1, 3), (3, -1), (1, -3), (3, 2), (2, 3), (3, -2), (2, -3))
    sets = {'0': (), '1': D1, '2': D2, '3': D3}
    for arg in sys.argv[1:]:
        N, K, dset = arg.split(',')
        solve(int(N), int(K), sets[dset])
