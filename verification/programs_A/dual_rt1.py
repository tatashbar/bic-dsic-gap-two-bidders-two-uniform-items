# Upper bound on the Bayesian revenue with a Raviart-Thomas field of ORDER 1 on a tensor grid (any nodes x_0..x_N).
#
# Theorem (same proof as Theorem 4.1 of the note; only the field and the quadrature change). On each cell
# [x_i, x_{i+1}] x [x_j, x_{j+1}] let c1 be a polynomial of degree 2 in x1 and 1 in x2, with tensor Bernstein
# coefficients b[i,j,al,be] (al = 0,1,2 in x1, be = 0,1 in x2), and c2(x1, x2) = c1(x2, x1). Require
#   (R0) continuity of c1 across the vertical line x1 = x_i in every row j: b[i-1,j,2,be] = b[i,j,0,be]
#        (the normal component of c is then continuous across all interior edges, by the symmetry also for c2);
#   (R1) c1 <= 0 on x1 = 0 and c1 >= 1 on x1 = 1: b[0,j,0,be] <= 0, b[N-1,j,2,be] >= 1 (c1 is linear in x2 there);
#   (R2) div c <= 3 on every cell: div c is bilinear, its Bernstein (= corner) coefficients are
#        d[i,j,al,be] + d[j,i,be,al] with d[i,j,al,be] = 2 (b[i,j,al+1,be] - b[i,j,al,be]) / h_i, al, be in {0,1};
#   (U3) phi convex, nondecreasing, piecewise linear on 0 = s_0 < ... < s_K = 1, phi(0) = 0.
# Then revenue <= 4 [ sum_cells h_i h_j (1/6) sum_{al,be} phi*(b[i,j,al,be]) + int_0^1 phi ],
# because int_cell phi*(c1) <= int_cell sum B_al(x1) B_be(x2) phi*(b) (Jensen: the tensor Bernstein basis is
# nonnegative and sums to 1) = h_i h_j sum phi*(b) / 6.
# Variables are the b's (with (R0) imposed by sharing), z = phi*(b) by constraint generation, and f.
import sys, time, os
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def solve(x, s, stride=8, tol=1e-8, method='highs-ipm', verbose=True, tag=None, div_slack=0.0, jumps=False, flat=1e-9):
    x = np.asarray(x, float); s = np.asarray(s, float)
    N = len(x) - 1; K = len(s) - 1; h = np.diff(x); hs = np.diff(s)
    if not jumps:
        # c1 dofs in row j: along x1 the Bernstein points are 2N+1 (shared ends), times be in {0,1}
        nb = N * (2 * N + 1) * 2

        def ib(i, j, al, be):           # cell (i, j), x1-index al, x2-index be
            return (j * (2 * N + 1) + 2 * i + al) * 2 + be
    else:
        # every cell has its own 3 x 2 coefficients; across x1 = x_i the normal component may only DROP:
        # c1(x_i+) <= c1(x_i-)  (a nonpositive singular part of div c, allowed since only div c <= 3 is needed)
        nb = N * N * 6

        def ib(i, j, al, be):
            return ((j * N + i) * 3 + al) * 2 + be
    nzv = nb                         # one z per distinct Bernstein coefficient (shared ones counted once)
    iz = lambda k: nb + k
    jf = lambda k: 2 * nb + (k - 1)
    nv = 2 * nb + K
    cost = np.zeros(nv)
    # weight of each distinct coefficient: sum over the cells that use it of h_i h_j / 6
    for j in range(N):
        for i in range(N):
            for al in range(3):
                for be in range(2):
                    cost[iz(ib(i, j, al, be))] += 4 * h[i] * h[j] / 6
    for k in range(1, K + 1):
        cost[jf(k)] = 4 * (hs[k - 1] / 2 + (hs[k] / 2 if k < K else 0.0))
    R, C, V, B = [], [], [], []
    r = 0
    for i in range(N):
        for j in range(N):
            for al in range(2):
                for be in range(2):
                    # 2(b[i,j,al+1,be] - b[i,j,al,be])/h_i + 2(b[j,i,be+1,al] - b[j,i,be,al])/h_j <= 3
                    R += [r] * 4
                    C += [ib(i, j, al + 1, be), ib(i, j, al, be), ib(j, i, be + 1, al), ib(j, i, be, al)]
                    V += [2 / h[i], -2 / h[i], 2 / h[j], -2 / h[j]]
                    B.append(3.0 - div_slack); r += 1
    for k in range(1, K):
        R += [r, r]; C += [jf(k + 1), jf(k)]; V += [-1 / hs[k], 1 / hs[k] + 1 / hs[k - 1]]
        if k >= 2:
            R.append(r); C.append(jf(k - 1)); V.append(-1 / hs[k - 1])
        B.append(0.0); r += 1
    if jumps:
        for i in range(1, N):
            for j in range(N):
                for be in range(2):
                    R += [r, r]; C += [ib(i, j, 0, be), ib(i - 1, j, 2, be)]; V += [1.0, -1.0]; B.append(0.0); r += 1
    R0, C0, V0, B0 = np.array(R), np.array(C, dtype=np.int64), np.array(V), np.array(B)
    bounds = [(None, None)] * nb
    for j in range(N):
        for be in range(2):
            bounds[ib(0, j, 0, be)] = (None, 0.0)
            bounds[ib(N - 1, j, 2, be)] = (1.0, None)
    bounds += [(0.0, None)] * nb + [(0.0, None)] * K
    active = set((n, k) for n in range(nb) for k in list(range(1, K + 1, stride)) + [K])
    t0 = time.time(); it = 0; prev = None
    while True:
        it += 1
        act = np.array(sorted(active)); m = len(act)
        rows = np.arange(r, r + m)
        RR = np.concatenate([R0, rows, rows, rows])
        CC = np.concatenate([C0, act[:, 0], nb + act[:, 0], 2 * nb + act[:, 1] - 1])
        VV = np.concatenate([V0, s[act[:, 1]], -np.ones(m), -np.ones(m)])
        BB = np.concatenate([B0, np.zeros(m)])
        A = coo_matrix((VV, (RR, CC)), shape=(r + m, nv)).tocsr()
        res = linprog(cost, A_ub=A, b_ub=BB, bounds=bounds, method=method)
        if res.status != 0:
            print('status', res.status, res.message, flush=True); return None
        xx = res.x
        b = xx[:nb]; z = xx[nb:2 * nb]; f = np.concatenate([[0.0], xx[2 * nb:]])
        viol = b[:, None] * s[None, :] - f[None, :] - z[:, None]
        kmax = viol.argmax(axis=1); vmax = viol.max(axis=1)
        bad = np.where(vmax > tol)[0]
        if verbose:
            print('  it %d rows %d value %.9f violated %d time %.0fs' % (it, m, res.fun, len(bad), time.time() - t0), flush=True)
        if len(bad) == 0:
            break
        if it >= 2 and abs(res.fun - prev) < flat:
            # the value no longer moves; the remaining violations are solver noise. Stop (the certificate made
            # from this solution is checked exactly, with phi* over all k, so stopping here is safe).
            if verbose:
                print('  value flat (change %.1e); stopping with max violation %.2e' % (abs(res.fun - prev), vmax.max()), flush=True)
            break
        prev = res.fun
        before = len(active)
        for n_ in bad:
            for dk in (-2, -1, 0, 1, 2):
                k = kmax[n_] + dk
                if 1 <= k <= K:
                    active.add((n_, k))
        if len(active) == before:
            # every violated row is already in the LP: the violation is within the solver's tolerance.
            # Stop; any certificate made from this solution is checked exactly (phi* over all k) anyway.
            if verbose:
                print('  no new rows: violations %.2e are within solver tolerance; stopping' % vmax.max(), flush=True)
            break
    if tag:
        np.savez('rt1_%s.npz' % tag, x=x, s=s, b=b, f=f, value=res.fun)
    return res.fun, b, f


if __name__ == '__main__':
    N, K = int(sys.argv[1]), int(sys.argv[2])
    jumps = len(sys.argv) > 3 and sys.argv[3] == 'jumps'
    t0 = time.time()
    v = solve(np.linspace(0, 1, N + 1), np.linspace(0, 1, K + 1), verbose=False, tag='N%d_K%d%s' % (N, K, '_j' if jumps else ''), jumps=jumps)
    print('RT1%s N %d K %d bound %.9f time %.0fs' % (' with jumps' if jumps else '', N, K, v[0], time.time() - t0), flush=True)
