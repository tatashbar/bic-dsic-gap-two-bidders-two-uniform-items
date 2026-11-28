# Programs A: independent check. EXACT model, no relaxation: the Bayesian (BIC, interim IR) optimal
# auction for 2 bidders, 2 items, values i.i.d. uniform on the grid {1/K, 2/K, ..., 1}, as a linear programme over
# ex-post allocations (symmetric mechanisms, without loss of generality) and interim payments.
# To compare with the DSIC optimum on the same grid: Jiang-Parkes-Wang, arXiv 2606.10112, Table 2 (LP exact):
#   K = 2: 1.5625, K = 4: 1.2275, K = 8: 1.0574, K = 10: 1.0212.
import sys, time, itertools
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def solve(K, grid='upper'):
    vals = [(a + 1) / K for a in range(K)] if grid == 'upper' else [(a + 0.5) / K for a in range(K)]
    types = list(itertools.product(range(K), repeat=2))          # (index of value for item 1, item 2)
    nT = len(types)
    # variables: x[j][s][t] = probability that bidder 1 with type s gets item j when the other has type t
    def ix(j, s, t):
        return (j * nT + s) * nT + t
    nX = 2 * nT * nT
    def iT(s):
        return nX + s
    nv = nX + nT
    cost = np.zeros(nv)
    for s in range(nT):
        cost[iT(s)] = -2.0 / nT                                 # maximise 2 * E[T]
    R, C, V, b = [], [], [], []
    r = 0
    # feasibility: x[j][s][t] + x[j][t][s] <= 1
    for j in range(2):
        for s in range(nT):
            for t in range(s, nT):
                if s == t:
                    R.append(r); C.append(ix(j, s, s)); V.append(2.0)
                else:
                    R += [r, r]; C += [ix(j, s, t), ix(j, t, s)]; V += [1.0, 1.0]
                b.append(1.0); r += 1
    # interim IR: sum_j v_j(s) P_j(s) - T(s) >= 0 ;  BIC: U(s) >= sum_j v_j(s) P_j(s') - T(s')
    for s in range(nT):
        vs = (vals[types[s][0]], vals[types[s][1]])
        # IR
        for j in range(2):
            for t in range(nT):
                R.append(r); C.append(ix(j, s, t)); V.append(-vs[j] / nT)
        R.append(r); C.append(iT(s)); V.append(1.0)
        b.append(0.0); r += 1
        for s2 in range(nT):
            if s2 == s:
                continue
            for j in range(2):
                for t in range(nT):
                    R.append(r); C.append(ix(j, s2, t)); V.append(vs[j] / nT)
                    R.append(r); C.append(ix(j, s, t)); V.append(-vs[j] / nT)
            R += [r, r]; C += [iT(s2), iT(s)]; V += [-1.0, 1.0]
            b.append(0.0); r += 1
    A = coo_matrix((V, (R, C)), shape=(r, nv)).tocsr()
    bounds = [(0.0, 1.0)] * nX + [(None, None)] * nT
    t0 = time.time()
    res = linprog(cost, A_ub=A, b_ub=np.array(b), bounds=bounds, method='highs')
    print('grid', grid, 'K', K, 'types', nT, 'vars', nv, 'rows', r, 'status', res.status, 'BIC optimum %.6f' % (-res.fun),
          'time %.1fs' % (time.time() - t0), flush=True)
    return -res.fun


if __name__ == '__main__':
    for K in map(int, sys.argv[2:]):
        solve(K, sys.argv[1])
