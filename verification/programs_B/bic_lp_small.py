"""Independent small LP (independent re-verification): exact Bayesian optimum for two bidders, two items, values
i.i.d. uniform on the grid {1/K, ..., 1}; ex-post allocation variables, interim payments, BIC and interim IR.
Compared with the table (K = 2: 1.593750, K = 4: 1.251953) and with the dominant-strategy optima
printed in arXiv 2606.10112, Table 2 (1.5625, 1.2275), as quoted in the notes."""
import sys, itertools
import numpy as np
from scipy.optimize import linprog

def solve(K):
    vals = [(a + 1) / K for a in range(K)]
    types = list(itertools.product(range(K), repeat=2))          # (index of value for item 1, item 2)
    n = len(types)
    pr = 1.0 / n
    # variables: x[b][t1][t2][item] for bidder b in {0,1}, then pay[b][t]
    def xi(b, t1, t2, i): return ((b * n + t1) * n + t2) * 2 + i
    nx = 2 * n * n * 2
    def pi(b, t): return nx + b * n + t
    nv = nx + 2 * n
    c = np.zeros(nv)
    for b in range(2):
        for t in range(n):
            c[pi(b, t)] = -pr
    A_ub, b_ub = [], []
    # feasibility: for each profile and item, sum over bidders <= 1
    for t1 in range(n):
        for t2 in range(n):
            for i in range(2):
                row = np.zeros(nv); row[xi(0, t1, t2, i)] = 1; row[xi(1, t1, t2, i)] = 1
                A_ub.append(row); b_ub.append(1)
    def interim_row(b, rep, true):
        """coefficients of the interim utility of bidder b with true type `true` reporting `rep`"""
        row = np.zeros(nv)
        for o in range(n):
            for i in range(2):
                v = vals[types[true][i]]
                idx = xi(0, rep, o, i) if b == 0 else xi(1, o, rep, i)
                row[idx] += pr * v
        row[pi(b, rep)] -= 1
        return row
    for b in range(2):
        for t in range(n):
            A_ub.append(-interim_row(b, t, t)); b_ub.append(0)              # interim IR
            for rep in range(n):
                if rep != t:
                    A_ub.append(interim_row(b, rep, t) - interim_row(b, t, t)); b_ub.append(0)   # BIC
    bounds = [(0, 1)] * nx + [(None, None)] * (2 * n)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
    return -res.fun

for K in [int(v) for v in (sys.argv[1] if len(sys.argv) > 1 else "2,3,4").split(",")]:
    print("K=%d: Bayesian optimum %.6f" % (K, solve(K)), flush=True)
