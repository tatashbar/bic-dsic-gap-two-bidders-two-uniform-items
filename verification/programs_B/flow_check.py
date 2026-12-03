"""Brute sanity check by a different route (independent re-verification): does an EX-POST feasible symmetric
allocation rule exist for the menu's interim rule?  No use of Border's theorem here.

Types are discretised to the M x M grid squares (each of probability 1/M^2); the interim probability of a
square is the EXACT average of q_i over it (cell polygons from verify_cert.py intersected with the square).
For one item, a symmetric ex-post rule a(c, c') >= 0 with a(c,c') + a(c',c) <= 1 and interim probabilities Qbar
exists iff a transportation problem is feasible:
   source -> unordered pair {c,c'}   capacity 2/n^2 (1/n^2 if c = c')      (probability of the pair)
   pair   -> c and c'                unlimited
   c      -> sink                    capacity 2 Qbar(c) / n                 (probability that a bidder of type c wins)
feasible iff the maximum flow saturates all sink arcs.  Integer max-flow (scipy); the demands are rounded UP
to multiples of 1/(n^2 K), so saturation proves feasibility for the true, smaller demands.
The piecewise constant rule obtained is an ex-post feasible mechanism whose interim rule is the square-average of
the menu's; this is a sanity check of existence, not a replacement for the theorem.
"""
import sys as _s; _s.set_int_max_str_digits(0)
import json, sys, time
from fractions import Fraction as Fr
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow

d = json.load(open("../programs_A/cert_lower_N16.json"))
P = [tuple(Fr(s) for s in row) for row in d["pieces"]]
cells = [[(Fr(x), Fr(y)) for x, y in poly] for poly in json.load(open("cells.json"))["cells"]]


def cut(poly, a, b, c):
    res = []
    m = len(poly)
    for i in range(m):
        p, q = poly[i], poly[(i + 1) % m]
        fp = a * p[0] + b * p[1] - c
        fq = a * q[0] + b * q[1] - c
        if fp >= 0:
            res.append(p)
        if fp * fq < 0:
            s = fp / (fp - fq)
            res.append((p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1])))
    return res


def area(poly):
    return sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1]
               for i in range(len(poly))) / 2 if len(poly) >= 3 else Fr(0)


def averages(M):
    """exact average of (q1, q2) over each grid square"""
    Q = [[[Fr(0), Fr(0)] for _ in range(M)] for _ in range(M)]
    tot = Fr(0)
    for k, poly in enumerate(cells):
        if len(poly) < 3:
            continue
        xs = [p[0] for p in poly]; ys = [p[1] for p in poly]
        i0, i1 = int(min(xs) * M), min(M - 1, int(max(xs) * M))
        j0, j1 = int(min(ys) * M), min(M - 1, int(max(ys) * M))
        for i in range(i0, i1 + 1):
            for j in range(j0, j1 + 1):
                pc = cut(cut(cut(cut(poly, 1, 0, Fr(i, M)), -1, 0, -Fr(i + 1, M)), 0, 1, Fr(j, M)), 0, -1, -Fr(j + 1, M))
                a = area(pc)
                if a > 0:
                    Q[i][j][0] += a * P[k][0]
                    Q[i][j][1] += a * P[k][1]
                    tot += a
    assert tot == 1
    return [[(Q[i][j][0] * M * M, Q[i][j][1] * M * M) for j in range(M)] for i in range(M)]


for M in [int(v) for v in (sys.argv[1] if len(sys.argv) > 1 else "6,10,16").split(",")]:
    t0 = time.time()
    Qb = averages(M)
    n = M * M
    K = 10 ** 5 if n <= 100 else 1000
    types = [(i, j) for i in range(M) for j in range(M)]
    for item in (0, 1):
        q = [Qb[i][j][item] for (i, j) in types]
        dem = [-((-2 * n * K * v).numerator // (2 * n * K * v).denominator) if v > 0 else 0 for v in q]   # ceil(2 n K q)
        npairs = n * (n + 1) // 2
        S, T = 0, 1 + npairs + n
        rows, cols, caps = [], [], []
        pid = 1
        for c in range(n):
            for c2 in range(c, n):
                rows.append(S); cols.append(pid); caps.append(K if c == c2 else 2 * K)
                rows.append(pid); cols.append(1 + npairs + c); caps.append(2 * K)
                if c2 != c:
                    rows.append(pid); cols.append(1 + npairs + c2); caps.append(2 * K)
                pid += 1
        for c in range(n):
            rows.append(1 + npairs + c); cols.append(T); caps.append(dem[c])
        g = csr_matrix((np.array(caps, dtype=np.int32), (rows, cols)), shape=(T + 1, T + 1))
        f = maximum_flow(g, S, T).flow_value
        print("M=%d (n=%d types) item %d: demand %d, max flow %d, supply %d -> ex-post rule exists: %s  [mean interim prob %.6f, %.0fs]"
              % (M, n, item + 1, sum(dem), f, n * n * K, f == sum(dem), float(sum(q) / n), time.time() - t0), flush=True)
