"""Independent exact verification of the certificate cert_lower_N16.json (independent re-verification).
Own code; only the data format of the certificate is taken from programs A. Integer arithmetic throughout.

Model: two bidders, two items, additive values, types uniform on the unit square, i.i.d.
Menu: pieces (q1, q2, p).  Interim utility u(x) = max_k (q_k . x - p_k).
Checks:
  M1  every q_k in [0,1]^2, every p_k >= 0, the piece (0,0,0) is present, the menu is symmetric in the items
  M2  cells C_k = {x in [0,1]^2 : piece k is a maximiser} computed by my own half-plane intersection
      (exact rationals over one common denominator); areas sum to exactly 1; they equal the areas in the file
  M3  independent test of the cells: every vertex of every cell is on the upper envelope (no piece is strictly
      better there), and at the centroid of every cell of positive area piece k is the UNIQUE maximiser
  M4  supply, Border's condition in threshold form, exactly, for both items and every t in [0,1]:
          S_i(t) = sum_k area_k * max(q_k,i - t, 0) <= (1 - t)^2 / 2
      checked through the equivalent set form on the upper level sets: for every value v of q_i,
          int_{q_i >= v} q_i <= m - m^2/2  with m = measure{q_i >= v},
      and ALSO through the threshold form interval by interval (two different formulas)
  M5  revenue = 2 * sum_k area_k * p_k, compared with the file
"""
import sys as _s; _s.set_int_max_str_digits(0)
import json, sys
from fractions import Fraction as Fr

d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "../programs_A/cert_lower_N16.json"))
P = [tuple(Fr(s) for s in row) for row in d["pieces"]]
A_file = [Fr(s) for s in d["areas"]]
n = len(P)
print("pieces:", n)

# M1
assert all(0 <= a <= 1 and 0 <= b <= 1 for a, b, c in P), "allocation outside [0,1]^2"
assert (Fr(0), Fr(0), Fr(0)) in P
print("M1 allocations in [0,1]^2: True; zero piece present: True; prices >= 0:", all(c >= 0 for a, b, c in P),
      "; symmetric in the items:", all((b, a, c) in P for a, b, c in P), "; distinct pieces:", len(set(P)) == n)
print("   denominators of q:", sorted({a.denominator for a, b, c in P} | {b.denominator for a, b, c in P}),
      "; largest denominator of a price:", max(c.denominator for a, b, c in P))


def cut(poly, a, b, c):
    """part of a convex polygon (list of exact points, counter-clockwise) where a*x + b*y >= c"""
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
    # remove repeated consecutive points
    out = []
    for p in res:
        if not out or out[-1] != p:
            out.append(p)
    if len(out) > 1 and out[0] == out[-1]:
        out.pop()
    return out


def shoelace(poly):
    return sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1]
               for i in range(len(poly))) / 2


square = [(Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(1), Fr(1)), (Fr(0), Fr(1))]
cells, areas = [], []
for k, (a, b, c) in enumerate(P):
    poly = square
    for l, (a2, b2, c2) in enumerate(P):
        if l != k:
            poly = cut(poly, a - a2, b - b2, c - c2)
            if len(poly) < 3:
                poly = []
                break
    cells.append(poly)
    areas.append(shoelace(poly) if poly else Fr(0))
print("M2 sum of areas == 1:", sum(areas) == 1, "; cells of positive area:", sum(1 for x in areas if x > 0),
      "; areas identical to the file:", areas == A_file)

# M3
val = lambda k, x: P[k][0] * x[0] + P[k][1] * x[1] - P[k][2]
bad_vertex = bad_centroid = 0
for k, poly in enumerate(cells):
    if areas[k] == 0:
        continue
    for v in poly:
        if any(val(l, v) > val(k, v) for l in range(n)):
            bad_vertex += 1
    cx = sum(p[0] for p in poly) / len(poly)
    cy = sum(p[1] for p in poly) / len(poly)
    if any(val(l, (cx, cy)) >= val(k, (cx, cy)) for l in range(n) if l != k):
        bad_centroid += 1
print("M3 cell vertices below the envelope:", bad_vertex, "; cells whose centre has another maximiser:", bad_centroid)
umin = min(max(val(k, v) for k in range(n)) for v in square)
print("   interim utility at the corner (0,0):", max(val(k, (Fr(0), Fr(0))) for k in range(n)), "(u is nondecreasing, so u >= 0 everywhere)")

# M4
def supply(item):
    mass = {}
    for (a, b, c), ar in zip(P, areas):
        if ar > 0:
            q = (a, b)[item]
            mass[q] = mass.get(q, Fr(0)) + ar
    vals = sorted(mass, reverse=True)
    # (a) set form on upper level sets {q >= v}
    m = s = Fr(0)
    worst_set = None
    for v in vals:
        m += mass[v]
        s += mass[v] * v
        slack = m - m * m / 2 - s
        if worst_set is None or slack < worst_set[0]:
            worst_set = (slack, v, m)
    # (b) threshold form: S(t) = sum mass*(q-t)^+ against (1-t)^2/2, exact minimum of the gap on each interval
    pts = sorted(set([Fr(0), Fr(1)] + [v for v in vals if 0 <= v <= 1]))
    worst_thr = None
    for lo, hi in zip(pts[:-1], pts[1:]):
        W = sum(mass[v] for v in vals if v > lo)          # active for t in [lo, hi): q > t
        S = sum(mass[v] * v for v in vals if v > lo)
        gap = lambda t: (1 - t) ** 2 / 2 - (S - t * W)
        cand = [lo, hi]
        ts = 1 - W                                       # stationary point of the convex quadratic gap
        if lo < ts < hi:
            cand.append(ts)
        for t in cand:
            if t < 1 and (worst_thr is None or gap(t) < worst_thr[0]):
                worst_thr = (gap(t), t)
    return worst_set, worst_thr, sum(mass[v] * v for v in vals), len(vals)

for item in (0, 1):
    ws, wt, mean, nv = supply(item)
    print("M4 item %d: %d distinct values of q; interim probability of winning, mean %.6f (must be <= 1/2);"
          % (item + 1, nv, float(mean)))
    print("      set form: least slack %.6e at level q >= %s (measure %.6f): %s" % (float(ws[0]), ws[1], float(ws[2]), "OK" if ws[0] >= 0 else "VIOLATED"))
    print("      threshold form, t in [0, max q_i]: least gap %.6e at t = %.6f: %s" % (float(wt[0]), float(wt[1]), "OK" if wt[0] >= 0 else "VIOLATED"))

# M5
rev = 2 * sum(ar * c for ar, (a, b, c) in zip(areas, P))
print("M5 revenue = %.12f ; equal to the file's rational: %s" % (float(rev), rev == Fr(d["revenue"])))
print("   revenue - 0.890560 > 0:", rev > Fr(890560, 10 ** 6), "; revenue - 0.882351585 = %.6f" % float(rev - Fr(882351585, 10 ** 9)),
      "; revenue - 0.8919 = %.6f" % float(rev - Fr(8919, 10 ** 4)))
json.dump({"cells": [[[str(x), str(y)] for x, y in poly] for poly in cells]}, open(sys.argv[2] if len(sys.argv) > 2 else "cells.json", "w"))
