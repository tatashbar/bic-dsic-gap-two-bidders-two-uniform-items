# Programs A: EXACT certificate of a lower bound on the optimal revenue of Bayesian
# incentive compatible, interim individually rational auctions for 2 bidders, 2 items, values i.i.d. U[0,1].
#
# Input: a menu, i.e. finitely many triples (q1, q2, price) with q in [0,1]^2, containing (0, 0, 0).
# The interim utility is u(x) = max_k (q_k . x - price_k): convex, >= 0, with gradient q_k on the cell R_k
# where piece k is the maximum. A bidder of type x gets item i with interim probability q_k,i and pays price_k.
# Checks, all in rational arithmetic:
#   (1) every q_k is in [0,1]^2 and the menu contains (0,0,0);
#   (2) the cells R_k (convex polygons, by exact half-plane clipping) have areas summing to exactly 1;
#   (3) supply (Border's condition in its threshold form), for each item i and EVERY t in [0,1]:
#           sum_k area_k * max(q_k,i - t, 0)  <=  (1 - t)^2 / 2 ;
#       the difference is a convex quadratic on each interval between consecutive values of q, minimised exactly;
#   (4) revenue = 2 * sum_k area_k * price_k.
# By Border's theorem (symmetric bidders, per item) a pair (P1, P2) passing (3) is the reduced form of a
# feasible symmetric allocation rule, so the menu is the interim description of a BIC, interim-IR mechanism.
#
# Usage: python certify_lower.py menu.npz DENOM SCALE_NUM SCALE_DEN [out.json]
import sys, json, time
from fractions import Fraction as Fr
import numpy as np


def clip(poly, a1, a2, b):
    """keep the part of the convex polygon where a1*x + a2*y >= b"""
    out = []
    n = len(poly)
    vals = [a1 * p[0] + a2 * p[1] - b for p in poly]
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        vp, vq = vals[i], vals[(i + 1) % n]
        if vp >= 0:
            out.append(p)
        if (vp > 0 and vq < 0) or (vp < 0 and vq > 0):
            t = vp / (vp - vq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def area(poly):
    s = Fr(0)
    n = len(poly)
    for i in range(n):
        s += poly[i][0] * poly[(i + 1) % n][1] - poly[(i + 1) % n][0] * poly[i][1]
    return s / 2


def supply_ok(vals_areas):
    """vals_areas: list of (q, area). Exact minimum over t in [0,1] of (1-t)^2/2 - sum area*(q-t)^+."""
    agg = {}
    for q, a in vals_areas:
        if a > 0:
            agg[q] = agg.get(q, Fr(0)) + a
    vs = sorted(agg)
    pts = [Fr(0)] + [v for v in vs if 0 < v < 1] + [Fr(1)]
    worst = None
    for lo, hi in zip(pts[:-1], pts[1:]):
        # on (lo, hi): the active set is {q >= hi}  (q > t for t in the open interval)
        W = sum(agg[v] for v in vs if v >= hi)
        S = sum(agg[v] * v for v in vs if v >= hi)
        g = lambda t: (1 - t) ** 2 / 2 - (S - t * W)
        cand = [lo, hi]
        tstar = 1 - W
        if lo < tstar < hi:
            cand.append(tstar)
        m = min(g(t) for t in cand)
        if worst is None or m < worst:
            worst = m
    return worst


def main():
    d = np.load(sys.argv[1])
    den = int(sys.argv[2])
    scale = Fr(int(sys.argv[3]), int(sys.argv[4]))
    out = sys.argv[5] if len(sys.argv) > 5 else None
    rq = lambda x: Fr(int(round(float(x) * den)), den)
    pieces = set()
    for (q1, q2), t in zip(d['Q'], d['T']):
        a, b, c = rq(q1) * scale, rq(q2) * scale, rq(t) * scale
        pieces.add((a, b, c))
        pieces.add((b, a, c))                 # exact symmetry between the items
    pieces.add((Fr(0), Fr(0), Fr(0)))
    pieces = sorted(pieces)
    assert all(0 <= a <= 1 and 0 <= b <= 1 for a, b, c in pieces)
    t0 = time.time()
    sq = [(Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(1), Fr(1)), (Fr(0), Fr(1))]
    areas = []
    polys = []
    for k, (a, b, c) in enumerate(pieces):
        poly = sq
        for l, (a2, b2, c2) in enumerate(pieces):
            if l == k:
                continue
            # piece k at least as good as piece l:  (a - a2) x + (b - b2) y >= c - c2
            poly = clip(poly, a - a2, b - b2, c - c2)
            if len(poly) < 3:
                poly = []
                break
        areas.append(area(poly) if poly else Fr(0))
        polys.append(poly if poly and area(poly) > 0 else [])
    tot = sum(areas)
    used = sum(1 for x in areas if x > 0)
    rev = 2 * sum(ar * c for ar, (a, b, c) in zip(areas, pieces))
    w1 = supply_ok([(a, ar) for ar, (a, b, c) in zip(areas, pieces)])
    w2 = supply_ok([(b, ar) for ar, (a, b, c) in zip(areas, pieces)])
    ok = (tot == 1) and w1 >= 0 and w2 >= 0
    print('pieces', len(pieces), 'with positive area', used, '| total area == 1:', tot == 1,
          '| supply slack item 1: %.3e, item 2: %.3e' % (float(w1), float(w2)),
          '| revenue = %.9f' % float(rev), '| CERTIFIED' if ok else '| NOT certified',
          '| %.0fs' % (time.time() - t0), flush=True)
    if out and ok:
        json.dump({'statement': 'BIC, interim-IR revenue for 2 bidders, 2 items, i.i.d. U[0,1] is at least revenue',
                   'revenue': str(rev), 'revenue_float': float(rev),
                   'supply_slack': [str(w1), str(w2)],
                   'pieces': [[str(a), str(b), str(c)] for (a, b, c) in pieces],
                   'areas': [str(x) for x in areas],
                   'cells': [[[str(v[0]), str(v[1])] for v in p] for p in polys]}, open(out, 'w'))
    return ok, rev


if __name__ == '__main__':
    main()
