# EXACT certificate of a lower bound (same statement as certify_lower.py of the note) for a menu that need NOT be
# symmetric in the items, with cells computed against floating-point NEIGHBOUR lists to avoid the O(n^2) exact
# clipping. Correctness does not depend on the neighbour lists: clipping against a subset of the pieces gives a
# cell that CONTAINS the true cell; the true cells partition the square, so if the computed cells have total area
# exactly 1 they equal the true cells up to measure zero (and the check is exact). If the total exceeds 1, more
# neighbours are added and the cell recomputed.
#   (1) q in [0,1]^2, price >= 0 after rounding, (0,0,0) present; (2) exact cells, total area 1;
#   (3) supply for each item and EVERY t (exact minimum of a quadratic on each interval);  (4) exact revenue.
# Usage: python certify_menu.py menu.npz DENOM SCALE_NUM SCALE_DEN out.json
import sys, json, time
sys.set_int_max_str_digits(0)
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from certify_lower import clip, area, supply_ok


def neighbours(Qf, Tf, S=1200, extra=0.02):
    """candidate neighbours of every piece: labels adjacent on a fine sample grid, plus pieces within a small
    value gap at the sample points of the cell"""
    c = (np.arange(S + 1)) / S
    X1, X2 = np.meshgrid(c, c)
    X = np.column_stack([X1.ravel(), X2.ravel()])
    lab = np.empty(len(X), int)
    for s in range(0, len(X), 20000):
        lab[s:s + 20000] = (X[s:s + 20000] @ Qf.T - Tf).argmax(axis=1)
    L = lab.reshape(S + 1, S + 1)
    nb = [set() for _ in range(len(Qf))]
    for A, B in ((L[:, :-1], L[:, 1:]), (L[:-1, :], L[1:, :]), (L[:-1, :-1], L[1:, 1:]), (L[:-1, 1:], L[1:, :-1])):
        m = A != B
        for a, b in zip(A[m].ravel(), B[m].ravel()):
            nb[a].add(b); nb[b].add(a)
    return nb, set(np.unique(lab))


def main():
    d = np.load(sys.argv[1]); den = int(sys.argv[2]); scale = Fr(int(sys.argv[3]), int(sys.argv[4])); out = sys.argv[5]
    rq = lambda x: Fr(int(round(float(x) * den)), den)
    pieces = {}
    for (q1, q2), t in zip(d['Q'], d['T']):
        a, b, c = rq(min(max(q1, 0), 1)) * scale, rq(min(max(q2, 0), 1)) * scale, rq(max(t, 0)) * scale
        pieces[(a, b, c)] = 1
    pieces[(Fr(0), Fr(0), Fr(0))] = 1
    P = sorted(pieces)
    assert all(0 <= a <= 1 and 0 <= b <= 1 and c >= 0 for a, b, c in P)
    Qf = np.array([[float(a), float(b)] for a, b, c in P]); Tf = np.array([float(c) for a, b, c in P])
    t0 = time.time()
    nb, present = neighbours(Qf, Tf)
    sq = [(Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(1), Fr(1)), (Fr(0), Fr(1))]

    def cell(k, others):
        a, b, c = P[k]
        poly = sq
        for l in others:
            a2, b2, c2 = P[l]
            poly = clip(poly, a - a2, b - b2, c - c2)
            if len(poly) < 3:
                return []
        return poly
    cells = [None] * len(P)
    areas = [Fr(0)] * len(P)
    for k in range(len(P)):
        if k not in present:
            # never the argmax on the sample grid: check exactly that its cell is empty or null against all pieces
            poly = cell(k, [l for l in range(len(P)) if l != k])
        else:
            poly = cell(k, sorted(nb[k] - {k}))
        cells[k] = poly
        areas[k] = area(poly) if poly else Fr(0)
    tot = sum(areas)
    rounds = 0
    while tot != 1:
        rounds += 1
        # enlarge neighbour lists of cells that overlap others: use second-order neighbours, then all
        for k in range(len(P)):
            if areas[k] > 0:
                nb2 = set(nb[k])
                for l in list(nb[k]):
                    nb2 |= nb[l]
                nb[k] = nb2 if rounds == 1 else set(range(len(P)))
                cells[k] = cell(k, sorted(nb[k] - {k}))
                areas[k] = area(cells[k]) if cells[k] else Fr(0)
        tot = sum(areas)
        print('  round', rounds, 'total area', float(tot), flush=True)
        if rounds >= 2 and tot != 1:
            raise SystemExit('cells do not partition the square')
    cells = [c if c and area(c) > 0 else [] for c in cells]
    rev = 2 * sum(ar * c for ar, (a, b, c) in zip(areas, P))
    w1 = supply_ok([(a, ar) for ar, (a, b, c) in zip(areas, P)])
    w2 = supply_ok([(b, ar) for ar, (a, b, c) in zip(areas, P)])
    ok = (tot == 1) and w1 >= 0 and w2 >= 0
    print('pieces', len(P), 'with positive area', sum(1 for x in areas if x > 0), '| total area == 1:', tot == 1,
          '| supply slack item 1: %.3e, item 2: %.3e' % (float(w1), float(w2)),
          '| revenue = %.9f' % float(rev), '| CERTIFIED' if ok else '| NOT certified', '| %.0fs' % (time.time() - t0), flush=True)
    if ok:
        json.dump({'statement': 'BIC, interim-IR revenue for 2 bidders, 2 items, i.i.d. U[0,1] is at least revenue',
                   'revenue': str(rev), 'revenue_float': float(rev), 'supply_slack': [str(w1), str(w2)],
                   'pieces': [[str(a), str(b), str(c)] for (a, b, c) in P], 'areas': [str(x) for x in areas],
                   'cells': [[[str(v[0]), str(v[1])] for v in p] for p in cells]}, open(out, 'w'))
    return ok, rev, w1, w2


if __name__ == '__main__':
    main()
