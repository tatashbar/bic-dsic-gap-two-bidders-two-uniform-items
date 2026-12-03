# Programs A: INDEPENDENT verifier of a lower-bound certificate written by certify_lower.py.
# It does not compute the cells; it only checks the ones listed in the file. Rational arithmetic throughout.
#
# The file lists menu pieces (q1, q2, price) and, for each piece, a polygon ("cell").  Checked:
#  V1. every q is in [0,1]^2, and (0, 0, 0) is a piece;
#  V2. each cell is a convex polygon inside the unit square, and at every vertex of the cell its own piece
#      attains the maximum of all pieces (both sides are affine, so the piece is maximal on the whole cell);
#  V3. the cell areas sum to exactly 1.  Two different pieces agree only on a line, so cells of different
#      pieces overlap in area zero; with V2 and total area 1 the cells are exactly the regions where each
#      piece is the maximum, up to measure zero.  Hence u = max of the pieces has gradient q_k on cell k;
#  V4. Border's condition in its direct form, for each item i: for every value v taken by q_i, with
#      a = total area of the cells with q_i >= v and s = sum of area * q_i over them,   s <= a - a^2 / 2.
#      (For a set A of measure a the integral of P_i over A is largest on an upper level set, possibly with
#      part of one level; the right-hand side is concave in a and the left-hand side linear on such a
#      partial level, so the level-set prefixes suffice.)
#  V5. revenue = 2 * sum of area * price is recomputed and compared with the stated value.
import sys as _s; _s.set_int_max_str_digits(0)
import sys, json
from fractions import Fraction as Fr

d = json.load(open(sys.argv[1]))
P = [tuple(Fr(x) for x in p) for p in d['pieces']]
cells = [[(Fr(v[0]), Fr(v[1])) for v in c] for c in d['cells']]
assert len(P) == len(cells) and len(set(P)) == len(P)
assert all(0 <= a <= 1 and 0 <= b <= 1 for a, b, c in P), 'V1'
assert (Fr(0), Fr(0), Fr(0)) in P, 'V1'


def val(k, v):
    return P[k][0] * v[0] + P[k][1] * v[1] - P[k][2]


areas = []
for k, poly in enumerate(cells):
    if not poly:
        areas.append(Fr(0))
        continue
    n = len(poly)
    assert n >= 3
    twice = Fr(0)
    for i in range(n):
        p, q, r = poly[i], poly[(i + 1) % n], poly[(i + 2) % n]
        assert 0 <= p[0] <= 1 and 0 <= p[1] <= 1, 'V2 inside the square'
        cross = (q[0] - p[0]) * (r[1] - q[1]) - (q[1] - p[1]) * (r[0] - q[0])
        assert cross >= 0, 'V2 convex, counter-clockwise'
        twice += p[0] * q[1] - q[0] * p[1]
        mine = val(k, p)
        assert all(mine >= val(l, p) for l in range(len(P))), 'V2 maximal at the vertex'
    assert twice > 0
    areas.append(twice / 2)
assert sum(areas) == 1, 'V3'

for item in (0, 1):
    levels = sorted({P[k][item] for k in range(len(P)) if areas[k] > 0}, reverse=True)
    for v in levels:
        a = sum(areas[k] for k in range(len(P)) if P[k][item] >= v)
        s = sum(areas[k] * P[k][item] for k in range(len(P)) if P[k][item] >= v)
        assert s <= a - a * a / 2, ('V4 Border fails', item, float(v))
rev = 2 * sum(areas[k] * P[k][2] for k in range(len(P)))
assert rev == Fr(d['revenue']), 'V5'
print('VERIFIED: pieces', len(P), 'cells with positive area', sum(1 for x in areas if x > 0),
      '| revenue =', float(rev), '(exact rational with denominator of', len(str(rev.denominator)), 'digits)')
