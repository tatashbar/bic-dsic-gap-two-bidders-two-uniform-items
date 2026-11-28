"""Own exact verification of the upper-bound certificate cert_upper_N32.json (independent re-verification).
Only the data format is taken from programs A. Checks (U1), (U2), (U3) of Theorem U in Fractions, evaluates the
bound of the theorem, and ALSO evaluates the same bound with the integral of phi*(c1) computed exactly instead of
by the trapezoid rule (this must be smaller or equal: a test of the direction of step 6, and a slightly better
valid bound)."""
import json, sys
from fractions import Fraction as Fr

d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "../programs_A/cert_upper_N32.json"))
N, K, D = d["N"], d["K"], d["D"]
a = [[Fr(v, D) for v in row] for row in d["a"]]
f = [Fr(v, D) for v in d["f"]]
assert len(a) == N + 1 and all(len(r) == N for r in a) and len(f) == K + 1
h = Fr(1, N)
u1 = all(a[0][j] <= 0 for j in range(N)) and all(a[N][j] >= 1 for j in range(N))
div = [(a[i + 1][j] - a[i][j]) + (a[j + 1][i] - a[j][i]) for i in range(N) for j in range(N)]
u2 = all(s <= 3 * h for s in div)
u3 = f[0] == 0 and f[1] >= 0 and all(f[k + 1] - 2 * f[k] + f[k - 1] >= 0 for k in range(1, K))
print("U1 (a <= 0 on the left side, >= 1 on the right side):", u1)
print("U2 (divergence <= 3 on all %d cells): %s; largest value of divergence - 3: %.3e; smallest: %.3f"
      % (N * N, u2, float(max(div) / h - 3), float(min(div) / h - 3)))
print("U3 (phi convex, phi(0) = 0, first slope >= 0):", u3, "; phi(1) = %.6f" % float(f[K]))

def conj(c):
    """phi*(c) = max over p in [0,1] of c p - phi(p); the maximum of a concave piecewise linear function is at a node"""
    return max(c * Fr(k, K) - f[k] for k in range(K + 1))

# bound of the theorem (trapezoid rule in x1)
tot = Fr(0)
for j in range(N):
    col = [conj(a[i][j]) for i in range(N + 1)]
    tot += col[0] / 2 + sum(col[1:N]) + col[N] / 2
phi_int = (sum(f[1:K]) + f[K] / 2) / K
bound = 4 * (h * h * tot + phi_int)
print("bound of Theorem U: %.12f  (exact rational, denominator %d)" % (float(bound), bound.denominator))

# the same with the exact integral of the convex piecewise linear function phi* along each cell
slopes = [K * (f[k + 1] - f[k]) for k in range(K)]            # phi* has its kinks at the slopes of phi
def integral_conj(c0, c1):
    """exact integral over s in [0,1] of phi*(c0 + s (c1 - c0))"""
    if c0 == c1:
        return conj(c0)
    lo, hi = min(c0, c1), max(c0, c1)
    pts = [lo] + sorted(s for s in set(slopes) if lo < s < hi) + [hi]
    area = Fr(0)
    for p, q in zip(pts[:-1], pts[1:]):
        area += (q - p) * (conj(p) + conj(q)) / 2             # phi* is linear between consecutive kinks
    return area / (hi - lo)
tot2 = Fr(0)
worse = 0
for j in range(N):
    for i in range(N):
        ex = integral_conj(a[i][j], a[i + 1][j])
        tr = (conj(a[i][j]) + conj(a[i + 1][j])) / 2
        if ex > tr:
            worse += 1
        tot2 += ex
bound2 = 4 * (h * h * tot2 + phi_int)
print("cells where the exact integral exceeds the trapezoid value (must be 0):", worse)
print("bound with the exact integral: %.12f" % float(bound2))
print("ALL CONDITIONS HOLD:", u1 and u2 and u3, "; bound < 0.894537331:", bound < Fr(894537331, 10 ** 9),
      "; lower certificate 0.892190 below it:", Fr(892190, 10 ** 6) < bound2)
