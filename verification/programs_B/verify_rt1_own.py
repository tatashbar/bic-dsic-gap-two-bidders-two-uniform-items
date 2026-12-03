"""Second, separately written exact check of an order-1 upper-bound certificate (make_rt1_cert.py format).
Different route from verify_rt1.py: integers only (everything scaled by D), the field on each cell is converted
from Bernstein to monomial form and differentiated symbolically, the divergence is evaluated at the 4 corners of
every cell (div is bilinear, so its maximum on the cell is at a corner), continuity is tested by evaluating c1 from
both sides of every interior vertical line at its two end points, and phi* is evaluated by walking the slopes of f
(phi* is the conjugate of a convex piecewise-linear function: phi*(g) = g s - f(s) at the last node s whose left
slope is <= g)."""
import sys, json
from fractions import Fraction as Fr
d = json.load(open(sys.argv[1]))
N, K, D = d['N'], d['K'], d['D']
B = d['b']; F = d['f']
# c1 on cell (i, j), local coordinates t = N x1 - i, s = N x2 - j in [0,1]:
#   c1 = sum_al sum_be B[al][be] * bern2_al(t) * bern1_be(s);  bern2 = ((1-t)^2, 2t(1-t), t^2), bern1 = (1-s, s)
def mono(cell):
    # returns coefficients m[p][q] of t^p s^q (p = 0..2, q = 0..1), integers over D
    b2 = [[1, -2, 1], [0, 2, -2], [0, 0, 1]]      # bern2_al = sum_p b2[al][p] t^p
    b1 = [[1, -1], [0, 1]]                         # bern1_be = sum_q b1[be][q] s^q
    m = [[0, 0] for _ in range(3)]
    for al in range(3):
        for be in range(2):
            for p in range(3):
                for q in range(2):
                    m[p][q] += cell[al][be] * b2[al][p] * b1[be][q]
    return m
M = [[mono(B[i][j]) for j in range(N)] for i in range(N)]
def c1_at(i, j, t, s):     # t, s Fractions in [0,1]; value times D
    m = M[i][j]
    return sum(m[p][q] * t ** p * s ** q for p in range(3) for q in range(2))
def d1_at(i, j, t, s):     # d c1 / d x1 = N d/dt, times D
    m = M[i][j]
    return N * sum(p * m[p][q] * t ** (p - 1) * s ** q for p in range(1, 3) for q in range(2))
ok = True
for i in range(1, N):
    for j in range(N):
        for s in (Fr(0), Fr(1)):
            if c1_at(i - 1, j, Fr(1), s) != c1_at(i, j, Fr(0), s):
                ok = False
print('continuity of the normal component across interior lines:', ok)
bnd = all(c1_at(0, j, Fr(0), s) <= 0 and c1_at(N - 1, j, Fr(1), s) >= D for j in range(N) for s in (Fr(0), Fr(1)))
print('boundary conditions c1 <= 0 at x1 = 0 and c1 >= 1 at x1 = 1:', bnd)
worst = None
for i in range(N):
    for j in range(N):
        for t in (Fr(0), Fr(1)):          # x1 corner
            for s in (Fr(0), Fr(1)):      # x2 corner
                # div = d c1/d x1 (x1, x2) + d c2 / d x2 (x1, x2); c2(x1, x2) = c1(x2, x1): d c2/d x2 = (d c1/d x1)(x2, x1)
                v = d1_at(i, j, t, s) + d1_at(j, i, s, t)
                worst = v if worst is None or v > worst else worst
div_ok = worst <= 3 * D
print('divergence <= 3 at all cell corners:', div_ok, '; largest divergence - 3 = %.3e' % (float(worst) / D - 3))
conv = F[0] == 0 and F[1] >= 0 and all(F[k + 1] - 2 * F[k] + F[k - 1] >= 0 for k in range(1, K))
print('phi convex, nondecreasing, phi(0) = 0:', conv)
# phi* by slopes: slopes sl_k = K (F[k] - F[k-1]) (times D), nondecreasing. phi*(g) = max_k (g k/K - F[k]/D)
sl = [K * (F[k] - F[k - 1]) for k in range(1, K + 1)]
def conj_times_DK(gD):   # returns K * D * phi*(g) for g = gD / D, exact integer
    # maximiser: the largest k with sl[k-1] <= gD (k = 0 if none)
    lo, hi = 0, K
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if sl[mid - 1] <= gD:
            lo = mid
        else:
            hi = mid - 1
    k = lo
    return gD * k - K * F[k]
total = 0
for i in range(N):
    for j in range(N):
        for al in range(3):
            for be in range(2):
                total += conj_times_DK(B[i][j][al][be])
phi_int = Fr(sum(F[1:K]) * 2 + F[K], 2 * K * D)
bound = 4 * (Fr(total, K * D * 6 * N * N) + phi_int)
allok = ok and bnd and div_ok and conv
print(('CHECKED' if allok else 'FAILED') + ': upper bound = %.12f' % float(bound))
print('exact:', bound)
