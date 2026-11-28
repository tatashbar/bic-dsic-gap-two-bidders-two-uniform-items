# Programs A: INDEPENDENT exact verifier of an upper-bound certificate for the Bayesian problem
# (two bidders, two items, i.i.d. U[0,1] values; BIC and interim IR), hence also for the DSIC problem.
#
# THEOREM U.  Let N, K >= 1, h = 1/N.  Let a[i][j] (i = 0..N, j = 0..N-1) and f[0..K] be rationals with
#   (U1) a[0][j] <= 0 and a[N][j] >= 1 for all j;
#   (U2) (a[i+1][j] - a[i][j]) + (a[j+1][i] - a[j][i]) <= 3h for all cells 0 <= i, j <= N-1;
#   (U3) f[0] = 0, f[1] >= 0, and f[k+1] - 2 f[k] + f[k-1] >= 0 for 0 < k < K.
# Put z[i][j] = max over k = 0..K of ( a[i][j] * k/K - f[k] ).  Then the optimal revenue is at most
#   4 * [ h^2 * sum_j ( z[0][j]/2 + z[1][j] + ... + z[N-1][j] + z[N][j]/2 )  +  (1/K) * ( f[1] + ... + f[K-1] + f[K]/2 ) ].
# Proof: the paper, section "The upper bound as a theorem".  In short: c1(x) is the function that is
# linear in x1 on each cell with the values a[i][j], a[i+1][j] at its left and right sides and constant in x2;
# c2(x1, x2) = c1(x2, x1); phi is the piecewise-linear function with phi(k/K) = f[k].  (U1), (U2) say that the
# measure  (boundary terms) - 3 dx + div c  is nonpositive, (U3) that phi is convex and nondecreasing with
# phi(0) = 0, z is phi*(a), and the trapezoid rule overestimates the integral of the convex function phi*(c1)
# along x1.
# Usage: python verify_upper.py cert.json
import sys, json
from fractions import Fraction as Fr

d = json.load(open(sys.argv[1]))
N, K, D = d['N'], d['K'], d['D']
a = [[Fr(v, D) for v in row] for row in d['a']]
f = [Fr(v, D) for v in d['f']]
assert len(a) == N + 1 and all(len(r) == N for r in a) and len(f) == K + 1
h = Fr(1, N)
assert all(a[0][j] <= 0 and a[N][j] >= 1 for j in range(N)), 'U1'
worst = None
for i in range(N):
    for j in range(N):
        s = (a[i + 1][j] - a[i][j]) + (a[j + 1][i] - a[j][i])
        assert s <= 3 * h, ('U2', i, j)
        worst = s if worst is None or s > worst else worst
assert f[0] == 0 and f[1] >= 0, 'U3'
assert all(f[k + 1] - 2 * f[k] + f[k - 1] >= 0 for k in range(1, K)), 'U3'
tk = [Fr(k, K) for k in range(K + 1)]
total = Fr(0)
for i in range(N + 1):
    w = Fr(1, 2) if i in (0, N) else Fr(1)
    for j in range(N):
        z = max(a[i][j] * tk[k] - f[k] for k in range(K + 1))
        total += w * z
phi_int = (sum(f[1:K]) + f[K] / 2) / K
bound = 4 * (h * h * total + phi_int)
print('VERIFIED: N = %d, K = %d; upper bound = %s' % (N, K, float(bound)))
print('  exact value as a fraction has denominator', bound.denominator)
print('  largest divergence sum minus 3h = %.3e (must be <= 0)' % float(worst - 3 * h))
