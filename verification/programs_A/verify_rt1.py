# EXACT verifier of an order-1 upper-bound certificate (written by make_rt1_cert.py). Rational arithmetic.
# Theorem 4.2 of the paper: if
#  (R0) b[i-1][j][2][be] == b[i][j][0][be] for all interior lines (continuity of the normal component),
#  (R1) b[0][j][0][be] <= 0 and b[N-1][j][2][be] >= 1,
#  (R2) for every cell (i, j) and al, be in {0,1}:
#         2N (b[i][j][al+1][be] - b[i][j][al][be]) + 2N (b[j][i][be+1][al] - b[j][i][be][al]) <= 3,
#  (U3) f[0] = 0, f[1] >= 0, second differences of f >= 0,
# then the optimal Bayesian revenue is at most 4 [ (1/(6 N^2)) sum_{cells, al, be} phi*(b[i][j][al][be]) + (1/K)(f[1]+...+f[K-1]+f[K]/2) ],
# phi*(g) = max_k (g k/K - f[k]).
import sys, json
from fractions import Fraction as Fr
d = json.load(open(sys.argv[1]))
N, K, D = d['N'], d['K'], d['D']
b = [[[[Fr(v, D) for v in row_be] for row_be in cell] for cell in col] for col in d['b']]
f = [Fr(v, D) for v in d['f']]
assert len(b) == N and all(len(c) == N for c in b) and len(f) == K + 1
for i in range(1, N):
    for j in range(N):
        for be in range(2):
            assert b[i - 1][j][2][be] == b[i][j][0][be], ('R0', i, j, be)
for j in range(N):
    for be in range(2):
        assert b[0][j][0][be] <= 0 and b[N - 1][j][2][be] >= 1, ('R1', j, be)
worst = None
for i in range(N):
    for j in range(N):
        for al in range(2):
            for be in range(2):
                dv = 2 * N * (b[i][j][al + 1][be] - b[i][j][al][be]) + 2 * N * (b[j][i][be + 1][al] - b[j][i][be][al])
                assert dv <= 3, ('R2', i, j, al, be)
                worst = dv if worst is None or dv > worst else worst
assert f[0] == 0 and f[1] >= 0 and all(f[k + 1] - 2 * f[k] + f[k - 1] >= 0 for k in range(1, K)), 'U3'
tk = [Fr(k, K) for k in range(K + 1)]
cache = {}
def conj(g):
    if g not in cache:
        cache[g] = max(g * tk[k] - f[k] for k in range(K + 1))
    return cache[g]
tot = Fr(0)
for i in range(N):
    for j in range(N):
        for al in range(3):
            for be in range(2):
                tot += conj(b[i][j][al][be])
phi_int = (sum(f[1:K]) + f[K] / 2) / K
bound = 4 * (tot / (6 * N * N) + phi_int)
print('VERIFIED (order-1 field): N = %d, K = %d; upper bound = %.12f; largest divergence = 3 - %.3e' % (N, K, float(bound), float(3 - worst)))
print('exact bound:', bound)
