# Solve the order-1 dual (dual_rt1.py) on the uniform N x N grid with a small slack in div c <= 3, round the
# Bernstein coefficients and the phi values to integers over D, repair (R1) and the convexity of phi exactly,
# and write PER-CELL coefficients (so that a verifier checks the continuity (R0) itself).
# Usage: python make_rt1_cert.py N K out.json [slack]
import sys, json
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import dual_rt1 as R
N, K, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
slack = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-7
D = 10 ** 12
val, b, f = R.solve(np.linspace(0, 1, N + 1), np.linspace(0, 1, K + 1), verbose=True, div_slack=slack)
ib = lambda i, j, al, be: (j * (2 * N + 1) + 2 * i + al) * 2 + be
B = [[[[int(round(b[ib(i, j, al, be)] * D)) for be in range(2)] for al in range(3)] for j in range(N)] for i in range(N)]
for j in range(N):
    for be in range(2):
        B[0][j][0][be] = min(B[0][j][0][be], 0)
        B[N - 1][j][2][be] = max(B[N - 1][j][2][be], D)
        # keep continuity: the shared coefficient is stored in two cells only for interior lines; boundary ones are single
fi = [0] + [int(round(v * D)) for v in f[1:]]
slope = max(fi[1], 0); g = [0, slope]
for k in range(1, K):
    slope += max(fi[k + 1] - 2 * fi[k] + fi[k - 1], 0)
    g.append(g[-1] + slope)
json.dump({'N': N, 'K': K, 'D': D, 'b': B, 'f': g, 'lp_value_float': float(val),
           'format': 'b[i][j][al][be]: Bernstein coefficient of c1 on cell [i/N,(i+1)/N]x[j/N,(j+1)/N], degree 2 in x1 (al), 1 in x2 (be); integers over D; c2(x1,x2)=c1(x2,x1); f[k]=phi(k/K)*D'},
          open(out, 'w'))
print('written', out, 'LP value', val)
