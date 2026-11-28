# Programs A: solve the dual LP in floating point with a small slack in the divergence constraint,
# round to rationals with denominator D, repair the sign and convexity constraints exactly, and write the dual
# object (a, f) as integers over D.  The file is checked by verify_upper.py, which shares no code with this one.
# Usage: python make_upper_cert.py N K out.json
import sys, json
import numpy as np
import bic_dual_lp as B

N, K, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
D = 10 ** 10
res, _ = B.solve(N, K, (), verbose=True, div_slack=1e-7)
x = res.x
nA = (N + 1) * N
a = [[int(round(x[i * N + j] * D)) for j in range(N)] for i in range(N + 1)]
for j in range(N):
    a[0][j] = min(a[0][j], 0)
    a[N][j] = max(a[N][j], D)
f = [0] + [int(round(v * D)) for v in x[2 * nA:2 * nA + K]]
# rebuild f from nonnegative first slope and nonnegative second differences
slope = max(f[1], 0)
g = [0, slope]
for k in range(1, K):
    d2 = max(f[k + 1] - 2 * f[k] + f[k - 1], 0)
    slope += d2
    g.append(g[-1] + slope)
json.dump({'N': N, 'K': K, 'D': D, 'a': a, 'f': g, 'lp_value_float': float(res.fun)}, open(out, 'w'))
print('written', out)
