# Programs A: build an explicit menu (convex interim utility u = max of affine pieces) from the
# solution of the dual LP, and measure on a fine grid (floating point, NOT a certificate):
#   - revenue 2 * E[payment],
#   - the supply (Border / majorisation) test  E[(P_i - t)^+] <= (1 - t)^2 / 2  for all t.
# Usage: python menu_from_lp.py N K FINE
import sys
import numpy as np
import bic_dual_lp as B


def lp_primal(N, K):
    res, _ = B.solve(N, K, (), verbose=True)
    m = res.ineqlin.marginals
    h = 1.0 / N
    nz = (N + 1) * N * K
    zc = -m[:nz].reshape(N + 1, N, K)
    div = -m[nz:nz + N * N].reshape(N, N)
    u = (div + div.T) / 2 / (2 * h)                       # cell averages of u
    tk = np.arange(1, K + 1) / K
    wsum = np.full((N + 1, N), 4 * h * h)
    wsum[0, :] = wsum[N, :] = 2 * h * h
    p1 = (zc * tk).sum(axis=2) / wsum                     # item-1 probability on vertical edges
    return res.fun, u, p1


def menu(N, u, p1):
    """one affine piece per cell with u > 0: slope = cell-averaged gradient, touching u at the cell centre"""
    h = 1.0 / N
    q1 = (p1[:-1, :] + p1[1:, :]) / 2                      # cell (i, j): average of its two vertical edges
    q2 = q1.T                                              # symmetry: P2(x1, x2) = P1(x2, x1)
    xc = (np.arange(N) + 0.5) * h
    X1, X2 = np.meshgrid(xc, xc, indexing='ij')
    tau = q1 * X1 + q2 * X2 - u                            # price of the piece
    keep = u > 1e-9
    Q = np.stack([q1[keep], q2[keep]], axis=1)
    T = tau[keep]
    Q = np.vstack([[0.0, 0.0], Q])
    T = np.concatenate([[0.0], T])
    return Q, T


def evaluate(Q, T, fine):
    xs = (np.arange(fine) + 0.5) / fine
    best_val = np.full((fine, fine), -np.inf)
    best = np.zeros((fine, fine), dtype=np.int32)
    X1 = xs[:, None]
    X2 = xs[None, :]
    for k in range(len(T)):
        v = Q[k, 0] * X1 + Q[k, 1] * X2 - T[k]
        better = v > best_val
        best_val = np.where(better, v, best_val)
        best[better] = k
    pay = T[best]
    P1 = Q[best, 0]
    rev = 2 * pay.mean()
    ts = np.linspace(0, 1, 2001)
    srt = np.sort(P1.ravel())
    csum = np.concatenate([[0.0], np.cumsum(srt)])
    n = srt.size
    idx = np.searchsorted(srt, ts, side='right')
    lhs = ((csum[-1] - csum[idx]) - ts * (n - idx)) / n    # E[(P1 - t)^+]
    viol = lhs - (1 - ts) ** 2 / 2
    return rev, float(viol.max()), float(ts[np.argmax(viol)]), float(P1.mean()), len(np.unique(best))


if __name__ == '__main__':
    N, K, fine = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    val, u, p1 = lp_primal(N, K)
    Q, T = menu(N, u, p1)
    rev, viol, tv, mean_p, used = evaluate(Q, T, fine)
    print('LP upper bound %.6f | menu pieces %d (used %d) | menu revenue %.6f | worst supply violation %.2e at t = %.3f'
          ' | E[P1] = %.4f (must be <= 0.5)' % (val, len(T), used, rev, viol, tv, mean_p))
    np.savez('menu_N%d_K%d.npz' % (N, K), Q=Q, T=T)
    # scaled-down versions: P -> (1 - delta) P keeps convexity; report revenue and violation
    for delta in (0.002, 0.005, 0.01, 0.02):
        r2, v2, t2, mp2, _ = evaluate((1 - delta) * Q, (1 - delta) * T, fine)
        print('  scaled by 1 - %.3f: revenue %.6f, worst supply violation %.2e at t = %.3f' % (delta, r2, v2, t2))
