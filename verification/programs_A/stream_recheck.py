# Programs A: independent re-evaluation of the dominant-strategy upper bound of programs B (the paper (Section 5), Section 4).  Own code.  Only DATA is read: the 32 rational coefficients
# and their monomial order (programs_B/fang_stream_manifest.json, a copy of data from the
# repository Baymax-ray/two-bidder-two-item-dsic-certificates).
#
# Claim re-evaluated:  OPT_DSIC <= 2 * I,   I = integral over [0,1]^4 of max(0, f(x,y,z,w), f(z,w,x,y)),
#   f = F0_1(x,y) + d psi/dy,  F0_1 = (3 r^2 - 1)/(2 r^2) * x,  r = max(x,y),
#   psi = x(1-x) y(1-y) A(x,y,z,w),  A = sum_k theta_k (m_k - m_k o swap),  swap: (x,y,z,w) -> (y,x,w,z).
#
# Part 1 (exact, SymPy rationals): hypotheses of the duality theorem: G = (psi_y, -psi_x) is divergence free,
#   its normal component vanishes on the four sides, psi is antisymmetric under swap (item symmetry).
# Part 2 (floating point with outward padding; NOT exact integer arithmetic): an upper bound for I.
#   Radial charts (x,y) = (s1, s1 t1) or (s1 t1, s1), same for (z,w); with the Jacobian s1 s2 the integrand is
#   max(0, P1, P2) for polynomials P1, P2 on [0,1]^4.  The power-basis coefficients are converted exactly
#   (Fractions) to tensor Bernstein coefficients on [0,1]^4 and then to floats.  For a box B with Bernstein
#   coefficients a_c (of P1) and b_c (of P2):
#     * the integral of a polynomial over B is volume * mean of its Bernstein coefficients (exact identity);
#     * a polynomial lies between the least and the largest of its Bernstein coefficients on B;
#     * max(0, P1, P2) <= sum_c max(0, a_c, b_c) * (basis function c), so its integral over B is at most
#       volume * mean_c max(0, a_c, b_c).
#   If the coefficients decide which of 0, P1, P2 is the maximum on all of B, the integral over B is taken from
#   the first identity; otherwise the third bound is used, and the boxes with the largest slack are bisected
#   (de Casteljau).  Every box contribution is padded upward by volume * 1e-9 to cover rounding.
# Usage: python stream_recheck.py [number of bisections per chart, default 15000]
import sys, os, json, time, heapq
from fractions import Fraction as Fr
from math import comb
import numpy as np
import sympy as sp

PAD = 1e-9
man = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'programs_B',
                                  'fang_stream_manifest.json')))
theta = [sp.Rational(s) for s in man['theta']]
basis = [tuple(e) for e in man['basis_order']]
assert len(theta) == len(basis) == 32
x, y, z, w, s1, t1, s2, t2 = sp.symbols('x y z w s1 t1 s2 t2')
V = (x, y, z, w)
mono = lambda e: sp.Mul(*[v ** k for v, k in zip(V, e)])
A = sum(th * (mono(e) - mono((e[1], e[0], e[3], e[2]))) for th, e in zip(theta, basis))
psi = sp.expand(x * (1 - x) * y * (1 - y) * A)
G1 = sp.diff(psi, y)
G2 = -sp.diff(psi, x)
t0 = time.time()
assert sp.expand(sp.diff(G1, x) + sp.diff(G2, y)) == 0
assert sp.expand(G1.subs(x, 0)) == 0 and sp.expand(G1.subs(x, 1)) == 0
assert sp.expand(G2.subs(y, 0)) == 0 and sp.expand(G2.subs(y, 1)) == 0
swap = {x: y, y: x, z: w, w: z}
assert sp.expand(psi.subs(swap, simultaneous=True) + psi) == 0
assert sp.expand(G1.subs(swap, simultaneous=True) - G2) == 0
print('Part 1, exact: div G = 0; G.n = 0 on the four sides; psi antisymmetric; G2 = G1 o swap  [%.0fs]' % (time.time() - t0), flush=True)

S = (s1, t1, s2, t2)


def chart_polys(c1, c2):
    """P1 = s1 s2 f(x,y,z,w), P2 = s1 s2 f(z,w,x,y) in the chart variables"""
    own = {x: s1, y: s1 * t1} if c1 == 0 else {x: s1 * t1, y: s1}
    opp = {z: s2, w: s2 * t2} if c2 == 0 else {z: s2 * t2, w: s2}
    sub = {**own, **opp}
    r1 = sp.Rational(1, 2) * (3 * s1 ** 2 - 1) * (1 if c1 == 0 else t1)      # s1 * F0_1(x, y)
    r2 = sp.Rational(1, 2) * (3 * s2 ** 2 - 1) * (1 if c2 == 0 else t2)      # s2 * F0_1(z, w)
    g_own = G1.subs(sub, simultaneous=True)                                   # psi_y(x, y, z, w)
    g_opp = G1.subs({x: z, y: w, z: x, w: y}, simultaneous=True).subs(sub, simultaneous=True)   # psi_y(z, w, x, y)
    P1 = sp.Poly(sp.expand(s2 * r1 + s1 * s2 * g_own), *S)
    P2 = sp.Poly(sp.expand(s1 * r2 + s1 * s2 * g_opp), *S)
    return P1, P2


def bernstein(P, deg):
    """exact conversion of the power basis to the tensor Bernstein basis of multidegree deg on [0,1]^4"""
    shape = tuple(d + 1 for d in deg)
    a = np.empty(shape, dtype=object)
    a[...] = Fr(0)
    for e, c in P.terms():
        a[e] = Fr(int(c.p), int(c.q))
    for ax in range(4):
        n = deg[ax]
        M = [[Fr(comb(i, k), comb(n, k)) if k <= i else Fr(0) for k in range(n + 1)] for i in range(n + 1)]
        a = np.moveaxis(a, ax, 0)
        new = np.empty_like(a)
        for i in range(n + 1):
            acc = None
            for k in range(i + 1):
                term = a[k] * M[i][k]
                acc = term if acc is None else acc + term
            new[i] = acc
        a = np.moveaxis(new, 0, ax)
    return np.array(a, dtype=np.float64)


def split(b, ax):
    """de Casteljau bisection along axis ax: returns the coefficient arrays of the two halves"""
    b = np.moveaxis(b, ax, 0).copy()
    n = b.shape[0] - 1
    left = np.empty_like(b)
    right = np.empty_like(b)
    left[0] = b[0]
    right[n] = b[n]
    for r in range(1, n + 1):
        b[:n - r + 1] = (b[:n - r + 1] + b[1:n - r + 2]) / 2
        left[r] = b[0]
        right[n - r] = b[n - r]
    return np.moveaxis(left, 0, ax), np.moveaxis(right, 0, ax)


def assess(a, b, vol):
    """returns (certified upper bound of the integral over the box, slack used as priority)"""
    amax, amin, bmax, bmin = a.max(), a.min(), b.max(), b.min()
    if amax <= 0 and bmax <= 0:
        return 0.0, 0.0
    d = a - b
    if amin >= 0 and d.min() >= 0:
        return vol * (a.mean() + PAD), 0.0
    if bmin >= 0 and d.max() <= 0:
        return vol * (b.mean() + PAD), 0.0
    ub = vol * (np.maximum(0, np.maximum(a, b)).mean() + PAD)
    lb = vol * max(0.0, a.mean(), b.mean())
    return ub, ub - lb


def chart_bound(c1, c2, nsplit):
    P1, P2 = chart_polys(c1, c2)
    deg = tuple(max(p, q) for p, q in zip(P1.degree_list(), P2.degree_list()))
    a0, b0 = bernstein(P1, deg), bernstein(P2, deg)
    ub, slack = assess(a0, b0, 1.0)
    heap = [(-slack, 0, a0, b0, 1.0, 0)]
    total = ub
    counter = 1
    done = 0
    while done < nsplit and heap and -heap[0][0] > 0:
        negs, _, a, b, vol, depth = heapq.heappop(heap)
        ub_old = vol * (np.maximum(0, np.maximum(a, b)).mean() + PAD)
        # bisect along the axis in which the coefficients vary most
        var = []
        for ax in range(4):
            da = np.abs(np.diff(a, axis=ax)).max() if a.shape[ax] > 1 else 0.0
            db = np.abs(np.diff(b, axis=ax)).max() if b.shape[ax] > 1 else 0.0
            var.append(max(da, db) * (a.shape[ax] - 1))
        ax = int(np.argmax(var))
        aL, aR = split(a, ax)
        bL, bR = split(b, ax)
        total -= ub_old
        for aa, bb in ((aL, bL), (aR, bR)):
            u, s = assess(aa, bb, vol / 2)
            total += u
            if s > 0:
                heapq.heappush(heap, (-s, counter, aa, bb, vol / 2, depth + 1))
                counter += 1
        done += 1
    # recompute the total from scratch is not possible (decided boxes are not stored); the running sum is the bound
    return total, done, len(heap), deg


if __name__ == '__main__':
    nsplit = int(sys.argv[1]) if len(sys.argv) > 1 else 15000
    I = 0.0
    for c1 in (0, 1):
        for c2 in (0, 1):
            t0 = time.time()
            val, done, left, deg = chart_bound(c1, c2, nsplit)
            I += val
            print('chart (%d, %d): degrees %s, contribution <= %.9f | bisections %d, undecided boxes left %d [%.0fs]'
                  % (c1, c2, deg, val, done, left, time.time() - t0), flush=True)
    bound = 2 * I * (1 + 1e-9) + 1e-8
    print('Part 2: I <= %.9f, hence OPT_DSIC <= 2 I <= %.9f   (floating point with upward padding; %d bisections per chart)'
          % (I, bound, nsplit))
    print('  for comparison: the exact-arithmetic program gives 0.885669895 with 3,000 boxes and 0.884476379 with 60,004 boxes; the smallest Bayesian lower bound is 0.890560178')
