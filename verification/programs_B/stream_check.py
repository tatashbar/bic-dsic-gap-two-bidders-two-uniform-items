"""Own-code re-check of the STREAM layer of the upper bound of J. Fang for the dominant-strategy problem
(two bidders, two items, i.i.d. U[0,1]; repository Baymax-ray/two-bidder-two-item-dsic-certificates).
Only DATA is taken from that repository: the 32 rational coefficients theta and their monomial order
(file fang_stream_manifest.json, a copy of the manifest of its two-level stream certificate). No code of the
repository is imported or executed.

Mathematics (re-derived in the paper (Section 5)): for psi(x,y;z,w) = x(1-x)y(1-y) A(x,y,z,w)
with A antisymmetric under (x,y,z,w) -> (y,x,w,z), the field G = (d psi/dy, -d psi/dx) is divergence free in (x,y)
and tangent to the boundary of the unit square, and with F0(x,y) = (3r^2-1)/(2r^2) (x,y), r = max(x,y),
    Rev(M) <= 2 * integral over [0,1]^4 of max(0, f(x,y,z,w), f(z,w,x,y)),   f = F0_1(x,y) + d psi/dy (x,y,z,w),
for every randomised dominant-strategy incentive compatible, ex-post individually rational mechanism M.

This script certifies an upper bound for that integral, rigorously:
  * radial charts (x,y) = (s1, s1 t1) or (s1 t1, s1), same for (z,w); the Jacobian s1 s2 >= 0 is multiplied in, so
    the integrand becomes max(0, P1, P2) with polynomials P1, P2 on [0,1]^4;
  * Bernstein form on a common degree; coefficients are rounded UP to multiples of 2^-SH (the polynomial only
    grows); de Casteljau bisection with every average rounded UP (children only grow);
  * on a box, max(0, P1, P2) <= sum_c max(0, a_c, b_c) B_c(point), because the Bernstein basis is nonnegative and
    sums to one; every basis function has the same integral, so the integral over the box is at most
    volume * mean_c max(0, a_c, b_c);
  * boxes are refined in order of (bound - max(0, mean a, mean b)) * volume.
Usage: python stream_check.py mc | cert <number of splits>
"""
import sys, json, itertools, heapq, time, math
from fractions import Fraction as Fr
import numpy as np

man = json.load(open("fang_stream_manifest.json"))
theta = [Fr(s) for s in man["theta"]]
basis = [tuple(e) for e in man["basis_order"]]
assert len(theta) == len(basis) == 32 and man["swap_rule"] == "(e0,e1,e2,e3)->(e1,e0,e3,e2)"


# ---- small exact polynomial arithmetic in four variables: dict exponent -> Fraction
def padd(p, q, c=1):
    r = dict(p)
    for e, v in q.items():
        r[e] = r.get(e, 0) + c * v
    return {e: v for e, v in r.items() if v != 0}


def pmul(p, q):
    r = {}
    for e1, v1 in p.items():
        for e2, v2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            r[e] = r.get(e, 0) + v1 * v2
    return {e: v for e, v in r.items() if v != 0}


def pdiff(p, k):
    r = {}
    for e, v in p.items():
        if e[k]:
            f = list(e)
            f[k] -= 1
            r[tuple(f)] = v * e[k]
    return r


def var(k):
    e = [0, 0, 0, 0]
    e[k] = 1
    return {tuple(e): Fr(1)}


ONE = {(0, 0, 0, 0): Fr(1)}


def const(c):
    return {(0, 0, 0, 0): Fr(c)} if c else {}


def psubst(p, subs):
    r = {}
    for e, v in p.items():
        term = {(0, 0, 0, 0): v}
        for k in range(4):
            for _ in range(e[k]):
                term = pmul(term, subs[k])
        r = padd(r, term)
    return r


X, Y, Z, W = var(0), var(1), var(2), var(3)
A = {}
for th, e in zip(theta, basis):
    sw = (e[1], e[0], e[3], e[2])
    assert e != sw
    A = padd(A, {e: th})
    A = padd(A, {sw: th}, -1)
bd = pmul(pmul(X, padd(ONE, X, -1)), pmul(Y, padd(ONE, Y, -1)))
psi = pmul(bd, A)
G1 = pdiff(psi, 1)                                   # first component of G = (psi_y, -psi_x)
G2 = {e: -v for e, v in pdiff(psi, 0).items()}
# hypotheses of the duality theorem, checked exactly
assert padd(pdiff(G1, 0), pdiff(G2, 1)) == {}, "G is not divergence free"
for edge_var, val, comp in ((0, 0, G1), (0, 1, G1), (1, 0, G2), (1, 1, G2)):
    subs = [X, Y, Z, W]
    subs[edge_var] = const(val)
    assert psubst(comp, subs) == {}, "normal component of G does not vanish on an edge"
swap = [Y, X, W, Z]
assert padd(psubst(psi, swap), psi) == {}, "psi is not antisymmetric"
assert padd(psubst(G1, swap), G2, -1) == {}, "item symmetry G2 = G1 o swap fails"
print("hypotheses checked exactly: div G = 0; G.n = 0 on the four edges; psi antisymmetric; G2 = G1 o swap; "
      "total degree of G1: %d" % max(sum(e) for e in G1), flush=True)


def chart_polys(c1, c2):
    s1, t1, s2, t2 = var(0), var(1), var(2), var(3)
    xy = (s1, pmul(s1, t1)) if c1 == 0 else (pmul(s1, t1), s1)
    zw = (s2, pmul(s2, t2)) if c2 == 0 else (pmul(s2, t2), s2)
    J = pmul(s1, s2)
    ray1 = ONE if c1 == 0 else t1                    # x / r for bidder 1
    ray2 = ONE if c2 == 0 else t2                    # z / r for bidder 2
    half = lambda s: {e: v / 2 for e, v in padd(pmul(pmul(s, s), const(3)), ONE, -1).items()}
    # F0_1(x,y) * J = (3 s1^2 - 1)/(2 s1^2) * x * s1 s2 = (3 s1^2 - 1)/2 * (x / s1) * s2
    P1 = padd(pmul(pmul(half(s1), ray1), s2), pmul(psubst(G1, [xy[0], xy[1], zw[0], zw[1]]), J))
    P2 = padd(pmul(pmul(half(s2), ray2), s1), pmul(psubst(G1, [zw[0], zw[1], xy[0], xy[1]]), J))
    return P1, P2


def f_float(x, y, z, w):
    """f(x,y,z,w) = F0_1(x,y) + G1(x,y,z,w) in floating point (Monte Carlo sanity check only)"""
    r = np.maximum(x, y)
    val = (3 * r * r - 1) / (2 * r * r) * x
    for e, v in G1.items():
        val = val + float(v) * x ** e[0] * y ** e[1] * z ** e[2] * w ** e[3]
    return val


def bern(p, deg):
    """Bernstein coefficients of p on [0,1]^4 for the degrees deg (exact Fractions)"""
    shape = tuple(d + 1 for d in deg)
    out = np.empty(shape, dtype=object)
    for idx in itertools.product(*(range(s) for s in shape)):
        v = Fr(0)
        for e, c in p.items():
            if all(e[k] <= idx[k] for k in range(4)):
                t = c
                for k in range(4):
                    t *= Fr(math.comb(idx[k], e[k]), math.comb(deg[k], e[k]))
                v += t
        out[idx] = v
    return out


SH = 44


def ceil_fixed(arr):
    flat = [-((-(v.numerator << SH)) // v.denominator) for v in arr.flat]
    return np.array(flat, dtype=np.int64).reshape(arr.shape)


def bisect_up(a, axis):
    """the two halves along an axis, every average rounded up"""
    m = np.moveaxis(a, axis, 0)
    n = m.shape[0] - 1
    work = m.copy()
    left = np.empty_like(m)
    right = np.empty_like(m)
    left[0] = work[0]
    right[n] = work[n]
    for s in range(1, n + 1):
        work[: n - s + 1] = (work[: n - s + 1] + work[1: n - s + 2] + 1) >> 1
        left[s] = work[0]
        right[n - s] = work[n - s]
    return np.moveaxis(left, 0, axis), np.moveaxis(right, 0, axis)


if sys.argv[1] == "mc":
    rng = np.random.default_rng(20261128)
    blocks = []
    for _ in range(8):
        v = rng.random((4, 100000))
        val = np.maximum(0, np.maximum(f_float(v[0], v[1], v[2], v[3]), f_float(v[2], v[3], v[0], v[1])))
        blocks.append(2 * val.mean())
    blocks = np.array(blocks)
    print("Monte Carlo, 800,000 points: 2 * E max(0, f, f swapped) = %.5f +- %.5f"
          % (blocks.mean(), blocks.std() / np.sqrt(len(blocks))))
    # the same quantity through the charts, as a test of the chart polynomials
    tot = 0.0
    for c1 in (0, 1):
        for c2 in (0, 1):
            P1, P2 = chart_polys(c1, c2)
            v = rng.random((4, 100000))
            ev = lambda P: sum(float(c) * v[0] ** e[0] * v[1] ** e[1] * v[2] ** e[2] * v[3] ** e[3] for e, c in P.items())
            tot += np.maximum(0, np.maximum(ev(P1), ev(P2))).mean()
    print("same integral through the four radial charts (400,000 points): %.5f" % (2 * tot))
    sys.exit()

nsplit = int(sys.argv[2])
t0 = time.time()
heap, cnt = [], 0
DMAX = 400                 # boxes have volume 2^-level; S_box * 2^(DMAX - level) is accumulated exactly
total = 0
ncoef = None


def push(a, b, level):
    global cnt, total
    S = int(np.maximum(0, np.maximum(a, b)).sum())
    low = max(0, int(a.sum()), int(b.sum()))
    total += (S * (NORM // a.size)) << (DMAX - level)
    cnt += 1
    heapq.heappush(heap, (-(S - low) / (a.size * 2.0 ** level), cnt, a, b, level, S))


roots = []
for c1 in (0, 1):
    for c2 in (0, 1):
        P1, P2 = chart_polys(c1, c2)
        deg = tuple(max(max(e[k] for e in P1), max(e[k] for e in P2)) for k in range(4))
        a = ceil_fixed(bern(P1, deg))
        b = ceil_fixed(bern(P2, deg))
        assert max(int(np.abs(a).max()), int(np.abs(b).max())) < 2 ** 48      # so that sums of at most 3969 entries fit in int64
        roots.append((a, b))
NORM = math.lcm(*[a.size for a, b in roots])      # box bound = S / (a.size * 2^level * 2^SH); common denominator NORM
for a, b in roots:
    push(a, b, 0)
print("charts built: Bernstein shapes %s [%.0fs]" % ([a.shape for a, b in roots], time.time() - t0), flush=True)
value = lambda: Fr(2 * total, NORM << (DMAX + SH))
print("initial bound %.6f" % float(value()), flush=True)
target = Fr(890560, 10 ** 6)
for it in range(1, nsplit + 1):
    _, _, a, b, level, S = heapq.heappop(heap)
    total -= (S * (NORM // a.size)) << (DMAX - level)
    axis = max(range(4), key=lambda k: max(int(np.abs(np.diff(a, axis=k)).max()), int(np.abs(np.diff(b, axis=k)).max())))
    al, ar = bisect_up(a, axis)
    bl, br = bisect_up(b, axis)
    push(al, bl, level + 1)
    push(ar, br, level + 1)
    if it % 20000 == 0 or it == nsplit:
        v = value()
        print("splits %d: boxes %d, certified upper bound %.9f, below 0.890560: %s [%.0fs]"
              % (it, len(heap), float(v), v < target, time.time() - t0), flush=True)
v = value()
json.dump({"upper_bound": str(v), "upper_bound_float": float(v), "splits": nsplit, "boxes": len(heap),
           "fixed_point_bits": SH}, open("stream_bound.json", "w"))
print("FINAL certified upper bound for the dominant-strategy optimum: %.12f (exact rational in stream_bound.json)" % float(v))
