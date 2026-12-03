# Triangulation induced by the lower convex envelope of (x_i, u_i): the lower facets of the 3-D hull, projected.
# Optionally refined by splitting every triangle into 4 (midpoints), which keeps all its edges.
import sys, time, numpy as np
from scipy.spatial import ConvexHull
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import tri_primal as TP, aligned_mesh as AM

def envelope_triangulation(P, u):
    pts = np.column_stack([P, u])
    hull = ConvexHull(pts, qhull_options='Qt')
    low = hull.equations[:, 2] < -1e-12
    T = hull.simplices[low]
    used = np.unique(T)
    remap = -np.ones(len(P), int); remap[used] = np.arange(len(used))
    return P[used], remap[T]

def refine4(P, T):
    P = [tuple(p) for p in P]; key = {p: i for i, p in enumerate(P)}
    def mid(a, b):
        m = ((P[a][0] + P[b][0]) / 2, (P[a][1] + P[b][1]) / 2)
        if m not in key:
            key[m] = len(P); P.append(m)
        return key[m]
    T2 = []
    for a, b, c in T:
        ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
        T2 += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
    return np.array(P), np.array(T2)

if __name__ == '__main__':
    src = sys.argv[1]; K = int(sys.argv[2]); ref = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    guess = sys.argv[4] if len(sys.argv) > 4 and sys.argv[4] != '-' else None
    pmax = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
    d = np.load(src)
    P, T = envelope_triangulation(d['P'], d['u'])
    for _ in range(ref):
        P, T = refine4(P, T)
    t0 = time.time()
    out = TP.run(P, T, K, verbose=True, g0=(AM.guess_from_tri(guess) if guess else AM.guess_from_grid()), pmax=pmax)
    print('envelope mesh of %s refine %d: nodes %d triangles %d convex primal value %.9f time %.0fs' %
          (src, ref, len(P), len(T), out[0], time.time() - t0), flush=True)
    np.savez(src.replace('.npz', '_envmesh_r%d_K%d_p%g.npz' % (ref, K, pmax)), P=P, T=out[4][1], u=out[1], g=out[2], pi=out[3], value=out[0])
