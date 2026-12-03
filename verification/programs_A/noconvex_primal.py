import sys, time, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import aligned_mesh as AM, tri_primal as TP
K = int(sys.argv[1])
for n in map(int, sys.argv[2:]):
    P, T = AM.tensor_antidiag(np.linspace(0, 1, n + 1))
    for cv in (True, False):
        t0 = time.time()
        out = TP.run(P, T, K, verbose=False, g0=AM.guess_from_grid(), convex=cv)
        print('uniform ad n %d K %d convex %s value %.9f time %.0fs' % (n, K, cv, out[0], time.time() - t0), flush=True)
        np.savez('noconv_n%d_K%d_%s.npz' % (n, K, cv), P=P, T=out[4][1], u=out[1], g=out[2], value=out[0])
