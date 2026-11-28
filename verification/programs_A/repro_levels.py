# Programs A: reproduce the published numerical figure of arXiv 2203.06837 (Section 5.4).
# Their scheme (Appendix E.2) replaces the majorising measure eta = U[0,1] by M buckets with atoms at the bucket
# means (m - 1/2)/M.  The same replacement in the dual programme of bic_dual_lp.py (option eta_M) gives the
# value of the M-level problem.  Floating point.  Usage: python repro_levels.py [N]
import sys
import bic_dual_lp as B
N = int(sys.argv[1]) if len(sys.argv) > 1 else 24
for M, K in ((2, 24), (3, 24), (4, 24), (5, 20), (6, 24), (7, 28), (8, 32), (10, 40), (12, 24), (16, 32), (24, 48)):
    res, _ = B.solve(N, K, (), verbose=False, eta_M=M)
    print('M = %2d: value %.6f, ratio to 5/6 = %.4f' % (M, res.fun, res.fun / (5 / 6)), flush=True)
res, _ = B.solve(N, 24, (), verbose=False)
print('all levels (no restriction): value %.6f, ratio to 5/6 = %.4f' % (res.fun, res.fun / (5 / 6)))
