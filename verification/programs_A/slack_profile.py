# Slack of the supply condition (1) of the paper, as a function of t, for a lower-bound certificate.
#   slack(t) = (1 - t)^2 / 2 - sum_k area_k * max(q_k,i - t, 0),   t in [0, 1].
# Exact rational arithmetic. Reports, for each item:
#   the largest allocation probability qmax;
#   the exact minimum of the slack over [0, qmax] and where it is attained;
#   the least slack of Border's inequality over the upper level sets {q_i >= v};
#   the slack at a few t above qmax, where it equals (1 - t)^2 / 2, and at t = 1 (zero);
#   the minimum over every interval between consecutive values of q, up to t = 1 (must be >= 0).
# Usage: python slack_profile.py certificate.json
import sys, json
from fractions import Fraction as Fr

d = json.load(open(sys.argv[1]))
P = [tuple(Fr(x) for x in p) for p in d['pieces']]
A = [Fr(x) for x in d['areas']]
assert sum(A) == 1

for item in (0, 1):
    mass = {}
    for p, a in zip(P, A):
        if a > 0:
            mass[p[item]] = mass.get(p[item], Fr(0)) + a
    vals = sorted(mass)
    qmax = vals[-1]
    assert qmax < 1

    def slack(t):
        return (1 - t) ** 2 / 2 - sum(m * (v - t) for v, m in mass.items() if v > t)

    pts = sorted(set([Fr(0), Fr(1)] + vals))
    best = None            # minimum over [0, qmax]
    last = None            # minimum over [qmax, 1]
    allmin = None          # minimum over [0, 1]
    for lo, hi in zip(pts[:-1], pts[1:]):
        W = sum(m for v, m in mass.items() if v > lo)
        cand = [lo, hi]
        ts = 1 - W
        if lo < ts < hi:
            cand.append(ts)
        for t in cand:
            g = slack(t)
            if hi <= qmax and (best is None or g < best[0]):
                best = (g, t)
            if lo >= qmax and (last is None or g < last[0]):
                last = (g, t)
            if allmin is None or g < allmin[0]:
                allmin = (g, t)
    # set form on the upper level sets
    m = s = Fr(0)
    bset = None
    for v in reversed(vals):
        m += mass[v]
        s += mass[v] * v
        g = m - m * m / 2 - s
        if bset is None or g < bset[0]:
            bset = (g, v, m)
    print('item %d: largest allocation probability qmax = %s = %.6f' % (item + 1, qmax, float(qmax)))
    print('   minimum of the slack over [0, qmax]: %.6e at t = %.6f' % (float(best[0]), float(best[1])))
    print('   least slack of the set form over upper level sets: %.6e at q >= %s (measure %.6f); equal: %s'
          % (float(bset[0]), bset[1], float(bset[2]), bset[0] == best[0]))
    print('   slack at t = qmax: %.6e = (1 - qmax)^2 / 2: %s' % (float(slack(qmax)), slack(qmax) == (1 - qmax) ** 2 / 2))
    for t in (Fr(999, 1000), Fr(9999, 10000)):
        if t > qmax:
            print('   slack at t = %s: %.3e = (1 - t)^2 / 2: %s' % (t, float(slack(t)), slack(t) == (1 - t) ** 2 / 2))
    print('   minimum over [qmax, 1]: %s at t = %s; minimum over [0, 1]: %s at t = %s; slack >= 0 for every t: %s'
          % (last[0], last[1], allmin[0], allmin[1], allmin[0] >= 0))
