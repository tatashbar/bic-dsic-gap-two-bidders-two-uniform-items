"""EXACT ex-post mechanism for the menu, without Border's theorem (independent re-verification).

For item i the menu's interim probability q_i(x) takes finitely many values v_1 > ... > v_r; class c has
probability mass mu_c = total area of the cells with q_i = v_c (exact rationals from my own cell computation).
Look for a(c, c') = probability that a bidder of class c gets the item when the other bidder has class c':
     a(c,c') >= 0,  a(c,c') + a(c',c) <= 1,  sum_c' mu_c' a(c,c') = v_c   for every class c.
With f(c,c') = mu_c mu_c' a(c,c') this is a transportation problem, solved here as a maximum flow in exact
integer arithmetic (own Dinic implementation on Python integers after clearing denominators):
     source -> pair {c,c'}  capacity 2 mu_c mu_c' (mu_c^2 if c = c');  pair -> c, c';  c -> sink capacity 2 mu_c v_c ... 
(the factor 2 on a diagonal pair's contribution is handled by giving class c the whole diagonal mass mu_c^2).
If the flow saturates every sink arc, the rule a is recovered and RE-CHECKED from scratch:
     0 <= a <= 1, a(c,c') + a(c',c) <= 1, and sum_c' mu_c' a(c,c') == v_c exactly.
The mechanism "item i goes to bidder 1 with probability a_i(class_i(x), class_i(y)), to bidder 2 with probability
a_i(class_i(y), class_i(x))" is then ex-post feasible and has exactly the menu's interim allocation.
"""
import sys as _s; _s.set_int_max_str_digits(0)
import json, sys
from fractions import Fraction as Fr
from math import lcm
from collections import deque

d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "../programs_A/cert_lower_N16.json"))
P = [tuple(Fr(s) for s in row) for row in d["pieces"]]
cells = [[(Fr(x), Fr(y)) for x, y in poly] for poly in json.load(open(sys.argv[2] if len(sys.argv) > 2 else "cells.json"))["cells"]]
area = lambda poly: sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1]
                        for i in range(len(poly))) / 2 if len(poly) >= 3 else Fr(0)
A = [area(c) for c in cells]
assert sum(A) == 1


def dinic(n, edges, s, t):
    """edges: list of [u, v, cap]; integer capacities; returns (value, flow per edge)"""
    adj = [[] for _ in range(n)]
    to, cap = [], []
    for u, v, c in edges:
        adj[u].append(len(to)); to.append(v); cap.append(c)
        adj[v].append(len(to)); to.append(u); cap.append(0)
    orig = cap[:]
    total = 0
    while True:
        level = [-1] * n
        level[s] = 0
        dq = deque([s])
        while dq:
            u = dq.popleft()
            for e in adj[u]:
                if cap[e] > 0 and level[to[e]] < 0:
                    level[to[e]] = level[u] + 1
                    dq.append(to[e])
        if level[t] < 0:
            break
        it = [0] * n

        def dfs(u, f):
            if u == t:
                return f
            while it[u] < len(adj[u]):
                e = adj[u][it[u]]
                v = to[e]
                if cap[e] > 0 and level[v] == level[u] + 1:
                    g = dfs(v, min(f, cap[e]))
                    if g > 0:
                        cap[e] -= g
                        cap[e ^ 1] += g
                        return g
                it[u] += 1
            return 0

        while True:
            f = dfs(s, 1 << 100000)
            if f == 0:
                break
            total += f
    return total, [orig[2 * i] - cap[2 * i] for i in range(len(edges))]


sys.setrecursionlimit(10000)
out = {}
for item in (0, 1):
    mass = {}
    for (a, b, c), ar in zip(P, A):
        if ar > 0:
            v = (a, b)[item]
            mass[v] = mass.get(v, Fr(0)) + ar
    vals = sorted(mass, reverse=True)
    r = len(vals)
    mu = [mass[v] for v in vals]
    L = lcm(*[m.denominator for m in mu])
    L2 = L * L * lcm(*[v.denominator for v in vals])       # common denominator of all capacities
    I = lambda x: (x * L2).numerator // (x * L2).denominator
    for x in [2 * mu[c] * vals[c] for c in range(r)] + [mu[c] * mu[c] for c in range(r)]:
        assert (x * L2).denominator == 1
    S, T = 0, 1
    pair_id = {}
    edges = []
    nid = 2 + r
    for c in range(r):
        for c2 in range(c, r):
            pair_id[(c, c2)] = nid
            edges.append([S, nid, I(mu[c] * mu[c2] * (1 if c == c2 else 2))])
            nid += 1
    first_out = len(edges)
    out_edge = {}
    for (c, c2), p in pair_id.items():
        out_edge[(c, c2, c)] = len(edges); edges.append([p, 2 + c, 1 << 100000])
        if c2 != c:
            out_edge[(c, c2, c2)] = len(edges); edges.append([p, 2 + c2, 1 << 100000])
    sink_edges = {}
    for c in range(r):
        sink_edges[c] = len(edges); edges.append([2 + c, T, I(2 * mu[c] * vals[c])])
    val, flow = dinic(nid, edges, S, T)
    demand = sum(I(2 * mu[c] * vals[c]) for c in range(r))
    saturated = (val == demand)
    # recover a(c, c') and re-check from scratch
    a = [[Fr(0)] * r for _ in range(r)]
    for (c, c2), p in pair_id.items():
        if c == c2:
            # diagonal pair: mass mu_c^2, flow f to class c counts both bidders: each wins with prob f / (2 mu_c^2)
            a[c][c] = Fr(flow[out_edge[(c, c, c)]], L2) / (2 * mu[c] * mu[c])
        else:
            # pair {c,c2} has mass 2 mu_c mu_c2 (two orders); flow to c = 2 mu_c mu_c2 a(c,c2)
            a[c][c2] = Fr(flow[out_edge[(c, c2, c)]], L2) / (2 * mu[c] * mu[c2])
            a[c2][c] = Fr(flow[out_edge[(c, c2, c2)]], L2) / (2 * mu[c] * mu[c2])
    ok_range = all(0 <= a[c][c2] <= 1 for c in range(r) for c2 in range(r))
    ok_pair = all(a[c][c2] + a[c2][c] <= 1 for c in range(r) for c2 in range(r))
    ok_interim = all(sum(mu[c2] * a[c][c2] for c2 in range(r)) == vals[c] for c in range(r))
    print("item %d: %d classes, %d pair nodes; max flow == total demand: %s; re-check of the recovered rule: "
          "0 <= a <= 1 %s, a(c,c') + a(c',c) <= 1 %s, interim probabilities equal to q exactly %s; "
          "probability the item is sold %.6f" % (item + 1, r, len(pair_id), saturated, ok_range, ok_pair, ok_interim,
          float(sum(2 * mu[c] * vals[c] for c in range(r)))), flush=True)
    out["item%d" % (item + 1)] = {"values": [str(v) for v in vals], "mass": [str(m) for m in mu],
                                  "a": [[str(x) for x in row] for row in a]}
rule_file = sys.argv[3] if len(sys.argv) > 3 else "expost_rule.json"
json.dump(out, open(rule_file, "w"))
print("ex-post rule written to " + rule_file)
