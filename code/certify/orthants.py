# Allowed sign patterns of the core turning angles in convex position (CDDHT: strictly convex position, diameters
# pairwise intersect).  For a cyclic (ccw) order of the 7 points: disjoint tree edges must interleave; the signed
# angle at p from (pp - p) to (c - p) is positive iff c comes after pp in the ccw order seen from p.
import sys, json, itertools
sys.path.insert(0, '.'); sys.path.insert(0, '..')
from peel import Peel
types = {t['name']: t for t in json.load(open('../types.json'))}
def interleave(order, e, f):
    pos = {v: i for i, v in enumerate(order)}
    a, b = sorted((pos[e[0]], pos[e[1]])); c, d = pos[f[0]], pos[f[1]]
    return (a < c < b) != (a < d < b)
def sign_after(order, p, x, y):
    """+1 if y comes after x in ccw order seen from p (i.e. in the sequence p+1, p+2, ...)"""
    n = len(order); i = order.index(p)
    seq = [order[(i + k) % n] for k in range(1, n)]
    return 1 if seq.index(y) > seq.index(x) else -1
def patterns(fam, w1, w2):
    PL = Peel([tuple(e) for e in types[fam]['edges']], w1, w2)
    M = PL.M; core = [v for v in range(7) if v not in (w1, w2)]; lab = {k: v for v, k in PL.idx.items()}   # core index -> original label
    E = [tuple(e) for e in types[fam]['edges']]
    pats = {}
    for perm in itertools.permutations(range(1, 7)):
        order = (0,) + perm
        ok = all(len(set(e) & set(f)) > 0 or interleave(order, e, f) for e, f in itertools.combinations(E, 2))
        if not ok: continue
        sg = []
        for k, (p, c) in enumerate(M.order):
            if k == 0: continue
            P_, C_ = lab[p], lab[c]
            if p == M.root:
                ref = lab[M.order[0][1]]
            else:
                ref = lab[M.parent[p]]
            sg.append(sign_after(order, P_, ref, C_))
        pats[tuple(sg)] = pats.get(tuple(sg), 0) + 1
    return pats
for fam, w1, w2 in [('T1[3222111]', 5, 6), ('T2[3222111]', 6, 3), ('T4[3321111]', 2, 3), ('T5[3321111]', 2, 3)]:
    print(fam, (w1, w2), patterns(fam, w1, w2))
