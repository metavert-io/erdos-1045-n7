# Enumeration: (1) P7 in convex position is the star {7/3}; (2) sign patterns of the core turning angles
# for T1, T2, T4, T5 (core parametrisation as in the certificates); (3) case split over the 18 graphs.
import itertools, sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'verify_independent'))
from av_deg4_peel import PEEL, Core

def interleave(pos, e, f):
    a, b = sorted((pos[e[0]], pos[e[1]]))
    return (a < pos[f[0]] < b) != (a < pos[f[1]] < b)

def thrackle_orders(edges, n=7):
    out = []
    for perm in itertools.permutations(range(1, n)):
        order = (0,) + perm
        pos = {v: i for i, v in enumerate(order)}
        if all(set(e) & set(f) or interleave(pos, e, f) for e, f in itertools.combinations(edges, 2)):
            out.append(order)
    return out

# (1) P7
P7 = [(i, i + 1) for i in range(6)]
orders = thrackle_orders(P7)
steps = set()
for o in orders:
    pos = {v: i for i, v in enumerate(o)}
    steps.add(tuple(sorted(set((pos[i + 1] - pos[i]) % 7 for i in range(6)))))
print('P7: %d admissible cyclic orders (0 first); consecutive-step sets mod 7: %s; closing pair step: %s' % (
    len(orders), steps, sorted(set(({v: i for i, v in enumerate(o)}[6] - {v: i for i, v in enumerate(o)}[0]) % 7 for o in orders))))

# (2) sign patterns
def after(order, p, x, y):
    i = order.index(p); seq = [order[(i + k) % 7] for k in range(1, 7)]
    return 1 if seq.index(y) > seq.index(x) else -1

for fam, (edges, (w1, w2), root) in PEEL.items():
    cedges = [(a, b) for a, b in edges if w1 not in (a, b) and w2 not in (a, b)]
    C = Core(cedges, root)
    pats = {}
    for o in thrackle_orders(edges):
        sg = []
        for k, (p, c) in enumerate(C.order):
            if k == 0: continue
            ref = C.order[0][1] if p == C.root else C.par[p]
            sg.append(after(o, p, ref, c))
        pats[tuple(sg)] = pats.get(tuple(sg), 0) + 1
    print(fam, 'core BFS edges', C.order, '-> sign patterns {pattern: #orders}:', pats)

# (3) case split: the 18 graphs
import networkx as nx
graphs = {}
def cyc(m, att):
    E = [(i, (i + 1) % m) for i in range(m)]; v = m
    for a in att: E.append((a, v)); v += 1
    return E
graphs['C7'] = cyc(7, [])
for att in [(0, 0), (0, 1), (0, 2)]: graphs['C5+%s' % (att,)] = cyc(5, att)
for att in [(0, 0, 0, 0), (0, 0, 0, 1), (0, 0, 1, 1), (0, 0, 1, 2)]: graphs['C3+%s' % (att,)] = cyc(3, att)
cats = []
for T in nx.nonisomorphic_trees(7):
    S = T.copy(); S.remove_nodes_from([v for v in T if T.degree(v) == 1])
    if nx.is_connected(S) and max(d for _, d in S.degree()) <= 2:
        cats.append(T)
for k, T in enumerate(cats): graphs['tree%d' % k] = list(T.edges())
print('number of graphs:', len(graphs))
trees = {f: nx.Graph(PEEL[f][0]) for f in PEEL}
P7g = nx.path_graph(7)
def contains_spanning(G, T):
    # does G contain a spanning subgraph isomorphic to T?
    from networkx.algorithms import isomorphism
    for E in itertools.combinations(G.edges(), 6):
        H = nx.Graph(list(E))
        if H.number_of_nodes() == 7 and nx.is_tree(H) and nx.is_isomorphic(H, T):
            return True
    return False
for name, E in graphs.items():
    G = nx.Graph(E)
    assert G.number_of_nodes() == 7
    tri = any(len(c) == 3 for c in nx.cycle_basis(G))
    dmax = max(d for _, d in G.degree())
    if tri: case = 'triangle (step 2)'
    elif dmax >= 5: case = 'degree>=5 (step 3)'
    elif dmax == 4: case = 'degree 4 (step 4)'
    elif contains_spanning(G, P7g): case = 'contains P7 (step 6)'
    else:
        hits = [f for f in trees if contains_spanning(G, trees[f])]
        case = 'peeling via %s (step 5)' % hits if hits else 'UNCOVERED'
    extra = [f for f in trees if contains_spanning(G, trees[f])] if dmax <= 3 and not tri else []
    print('%-16s deg %s max %d  -> %s   spanning trees among T1,T2,T4,T5: %s' % (name, sorted((d for _, d in G.degree()), reverse=True), dmax, case, extra))
