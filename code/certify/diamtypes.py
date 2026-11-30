# Enumerate the candidate diameter graphs of a maximiser for n = 7 (CDDHT: connected; caterpillar, or an odd cycle
# with pendant vertices joined to cycle vertices; <= n edges by Hopf-Pannwitz; no even cycle).
import networkx as nx, json, itertools
def is_caterpillar(T):
    S = T.copy(); S.remove_nodes_from([v for v in T if T.degree(v) == 1])
    return S.number_of_nodes() <= 1 or (nx.is_connected(S) and max(d for _, d in S.degree()) <= 2)
types = []
for k, T in enumerate(nx.nonisomorphic_trees(7)):
    T = nx.convert_node_labels_to_integers(T)
    degs = ''.join(map(str, sorted((d for _, d in T.degree()), reverse=True)))
    types.append({'name': 'T%d[%s]%s' % (k, degs, '' if is_caterpillar(T) else '-spider'), 'edges': sorted(map(tuple, map(sorted, T.edges()))),
                  'kind': 'tree', 'caterpillar': is_caterpillar(T)})
def cyc_with_pendants(m, attach):
    E = [(i, (i + 1) % m) for i in range(m)]
    v = m
    for a in attach: E.append((a, v)); v += 1
    return sorted(tuple(sorted(e)) for e in E)
types.append({'name': 'C7', 'edges': cyc_with_pendants(7, []), 'kind': 'cycle'})
for att, nm in [((0, 0), 'C5+2@v'), ((0, 1), 'C5+1@v,1@v+1'), ((0, 2), 'C5+1@v,1@v+2')]:
    types.append({'name': nm, 'edges': cyc_with_pendants(5, att), 'kind': 'cycle'})
for att, nm in [((0, 0, 0, 0), 'C3+4'), ((0, 0, 0, 1), 'C3+3,1'), ((0, 0, 1, 1), 'C3+2,2'), ((0, 0, 1, 2), 'C3+2,1,1')]:
    types.append({'name': nm, 'edges': cyc_with_pendants(3, att), 'kind': 'triangle'})
json.dump(types, open('types.json', 'w'), indent=0)
for t in types: print(t['name'], t['edges'])
