# Tree parametrisation of configurations whose diameter graph contains a given spanning tree (coleski's scheme,
# angle form). Root r at 0, first edge r -> c1 along +x with length 2. Every other edge p -> c has one turning
# angle th in [-pi/3, pi/3]: if p = r, direction(c) = th (relative to the first edge); otherwise
# direction(c) = direction(in-edge of p) + pi + th. All tree edges then have length exactly 2.
import numpy as np, math
from itertools import combinations


class TreeModel:
    def __init__(self, edges, root=0, n=7):
        self.n = n
        adj = {v: [] for v in range(n)}
        for a, b in edges:
            adj[a].append(b); adj[b].append(a)
        order, parent, seen = [], {root: None}, {root}
        q = [root]
        while q:
            v = q.pop(0)
            for w in sorted(adj[v]):
                if w not in seen:
                    seen.add(w); parent[w] = v; order.append((v, w)); q.append(w)
        assert len(order) == n - 1, 'not a spanning tree'
        self.root, self.parent, self.order = root, parent, order      # order[0] is the fixed first edge
        self.tree_pairs = set(tuple(sorted(e)) for e in order)
        self.nontree = [p for p in combinations(range(n), 2) if p not in self.tree_pairs]
        self.dim = n - 2
        # symbolic phase: phi_c = sum_k A[c,k] th_k + B[c] * pi
        A = np.zeros((n, self.dim)); B = np.zeros(n)
        for k, (p, c) in enumerate(order):
            if k == 0:
                continue
            if p == root:
                A[c, k - 1] = 1
            else:
                A[c] = A[p]; B[c] = B[p] + 1; A[c, k - 1] += 1
        self.A, self.B = A, B
        # path (as list of directed tree edges with signs) between every pair
        self.anc = {}
        for v in range(n):
            ch, u = [], v
            while u is not None:
                ch.append(u); u = parent[u]
            self.anc[v] = ch[::-1]                                    # root ... v

    def positions(self, th):
        th = np.asarray(th, float)
        z = np.zeros(self.n, complex)
        for k, (p, c) in enumerate(self.order):
            phi = self.A[c] @ th + self.B[c] * math.pi
            z[c] = z[p] + 2 * np.exp(1j * phi)
        return z

    def pair_terms(self, a, b):
        """z_b - z_a = sum_e sgn_e * 2 exp(i (A_e . th + B_e pi)) over the tree path; return list of (sgn, Avec, B)."""
        pa, pb = self.anc[a], self.anc[b]
        m = 0
        while m < min(len(pa), len(pb)) and pa[m] == pb[m]:
            m += 1
        terms = []
        for v in pb[m:]:
            terms.append((+1, self.A[v].copy(), self.B[v]))
        for v in pa[m:]:
            terms.append((-1, self.A[v].copy(), self.B[v]))
        return terms


def heptagon_path_model():
    """Path through the heptagon's diameter edges 0-3-6-2-5-1-4 (closing pair 4-0), relabelled 0..6 along the path."""
    edges = [(i, i + 1) for i in range(6)]
    return TreeModel(edges, root=0)


def wrap(a):
    return (a + math.pi) % (2 * math.pi) - math.pi


def params_from_config(M, z):
    """Turning angles of configuration z (complex array) in model M; assumes tree edges have length 2."""
    th = []
    first = M.order[0]
    a0 = np.angle(z[first[1]] - z[first[0]])
    rot = np.exp(-1j * a0); zz = (z - z[M.root]) * rot
    for k, (p, c) in enumerate(M.order):
        if k == 0:
            continue
        if p == M.root:
            th.append(wrap(np.angle(zz[c] - zz[p])))
        else:
            pp = M.parent[p]
            th.append(wrap(np.angle(zz[c] - zz[p]) - np.angle(zz[p] - zz[pp]) - math.pi))
    return np.array(th)


def heptagon_params(M):
    """Parameters of the regular heptagon (and its mirror image) in a path model M (tree must be a Hamiltonian path)."""
    import networkx as nx
    G = nx.Graph(); G.add_edges_from(M.tree_pairs)
    ends = [v for v in G if G.degree(v) == 1]
    assert len(ends) == 2 and all(G.degree(v) <= 2 for v in G)
    path = nx.shortest_path(G, ends[0], ends[1])
    R = 1 / math.cos(math.pi / 14); H = R * np.exp(2j * np.pi * np.arange(7) / 7)
    out = []
    for mirror in (False, True):
        z = np.zeros(7, complex)
        for i, v in enumerate(path):
            z[v] = H[(3 * i) % 7]
        if mirror:
            z = np.conj(z)
        th = params_from_config(M, z)
        zz = M.positions(th)
        # check: same shape up to isometry (compare pair distances)
        I, J = np.triu_indices(7, 1)
        assert np.allclose(np.abs(zz[I] - zz[J]), np.abs(z[I] - z[J]), atol=1e-9)
        out.append(th)
    return out
