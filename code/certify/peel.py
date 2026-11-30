# Leaf-peeling envelope (weighted 2x2 Hadamard bound):
# core A (5 vertices, a tree with 3 turning angles), leaves w1, w2 on arcs G_u = {|w-u| = 2} cap Omega(A),
#   Delta = Delta(A) |w1-w2|^2 |Q_A(w1)|^2 |Q_A(w2)|^2  <=  Delta(A) * B1 * B2,
# with B_j = max_{G_uj} |Q_A|^2 (alpha + |w-c|^2/alpha) (common alpha, c), or the decoupled
# Delta(A) * 4 * max_{G_u1} |Q_A|^2 * max_{G_u2} |Q_A|^2 (when u1 != u2).
import sys, numpy as np, math
from scipy.optimize import minimize
from itertools import combinations
sys.path.insert(0, '..')
from tree import TreeModel
LOGK = 7*math.log(7) - 42*math.log(math.cos(math.pi/14))
PHI = None

def arc(u, A, ngrid):
    phi = np.linspace(0, 2*np.pi, ngrid, endpoint=False)
    z = u + 2*np.exp(1j*phi)
    ok = (np.abs(z[:, None] - A[None, :]) <= 2 + 1e-12).all(1)
    return z[ok]

class Peel:
    def __init__(self, edges, w1, w2):
        core = [v for v in range(7) if v not in (w1, w2)]
        self.idx = {v: k for k, v in enumerate(core)}
        cedges = [(self.idx[a], self.idx[b]) for a, b in edges if a in self.idx and b in self.idx]
        assert len(cedges) == 4
        par = {}
        for a, b in edges:
            if a == w1 or b == w1: par[w1] = b if a == w1 else a
            if a == w2 or b == w2: par[w2] = b if a == w2 else a
        self.u1, self.u2 = self.idx[par[w1]], self.idx[par[w2]]
        # root = core centre
        best = None
        for r in range(5):
            M = TreeModel(cedges, root=r, n=5); key = max(len(M.anc[v]) for v in range(5))
            if best is None or key < best[0]: best = (key, M)
        self.M = best[1]

    def bound(self, th, ngrid=1500, mode='best'):
        A = self.M.positions(th)
        D = np.abs(A[:, None] - A[None, :])
        if D.max() > 2 + 1e-9: return -1e9
        dA = [D[i, j]**2 for i, j in combinations(range(5), 2)]
        if min(dA) <= 0: return -1e9
        lDA = sum(math.log(t) for t in dA)
        G1 = arc(A[self.u1], A, ngrid); G2 = G1 if self.u2 == self.u1 else arc(A[self.u2], A, ngrid)
        if len(G1) == 0 or len(G2) == 0: return -1e9
        q1 = np.abs(np.prod(G1[:, None] - A[None, :], axis=1))**2
        q2 = q1 if self.u2 == self.u1 else np.abs(np.prod(G2[:, None] - A[None, :], axis=1))**2
        if q1.max() <= 1e-300 or q2.max() <= 1e-300: return -1e9
        out = []
        if self.u1 != self.u2:
            dmax = min(4.0, (np.abs(G1[:, None] - G2[None, :])**2).max())
            out.append(lDA + math.log(q1.max()) + math.log(q2.max()) + math.log(dmax))
        Z = np.concatenate([G1, G2]); Q = np.concatenate([q1, q2]); n1 = len(G1)
        def obj(v):
            a = math.exp(v[0]); c = v[1] + 1j*v[2]
            f = a*Q + np.abs(Z - c)**2*Q/a
            return math.log(max(f[:n1].max(), 1e-300)) + math.log(max(f[n1:].max(), 1e-300))
        c0 = Z.mean(); a0 = max(1e-6, math.sqrt((np.abs(Z - c0)**2*Q).max()/Q.max()))
        r = minimize(obj, [math.log(a0), c0.real, c0.imag], method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-12, 'maxiter': 3000})
        out.append(lDA + r.fun)
        return min(out)
