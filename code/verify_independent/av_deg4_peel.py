# Independent checks for the degree-4 envelope lemma (note, section 6) and the leaf-peeling lemma (section 7).
import math, cmath
from flint import arb, acb
from av import (iv, lup, addup, maxup, PI, LOGK, LOG4, arc_candidate, pieces, finite_leaf)

# ------------------------------------------------------------------ helpers ----------------------------------
def expi_ball(t):
    """e^{i t} for an arb ball t"""
    return acb(t.cos(), t.sin())


def abs2(z):
    return z.real * z.real + z.imag * z.imag


# ------------------------------------------------------------------ step 4: degree-4 envelope ---------------------
# Fan: v = 0, partners 2, 2e^{i t2}, 2e^{i t3}, 2e^{i t4} (0 <= t2 <= t3 <= t4 <= pi/3).  The other two points
# lie in L = intersection of the five discs D(a, 2).  2x2 Hadamard + maximum principle:
#   Delta <= Delta(A) * (max over dL of f)^2,  f(w) = |p(w)|^2 (alpha + |w - c|^2/alpha),  p = prod (w - a).
def deg4_bound(box, wit, K):
    t2, t3, t4 = iv(box[0], box[1]), iv(box[2], box[3]), iv(box[4], box[5])
    ts = [arb(0), t2, t3, t4]
    # log Delta(A): 4 log 4 (v to partners) + sum over partner pairs log(16 sin^2((tk - tj)/2))
    terms = [4 * LOG4]
    for j in range(4):
        for k in range(j + 1, 4):
            s = ((ts[k] - ts[j]) / 2).sin()
            terms.append(lup(16 * s * s))
    lDA = addup(*terms)
    if lDA is None:
        return None
    A = [acb(0)] + [2 * expi_ball(t) for t in ts]
    # float samples of the anchors for the arc candidates
    samp = []
    for s2 in (box[0], box[1], 0.5 * (box[0] + box[1])):
        for s3 in (box[2], box[3], 0.5 * (box[2] + box[3])):
            for s4 in (box[4], box[5], 0.5 * (box[4] + box[5])):
                samp.append([0j] + [2 * cmath.exp(1j * t) for t in (0.0, s2, s3, s4)])
    alpha, c = arb(wit[0]), acb(wit[1], wit[2])
    best = None
    for own in range(5):
        D = [A[j] - A[own] for j in range(5) if j != own]
        Ds = [[S[j] - S[own] for j in range(5) if j != own] for S in samp]
        cand = arc_candidate(D, Ds)
        if cand == 'empty':
            continue
        for pa, pb in pieces(cand[0], cand[1], K):
            psi = iv(pa, pb)
            e = 2 * expi_ball(psi)
            dists = [abs2(e - d) for d in D]
            if any(bool(dd > 4) for dd in dists):
                continue
            w = A[own] + e
            p2 = arb(4)
            for dd in dists:
                p2 = p2 * dd
            f = p2 * (alpha + abs2(w - c) / alpha)
            best = maxup(best, lup(f))
    if best is None:
        return None
    return (lDA + 2 * best).upper()


def check_deg4_leaf(L, K=128, depth=0):
    if not finite_leaf(L):
        return False
    if L[0] == 'order':
        b = L[1:]
        return b[0] > b[3] or b[2] > b[5]          # t2 > t3 or t3 > t4 on the whole box: no fan here
    b, wit = L[1:7], L[7:10]
    if not wit[0] > 0:
        return False
    for KK in (K, 2 * K):
        v = deg4_bound(b, wit, KK)
        if v is None or bool(v < LOGK):
            return True
    if depth >= 3:
        return False
    k = max(range(3), key=lambda i: b[2 * i + 1] - b[2 * i])
    m = 0.5 * (b[2 * k] + b[2 * k + 1])
    lo_ = list(b); hi_ = list(b); lo_[2 * k + 1] = m; hi_[2 * k] = m
    return (check_deg4_leaf(['env'] + lo_ + list(wit), K, depth + 1) and
            check_deg4_leaf(['env'] + hi_ + list(wit), K, depth + 1))


# ------------------------------------------------------------------ step 5: leaf peeling ----------------------------
# Core: a 5-vertex tree (edges of length 2), parametrised by 3 turning angles in the certificate's convention:
#   root r; the first BFS edge r -> c1 points along +x; another child c of r has direction th_k; a child c of p != r
#   has direction dir(p) + pi + th_k  (th_k = signed angle from (parent(p) - p) to (c - p)).
# The BFS visits neighbours in increasing label order; th_k is numbered by BFS edge order (after the first edge).
class Core:
    def __init__(self, edges, root):
        adj = {}
        for a, b in edges:
            adj.setdefault(a, []).append(b); adj.setdefault(b, []).append(a)
        self.root = root
        order, par, seen, q = [], {root: None}, {root}, [root]
        while q:
            v = q.pop(0)
            for w in sorted(adj[v]):
                if w not in seen:
                    seen.add(w); par[w] = v; order.append((v, w)); q.append(w)
        self.order, self.par = order, par
        # direction of the edge into v: (coef vector over th, multiple of pi)
        self.dir = {}
        for k, (p, c) in enumerate(order):
            if k == 0:
                self.dir[c] = ([0, 0, 0], 0)
            elif p == root:
                v = [0, 0, 0]; v[k - 1] = 1; self.dir[c] = (v, 0)
            else:
                v = list(self.dir[p][0]); v[k - 1] += 1; self.dir[c] = (v, self.dir[p][1] + 1)
        self.verts = sorted(adj)

    def path_to_root(self, v):
        out = []
        while self.par[v] is not None:
            out.append(v); v = self.par[v]
        return out            # vertices whose in-edges form the path root -> v

    def diff_terms(self, a, b):
        """b - a as a list of (sign, coef, pi-multiple) of 2 e^{i(coef.th + m pi)}"""
        pa, pb = self.path_to_root(a), self.path_to_root(b)
        common = set(pa) & set(pb)
        terms = [(+1,) + self.dir[v] for v in pb if v not in common]
        terms += [(-1,) + self.dir[v] for v in pa if v not in common]
        return terms


def eval_terms_ball(terms, th):
    z = acb(0)
    for s, coef, m in terms:
        ang = m * PI
        for k in range(3):
            if coef[k]:
                ang = ang + coef[k] * th[k]
        z = z + (2 * s) * expi_ball(ang)
    return z


def eval_terms_float(terms, th):
    z = 0j
    for s, coef, m in terms:
        ang = m * math.pi + sum(coef[k] * th[k] for k in range(3))
        z += 2 * s * cmath.exp(1j * ang)
    return z


PEEL = {
    # family: (tree edges (original labels), peeled leaves (w1, w2), core root (original label))
    'T1': ([(0, 1), (0, 2), (1, 4), (2, 3), (4, 5), (4, 6)], (5, 6), 0),
    'T2': ([(0, 1), (0, 2), (1, 4), (1, 6), (2, 3), (4, 5)], (6, 3), 1),
    'T4': ([(0, 1), (0, 2), (0, 3), (1, 4), (4, 5), (4, 6)], (2, 3), 1),
    'T5': ([(0, 1), (0, 2), (0, 3), (1, 4), (1, 6), (4, 5)], (2, 3), 1),
}


class PeelFamily:
    def __init__(self, fam):
        edges, (w1, w2), root = PEEL[fam]
        self.fam = fam
        par = {}
        for a, b in edges:
            for w in (w1, w2):
                if w in (a, b):
                    par[w] = b if a == w else a
        self.u = [par[w1], par[w2]]
        cedges = [(a, b) for a, b in edges if w1 not in (a, b) and w2 not in (a, b)]
        assert len(cedges) == 4
        self.core = Core(cedges, root)
        self.cv = self.core.verts
        tree = set(tuple(sorted(e)) for e in cedges)
        self.nontree = [(a, b) for i, a in enumerate(self.cv) for b in self.cv[i + 1:] if (a, b) not in tree]
        self.nt_terms = [self.core.diff_terms(a, b) for a, b in self.nontree]
        self.rel = {}
        for uj in set(self.u):
            self.rel[uj] = [self.core.diff_terms(uj, a) for a in self.cv if a != uj]      # a - u_j
        self.E = self.core.diff_terms(self.u[0], self.u[1]) if self.u[0] != self.u[1] else None   # u2 - u1

    def positions_float(self, th):
        """all core positions (root at 0) for a float parameter, for cross-checks"""
        return {v: (0j if v == self.core.root else eval_terms_float(self.core.diff_terms(self.core.root, v), th))
                for v in self.cv}

    def bound(self, box, wit, K):
        th = [iv(box[0], box[1]), iv(box[2], box[3]), iv(box[4], box[5])]
        # log Delta(core) = 4 log 4 + sum over the six non-tree pairs
        terms = [4 * LOG4]
        for T in self.nt_terms:
            d2 = abs2(eval_terms_ball(T, th))
            if bool(d2 > 4):
                return None, 'infeasible'
            terms.append(lup(d2))
        lDA = addup(*terms)
        if lDA is None:
            return None, 'degenerate'
        samples = []
        for a in (box[0], box[1], 0.5 * (box[0] + box[1])):
            for b in (box[2], box[3], 0.5 * (box[2] + box[3])):
                for c in (box[4], box[5], 0.5 * (box[4] + box[5])):
                    samples.append((a, b, c))
        alpha, crel = arb(wit[0]), acb(wit[1], wit[2])
        Eb = eval_terms_ball(self.E, th) if self.E is not None else None
        out = {}
        for j, uj in enumerate(self.u):
            if j == 1 and self.u[1] == self.u[0]:
                out[1] = out[0]
                continue
            D = [eval_terms_ball(T, th) for T in self.rel[uj]]
            Ds = [[eval_terms_float(T, s) for T in self.rel[uj]] for s in samples]
            cand = arc_candidate(D, Ds)
            if cand == 'empty':
                return None, 'empty arc'
            bf, bq = None, None
            shift = Eb if (j == 1 and Eb is not None) else acb(0)     # (u_j - u_1)
            width = cand[1] - cand[0]
            wmin = width / K if width < 6.0 else 2 * math.pi / (4 * K)
            stack = list(pieces(cand[0], cand[1], 8))
            while stack:
                pa, pb = stack.pop()
                psi = iv(pa, pb)
                e = 2 * expi_ball(psi)
                dists = [abs2(e - d) for d in D]
                if any(bool(dd > 4) for dd in dists):
                    continue
                if pb - pa > wmin:
                    m = 0.5 * (pa + pb)
                    stack.append((pa, m)); stack.append((m, pb))
                    continue
                q2 = arb(4)
                for dd in dists:
                    q2 = q2 * dd
                Y = shift + e - crel
                f = q2 * (alpha + abs2(Y) / alpha)
                bq = maxup(bq, lup(q2))
                bf = maxup(bf, lup(f))
            if bf is None:
                return None, 'empty arc'
            out[j] = (bf, bq)
        had = (lDA + out[0][0] + out[1][0]).upper()
        dec = (lDA + LOG4 + out[0][1] + out[1][1]).upper()
        return (had if bool(had < dec) else dec), 'bound'


def check_peel_leaf(P, L, K=48, depth=0, margin=0):
    if not finite_leaf(L):
        return False
    if len(L) == 10 and L[9] == 'sym':
        return P.fam == 'T4' and L[2] > L[5]    # th_2 > th_3 (1-based) on the whole box: T4's 5<->6 swap
    b, wit = L[0:6], L[6:9]
    if not wit[0] > 0:
        return False
    for KK in (K, 4 * K):
        v, why = P.bound(b, wit, KK)
        if v is None or bool(v < LOGK - margin):
            return True
    if depth >= 5:
        return False
    k = max(range(3), key=lambda i: b[2 * i + 1] - b[2 * i])
    m = 0.5 * (b[2 * k] + b[2 * k + 1])
    lo_ = list(b); hi_ = list(b); lo_[2 * k + 1] = m; hi_[2 * k] = m
    return check_peel_leaf(P, lo_ + list(wit), K, depth + 1, margin) and check_peel_leaf(P, hi_ + list(wit), K, depth + 1, margin)
