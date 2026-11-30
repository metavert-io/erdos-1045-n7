# Leaf-peeling cover with mean-value bounds in the core angles (relative coordinates).
# Core A (5 vertices, 3 turning angles th), leaves w_j = u_j + 2 e^{i psi_j}.  With c = u1(th) + c_rel (a valid,
# configuration-dependent choice in the 2x2 Hadamard bound) every term is a function of th through path sums only:
#   log f_j(th, psi) = log 4 + sum_{a != u_j} log|2e^{i psi} - (a - u_j)(th)|^2 + log(alpha + |(u_j - u1)(th) + 2e^{i psi} - c_rel|^2/alpha)
#   bound = log Delta(A)(th) + max_psi log f_1 + max_psi log f_2           (Hadamard, common alpha, c)
#   bound'= log Delta(A)(th) + log 4 + max log|Q|^2 on G1 + max log|Q|^2 on G2   (decoupled)
# Mean-value form in th: value at the box centre (psi-piece intervals) + sum_k sup|d/dth_k| * h_k.
import sys, os, numpy as np, math, time, json
sys.path.insert(0, '.'); sys.path.insert(0, '..')
from iv import I, CI
from arcs import arc_range, bcast
from peel import Peel, arc as arc_samples
from scipy.optimize import minimize
from itertools import combinations
LOGK = 7*math.log(7) - 42*math.log(math.cos(math.pi/14))
T = 1.0472
MARGIN = 0.01
types = {t['name']: t for t in json.load(open('../types.json'))}


def phase(Ae, Be, th):
    """interval phase A.th + B pi (th: list of 3 intervals)"""
    nb = len(th[0].lo)
    p = I(np.full(nb, Be*math.pi - 4e-15*abs(Be)), np.full(nb, Be*math.pi + 4e-15*abs(Be)))
    for k in range(3):
        if Ae[k] != 0:
            p = p + th[k]*float(Ae[k])
    return p


def pathsum(terms, th):
    """z_b - z_a = sum s 2 e^{i phi}; returns CI and its th-derivatives [CI]*3"""
    nb = len(th[0].lo)
    zero = I(np.zeros(nb)); S = CI(zero, zero); dS = [CI(zero, zero) for _ in range(3)]
    for s, Ae, Be in terms:
        ph = phase(Ae, Be, th); co, si = ph.cos(), ph.sin()
        S = S + CI(co*(2.0*s), si*(2.0*s))
        for k in range(3):
            if Ae[k] != 0:
                # d/dth_k of 2 s e^{i phi} = 2 s A_k i e^{i phi} = (-2 s A_k sin, 2 s A_k cos)
                dS[k] = dS[k] + CI(si*(-2.0*s*Ae[k]), co*(2.0*s*Ae[k]))
    return S, dS


class PeelMV:
    def __init__(self, fam, w1, w2):
        self.PL = Peel([tuple(e) for e in types[fam]['edges']], w1, w2)
        self.M = self.PL.M; self.fam = fam
        self.u = [self.PL.u1, self.PL.u2]
        M = self.M
        self.rel = {}            # rel[(j, a)] = terms for a - u_j
        for j in set(self.u):
            for a in range(5):
                if a != j:
                    self.rel[(j, a)] = M.pair_terms(j, a)
        self.E2 = M.pair_terms(self.u[0], self.u[1]) if self.u[0] != self.u[1] else None   # u2 - u1
        self.pairs = [(i, j) for i, j in combinations(range(5), 2) if tuple(sorted((i, j))) not in M.tree_pairs]
        self.pterms = {p: M.pair_terms(*p) for p in self.pairs}

    def witness(self, thc):
        PL = self.PL; A = self.M.positions(thc)
        G1 = arc_samples(A[PL.u1], A, 1500); G2 = G1 if PL.u2 == PL.u1 else arc_samples(A[PL.u2], A, 1500)
        if len(G1) == 0 or len(G2) == 0: return (1.0, 0.0, 0.0)
        Z = np.concatenate([G1, G2]); n1 = len(G1)
        Q = np.abs(np.prod(Z[:, None] - A[None, :], axis=1))**2
        if Q.max() <= 0: return (1.0, 0.0, 0.0)
        def obj(v):
            a = math.exp(v[0]); c = v[1] + 1j*v[2]; f = a*Q + np.abs(Z - c)**2*Q/a
            return math.log(max(f[:n1].max(), 1e-300)) + math.log(max(f[n1:].max(), 1e-300))
        c0 = Z.mean(); a0 = max(1e-6, math.sqrt((np.abs(Z - c0)**2*Q).max()/Q.max()))
        r = minimize(obj, [math.log(a0), c0.real, c0.imag], method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-12, 'maxiter': 2000})
        crel = (r.x[1] + 1j*r.x[2]) - A[PL.u1]
        return (math.exp(r.x[0]), crel.real, crel.imag)

    def logDA_mv(self, l, u):
        nb = len(l); m = 0.5*(l + u); h = 0.5*(u - l)
        thm = [I(m[:, k], m[:, k]) for k in range(3)]; thb = [I(l[:, k], u[:, k]) for k in range(3)]
        val = np.full(nb, 4*math.log(4.0)); der = np.zeros((nb, 3))
        nat = np.full(nb, 4*math.log(4.0)); infeas = np.zeros(nb, bool)
        for p in self.pairs:
            Sm, _ = pathsum(self.pterms[p], thm); Sb, dSb = pathsum(self.pterms[p], thb)
            d2m, d2b = Sm.abs2(), Sb.abs2()
            infeas |= d2b.lo > 4.0
            val = val + d2m.log().hi; nat = nat + d2b.log().hi
            inv = d2b.recip()
            for k in range(3):
                g = (Sb.re*dSb[k].re + Sb.im*dSb[k].im)*inv*2.0
                with np.errstate(invalid='ignore'):
                    der[:, k] += np.maximum(np.abs(g.lo), np.abs(g.hi))
        mv = val + (der*h).sum(1)
        mv = np.where(np.isnan(mv), np.inf, mv)
        return np.minimum(mv, nat), infeas

    def arc_terms(self, j, l, u, wit, K=64, mode='f'):
        """per box: upper bound of max over the arc around u_j of log f_j (mode 'f') or log|Q|^2 (mode 'q'), MV in th"""
        nb = len(l); m = 0.5*(l + u); h = 0.5*(u - l)
        thm = [I(m[:, k], m[:, k]) for k in range(3)]; thb = [I(l[:, k], u[:, k]) for k in range(3)]
        uj = self.u[j]
        others = [a for a in range(5) if a != uj]
        Dm, Db, dDb = {}, {}, {}
        for a in others:
            Dm[a], _ = pathsum(self.rel[(uj, a)], thm)
            Db[a], dDb[a] = pathsum(self.rel[(uj, a)], thb)
        # arc range relative to u_j = 0 (anchors over the box)
        zero = I(np.zeros(nb)); origin = CI(zero, zero)
        anchors = [origin] + [Db[a] for a in others]
        LO, HI = arc_range(origin, anchors, 0)
        empty = LO > HI
        HI2 = np.where(empty, LO, HI)
        fr = np.linspace(0, 1, K + 1)
        PLo = np.nextafter(LO[:, None] + (HI2 - LO)[:, None]*fr[None, :-1], -np.inf)
        PHi = np.nextafter(LO[:, None] + (HI2 - LO)[:, None]*fr[None, 1:], np.inf)
        ps = I(PLo, PHi); e2 = CI(ps.cos()*2.0, ps.sin()*2.0)
        out = np.zeros((nb, K), bool)
        val = np.full((nb, K), math.log(4.0)); der = np.zeros((nb, K, 3)); natv = np.full((nb, K), math.log(4.0))
        for a in others:
            Xm = e2 - CI(bcast(Dm[a].re, K), bcast(Dm[a].im, K))
            Xb = e2 - CI(bcast(Db[a].re, K), bcast(Db[a].im, K))
            x2m, x2b = Xm.abs2(), Xb.abs2()
            out |= x2b.lo > 4.0
            val = val + x2m.log().hi; natv = natv + x2b.log().hi
            inv = x2b.recip()
            for k in range(3):
                dd = CI(bcast(dDb[a][k].re, K), bcast(dDb[a][k].im, K))
                g = (Xb.re*dd.re + Xb.im*dd.im)*inv*(-2.0)
                with np.errstate(invalid='ignore'):
                    der[:, :, k] += np.maximum(np.abs(g.lo), np.abs(g.hi))
        if mode == 'f':
            al = np.array([w[0] for w in wit]); cr = np.array([w[1] for w in wit]); ci = np.array([w[2] for w in wit])
            A_ = I(np.repeat(al[:, None], K, 1)); cR = CI(I(np.repeat(cr[:, None], K, 1)), I(np.repeat(ci[:, None], K, 1)))
            if j == 0 or self.E2 is None:
                Ym = e2 - cR; Yb = Ym; dY = None
            else:
                Em, _ = pathsum(self.E2, thm); Eb, dEb = pathsum(self.E2, thb)
                Ym = CI(bcast(Em.re, K), bcast(Em.im, K)) + e2 - cR
                Yb = CI(bcast(Eb.re, K), bcast(Eb.im, K)) + e2 - cR
                dY = dEb
            km = A_ + Ym.abs2()*A_.recip(); kb = A_ + Yb.abs2()*A_.recip()
            val = val + km.log().hi; natv = natv + kb.log().hi
            if dY is not None:
                ikb = kb.recip()*A_.recip()
                for k in range(3):
                    dd = CI(bcast(dY[k].re, K), bcast(dY[k].im, K))
                    g = (Yb.re*dd.re + Yb.im*dd.im)*ikb*2.0
                    with np.errstate(invalid='ignore'):
                        der[:, :, k] += np.maximum(np.abs(g.lo), np.abs(g.hi))
        tot = val + (der*h[:, None, :]).sum(2)
        tot = np.where(np.isnan(tot), np.inf, tot)
        tot = np.minimum(tot, np.where(np.isnan(natv), np.inf, natv))
        tot = np.where(out, -np.inf, tot)
        res = tot.max(1)
        return np.where(empty, -np.inf, res)

    def bound(self, l, u, wit):
        lDA, infeas = self.logDA_mv(l, u)
        f1 = self.arc_terms(0, l, u, wit, mode='f')
        f2 = f1 if self.u[1] == self.u[0] else self.arc_terms(1, l, u, wit, mode='f')
        q1 = self.arc_terms(0, l, u, wit, mode='q')
        q2 = q1 if self.u[1] == self.u[0] else self.arc_terms(1, l, u, wit, mode='q')
        b = np.minimum(lDA + f1 + f2, lDA + math.log(4.0) + q1 + q2)
        return np.where(infeas, -np.inf, b)


def run(fam, w1, w2, maxsplit=400000):
    P = PeelMV(fam, w1, w2); t0 = time.time(); LEAVES = []
    lo = np.array([[-T, -T, -T]]); hi = np.array([[T, T, T]])
    orth = os.environ.get('ORTH')
    if orth:
        sg = [int(v) for v in orth.split(',')]
        lo = np.array([[0.0 if s > 0 else -T for s in sg]]); hi = np.array([[T if s > 0 else 0.0 for s in sg]])
    st = dict(certified=0, splits=0); worst = -np.inf
    while len(lo):
        B = min(len(lo), 256); l, u = lo[:B], hi[:B]; lo, hi = lo[B:], hi[B:]
        sw = os.environ.get('SYMSWAP')
        symd = np.zeros(B, bool)
        if sw:
            i1, i2 = map(int, sw.split(','))
            symd = l[:, i1] > u[:, i2]           # entirely in th_i1 > th_i2: the mirror-swapped box is covered
        wit = [P.witness(0.5*(l[i] + u[i])) if not symd[i] else (1.0, 0.0, 0.0) for i in range(B)]
        b = P.bound(l, u, wit)
        b = np.where(symd, -np.inf, b)
        ok = b < LOGK - MARGIN
        if ok.any(): worst = max(worst, b[ok].max())
        st['certified'] += int(ok.sum())
        for i in np.where(ok)[0]:
            LEAVES.append([float(v) for v in (l[i, 0], u[i, 0], l[i, 1], u[i, 1], l[i, 2], u[i, 2])] + [float(x) for x in wit[i]] + (['sym'] if symd[i] else []))
        r = ~ok
        if r.any():
            l, u = l[r], u[r]
            if (u - l).max(1).min() < 1e-6:
                st['tiny'] = True; i = int(np.argmin((u - l).max(1))); st['tiny_box'] = [float(x) for x in np.r_[l[i], u[i]]]; break
            k = np.argmax(u - l, axis=1); m = 0.5*(l[np.arange(len(l)), k] + u[np.arange(len(l)), k])
            l2, u2 = l.copy(), u.copy(); u[np.arange(len(l)), k] = m; l2[np.arange(len(l)), k] = m
            lo = np.vstack([l, l2, lo]); hi = np.vstack([u, u2, hi]); st['splits'] += len(l)
            if st['splits'] > maxsplit: st['unresolved'] = len(lo); break
    st['leaves'] = st['certified']; st['worst'] = round(float(worst), 4); st['seconds'] = round(time.time() - t0, 1)
    print(fam, w1, w2, json.dumps(st), flush=True)
    json.dump({'lemma': 'peeling-mv', 'tree': fam, 'leaves_pair': [w1, w2], 'T': T, 'K': 64, 'c_relative_to_u1': True, 'margin': MARGIN,
               'orthant': os.environ.get('ORTH'), 'symswap': os.environ.get('SYMSWAP'), 'leaves': LEAVES},
              open('cert_peelmv_%s.json' % fam.split('[')[0], 'w'))


if __name__ == '__main__':
    run(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
