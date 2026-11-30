# arb re-verification of the mean-value peeling certificates (cert_peelmv_*.json).
# Same bound as peelmv.py, recomputed in arb rectangle arithmetic; the arc window is localised independently
# (centre sampling + certified complement: every complement piece lies outside some disc).
# usage: verify_peelmv.py CERT.json [start stop]
import sys, json, math
import numpy as np
from flint import arb
sys.path.insert(0, '.'); sys.path.insert(0, '..')
from verify_arb import iv, logup, CR, cos_iv, sin_iv, sq_iv, PI
from peel import Peel
from itertools import combinations
from fractions import Fraction as Fr

LOGK = 7 * arb(7).log() - 42 * (PI / 14).cos().log()
LOG4 = arb(4).log()
types = {t['name']: t for t in json.load(open('../types.json'))}


def pathsum(terms, th):
    S = CR(arb(0), arb(0)); dS = [CR(arb(0), arb(0)) for _ in range(3)]
    for s, Ae, Be in terms:
        ph = int(Be) * PI
        for k in range(3):
            if Ae[k] != 0:
                ph = ph + int(Ae[k]) * th[k]
        co, si = cos_iv(ph), sin_iv(ph)
        S = S + CR(2 * s * co, 2 * s * si)
        for k in range(3):
            if Ae[k] != 0:
                dS[k] = dS[k] + CR(-2 * s * int(Ae[k]) * si, 2 * s * int(Ae[k]) * co)
    return S, dS


def absmax(a):
    return a.abs_upper()


def outside(w, anchors):
    for D in anchors:
        if bool((w - D).abs2() > 4):
            return True
    return False


def e2(t):
    return CR(2 * cos_iv(t), 2 * sin_iv(t))


def localise(anchors, Dc, widen):
    phi = np.linspace(0, 2 * np.pi, 7200, endpoint=False)
    z = 2 * np.exp(1j * phi)
    ok = np.ones(len(phi), bool)
    for a in Dc:
        ok &= np.abs(z - a) <= 2 + 1e-9
    def cert_compl(lo, hi):
        top = lo + 2 * math.pi + 1e-9      # a little more than a full turn (the float 2 pi is below 2 pi)
        stack = [(hi + (top - hi) * k / 32, hi + (top - hi) * (k + 1) / 32, 0) for k in range(32)]
        while stack:
            a, b, d = stack.pop()
            if outside(e2(iv(a, b)), anchors):
                continue
            if d >= 20:
                return False
            m = 0.5 * (a + b); stack += [(a, m, d + 1), (m, b, d + 1)]
        return True
    if not ok.any():
        if cert_compl(0.0, 0.0):
            return 'empty'
        return (0.0, 7.0)
    idx = np.where(ok)[0]
    gaps = np.diff(np.r_[idx, idx[0] + len(phi)]); k = int(np.argmax(gaps))
    start = idx[(k + 1) % len(idx)]; end = idx[k]
    lo = phi[start] - widen; hi = phi[end] + (0 if end >= start else 2 * np.pi) + widen
    for _ in range(4):
        if hi - lo >= 2 * math.pi:
            return (0.0, 7.0)
        if cert_compl(lo, hi):
            return (lo, hi)
        lo -= widen; hi += widen; widen *= 2
    return (0.0, 7.0)


class V:
    def __init__(self, cert):
        self.PL = Peel([tuple(e) for e in types[cert['tree']]['edges']], *cert['leaves_pair'])
        self.M = self.PL.M; self.u = [self.PL.u1, self.PL.u2]; self.K = cert['K']
        self.rel = {(j, a): self.M.pair_terms(j, a) for j in set(self.u) for a in range(5) if a != j}
        self.E2 = self.M.pair_terms(self.u[0], self.u[1]) if self.u[0] != self.u[1] else None
        self.pairs = [(i, j) for i, j in combinations(range(5), 2) if tuple(sorted((i, j))) not in self.M.tree_pairs]
        self.pterms = {p: self.M.pair_terms(*p) for p in self.pairs}

    def leaf(self, L):
        if not all(math.isfinite(x) for x in L[:9]) or not L[6] > 0:
            return False                             # malformed leaf or witness
        b = L[:6]; al, cr, ci = arb(L[6]), arb(L[7]), arb(L[8])
        thb = [iv(b[0], b[1]), iv(b[2], b[3]), iv(b[4], b[5])]
        mf = [0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3]), 0.5 * (b[4] + b[5])]
        thm = [arb(x) for x in mf]
        h = [max(arb(mf[k]) - arb(b[2 * k]), arb(b[2 * k + 1]) - arb(mf[k]), key=lambda t: float(t.upper().mid())).upper() for k in range(3)]   # exact |th - m| bound
        # log Delta(A): natural and mean value
        nat = 4 * LOG4; mvc = 4 * LOG4; mvd = arb(0)
        for p in self.pairs:
            Sb, dSb = pathsum(self.pterms[p], thb); Sm, _ = pathsum(self.pterms[p], thm)
            d2b, d2m = Sb.abs2(), Sm.abs2()
            if bool(d2b > 4):
                return True                          # infeasible core
            lb, lm = logup(d2b), logup(d2m)
            if lb is None:
                return True                          # Delta(A) = 0 on the box: bound -inf
            nat = nat + lb
            if lm is None or not (d2b > 0):
                mvc = None
            if mvc is not None:
                mvc = mvc + lm
                for k in range(3):
                    mvd = mvd + absmax(2 * (Sb.re * dSb[k].re + Sb.im * dSb[k].im) / d2b) * h[k]
        lDA = nat.upper()
        if mvc is not None:
            t = (mvc + mvd).upper()
            lDA = t if bool(t < lDA) else lDA
        Mpos = self.M.positions(np.array(mf))
        res = {}
        for j in sorted(set([0, 1])):
            if j == 1 and self.u[1] == self.u[0]:
                res[1] = res[0]; continue
            uj = self.u[j]; others = [a for a in range(5) if a != uj]
            Db, dDb, Dm = {}, {}, {}
            for a in others:
                Db[a], dDb[a] = pathsum(self.rel[(uj, a)], thb); Dm[a], _ = pathsum(self.rel[(uj, a)], thm)
            Dc = [Mpos[a] - Mpos[uj] for a in others]
            widen = 0.03 + 6 * max(b[1] - b[0], b[3] - b[2], b[5] - b[4])
            win = localise([Db[a] for a in others], Dc, widen)
            if win == 'empty':
                return True
            lo, hi = win
            if j == 1 and self.E2 is not None:
                Eb, dEb = pathsum(self.E2, thb); Em, _ = pathsum(self.E2, thm)
            bestf = None; bestq = None
            for k in range(self.K):
                ps = iv(lo + (hi - lo) * k / self.K, hi if k == self.K - 1 else lo + (hi - lo) * (k + 1) / self.K)
                w = e2(ps)
                if outside(w, [Db[a] for a in others]):
                    continue
                vq_m = LOG4; vq_b = LOG4; der = [arb(0)] * 3; okm = True
                for a in others:
                    Xm = w - Dm[a]; Xb = w - Db[a]
                    x2m, x2b = Xm.abs2(), Xb.abs2()
                    lm, lb = logup(x2m), logup(x2b)
                    if lb is None:
                        vq_b = None; break
                    vq_b = vq_b + lb
                    if lm is None or not (x2b > 0):
                        okm = False
                    else:
                        vq_m = vq_m + lm
                        for kk in range(3):
                            der[kk] = der[kk] + absmax(-2 * (Xb.re * dDb[a][kk].re + Xb.im * dDb[a][kk].im) / x2b)
                if vq_b is None:
                    continue                          # Q = 0 on the piece
                q_nat = vq_b.upper()
                q_mv = (vq_m + sum((der[kk] * h[kk] for kk in range(3)), arb(0))).upper() if okm else None
                q = q_nat if q_mv is None or bool(q_nat < q_mv) else q_mv
                bestq = q if bestq is None or bool(q > bestq) else bestq
                # kappa term
                cR = CR(cr, ci)
                if j == 0 or self.E2 is None:
                    Ym = w - cR; Yb = Ym; dY = None
                else:
                    Ym = Em + w - cR; Yb = Eb + w - cR; dY = dEb
                km = al + Ym.abs2() / al; kb = al + Yb.abs2() / al
                f_nat = (vq_b + logup(kb)).upper()
                if okm:
                    derf = list(der)
                    if dY is not None:
                        for kk in range(3):
                            derf[kk] = derf[kk] + absmax(2 * (Yb.re * dY[kk].re + Yb.im * dY[kk].im) / (al * kb))
                    f_mv = (vq_m + logup(km) + sum((derf[kk] * h[kk] for kk in range(3)), arb(0))).upper()
                    f = f_nat if bool(f_nat < f_mv) else f_mv
                else:
                    f = f_nat
                bestf = f if bestf is None or bool(f > bestf) else bestf
            res[j] = (bestf, bestq)
        (f1, q1), (f2, q2) = res[0], res[1]
        if f1 is None or f2 is None:
            return True
        hb = lDA + f1 + f2
        dc = lDA + LOG4 + q1 + q2
        return bool(hb < LOGK) or bool(dc < LOGK)


if __name__ == '__main__':
    cert = json.load(open(sys.argv[1]))
    a = int(sys.argv[2]) if len(sys.argv) > 2 else 0; bnd = int(sys.argv[3]) if len(sys.argv) > 3 else None
    v = V(cert); leaves = cert['leaves'][a:bnd]; bad = []; vol = Fr(0)
    def split_ok(L, depth):
        if v.leaf(L):
            return True
        if depth == 0:
            return False
        b = L[:6]; k = max(range(3), key=lambda i: b[2 * i + 1] - b[2 * i]); m = 0.5 * (b[2 * k] + b[2 * k + 1])
        lo_ = list(b); hi_ = list(b); lo_[2 * k + 1] = m; hi_[2 * k] = m
        return split_ok(lo_ + L[6:], depth - 1) and split_ok(hi_ + L[6:], depth - 1)
    sw = cert.get('symswap')
    for L in leaves:
        vol += (Fr(L[1]) - Fr(L[0])) * (Fr(L[3]) - Fr(L[2])) * (Fr(L[5]) - Fr(L[4]))
        if len(L) > 9 and L[9] == 'sym':
            if not cert['tree'].startswith('T4'):   # the 5<->6 swap is an automorphism of T4 only
                bad.append(L[:6]); continue
            i1, i2 = map(int, sw.split(','))
            if not (L[2 * i1] > L[2 * i2 + 1]):
                bad.append(L[:6])
            continue
        if not split_ok(L, 6):
            bad.append(L[:6])
    full = (2 * Fr(cert['T'])) ** 3
    if cert.get('orthant'):
        full = Fr(cert['T']) ** 3          # the certificate covers one octant
    print(json.dumps(dict(tree=cert['tree'], range=[a, bnd], leaves=len(leaves), failures=len(bad), first=bad[:3],
                          volume_fraction=float(vol / full), volume_equal=(vol == full) if a == 0 and bnd is None else None)))
