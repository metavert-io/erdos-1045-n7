# 5D end lemma for the P7 family: D(c,g5,g6,g0,g1) = U - RHS < 0 on the constrained domain, except the local box
# near (2,g,g,g,g) where dU/dc > 0 reduces to c = 2 (three 2D tangent-plane inequalities).
import sys, numpy as np, math, time
sys.path.insert(0, '.')
from iv import I, CI
exec(open('tp2d.py').read().split('def phi_hi')[0].split("print('phi(g,g)")[0])
AMIN = 0.2086; CMIN = 0.9638
import os
SPLIT = os.environ.get('SPLIT', 'wide'); CLO = float(os.environ.get('CLO', '0.964')); SYM = os.environ.get('SYM') == '1'; CHI = float(os.environ.get('CHI', '2.0')); AMAXEND = float(os.environ.get('AMAXEND', str(math.pi/3)))
def eI(t):          # e^{-i t} as complex interval
    return CI(t.cos(), -t.sin())
def terms(c, g5, g6, g0, g1):
    two = I(2.0, 2.0)
    z = lambda v: CI(v, I(0.0, 0.0))
    A50 = z(two) - eI(g6)*z(c)                                  # w0 - w5 (rotated)
    A61 = z(c) - eI(g0)*z(two)
    B40 = z(two) - eI(g5)*z(two) + eI(g5 + g6)*z(c)
    B51 = z(two) - eI(g6)*z(c) + eI(g6 + g0)*z(two)
    B62 = z(c) - eI(g0)*z(two) + eI(g0 + g1)*z(two)
    return A50, A61, B40, B51, B62
def D_hi(c, g5, g6, g0, g1):
    A50, A61, B40, B51, B62 = terms(c, g5, g6, g0, g1)
    U = (4*(g1*0.5).sin()).log().hi + (4*(g5*0.5).sin()).log().hi + c.sq().log().hi + sum(X.abs2().log().hi for X in (A50, A61, B40, B51, B62))
    rhs = (PHI0i*3 + LAMi*(g5 + g6*2 + g0*2 + g1 - Gi*6)).lo + math.log(4) - 1e-15
    return U - rhs
def infeasible(c, g5, g6, g0, g1):
    A50, A61, B40, B51, B62 = terms(c, g5, g6, g0, g1)
    d2 = [X.abs2() for X in (A50, A61, B40, B51, B62)]
    bad = np.zeros(len(c.lo), bool)
    for d in d2: bad |= d.lo > 4.0
    for d in d2[:2]: bad |= d.hi < AMIN**2
    bad |= (4*(g5*0.5).sin()).hi < AMIN
    bad |= (4*(g1*0.5).sin()).hi < AMIN
    return bad
def dUdc_lo(c, g5, g6, g0, g1):
    """lower bound of dU/dc: 2/c + sum over terms of 2 Re(conj(X) dX/dc)/|X|^2"""
    two = I(2.0, 2.0); zero = I(0.0, 0.0)
    A50, A61, B40, B51, B62 = terms(c, g5, g6, g0, g1)
    dA50 = CI(zero, zero) - eI(g6); dA61 = CI(I(1.0, 1.0), zero); dB40 = eI(g5 + g6); dB51 = CI(zero, zero) - eI(g6); dB62 = CI(I(1.0, 1.0), zero)
    tot = (c.recip()*2.0)
    for X, dX in ((A50, dA50), (A61, dA61), (B40, dB40), (B51, dB51), (B62, dB62)):
        num = (X.re*dX.re + X.im*dX.im)*2.0
        tot = tot + num*X.abs2().recip()
    return tot.lo
def mulI(z):   # multiply complex interval by i
    return CI(-z.im, z.re)
def gradD(c, g5, g6, g0, g1):
    """interval enclosures of dD/d(c,g5,g6,g0,g1) over the box"""
    zero = I(np.zeros_like(c.lo), np.zeros_like(c.lo)); one = I(np.ones_like(c.lo), np.ones_like(c.lo))
    z = lambda v: CI(v, zero)
    A50, A61, B40, B51, B62 = terms(c, g5, g6, g0, g1)
    e6, e0, e5 = eI(g6), eI(g0), eI(g5); e56, e60, e01 = eI(g5 + g6), eI(g6 + g0), eI(g0 + g1)
    cz = z(c)
    # derivatives of each X wrt (c, g5, g6, g0, g1); None = 0
    dX = {
        'A50': (CI(zero, zero) - e6, None, mulI(e6*cz), None, None),
        'A61': (z(one), None, None, mulI(e0*z(one*2.0)), None),
        'B40': (e56, mulI(e5*z(one*2.0)) - mulI(e56*cz), CI(zero, zero) - mulI(e56*cz), None, None),
        'B51': (CI(zero, zero) - e6, None, mulI(e6*cz) - mulI(e60*z(one*2.0)), CI(zero, zero) - mulI(e60*z(one*2.0)), None),
        'B62': (z(one), None, None, mulI(e0*z(one*2.0)) - mulI(e01*z(one*2.0)), CI(zero, zero) - mulI(e01*z(one*2.0))),
    }
    Xs = {'A50': A50, 'A61': A61, 'B40': B40, 'B51': B51, 'B62': B62}
    grad = [c.recip()*2.0, zero - LAMi, zero - LAMi*2.0, zero - LAMi*2.0, zero - LAMi]
    for name, X in Xs.items():
        inv = X.abs2().recip()
        for k, d in enumerate(dX[name]):
            if d is None: continue
            grad[k] = grad[k] + (X.re*d.re + X.im*d.im)*inv*2.0
    grad[1] = grad[1] + (g5*0.5).cos()*(g5*0.5).sin().recip()*0.5
    grad[4] = grad[4] + (g1*0.5).cos()*(g1*0.5).sin().recip()*0.5
    return grad
def D_mv(l, u):
    m = 0.5*(l + u); h = 0.5*(u - l)
    Dm = D_hi(*[I(m[:, k], m[:, k]) for k in range(5)])
    G = gradD(*[I(l[:, k], u[:, k]) for k in range(5)])
    with np.errstate(invalid='ignore'):
        tot = Dm + sum(np.maximum(np.abs(G[k].lo), np.abs(G[k].hi))*h[:, k] for k in range(5))
    return np.where(np.isnan(tot), np.inf, tot)
def run(dc, da, maxsplit=3_000_000, verbose=True):
    t0 = time.time(); g = math.pi/7
    lo = np.array([[CLO, 0.0, 0.0, 0.0, 0.0]]); hi = np.array([[CHI, math.pi/3, math.pi/2, math.pi/2, math.pi/3]])
    st = dict(infeasible=0, value=0, local=0, splits=0)
    while len(lo):
        B = min(len(lo), 20000); l, u = lo[:B], hi[:B]; lo, hi = lo[B:], hi[B:]
        V = [I(l[:, k], u[:, k]) for k in range(5)]
        inf = infeasible(*V)
        if SYM: inf |= l[:, 2] > u[:, 3]
        val = ~inf & ((D_hi(*V) < 0) | (D_mv(l, u) < 0))
        # monotone leaf: dU/dc > 0 on [c_lo, 2] x (angle box), and all four angles inside (0, pi/3]
        # (then D(c, .) <= D(2, .) = sum of three 2D tangent-plane gaps <= 0)
        cand = ~inf & ~val & (u[:, [1, 4]] <= math.pi/3).all(1) & (u[:, [2, 3]] <= AMAXEND).all(1) & (l[:, 1:] > 0).all(1)
        loc = np.zeros(len(l), bool)
        if cand.any():
            ix = np.where(cand)[0]
            V2 = [I(l[ix, 0], np.full(len(ix), 2.0))] + [I(l[ix, k], u[ix, k]) for k in range(1, 5)]
            loc[ix] = dUdc_lo(*V2) > 0
        st['infeasible'] += int(inf.sum()); st['value'] += int(val.sum()); st['local'] += int(loc.sum())
        r = ~(inf | val | loc)
        if r.any():
            l, u = l[r], u[r]
            if (u - l).max(1).min() < 1e-7:
                print('UNRESOLVED near', l[np.argmin((u-l).max(1))]); return None
            G = gradD(*[I(l[:, k], u[:, k]) for k in range(5)])
            with np.errstate(invalid='ignore'):
                gm = np.stack([np.maximum(np.abs(G[k].lo), np.abs(G[k].hi)) for k in range(5)], 1)
            gm = np.where(np.isfinite(gm), gm, 1e6)
            if SPLIT == 'mixed':
                Vr = [I(l[:, k], u[:, k]) for k in range(5)]
                A50, A61, B40, B51, B62 = terms(*Vr)
                strad = np.zeros(len(l), bool)
                for X in (A50, A61, B40, B51, B62):
                    d = X.abs2(); strad |= (d.lo <= 4.0) & (d.hi > 4.0)
                sc = np.where(strad[:, None], (u - l), (u - l) * (gm + 1e-3))
            else:
                sc = (u - l) * (gm + 1e-3) if SPLIT == 'grad' else (u - l)
            k = np.argmax(sc, axis=1); m = 0.5*(l[np.arange(len(l)), k] + u[np.arange(len(l)), k])
            l2, u2 = l.copy(), u.copy(); u[np.arange(len(l)), k] = m; l2[np.arange(len(l)), k] = m
            lo = np.vstack([l, l2, lo]); hi = np.vstack([u, u2, hi]); st['splits'] += len(l)
            if st['splits'] > maxsplit: st['unresolved'] = len(lo); break
    st['leaves'] = st['infeasible'] + st['value'] + st['local']; st['seconds'] = round(time.time() - t0, 1)
    return st
if __name__ == '__main__':
    for dc, da in [(0, 0)]:
        print('local box c in [2-%.2f,2], angles g +/- %.2f:' % (dc, da), run(dc, da), flush=True)
