# End lemma with the private angles (g5, g1) maximised out exactly: 3D outer cover in (c, g6, g0), g6 <= g0,
#   H(c, x) = max_y [ log(4 sin(y/2)) + log|2 - 2e^{-iy} + c e^{-i(y+x)}|^2 - lam y ]   (y in [ymin, pi/3], |.| <= 2)
#   need  H(c, g6) + H(c, g0) + R(c, g6, g0) < C0 := log4 + 3 phi(g,g) - 6 lam g,
#   R = log c^2 + log|A50|^2 + log|A61|^2 + log|B51|^2 - 2 lam (g6 + g0).
# Near (2, g, g): monotone in c (dU/dc > 0 with g5, g1 near g) + the 2D lemma at c = 2, and an outer check for
# private angles away from g.
import sys, os, numpy as np, math, time, json
sys.path.insert(0, '.')
from iv import I, CI
exec(open('end5d.py').read().split("def run(dc, da")[0])
AMIN = 0.2086; YMIN = 2*math.asin(AMIN/4)*(1 - 1e-12); g = math.pi/7
C0 = (PHI0i*3.0 - LAMi*(Gi*6.0)).lo + math.log(4.0) - 1e-14          # lower bound of the constant
KY = int(os.environ.get('KY', '128'))
# Note: with excl, this search drops every y-piece that meets the window, including the part of the piece outside
# the window, so it is not a valid bound by itself for the 'local' leaves.  Both verifiers clip the pieces at the
# window instead (verify_arb.py: end_local_ok; the independent verifier covers [YMIN, g-0.2] and [g+0.2, 1.0472]).
def H_hi(cI, xI, ylo=YMIN, yhi=1.0472, excl=None):
    """upper bound of max_y h over y pieces in [ylo, yhi] (optionally excluding (a, b)); -inf if no feasible piece"""
    nb = len(cI.lo)
    e = np.linspace(ylo, yhi, KY + 1); yl = np.repeat(e[None, :-1], nb, 0); yh = np.repeat(e[None, 1:], nb, 0)
    if excl is not None:
        a, b = excl
        keep = (yh <= a) | (yl >= b)
    else:
        keep = np.ones_like(yl, bool)
    y = I(yl, yh); c = I(np.repeat(cI.lo[:, None], KY, 1), np.repeat(cI.hi[:, None], KY, 1)); x = I(np.repeat(xI.lo[:, None], KY, 1), np.repeat(xI.hi[:, None], KY, 1))
    two = I(np.full(yl.shape, 2.0)); zero = I(np.zeros(yl.shape))
    ey, exy = CI(y.cos(), -y.sin()), CI((x + y).cos(), -(x + y).sin())
    B = CI(two, zero) - ey*CI(two, zero) + exy*CI(c, zero)
    b2 = B.abs2()
    val = (4*(y*0.5).sin()).log().hi + b2.log().hi - (LAMi*y).lo
    bad = (b2.lo > 4.0) | ~keep
    val = np.where(bad, -np.inf, val); val = np.where(np.isnan(val), np.inf, val)
    return val.max(1)
RAW = [False]
def R_hi(cI, x, xp):
    zeroI = I(np.zeros(len(cI.lo)))
    V = [cI, zeroI + YMIN, x, xp, zeroI + YMIN]      # g5, g1 unused in A50, A61, B51
    A50, A61, B40, B51, B62 = terms(*V)
    r = cI.sq().log().hi + A50.abs2().log().hi + A61.abs2().log().hi + B51.abs2().log().hi - (LAMi*(x + xp)*2.0).lo
    bad = (A50.abs2().lo > 4) | (A61.abs2().lo > 4) | (B51.abs2().lo > 4) | (A50.abs2().hi < AMIN**2) | (A61.abs2().hi < AMIN**2)
    if RAW[0]:
        return r, bad          # unmasked value (used at the centre by the mean-value bound)
    return np.where(bad, -np.inf, r), bad

def _rep(a, K): return I(np.repeat(a.lo[:, None], K, 1), np.repeat(a.hi[:, None], K, 1))
def H_mv(cI, xI, ylo=YMIN, yhi=1.0472, excl=None):
    """mean-value bound: max over y-pieces of [h(mc, mx, y) + sup|dh/dc| hc + sup|dh/dx| hx]"""
    nb = len(cI.lo); K = KY
    e = np.linspace(ylo, yhi, K + 1); yl = np.repeat(e[None, :-1], nb, 0); yh = np.repeat(e[None, 1:], nb, 0)
    keep = np.ones_like(yl, bool) if excl is None else ((yh <= excl[0]) | (yl >= excl[1]))
    y = I(yl, yh)
    mc = 0.5*(cI.lo + cI.hi); mx = 0.5*(xI.lo + xI.hi); hc = 0.5*(cI.hi - cI.lo); hx = 0.5*(xI.hi - xI.lo)
    def hval(c, x):
        two = I(np.full(yl.shape, 2.0)); zero = I(np.zeros(yl.shape))
        ey, exy = CI(y.cos(), -y.sin()), CI((x + y).cos(), -(x + y).sin())
        B = CI(two, zero) - ey*CI(two, zero) + exy*CI(c, zero)
        return B, exy
    cM = _rep(I(mc, mc), K); xM = _rep(I(mx, mx), K)
    Bm, _ = hval(cM, xM)
    v0 = (4*(y*0.5).sin()).log().hi + Bm.abs2().log().hi - (LAMi*y).lo
    cB = _rep(cI, K); xB = _rep(xI, K)
    B, exy = hval(cB, xB)
    b2 = B.abs2(); inv = b2.recip()
    dc = (B.re*exy.re + B.im*exy.im)*inv*2.0
    # d/dx of c e^{-i(x+y)} = -i c e^{-i(x+y)} = (c*exy.im, -c*exy.re)
    dxre, dxim = exy.im*cB, (exy.re*cB)*(-1.0)
    dx = (B.re*dxre + B.im*dxim)*inv*2.0
    with np.errstate(invalid='ignore'):
        val = v0 + np.maximum(np.abs(dc.lo), np.abs(dc.hi))*hc[:, None] + np.maximum(np.abs(dx.lo), np.abs(dx.hi))*hx[:, None]
    bad = (b2.lo > 4.0) | ~keep
    val = np.where(bad, -np.inf, val); val = np.where(np.isnan(val), np.inf, val)
    return val.max(1)
def R_mv(cI, x, xp):
    m = [0.5*(v.lo + v.hi) for v in (cI, x, xp)]; hw = [0.5*(v.hi - v.lo) for v in (cI, x, xp)]
    RAW[0] = True
    r0, _ = R_hi(I(m[0], m[0]), I(m[1], m[1]), I(m[2], m[2]))
    RAW[0] = False
    two = I(np.full(len(cI.lo), 2.0)); zero = I(np.zeros(len(cI.lo)))
    ex, exp_, exx = CI(x.cos(), -x.sin()), CI(xp.cos(), -xp.sin()), CI((x + xp).cos(), -(x + xp).sin())
    cz = CI(cI, zero)
    A50 = CI(two, zero) - ex*cz; A61 = cz - exp_*CI(two, zero); B51 = CI(two, zero) - ex*cz + exx*CI(two, zero)
    def dlog(X, dX): return (X.re*dX.re + X.im*dX.im)*X.abs2().recip()*2.0
    mi = lambda z: CI(z.im*(-1.0), z.re)        # i*z
    neg = lambda z: CI(z.re*(-1.0), z.im*(-1.0))
    gc = cI.recip()*2.0 + dlog(A50, neg(ex)) + dlog(A61, CI(two*0.5, zero)) + dlog(B51, neg(ex))
    gx = dlog(A50, mi(ex*cz)) + dlog(B51, mi(ex*cz) - mi(exx*CI(two, zero))) - LAMi*2.0
    gxp = dlog(A61, mi(exp_*CI(two, zero))) + dlog(B51, neg(mi(exx*CI(two, zero)))) - LAMi*2.0
    with np.errstate(invalid='ignore'):
        tot = r0 + sum(np.maximum(np.abs(gg.lo), np.abs(gg.hi))*hh for gg, hh in zip((gc, gx, gxp), hw))
    return np.where(np.isnan(tot), np.inf, tot)

LEAVES = []
def run(dc=0.1, da=0.12, dy=0.15, maxsplit=400000):
    t0 = time.time()
    lo = np.array([[CMIN, 0.0, 0.0]]); hi = np.array([[2.0, math.pi/2, math.pi/2]])
    st = dict(sym=0, infeasible=0, value=0, local=0, splits=0)
    while len(lo):
        B = min(len(lo), 2048); l, u = lo[:B], hi[:B]; lo, hi = lo[B:], hi[B:]
        cI, x, xp = I(l[:, 0], u[:, 0]), I(l[:, 1], u[:, 1]), I(l[:, 2], u[:, 2])
        sym = l[:, 1] > u[:, 2]
        R, bad = R_hi(cI, x, xp)
        Hx = np.minimum(H_hi(cI, x), H_mv(cI, x)); Hxp = np.minimum(H_hi(cI, xp), H_mv(cI, xp))
        Rb = np.minimum(R, R_mv(cI, x, xp))
        tot = Hx + Hxp + Rb
        val = ~sym & ~bad & (tot < C0)
        loc = np.zeros(B, bool)
        inl = ~sym & ~bad & ~val & (l[:, 0] >= 2 - dc) & (l[:, 1] >= g - da) & (u[:, 2] <= g + da) & (l[:, 2] >= g - da) & (u[:, 1] <= g + da)
        if inl.any():
            ix = np.where(inl)[0]
            ci_, xi_, xpi_ = cI[ix], x[ix], xp[ix]
            Ho1 = np.minimum(H_hi(ci_, xi_, excl=(g - dy, g + dy)), H_mv(ci_, xi_, excl=(g - dy, g + dy)))
            Ho2 = np.minimum(H_hi(ci_, xpi_, excl=(g - dy, g + dy)), H_mv(ci_, xpi_, excl=(g - dy, g + dy)))
            o1 = Ho1 + Hxp[ix] + Rb[ix] < C0
            o2 = Hx[ix] + Ho2 + Rb[ix] < C0
            n = len(ix); yI = I(np.full(n, g - dy), np.full(n, g + dy))
            mono = dUdc_lo(I(ci_.lo, np.full(n, 2.0)), yI, xi_, xpi_, yI) > 0
            loc[ix] = o1 & o2 & mono
        st['sym'] += int(sym.sum()); st['infeasible'] += int((bad & ~sym).sum()); st['value'] += int(val.sum()); st['local'] += int(loc.sum())
        for kind, msk in (('sym', sym), ('infeasible', bad & ~sym), ('value', val), ('local', loc)):
            for i in np.where(msk)[0]: LEAVES.append([kind] + [float(v) for v in (l[i, 0], u[i, 0], l[i, 1], u[i, 1], l[i, 2], u[i, 2])])
        r = ~(sym | bad | val | loc)
        if r.any():
            l, u = l[r], u[r]
            if (u - l).max(1).min() < 1e-7: st['tiny'] = True; break
            k = np.argmax(u - l, axis=1); m = 0.5*(l[np.arange(len(l)), k] + u[np.arange(len(l)), k])
            l2, u2 = l.copy(), u.copy(); u[np.arange(len(l)), k] = m; l2[np.arange(len(l)), k] = m
            lo = np.vstack([l, l2, lo]); hi = np.vstack([u, u2, hi]); st['splits'] += len(l)
            if st['splits'] > maxsplit: st['unresolved'] = len(lo); break
    st['leaves'] = st['sym'] + st['infeasible'] + st['value'] + st['local']; st['seconds'] = round(time.time() - t0, 1)
    return st
if __name__ == '__main__':
    print('C0 =', C0)
    st = run(0.2, 0.15, 0.2); print('local dc=0.2 da=0.15 dy=0.2:', st, flush=True)
    json.dump({'lemma': 'end lemma 3D', 'CMIN': CMIN, 'AMIN': AMIN, 'KY': KY, 'local': [0.2, 0.15, 0.2], 'leaves': LEAVES}, open('cert_end3d.json', 'w'))
