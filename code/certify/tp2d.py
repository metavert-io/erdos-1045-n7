# 2D tangent-plane lemma: psi(x,y) = phi(g,g) + lam (x+y-2g) - phi(x,y) >= 0 on [0, pi/3]^2, equality only at (g,g).
# Float-interval branch and bound (outward widened); local convexity box around (g,g).
import sys, numpy as np, math, time
sys.path.insert(0, '.')
from iv import I
from flint import arb, ctx
ctx.prec = 120
G = arb.pi()/7
def phi_arb(x, y):
    q = 3 - 2*x.cos() - 2*y.cos() + 2*(x+y).cos()
    return (4*(x/2).sin()).log() + (4*(y/2).sin()).log() + (4*q).log()
def dphix_arb(x, y):
    q = 3 - 2*x.cos() - 2*y.cos() + 2*(x+y).cos()
    return (x/2).cos()/(x/2).sin()/2 + (2*x.sin() - 2*(x+y).sin())/q
PHI0 = phi_arb(G, G); LAM = dphix_arb(G, G)
def iv_of(a):  # arb -> float interval
    m, r = float(a.mid()), float(a.rad())
    return I(np.nextafter(m - r, -np.inf), np.nextafter(m + r, np.inf))
PHI0i, LAMi, Gi = iv_of(PHI0), iv_of(LAM), iv_of(G)
print('phi(g,g) =', PHI0, ' lam =', LAM)
def phi_hi(x, y):
    q = 3 - 2*x.cos() - 2*y.cos() + 2*(x+y).cos()
    return (4*(x*0.5).sin()).log().hi + (4*(y*0.5).sin()).log().hi + (4*q).log().hi
def psi_lo(x, y):
    plane = PHI0i + LAMi*(x + y - Gi*2)
    return plane.lo - phi_hi(x, y)
def hess_negphi_pd(x, y):
    """-Hess phi positive definite on the box?"""
    q = 3 - 2*x.cos() - 2*y.cos() + 2*(x+y).cos()
    s = (x+y).sin(); cxy = (x+y).cos()
    qx = 2*x.sin() - 2*s; qy = 2*y.sin() - 2*s
    qxx = 2*x.cos() - 2*cxy; qyy = 2*y.cos() - 2*cxy; qxy = cxy*(-2.0)
    iq = q.recip(); iq2 = iq.sq()
    sx2 = (x*0.5).sin().sq().recip(); sy2 = (y*0.5).sin().sq().recip()
    pxx = sx2*(-0.25) + qxx*iq - qx.sq()*iq2
    pyy = sy2*(-0.25) + qyy*iq - qy.sq()*iq2
    pxy = qxy*iq - qx*qy*iq2
    h11, h22, h12 = -pxx, -pyy, -pxy
    det = h11*h22 - h12.sq()
    return (h11.lo > 0) & (h22.lo > 0) & (det.lo > 0) & (q.lo > 0)
LEAVES = []
TOP = 1.0472   # > pi/3
def run(delta):
    t0 = time.time()
    lo = np.array([[0.0, 0.0]]); hi = np.array([[TOP, TOP]])
    st = dict(value=0, local=0, sym=0, splits=0)
    g = math.pi/7
    while len(lo):
        x = I(lo[:, 0], hi[:, 0]); y = I(lo[:, 1], hi[:, 1])
        sym = lo[:, 0] > hi[:, 1]                    # entirely x > y: covered by symmetry
        ok = psi_lo(x, y) > 0
        inloc = (lo[:, 0] >= g - delta) & (hi[:, 0] <= g + delta) & (lo[:, 1] >= g - delta) & (hi[:, 1] <= g + delta)
        loc = inloc & hess_negphi_pd(x, y) & ~ok
        done = sym | ok | loc
        st['sym'] += int(sym.sum()); st['value'] += int((ok & ~sym).sum()); st['local'] += int((loc & ~sym).sum())
        for kind, msk in (('sym', sym), ('value', ok & ~sym), ('local', loc & ~sym & ~ok)):
            for i in np.where(msk)[0]: LEAVES.append([kind, float(lo[i, 0]), float(hi[i, 0]), float(lo[i, 1]), float(hi[i, 1])])
        r = ~done
        if not r.any(): break
        l, u = lo[r], hi[r]
        if (u - l).max() < 1e-9:
            print('UNRESOLVED box', l[0], u[0]); return None
        k = np.argmax(u - l, axis=1); m = 0.5*(l[np.arange(len(l)), k] + u[np.arange(len(l)), k])
        l2, u2 = l.copy(), u.copy(); u[np.arange(len(l)), k] = m; l2[np.arange(len(l)), k] = m
        lo = np.vstack([l, l2]); hi = np.vstack([u, u2]); st['splits'] += len(l)
    st['leaves'] = st['value'] + st['local'] + st['sym']; st['seconds'] = round(time.time() - t0, 2)
    return st
if __name__ == '__main__':
    import json
    st = run(0.08); print('local box half-width 0.08:', st)
    json.dump({'lemma': 'tangent-plane 2D', 'g': 'pi/7', 'local_halfwidth': 0.08, 'leaves': LEAVES}, open('cert_tp2d.json', 'w'))
