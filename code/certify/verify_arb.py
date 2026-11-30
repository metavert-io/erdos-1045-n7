# Independent re-verification of the float-interval certificates with arb ball arithmetic (python-flint).
# Every leaf is re-checked; a leaf that fails at its own size is subdivided (outer and inner) up to a depth limit,
# which is still a complete check.  Coverage is checked by exact (Fraction) volume sums.
# usage: verify_arb.py tp2d|end3d  [start stop]
import sys, json, math
from fractions import Fraction as Fr
from flint import arb, acb, ctx
ctx.prec = 96

PI = arb.pi()
G = PI / 7


def iv(lo, hi):
    return arb(lo).union(arb(hi))


def lt(a, b):          # certainly a < b
    return bool(a < b)


def logup(v):
    """upper bound of log on a ball; -inf if the ball is <= 0 (a NaN ball raises)"""
    u = v.upper()
    if v.is_nan() or u.is_nan():
        raise ValueError('NaN in a bound')
    if not (u > 0):
        return None              # means -infinity
    return u.log()


def phi_parts(x, y):
    q = 3 - 2 * x.cos() - 2 * y.cos() + 2 * (x + y).cos()
    return 4 * (x / 2).sin(), 4 * (y / 2).sin(), 4 * q


def phi_arb(x, y):
    a, b, q = phi_parts(x, y)
    return a.log() + b.log() + q.log()


def dphix(x, y):
    q = 3 - 2 * x.cos() - 2 * y.cos() + 2 * (x + y).cos()
    return (x / 2).cos() / (x / 2).sin() / 2 + (2 * x.sin() - 2 * (x + y).sin()) / q


PHI0 = phi_arb(G, G)
LAM = dphix(G, G)
LOGK = 7 * arb(7).log() - 42 * (PI / 14).cos().log()


def phi_up(x, y):
    tot = arb(0)
    for v in phi_parts(x, y):
        l = logup(v)
        if l is None:
            return None
        tot = tot + l
    return tot


# ---------------- 2D tangent-plane lemma ----------------
def tp_value_ok(x0, x1, y0, y1, depth=0):
    x, y = iv(x0, x1), iv(y0, y1)
    pu = phi_up(x, y)
    plane = PHI0 + LAM * (x + y - 2 * G)
    if pu is None or lt(pu, plane):
        return True
    if depth >= 8:
        return False
    if x1 - x0 >= y1 - y0:
        m = 0.5 * (x0 + x1)
        return tp_value_ok(x0, m, y0, y1, depth + 1) and tp_value_ok(m, x1, y0, y1, depth + 1)
    m = 0.5 * (y0 + y1)
    return tp_value_ok(x0, x1, y0, m, depth + 1) and tp_value_ok(x0, x1, m, y1, depth + 1)


def negphi_hess_pd(x, y):
    q = 3 - 2 * x.cos() - 2 * y.cos() + 2 * (x + y).cos()
    s = (x + y).sin(); cxy = (x + y).cos()
    qx = 2 * x.sin() - 2 * s; qy = 2 * y.sin() - 2 * s
    qxx = 2 * x.cos() - 2 * cxy; qyy = 2 * y.cos() - 2 * cxy; qxy = -2 * cxy
    if not (q > 0):
        return False
    pxx = -1 / (4 * (x / 2).sin() ** 2) + qxx / q - qx ** 2 / q ** 2
    pyy = -1 / (4 * (y / 2).sin() ** 2) + qyy / q - qy ** 2 / q ** 2
    pxy = qxy / q - qx * qy / q ** 2
    h11, h22, h12 = -pxx, -pyy, -pxy
    return bool(h11 > 0) and bool(h22 > 0) and bool(h11 * h22 - h12 ** 2 > 0)


def verify_tp2d(path='cert_tp2d.json'):
    C = json.load(open(path))
    TOP = 1.0472
    delta = C['local_halfwidth']
    gf = math.pi / 7
    b0 = (gf - delta, gf + delta)
    # (a) -Hess phi positive definite on the whole local box B0 (grid of cells, each checked with arb)
    n = 48
    pd_ok = True
    def pd_cell(x0, x1, y0, y1, d=0):
        if negphi_hess_pd(iv(x0, x1), iv(y0, y1)): return True
        if d >= 3: return False
        mx, my = 0.5*(x0 + x1), 0.5*(y0 + y1)
        return all(pd_cell(a, b, c, e, d + 1) for a, b in ((x0, mx), (mx, x1)) for c, e in ((y0, my), (my, y1)))
    for i in range(n):
        for j in range(n):
            x0 = b0[0] + (b0[1] - b0[0]) * i / n; x1 = b0[0] + (b0[1] - b0[0]) * (i + 1) / n
            y0 = b0[0] + (b0[1] - b0[0]) * j / n; y1 = b0[0] + (b0[1] - b0[0]) * (j + 1) / n
            if i == n - 1: x1 = b0[1]
            if j == n - 1: y1 = b0[1]
            if not pd_cell(x0, x1, y0, y1):
                pd_ok = False
    # B0 must contain (g, g)
    contains = bool(iv(*b0).contains(G))
    # (b) every leaf: sym (x > y, covered by symmetry), inside B0 (convexity), or value-certified
    bad = 0; area = Fr(0); nval = 0
    for kind, x0, x1, y0, y1 in C['leaves']:
        area += (Fr(x1) - Fr(x0)) * (Fr(y1) - Fr(y0))
        if kind == 'sym':
            if not (x0 > y1): bad += 1
            continue
        if x0 >= b0[0] and x1 <= b0[1] and y0 >= b0[0] and y1 <= b0[1]:
            continue
        nval += 1
        if not tp_value_ok(x0, x1, y0, y1):
            bad += 1
    full = Fr(TOP) * Fr(TOP)
    return dict(leaves=len(C['leaves']), value_checked=nval, failures=bad, pd_on_B0=pd_ok, B0_contains_g=contains,
                area_equal=(area == full))




# ---- tight interval helpers (arb balls used as real intervals) ----
def cos_iv(t):
    """cos over the interval t (arb ball), via endpoints and interior critical points"""
    lo, hi = t.lower(), t.upper()
    vals = [lo.cos(), hi.cos()]
    r = vals[0].union(vals[1])
    # interior maxima at 2k pi, minima at (2k+1) pi
    k0 = (lo / (2 * PI)).floor(); k1 = (hi / (2 * PI)).ceil()
    k0i, k1i = int(float(k0.mid())) - 1, int(float(k1.mid())) + 1
    for k in range(k0i, k1i + 1):
        for crit, val in ((2 * k * PI, arb(1)), ((2 * k + 1) * PI, arb(-1))):
            if not (crit < lo) and not (crit > hi):      # possibly inside
                r = r.union(val)
    return r


def sin_iv(t):
    return cos_iv(t - PI / 2)


class CR:
    """complex rectangle: real and imaginary parts are arb intervals"""
    __slots__ = ('re', 'im')
    def __init__(s, re, im=None):
        s.re = re if isinstance(re, arb) else arb(re)
        s.im = arb(0) if im is None else (im if isinstance(im, arb) else arb(im))
    def __add__(s, o): o = o if isinstance(o, CR) else CR(o); return CR(s.re + o.re, s.im + o.im)
    def __sub__(s, o): o = o if isinstance(o, CR) else CR(o); return CR(s.re - o.re, s.im - o.im)
    def __mul__(s, o):
        o = o if isinstance(o, CR) else CR(o)
        return CR(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)
    __rmul__ = __mul__
    def __neg__(s): return CR(-s.re, -s.im)
    def abs2(s): return sq_iv(s.re) + sq_iv(s.im)


def sq_iv(a):
    """a^2 for an interval (tight: contains 0 when a does)"""
    lo, hi = a.lower(), a.upper()
    l2, h2 = lo * lo, hi * hi
    top = l2.union(h2)
    if not (lo > 0) and not (hi < 0):
        return arb(0).union(top)
    return l2.union(h2)


def exr(t):        # e^{-i t} as a rectangle
    return CR(cos_iv(t), -sin_iv(t))

# ---------------- end lemma (3D outer) ----------------
TWO = arb(2)


def ex(t):             # e^{-i t}
    return acb(t.cos(), -t.sin())


AMIN = None; CMIN = None; KY = None


def C0():
    return PHI0 * 3 - LAM * G * 6 + arb(4).log()


def H_up(c, x, ylo, yhi, excl=None, ky=None):
    """upper bound of max over y in [ylo, yhi] (minus excl) of log(4 sin(y/2)) + log|2 - 2e^{-iy} + c e^{-i(y+x)}|^2 - lam*y;
    None = -infinity (no feasible y)"""
    ky = ky or KY
    best = None
    for k in range(ky):
        a = ylo + (yhi - ylo) * k / ky; b = yhi if k == ky - 1 else ylo + (yhi - ylo) * (k + 1) / ky
        if excl is not None and not (b <= excl[0] or a >= excl[1]):
            # piece meets the excluded window: clip it
            pieces = []
            if a < excl[0]: pieces.append((a, min(b, excl[0])))
            if b > excl[1]: pieces.append((max(a, excl[1]), b))
        else:
            pieces = [(a, b)]
        for a2, b2 in pieces:
            y = iv(a2, b2)
            B = CR(TWO) - CR(TWO) * exr(y) + CR(c) * exr(y + x)
            b2_ = B.abs2()
            if bool(b2_ > 4):
                continue
            l1 = logup(4 * (y / 2).sin()); l2 = logup(b2_)
            if l1 is None or l2 is None:
                continue
            v = l1 + l2 - LAM * y
            u = v.upper()
            best = u if best is None or bool(u > best) else best
    return best


def R_up(c, x, xp):
    A50 = CR(TWO) - CR(c) * exr(x); A61 = CR(c) - CR(TWO) * exr(xp); B51 = CR(TWO) - CR(c) * exr(x) + CR(TWO) * exr(x + xp)
    a50, a61, b51 = A50.abs2(), A61.abs2(), B51.abs2()
    if bool(a50 > 4) or bool(a61 > 4) or bool(b51 > 4) or bool(a50 < AMIN ** 2) or bool(a61 < AMIN ** 2):
        return 'infeasible'
    parts = [logup(c ** 2), logup(a50), logup(a61), logup(b51)]
    if any(p is None for p in parts):
        return None
    return (sum(parts[1:], parts[0]) - 2 * LAM * (x + xp)).upper()


def dUdc_low(c, g5, g6, g0, g1):
    C_ = CR(c); T2 = CR(TWO)
    A50 = T2 - C_ * exr(g6); A61 = C_ - T2 * exr(g0)
    B40 = T2 - T2 * exr(g5) + C_ * exr(g5 + g6); B51 = T2 - C_ * exr(g6) + T2 * exr(g6 + g0)
    B62 = C_ - T2 * exr(g0) + T2 * exr(g0 + g1)
    d = [(A50, -exr(g6)), (A61, CR(1)), (B40, exr(g5 + g6)), (B51, -exr(g6)), (B62, CR(1))]
    tot = 2 / c
    for X, dX in d:
        tot = tot + 2 * (X.re * dX.re + X.im * dX.im) / X.abs2()
    return tot




def mid_rad(a):
    return a.mid(), (a.upper() - a.lower()) / 2


def ire(Z):         # i*Z
    return CR(-Z.im, Z.re)


def dot(X, Z):      # Re(conj(X) Z)
    return X.re * Z.re + X.im * Z.im


def absmax(a):
    return a.abs_upper()


def H_mv_up(c, x, ylo, yhi, excl=None, ky=None):
    ky = ky or KY
    mc, hc = mid_rad(c); mx, hx = mid_rad(x)
    best = None
    for k in range(ky):
        a = ylo + (yhi - ylo) * k / ky; b = yhi if k == ky - 1 else ylo + (yhi - ylo) * (k + 1) / ky
        if excl is not None and not (b <= excl[0] or a >= excl[1]):
            pieces = []
            if a < excl[0]: pieces.append((a, min(b, excl[0])))
            if b > excl[1]: pieces.append((max(a, excl[1]), b))
        else:
            pieces = [(a, b)]
        for a2, b2 in pieces:
            y = iv(a2, b2)
            B = CR(TWO) - CR(TWO) * exr(y) + CR(c) * exr(y + x)
            b2_ = B.abs2()
            if bool(b2_ > 4):
                continue
            Bm = CR(TWO) - CR(TWO) * exr(y) + CR(mc) * exr(y + mx)
            l1 = logup(4 * (y / 2).sin()); l2 = logup(Bm.abs2())
            if l1 is None or l2 is None:
                return arb('inf')                    # mean-value bound unavailable; the natural bound is used
            exy = exr(y + x)
            if not (b2_ > 0):
                return None if False else arb('inf')
            dc = 2 * dot(B, exy) / b2_
            dx = 2 * dot(B, CR(c * exy.im, -(c * exy.re))) / b2_
            v = ((l1 + l2 - LAM * y).upper() + absmax(dc) * hc + absmax(dx) * hx).upper()   # exact upper endpoint
            best = v if best is None or bool(v > best) else best
    return best


def R_mv_up(c, x, xp):
    mc, hc = mid_rad(c); mx, hx = mid_rad(x); mp, hp = mid_rad(xp)
    T2 = CR(TWO)
    A50m = T2 - CR(mc) * exr(mx); A61m = CR(mc) - T2 * exr(mp); B51m = T2 - CR(mc) * exr(mx) + T2 * exr(mx + mp)
    parts = [logup(mc ** 2), logup(A50m.abs2()), logup(A61m.abs2()), logup(B51m.abs2())]
    if any(p is None for p in parts):
        return None
    r0 = (sum(parts[1:], parts[0]) - 2 * LAM * (mx + mp)).upper()
    ex_, ep_, exx = exr(x), exr(xp), exr(x + xp); C_ = CR(c)
    A50 = T2 - C_ * ex_; A61 = C_ - T2 * ep_; B51 = T2 - C_ * ex_ + T2 * exx
    a50, a61, b51 = A50.abs2(), A61.abs2(), B51.abs2()
    if not (a50 > 0 and a61 > 0 and b51 > 0):
        return arb('inf')
    gc = 2 / c + 2 * dot(A50, -ex_) / a50 + 2 * dot(A61, CR(1)) / a61 + 2 * dot(B51, -ex_) / b51
    gx = 2 * dot(A50, ire(C_ * ex_)) / a50 + 2 * dot(B51, ire(C_ * ex_) - ire(T2 * exx)) / b51 - 2 * LAM
    gp = 2 * dot(A61, ire(T2 * ep_)) / a61 + 2 * dot(B51, -ire(T2 * exx)) / b51 - 2 * LAM
    return r0 + absmax(gc) * hc + absmax(gx) * hx + absmax(gp) * hp


def minup(a, b):
    if a is None or b is None:
        return None
    return a if bool(a < b) else b


def end_value_ok(b, depth=0, ky=None):
    c0, c1, x0, x1, p0, p1 = b
    c, x, xp = iv(c0, c1), iv(x0, x1), iv(p0, p1)
    R = R_up(c, x, xp)
    if R == 'infeasible':
        return True
    if R is not None:
        Rm = R_mv_up(c, x, xp); R = R if Rm is None else minup(R, Rm)
        if R is None: return True
        Hx = H_up(c, x, YMIN, 1.0472, ky=ky); Hp = H_up(c, xp, YMIN, 1.0472, ky=ky)
        if Hx is not None: Hx = minup(Hx, H_mv_up(c, x, YMIN, 1.0472, ky=ky)) or Hx
        if Hp is not None: Hp = minup(Hp, H_mv_up(c, xp, YMIN, 1.0472, ky=ky)) or Hp
        if Hx is None or Hp is None or lt(Hx + Hp + R, C0()):
            return True
    else:
        return True        # R = -infinity
    if depth >= 3:
        return False
    k = max(range(3), key=lambda i: b[2 * i + 1] - b[2 * i])
    m = 0.5 * (b[2 * k] + b[2 * k + 1])
    lo_ = list(b); hi_ = list(b); lo_[2 * k + 1] = m; hi_[2 * k] = m
    return end_value_ok(lo_, depth + 1, ky) and end_value_ok(hi_, depth + 1, ky)


def end_local_ok(b, dy, depth=0):
    c0, c1, x0, x1, p0, p1 = b
    gf = math.pi / 7
    c, x, xp = iv(c0, c1), iv(x0, x1), iv(p0, p1)
    R = R_up(c, x, xp)
    if R == 'infeasible' or R is None:
        return True
    excl = (gf - dy, gf + dy)
    Rm = R_mv_up(c, x, xp); R = R if Rm is None else minup(R, Rm)
    if R is None: return True
    def best(h1, h2): return h1 if h2 is None else (h2 if h1 is None else minup(h1, h2))
    Hx = best(H_up(c, x, YMIN, 1.0472), H_mv_up(c, x, YMIN, 1.0472)); Hp = best(H_up(c, xp, YMIN, 1.0472), H_mv_up(c, xp, YMIN, 1.0472))
    Hox = best(H_up(c, x, YMIN, 1.0472, excl=excl), H_mv_up(c, x, YMIN, 1.0472, excl=excl))
    Hop = best(H_up(c, xp, YMIN, 1.0472, excl=excl), H_mv_up(c, xp, YMIN, 1.0472, excl=excl))
    inf = lambda h: h is None
    o1 = inf(Hox) or inf(Hp) or lt(Hox + Hp + R, C0())
    o2 = inf(Hx) or inf(Hop) or lt(Hx + Hop + R, C0())
    yI = iv(gf - dy, gf + dy)
    mono = bool(dUdc_low(iv(c0, 2.0), yI, x, xp, yI) > 0)
    # the reduction to c = 2 needs all four angles inside (0, pi/3]
    inside = (x1 <= 1.0471975) and (p1 <= 1.0471975) and (gf + dy <= 1.0471975) and x0 > 0 and p0 > 0
    if o1 and o2 and mono and inside:
        return True
    if depth >= 3:
        return False
    k = max(range(3), key=lambda i: b[2 * i + 1] - b[2 * i])
    m = 0.5 * (b[2 * k] + b[2 * k + 1])
    lo_ = list(b); hi_ = list(b); lo_[2 * k + 1] = m; hi_[2 * k] = m
    return end_local_ok(lo_, dy, depth + 1) and end_local_ok(hi_, dy, depth + 1)


def verify_end3d(path='cert_end3d.json', start=0, stop=None):
    global AMIN, CMIN, KY, YMIN
    C = json.load(open(path))
    AMIN = arb(C['AMIN']); CMIN = C['CMIN']; KY = C['KY']
    YMIN = 2 * math.asin(C['AMIN'] / 4) * (1 - 1e-12)
    # constants must be below the exact Reinhardt thresholds
    a = 4 * (PI / 14).sin(); bs = 8 * (PI / 14).sin() * (PI / 7).cos(); S0 = 14 * (2 * a / bs).log()
    cmin_exact = 2 * (-S0 / 2).exp()
    consts_ok = bool(arb(CMIN) < cmin_exact) and bool(arb(C['AMIN']) < arb('0.20868'))
    dc, da, dy = C['local']
    leaves = C['leaves'][start:stop]
    bad = []; vol = Fr(0)
    for L in leaves:
        kind, b = L[0], L[1:]
        vol += (Fr(b[1]) - Fr(b[0])) * (Fr(b[3]) - Fr(b[2])) * (Fr(b[5]) - Fr(b[4]))
        if kind == 'sym':
            if not (b[2] > b[5]): bad.append(L)
        elif kind == 'local':
            if not end_local_ok(b, dy): bad.append(L)
        else:   # value or infeasible
            if not end_value_ok(b): bad.append(L)
    full = (Fr(2) - Fr(CMIN)) * Fr(math.pi / 2) * Fr(math.pi / 2)
    return dict(leaves=len(leaves), failures=len(bad), first_failures=bad[:3], volume=float(vol), full_volume=float(full),
                volume_equal=(vol == full) if stop is None and start == 0 else None, constants_ok=consts_ok)


if __name__ == '__main__':
    what = sys.argv[1]
    if what == 'tp2d':
        print(json.dumps(verify_tp2d()))
    elif what == 'end3d':
        a = int(sys.argv[2]) if len(sys.argv) > 2 else 0
        b = int(sys.argv[3]) if len(sys.argv) > 3 else None
        print(json.dumps(verify_end3d(start=a, stop=b), default=str))
