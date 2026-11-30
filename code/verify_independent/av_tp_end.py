# Independent checks for the tangent-plane lemma (note, Lemma 7) and the end lemma (Lemma 8).
import math
from flint import arb, acb
from av import (iv, lup, addup, certainly_lt, maxup, PI, G, LAM, PHI0, E0, C0, LOG4, PI3_UP, qfun, pieces, finite_leaf)

# ------------------------------------------------------------------ 6a: phi(x,y) - lam(x+y) < E0 off B0 ------
def E_sup_direct(x0, x1, y0, y1):
    """upper bound of phi - lam(x+y) on the box, using monotonicity of log(4 sin(t/2)) on [0, pi]"""
    sx = lup(4 * (arb(x1) / 2).sin())
    sy = lup(4 * (arb(y1) / 2).sin())
    x, y = iv(x0, x1), iv(y0, y1)
    lq = lup(4 * qfun(x, y))
    s = addup(sx, sy, lq)
    if s is None:
        return None
    return (s - LAM * (arb(x0) + arb(y0))).upper()


def grad_E(x, y):
    q = qfun(x, y)
    ex = (x / 2).cos() / (2 * (x / 2).sin()) + (2 * x.sin() - 2 * (x + y).sin()) / q - LAM
    ey = (y / 2).cos() / (2 * (y / 2).sin()) + (2 * y.sin() - 2 * (x + y).sin()) / q - LAM
    return ex, ey


def E_sup_mv(x0, x1, y0, y1):
    if x0 <= 0 or y0 <= 0:
        return arb('inf')
    xm, ym = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
    X, Y = arb(xm), arb(ym)
    v = (4 * (X / 2).sin()).log() + (4 * (Y / 2).sin()).log() + (4 * qfun(X, Y)).log() - LAM * (X + Y)
    x, y = iv(x0, x1), iv(y0, y1)
    q = qfun(x, y)
    if not bool(q > 0):
        return arb('inf')
    ex, ey = grad_E(x, y)
    rx = max(arb(xm) - arb(x0), arb(x1) - arb(xm), key=lambda t: float(t.mid())).abs_upper()
    ry = max(arb(ym) - arb(y0), arb(y1) - arb(ym), key=lambda t: float(t.mid())).abs_upper()
    return (v + ex.abs_upper() * rx + ey.abs_upper() * ry).upper()


def tp_value_ok(x0, x1, y0, y1, depth=0, stats=None):
    b = E_sup_direct(x0, x1, y0, y1)
    if certainly_lt(b, E0):
        return True
    b2 = E_sup_mv(x0, x1, y0, y1)
    if certainly_lt(b2, E0):
        return True
    if depth >= 12:
        return False
    if stats is not None:
        stats['splits'] = stats.get('splits', 0) + 1
    if x1 - x0 >= y1 - y0:
        m = 0.5 * (x0 + x1)
        return tp_value_ok(x0, m, y0, y1, depth + 1, stats) and tp_value_ok(m, x1, y0, y1, depth + 1, stats)
    m = 0.5 * (y0 + y1)
    return tp_value_ok(x0, x1, y0, m, depth + 1, stats) and tp_value_ok(x0, x1, m, y1, depth + 1, stats)


def neg_hess_pd(x0, x1, y0, y1):
    x, y = iv(x0, x1), iv(y0, y1)
    q = qfun(x, y)
    if not bool(q > 0):
        return False
    sxy, cxy = (x + y).sin(), (x + y).cos()
    qx = 2 * x.sin() - 2 * sxy
    qy = 2 * y.sin() - 2 * sxy
    qxx = 2 * x.cos() - 2 * cxy
    qyy = 2 * y.cos() - 2 * cxy
    qxy = -2 * cxy
    sx, sy = (x / 2).sin(), (y / 2).sin()
    # Hessian of phi
    pxx = -1 / (4 * sx * sx) + qxx / q - qx * qx / (q * q)
    pyy = -1 / (4 * sy * sy) + qyy / q - qy * qy / (q * q)
    pxy = qxy / q - qx * qy / (q * q)
    h11, h22, h12 = -pxx, -pyy, -pxy
    return bool(h11 > 0) and bool(h11 * h22 - h12 * h12 > 0)


def prove_pd(x0, x1, y0, y1, depth=0):
    if neg_hess_pd(x0, x1, y0, y1):
        return 1
    if depth >= 14:
        return None
    if x1 - x0 >= y1 - y0:
        m = 0.5 * (x0 + x1)
        a = prove_pd(x0, m, y0, y1, depth + 1)
        return None if a is None else (lambda b: None if b is None else a + b)(prove_pd(m, x1, y0, y1, depth + 1))
    m = 0.5 * (y0 + y1)
    a = prove_pd(x0, x1, y0, m, depth + 1)
    return None if a is None else (lambda b: None if b is None else a + b)(prove_pd(x0, x1, m, y1, depth + 1))


def check_tp_leaf(L, B0, stats):
    if not finite_leaf(L):
        return False
    kind, x0, x1, y0, y1 = L
    if kind == 'sym':
        return x0 > y1                              # entirely in x > y: mirror of a box in x < y (phi symmetric)
    if kind == 'local':
        if B0 is None:                              # concavity on B0 not proved: local leaves fail
            return False
        return B0[0] <= x0 and x1 <= B0[1] and B0[0] <= y0 and y1 <= B0[1]
    if kind == 'value':
        return tp_value_ok(x0, x1, y0, y1, 0, stats)
    return False


# ------------------------------------------------------------------ 6b: end lemma -------------------------------
# Squared distances in positive forms (note, section 8):
#   B(c,x,y)^2 = (4 sin(y/2) - c)^2 + 8 c sin(y/2) (1 - sin(x + y/2))        [short diagonal 0-4 with y=g5, x=g6]
#   A(c,x)^2   = (2 - c)^2 + 8 c sin(x/2)^2                                  [side 0-5 (x=g6) / side 1-6 (x=g0)]
#   B51^2      = (4 cos s - c cos d)^2 + c^2 sin(d)^2,  s = (x+x')/2, d = (x-x')/2
AMIN = 0.2086
YMIN = float((2 * (arb(AMIN) / 4).asin()).lower()) * (1 - 1e-15)     # rounded down
YTOP = 1.0472                                                        # > pi/3


def B2(c, x, y):
    s = (y / 2).sin()
    return (4 * s - c) ** 2 + 8 * c * s * (1 - (x + y / 2).sin())


def A2(c, x):
    return (2 - c) ** 2 + 8 * c * (x / 2).sin() ** 2


def B51sq(c, x, xp):
    s, d = (x + xp) / 2, (x - xp) / 2
    return (4 * s.cos() - c * d.cos()) ** 2 + (c * d.sin()) ** 2


def H_piece(c, x, ya, yb):
    """upper bound of log(4 sin(y/2)) + log B^2 - lam y over y in [ya, yb]; None if infeasible (B^2 > 4) or -inf"""
    y = iv(ya, yb)
    b2 = B2(c, x, y)
    if bool(b2 > 4):
        return 'inf'
    l1 = lup(4 * (arb(yb) / 2).sin())             # increasing on [0, pi]
    l2 = lup(b2)
    s = addup(l1, l2)
    if s is None:
        return None
    return (s - LAM * arb(ya)).upper()


def H_sup(c, x, ranges, K):
    """max over the union of y-ranges (list of (a, b) floats), each cut into pieces of width <= (range/K)"""
    best = None
    for a, b in ranges:
        if b <= a:
            continue
        for pa, pb in pieces(a, b, K):
            v = H_piece(c, x, pa, pb)
            if v == 'inf':
                continue
            best = maxup(best, v) if v is not None else best
    return best


def R_sup(c, x, xp):
    """('infeasible', None) or (False, upper bound of log c^2 + log A50^2 + log A61^2 + log B51^2 - 2 lam (x + xp))"""
    a50, a61, b51 = A2(c, x), A2(c, xp), B51sq(c, x, xp)
    amin2 = arb(AMIN) ** 2
    if bool(a50 > 4) or bool(a61 > 4) or bool(b51 > 4) or bool(a50 < amin2) or bool(a61 < amin2):
        return True, None
    s = addup(lup(c * c), lup(a50), lup(a61), lup(b51))
    if s is None:
        return False, None
    return False, (s - 2 * LAM * (arb(x.lower()) + arb(xp.lower()))).upper()


def end_value_ok(b, K=64, depth=0, maxdepth=6, ranges=((YMIN, YTOP),), ranges2=None):
    """b = (c0,c1,x0,x1,p0,p1).  H(c,x) over 'ranges', H(c,xp) over 'ranges2' (default = ranges)."""
    ranges2 = ranges if ranges2 is None else ranges2
    c0, c1, x0, x1, p0, p1 = b
    c, x, xp = iv(c0, c1), iv(x0, x1), iv(p0, p1)
    inf, R = R_sup(c, x, xp)
    if inf or R is None:
        return True
    for KK in (K, 4 * K):
        Hx = H_sup(c, x, ranges, KK)
        Hp = H_sup(c, xp, ranges2, KK)
        if Hx is None or Hp is None:
            return True
        if bool((Hx + Hp + R) < C0):
            return True
    if depth >= maxdepth:
        return False
    k = max(range(3), key=lambda i: b[2 * i + 1] - b[2 * i])
    m = 0.5 * (b[2 * k] + b[2 * k + 1])
    lo_ = list(b); hi_ = list(b); lo_[2 * k + 1] = m; hi_[2 * k] = m
    return (end_value_ok(lo_, K, depth + 1, maxdepth, ranges, ranges2) and
            end_value_ok(hi_, K, depth + 1, maxdepth, ranges, ranges2))


def end_infeasible_ok(b, depth=0):
    c0, c1, x0, x1, p0, p1 = b
    inf, R = R_sup(iv(c0, c1), iv(x0, x1), iv(p0, p1))
    if inf:
        return True
    return end_value_ok(b)


# local region (fixed by the certificate): c >= 2 - 0.2, g6, g0 in g +- 0.15, private-angle window g +- 0.2
GF = math.pi / 7
WIN = (GF - 0.2, GF + 0.2)             # floats; the mono region uses exactly these endpoints
LOC_C, LOC_A = 2 - 0.2, 0.15


def dUdc(c, g5, g6, g0, g1):
    """ball enclosure of dU/dc (U = log c^2 + log A50^2 + log A61^2 + log B40^2 + log B51^2 + log B62^2 + ...)"""
    a50, a61 = A2(c, g6), A2(c, g0)
    b40, b62 = B2(c, g6, g5), B2(c, g0, g1)
    b51 = B51sq(c, g6, g0)
    t = 2 / c
    t += (2 * c - 4 * g6.cos()) / a50
    t += (2 * c - 4 * g0.cos()) / a61
    t += (2 * c - 8 * (g6 + g5 / 2).sin() * (g5 / 2).sin()) / b40
    t += (2 * c - 8 * (g0 + g1 / 2).sin() * (g1 / 2).sin()) / b62
    t += (2 * c - 4 * g6.cos() - 4 * g0.cos()) / b51
    return t


def prove_mono(box, depth=0, maxdepth=30, cnt=None):
    """dU/dc > 0 on the 5-box (c, g5, g6, g0, g1); adaptive bisection (largest relative width)"""
    balls = [iv(box[2 * k], box[2 * k + 1]) for k in range(5)]
    v = dUdc(*balls)
    if bool(v > 0):
        if cnt is not None:
            cnt[0] += 1
        return True
    if depth >= maxdepth:
        return False
    w = [box[2 * k + 1] - box[2 * k] for k in range(5)]
    k = max(range(5), key=lambda i: w[i] * (4 if i == 0 else 1))
    m = 0.5 * (box[2 * k] + box[2 * k + 1])
    lo_ = list(box); hi_ = list(box); lo_[2 * k + 1] = m; hi_[2 * k] = m
    return prove_mono(lo_, depth + 1, maxdepth, cnt) and prove_mono(hi_, depth + 1, maxdepth, cnt)


def end_local_ok(b, mono_region_ok):
    c0, c1, x0, x1, p0, p1 = b
    inside = (c0 >= LOC_C and c1 <= 2.0 and x0 >= GF - LOC_A and x1 <= GF + LOC_A and p0 >= GF - LOC_A and p1 <= GF + LOC_A)
    if not (inside and mono_region_ok):
        return False
    out = ((YMIN, WIN[0]), (WIN[1], YTOP))
    full = ((YMIN, YTOP),)
    o1 = end_value_ok(b, ranges=out, ranges2=full)       # g5 outside the window, g1 anywhere
    o2 = end_value_ok(b, ranges=full, ranges2=out)       # g1 outside the window, g5 anywhere
    return o1 and o2


def check_end_leaf(L, mono_region_ok):
    if not finite_leaf(L):
        return False
    kind, b = L[0], L[1:]
    if kind == 'sym':
        return b[2] > b[5]                 # g6 > g0 on the whole box; the reduced inequality is symmetric
    if kind == 'infeasible':
        return end_infeasible_ok(b)
    if kind == 'value':
        return end_value_ok(b)
    if kind == 'local':
        return end_local_ok(b, mono_region_ok)
    return False
