# Independent verifier for the Erdos #1045 (n = 7) box certificates.
# Written separately from the mathematical statements; it shares no code with the search (code/certify) or with
# the verifiers there.  All bounds use arb ball arithmetic (python-flint), which rounds outward.
#
# Conventions (see the note):
#   g = pi/7, K = 7^7 sec^42(pi/14), LOGK = log K.
#   phi(x, y) = log(4 sin(x/2)) + log(4 sin(y/2)) + log(4 q(x, y)),  q = 3 - 2cos x - 2cos y + 2cos(x+y).
#   lam = d/dx phi(g, g).
import math
from fractions import Fraction as Fr
from flint import arb, acb, ctx

ctx.prec = 96
PI = arb.pi()
G = PI / 7
LOGK = 7 * arb(7).log() - 42 * (PI / 14).cos().log()
LOG4 = arb(4).log()
PI3_UP = (PI / 3).upper()


def iv(lo, hi):
    lo = float(lo); hi = float(hi)
    if not lo <= hi:
        raise ValueError('bad interval %r %r' % (lo, hi))
    return arb(lo).union(arb(hi))


def lup(v):
    """upper bound (exact arb point) of log over the ball v; None means -infinity (v <= 0).
    A NaN ball raises (counted as a failure); an unbounded ball gives +inf (the check then fails)."""
    if v.is_nan():
        raise ValueError('NaN in a bound')
    u = v.upper()
    if u.is_nan():
        raise ValueError('NaN in a bound')
    if not u.is_finite():
        return u
    if not bool(u > 0):
        return None
    return u.log().upper()


KINDS = {'sym', 'value', 'local', 'infeasible', 'order', 'env'}


def finite_leaf(L):
    """a certificate leaf: finite numbers (not booleans) plus at most one known kind tag, first or last"""
    strs = [i for i, v in enumerate(L) if isinstance(v, str)]
    if len(strs) > 1 or (strs and (strs[0] not in (0, len(L) - 1) or L[strs[0]] not in KINDS)):
        return False
    return all(isinstance(v, str) or (isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v))
               for v in L)


def addup(*terms):
    """sum of upper bounds; None (-inf) absorbs"""
    tot = arb(0)
    for t in terms:
        if t is None:
            return None
        tot = tot + t
    return tot.upper()


def certainly_lt(a, b):
    """a, b arb or None(-inf); True iff a < b certainly"""
    if a is None:
        return True
    return bool(a < b)


def maxup(a, b):
    if a is None:
        return b
    if b is None:
        return a
    return a if bool(a > b) else b


# ----------------------------------------------------------------------------------------------------------
# phi and its derivatives
def qfun(x, y):
    return 3 - 2 * x.cos() - 2 * y.cos() + 2 * (x + y).cos()


def phi_ball(x, y):
    return (4 * (x / 2).sin()).log() + (4 * (y / 2).sin()).log() + (4 * qfun(x, y)).log()


def dphi_dx(x, y):
    q = qfun(x, y)
    return (x / 2).cos() / (2 * (x / 2).sin()) + (2 * x.sin() - 2 * (x + y).sin()) / q


PHI0 = phi_ball(G, G)
LAM = dphi_dx(G, G)
E0 = PHI0 - 2 * LAM * G                     # value of phi - lam(x+y) at (g, g)
C0 = LOG4 + 3 * PHI0 - 6 * LAM * G          # end-lemma constant


def check_constants():
    """LOGK = 7 log 4 + 7 phi(g,g) (identity), and lam = d/dy phi(g,g) too."""
    ident = LOGK - (7 * LOG4 + 7 * PHI0)
    q = qfun(G, G)
    dy = (G / 2).cos() / (2 * (G / 2).sin()) + (2 * G.sin() - 2 * (G + G).sin()) / q
    return dict(LOGK=str(LOGK), PHI0=str(PHI0), LAM=str(LAM), C0=str(C0),
                identity_contains_0=bool(ident.contains(0)), identity_rad=float(ident.rad()),
                lam_sym=bool((dy - LAM).contains(0)))


# ----------------------------------------------------------------------------------------------------------
# exact tiling check: leaves (list of tuples of floats lo0,hi0,lo1,hi1,...) tile the box exactly, as a binary
# subdivision tree with float midpoints m = 0.5*(lo+hi).  Returns (ok, message).
def tiling(domain, leaves):
    d = len(domain) // 2
    boxes = [tuple(float(v) for v in L) for L in leaves]
    for b in boxes:
        for k in range(d):
            if not b[2 * k] < b[2 * k + 1]:
                return False, 'degenerate leaf %r' % (b,)
    stack = [(tuple(float(v) for v in domain), list(range(len(boxes))))]
    while stack:
        box, idx = stack.pop()
        if not idx:
            return False, 'gap: no leaf in %r' % (box,)
        if len(idx) == 1 and boxes[idx[0]] == box:
            continue
        # every leaf must lie inside box
        split_done = False
        widths = [box[2 * k + 1] - box[2 * k] for k in range(d)]
        order = sorted(range(d), key=lambda k: -widths[k])
        for k in order:
            m = 0.5 * (box[2 * k] + box[2 * k + 1])
            if not (box[2 * k] < m < box[2 * k + 1]):
                continue
            left, right, ok = [], [], True
            for i in idx:
                b = boxes[i]
                if b[2 * k + 1] <= m and b[2 * k] >= box[2 * k]:
                    left.append(i)
                elif b[2 * k] >= m and b[2 * k + 1] <= box[2 * k + 1]:
                    right.append(i)
                else:
                    ok = False
                    break
            if ok:
                lb = list(box); lb[2 * k + 1] = m
                rb = list(box); rb[2 * k] = m
                stack.append((tuple(lb), left)); stack.append((tuple(rb), right))
                split_done = True
                break
        if not split_done:
            return False, 'no consistent split of %r (%d leaves)' % (box, len(idx))
    return True, 'exact tiling'


def volume(leaves):
    tot = Fr(0)
    for L in leaves:
        v = Fr(1)
        for k in range(len(L) // 2):
            v *= Fr(L[2 * k + 1]) - Fr(L[2 * k])
        tot += v
    return tot


# ----------------------------------------------------------------------------------------------------------
# arcs: w = U + 2 e^{i psi} with |w - a| <= 2 for anchors a; D_a = a - U (acb balls over a parameter box)
def float_arc(Ds):
    """float approximation of the feasible psi-interval at one parameter point (complex floats D_a);
    returns (lo, hi) with lo <= hi, or None if empty"""
    lo, hi, ref = None, None, None
    for d in Ds:
        r = abs(d)
        if r > 4:
            return None
        h = math.acos(min(1.0, r / 4.0))
        c = math.atan2(d.imag, d.real)
        if ref is None:
            ref = c
        c = c + 2 * math.pi * round((ref - c) / (2 * math.pi))
        a, b = c - h, c + h
        lo = a if lo is None else max(lo, a)
        hi = b if hi is None else min(hi, b)
        if lo > hi:
            return None
    return lo, hi


def piece_infeasible(Dballs, psi):
    """True if for every psi in the ball and every parameter in the box some anchor is at distance > 2"""
    e = acb(psi.cos(), psi.sin()) * 2
    for D in Dballs:
        X = e - D
        if bool(X.real * X.real + X.imag * X.imag > 4):
            return True
    return False


def prove_infeasible(Dballs, a, b, depth=0, maxdepth=14):
    """psi in [a, b] (floats) infeasible?"""
    if piece_infeasible(Dballs, iv(a, b)):
        return True
    if depth >= maxdepth:
        return False
    m = 0.5 * (a + b)
    return prove_infeasible(Dballs, a, m, depth + 1, maxdepth) and prove_infeasible(Dballs, m, b, depth + 1, maxdepth)


def arc_candidate(Dballs, Dsamples_list, margin0=2e-3):
    """returns a float interval (lo, hi) (hi - lo <= 7) containing every feasible psi for every parameter in
    the box (rigorously: its complement is proven infeasible), or 'empty' if no psi is feasible."""
    cands = [float_arc(Ds) for Ds in Dsamples_list]
    good = [c for c in cands if c is not None]
    if not good:
        if prove_infeasible(Dballs, 0.0, 7.0):          # 7 > 2 pi: a full turn with overlap
            return 'empty'
        return (0.0, 7.0)
    ref = 0.5 * (good[0][0] + good[0][1])
    los, his = [], []
    for lo, hi in good:
        s = 2 * math.pi * round((ref - 0.5 * (lo + hi)) / (2 * math.pi))
        los.append(lo + s); his.append(hi + s)
    lo, hi = min(los), max(his)
    margin = margin0
    for _ in range(4):
        a, b = lo - margin, hi + margin
        if b - a >= 2 * math.pi - 1e-9:
            break
        if prove_infeasible(Dballs, b, a + 2 * math.pi + 1e-9):   # overlaps [a, b]: no sliver left uncovered
            return (a, b)
        margin *= 4
    return (lo - 3.5, lo + 3.5)                                    # length 7 > 2 pi


# ----------------------------------------------------------------------------------------------------------
# generic piece list for an interval
def pieces(a, b, K):
    pts = [a + (b - a) * k / K for k in range(K + 1)]
    pts[0], pts[-1] = a, b
    return [(pts[k], pts[k + 1]) for k in range(K)]
