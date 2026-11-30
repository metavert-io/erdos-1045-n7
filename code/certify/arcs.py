# Interval upper bounds of envelope functions over circle arcs inside an intersection of discs.
# Boxes are vectorised: every interval array has shape (nb,) for the parameter boxes; arc pieces add a 2nd axis.
# The angular range of the arc is first enclosed (circle-circle intersection angles, interval arithmetic), and only
# that range is cut into K pieces, so short arcs get fine pieces automatically.
import numpy as np, math
from iv import I, CI

TWO_PI = 2 * math.pi


def bcast(x, K):
    """(nb,) interval -> (nb, K)"""
    return I(np.repeat(x.lo[:, None], K, 1), np.repeat(x.hi[:, None], K, 1))


def _angle_enclosure(dx, dy):
    """enclosure [lo, hi] of arg(dx + i dy) over a rectangle not containing 0; returns (lo, hi, ok)"""
    # corner angles; valid when the rectangle does not meet the branch cut region badly: shift by the centre angle
    cx = 0.5 * (dx.lo + dx.hi); cy = 0.5 * (dy.lo + dy.hi)
    ref = np.arctan2(cy, cx)
    angs = []
    for X in (dx.lo, dx.hi):
        for Y in (dy.lo, dy.hi):
            a = np.arctan2(Y, X) - ref
            a = (a + math.pi) % TWO_PI - math.pi
            angs.append(a)
    angs = np.stack(angs)
    contains0 = (dx.lo <= 0) & (dx.hi >= 0) & (dy.lo <= 0) & (dy.hi >= 0)
    lo = ref + angs.min(0) - 1e-12; hi = ref + angs.max(0) + 1e-12
    ok = ~contains0 & ((hi - lo) < math.pi / 2)
    return lo, hi, ok


def arc_range(u, anchors, own):
    """enclosure (lo, hi) of the arc {phi : |u + 2e^{i phi} - a| <= 2 for all a}; full circle when unsure;
    empty (lo > hi) when surely empty."""
    nb = len(u.re.lo)
    LO = np.full(nb, -np.inf); HI = np.full(nb, np.inf); ref = None
    first = True
    for j, a in enumerate(anchors):
        if j == own:
            continue
        dx = a.re - u.re; dy = a.im - u.im
        d2 = dx.sq() + dy.sq()
        dlo = np.sqrt(np.maximum(d2.lo, 0.0)) * (1 - 1e-15)
        alo, ahi, ok = _angle_enclosure(dx, dy)
        half = np.arccos(np.clip(dlo / 4.0, -1.0, 1.0)) + 1e-12           # largest half-width over the box
        ilo, ihi = alo - half, ahi + half
        ok &= (dlo > 1e-9) & (half < math.pi / 2 - 0.2) & ((ahi - alo) < 0.1)   # keeps branch choice unambiguous
        if first:
            ref = np.full(nb, np.nan); first = False
        ref = np.where(np.isnan(ref) & ok, 0.5 * (ilo + ihi), ref)
        # shift interval to be near ref (the centre of the first usable interval of this box)
        sh = np.round((0.5 * (ilo + ihi) - np.where(np.isnan(ref), 0.0, ref)) / TWO_PI) * TWO_PI
        ilo, ihi = ilo - sh, ihi - sh
        LO = np.where(ok, np.maximum(LO, ilo), LO); HI = np.where(ok, np.minimum(HI, ihi), HI)
    full = ~np.isfinite(LO) | ~np.isfinite(HI) | ((HI - LO) > TWO_PI)
    LO = np.where(full, 0.0, LO); HI = np.where(full, TWO_PI, HI)
    return LO, HI


def arc_bound(u, anchors, own, fvals, K=64):
    """
    u: CI (nb,) centre of the circle |w - u| = 2; anchors: list of CI (nb,) (anchors[own] is u itself)
    fvals(w, own): interval (nb, K) of the function at w (CI of shape (nb, K))
    Returns per-box upper bound of f over {w : |w-u| = 2, |w - a| <= 2 for all anchors a} (-inf if surely empty).
    """
    nb = len(u.re.lo)
    LO, HI = arc_range(u, anchors, own)
    empty = LO > HI
    HI2 = np.where(empty, LO, HI)
    fr = np.linspace(0, 1, K + 1)
    PL = LO[:, None] + (HI2 - LO)[:, None] * fr[None, :-1]
    PH = LO[:, None] + (HI2 - LO)[:, None] * fr[None, 1:]
    PL = np.nextafter(PL, -np.inf); PH = np.nextafter(PH, np.inf)
    t = I(PL, PH)
    w = CI(bcast(u.re, K) + t.cos() * 2.0, bcast(u.im, K) + t.sin() * 2.0)
    out = np.zeros((nb, K), bool)
    for j, a in enumerate(anchors):
        if j == own:
            continue
        d = CI(w.re - bcast(a.re, K), w.im - bcast(a.im, K)).abs2()
        out |= d.lo > 4.0
    f = fvals(w, own)
    ub = np.where(out, -np.inf, f.hi)
    ub = np.where(np.isnan(ub), np.inf, ub)
    res = ub.max(1)
    return np.where(empty, -np.inf, res)
