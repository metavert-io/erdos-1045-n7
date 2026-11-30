# Vectorised interval arithmetic on numpy arrays with outward widening (nextafter after every operation,
# several ulps for transcendental functions). Used for the search and certificate generation; every final
# leaf is re-checked with arb ball arithmetic (python-flint) in a separate pass.
import numpy as np, math

UL = np.inf


def _dn(x, k=1):
    for _ in range(k):
        x = np.nextafter(x, -UL)
    return x


def _up(x, k=1):
    for _ in range(k):
        x = np.nextafter(x, UL)
    return x


class I:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        lo = np.asarray(lo, float)
        self.lo = lo
        self.hi = lo if hi is None else np.asarray(hi, float)

    @staticmethod
    def c(x):
        """exact constant (python float assumed exact) or (lo, hi)"""
        return I(x, x)

    def __add__(s, o):
        o = o if isinstance(o, I) else I(o, o)
        return I(_dn(s.lo + o.lo), _up(s.hi + o.hi))
    __radd__ = __add__

    def __neg__(s):
        return I(-s.hi, -s.lo)

    def __sub__(s, o):
        o = o if isinstance(o, I) else I(o, o)
        return I(_dn(s.lo - o.hi), _up(s.hi - o.lo))

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o, o)
        p = np.stack([s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi])
        return I(_dn(np.nanmin(p, 0)), _up(np.nanmax(p, 0)))
    __rmul__ = __mul__

    def sq(s):
        a, b = s.lo * s.lo, s.hi * s.hi
        lo = np.where((s.lo <= 0) & (s.hi >= 0), 0.0, np.minimum(a, b))
        return I(_dn(lo), _up(np.maximum(a, b)))

    def recip(s):
        """requires lo > 0 or hi < 0"""
        return I(_dn(1.0 / s.hi), _up(1.0 / s.lo))

    def __truediv__(s, o):
        o = o if isinstance(o, I) else I(o, o)
        return s * o.recip()

    def sqrt(s):
        return I(_dn(np.sqrt(np.maximum(s.lo, 0.0)), 2), _up(np.sqrt(np.maximum(s.hi, 0.0)), 2))

    def log(s):
        """log of the positive part; lo <= 0 gives -inf lower bound"""
        with np.errstate(divide='ignore', invalid='ignore'):
            lo = np.where(s.lo > 0, _dn(np.log(np.where(s.lo > 0, s.lo, 1.0)), 4), -np.inf)
            hi = np.where(s.hi > 0, _up(np.log(np.where(s.hi > 0, s.hi, 1.0)), 4), -np.inf)
        return I(lo, hi)

    def cos(s):
        lo, hi = s.lo, s.hi
        cl, ch = np.cos(lo), np.cos(hi)
        mn, mx = np.minimum(cl, ch), np.maximum(cl, ch)
        k_max = np.ceil(lo / (2 * np.pi)) * 2 * np.pi
        mx = np.where(k_max <= hi, 1.0, mx)
        k_min = np.ceil((lo - np.pi) / (2 * np.pi)) * 2 * np.pi + np.pi
        mn = np.where(k_min <= hi, -1.0, mn)
        wide = (hi - lo) >= 2 * np.pi
        mn = np.where(wide, -1.0, mn); mx = np.where(wide, 1.0, mx)
        return I(np.maximum(_dn(mn, 4), -1.0), np.minimum(_up(mx, 4), 1.0))

    def sin(s):
        # sin(x) = cos(x - pi/2); the float shift is widened by 4e-15 (covers pi/2's representation error and the
        # rounding of the subtraction for |x| < 8)
        return I(s.lo - math.pi / 2 - 4e-15, s.hi - math.pi / 2 + 4e-15).cos()

    def __getitem__(s, k):
        return I(s.lo[k], s.hi[k])

    def sup(s):
        return s.hi

    def inf(s):
        return s.lo


class CI:
    """complex interval as a rectangle"""
    __slots__ = ('re', 'im')

    def __init__(s, re, im):
        s.re, s.im = re, im

    def __add__(s, o):
        return CI(s.re + o.re, s.im + o.im)

    def __sub__(s, o):
        return CI(s.re - o.re, s.im - o.im)

    def __mul__(s, o):
        return CI(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)

    def abs2(s):
        return s.re.sq() + s.im.sq()

    @staticmethod
    def expi(t, r=2.0):
        """r e^{i t} for an interval t"""
        return CI(t.cos() * r, t.sin() * r)
