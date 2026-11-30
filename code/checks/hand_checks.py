# Rigorous checks of the hand steps (Arb ball arithmetic): Lemmas 1-3 of the note and the triangle identity.
from flint import arb, acb, ctx
import itertools, random, math
ctx.prec = 120
PI = arb.pi()
LOGK = 7*arb(7).log() - 42*(PI/14).cos().log()
print('log K =', LOGK)
# ---- Reinhardt stability constants
a = 4*(PI/14).sin(); b = 8*(PI/14).sin()*(PI/7).cos()
S0 = 14*(2*a/b).log()
print('a* =', a, ' b* =', b, ' b*/(2a*) - cos(pi/7) =', b/(2*a) - (PI/7).cos())
print('S0 = 14 log(2a*/b*) =', S0, ' = -14 log cos(pi/7):', S0 + 14*(PI/7).cos().log())
cmin = 2*(-S0/2).exp()
print('long-diagonal bound 2 e^{-S0/2} = 2 cos^7(pi/7) =', cmin, '  0.9638 < it:', bool(arb(0.9638) < cmin))
# side bound: g(u) = 2 log u + 12 log((7-u)/6) increasing on (0,1); root of g(u) = -S0, t* = a* u*
def gfun(u): return 2*u.log() + 12*((7-u)/6).log() + S0
lo, hi = arb(0.1), arb(1.0)
for _ in range(80):
    m = (lo+hi)/2
    if bool(gfun(m) < 0): lo = m
    else: hi = m
tstar_lo = (a*lo)
print('side bound: u* in [%s, %s], t* = a* u* >= %s ; 0.2086 < t*: %s' % (lo.mid(), hi.mid(), tstar_lo.lower(), bool(arb(0.2086) < tstar_lo)))
print('   check g(0.2086/a*) < 0 (so sides < 0.2086 are excluded):', bool(gfun(arb(0.2086)/a) < 0))
# ---- Schur / Fekete constant for 5 points on [-1,1]
s = (arb(3)/7).sqrt()
pts = [arb(-1), -s, arb(0), s, arb(1)]
V = arb(1)
for i in range(5):
    for j in range(i+1, 5):
        V *= (pts[i]-pts[j])**2
print('Fekete 5-point product of squared differences:', V, ' 110592/7^7 =', arb(110592)/arb(7)**7)
deg5 = 11*arb(4).log() + 20*(PI/3).log() + (arb(110592)/arb(7)**7).log()
print('degree>=5 bound 11 log 4 + 20 log(pi/3) + log M5 =', deg5, ' margin', LOGK - deg5)
# chord <= (pi/3)|x_i - x_j| check: 4 sin(|t|/2) <= 2|t| and t = (pi/6) x
# numerical sanity: random search for max of prod (x_i-x_j)^2 on [-1,1]^5
rng = random.Random(0); best = 0
def prodsq(x):
    p = 1.0
    for i in range(5):
        for j in range(i+1,5): p *= (x[i]-x[j])**2
    return p
for _ in range(20000):
    x = [rng.uniform(-1,1) for _ in range(5)]
    step = 0.3
    v = prodsq(x)
    for it in range(200):
        y = [min(1,max(-1,xi + rng.gauss(0,step))) for xi in x]
        w = prodsq(y)
        if w > v: x, v = y, w
        else: step *= 0.97
    best = max(best, v)
    if _ > 300: break
print('random-search max of prod (x_i-x_j)^2 on [-1,1]^5 ~', best, '(<= 0.1342883 expected)')
# ---- Triangle (Hadamard) bound: m_k = max over the Reuleaux triangle boundary of |z^k (z^3 - R^3)|
R = 2/arb(3).sqrt()
def mk_upper(k, N=4000):
    # one arc (centre R, radius 2, tau in [5pi/6, pi]) suffices by the 3-fold rotation and mirror symmetry
    best = None
    t0, t1 = 5*PI/6, PI
    for i in range(N):
        ta = t0 + (t1-t0)*i/N; tb = t0 + (t1-t0)*(i+1)/N
        tau = ta.union(tb)
        z = R + 2*acb(tau.cos(), tau.sin())
        val = abs(z)**k * abs(z**3 - R**3)
        u = val.upper()
        best = u if best is None or bool(u > best) else best
    return best
ms = [mk_upper(k) for k in range(4)]
print('m_k upper bounds:', [str(m) for m in ms])
tri = (arb(64)*256).log() + 2*sum((m.log() for m in ms), arb(0))
print('triangle bound log(64*256) + 2 sum log m_k <=', tri, ' margin', LOGK - tri)
# the identity Delta = 64 |det[B_i^k (B_i^3 - R^3)]|^2 on a random configuration
import cmath
Rf = 2/math.sqrt(3); A = [Rf*cmath.exp(2j*math.pi*j/3) for j in range(3)]
Bs = [complex(rng.uniform(-0.3,0.3), rng.uniform(-0.3,0.3)) for _ in range(4)]
import numpy as np
M = np.array([[Bi**k*(Bi**3 - Rf**3) for k in range(4)] for Bi in Bs])
pts_all = A + Bs
D = 1.0
for i in range(7):
    for j in range(i+1,7): D *= abs(pts_all[i]-pts_all[j])**2
print('identity check: Delta / (64 |det M|^2) =', D/(64*abs(np.linalg.det(M))**2))
