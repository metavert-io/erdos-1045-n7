# Determinant envelope (weighted 2x2 Hadamard bound):
#   Delta <= Delta(A) * [ min_{alpha>0, c} max_{z in dL_A} |p_A(z)|^2 (alpha + |z-c|^2/alpha) ]^2
# for 5 anchors A and the two remaining points anywhere in L_A = cap_{a in A} D(a, 2).
import numpy as np, math
from scipy.optimize import minimize
from itertools import combinations
LOGK = 7*math.log(7) - 42*math.log(math.cos(math.pi/14))

def lens_boundary(A, ngrid=3000, tol=1e-12):
    A = np.asarray(A, complex)
    phi = np.linspace(0, 2*np.pi, ngrid, endpoint=False)
    pts = []
    for a in A:
        z = a + 2*np.exp(1j*phi)
        ok = (np.abs(z[:, None] - A[None, :]) <= 2 + tol).all(1)
        pts.append(z[ok])
    return np.concatenate(pts) if pts else np.array([], complex)

def logDeltaA(A):
    v = [abs(a-b)**2 for a, b in combinations(A, 2)]
    return -np.inf if min(v) <= 0 else sum(math.log(t) for t in v)

def envelope(A, ngrid=3000, pts=None, split_variant=False):
    A = np.asarray(A, complex)
    z = lens_boundary(A, ngrid) if pts is None else pts
    if len(z) == 0 or logDeltaA(A) == -np.inf:
        return -np.inf, None
    p2 = np.abs(np.prod(z[:, None] - A[None, :], axis=1))**2
    c0 = z.mean()
    if split_variant:
        def obj(v):
            c = v[0] + 1j*v[1]
            return math.log(p2.max()) + math.log((np.abs(z - c)**2*p2).max()) + math.log(4)
        r = minimize(obj, [c0.real, c0.imag], method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 4000})
        return logDeltaA(A) + r.fun, r.x
    def obj(v):
        a = math.exp(v[0]); c = v[1] + 1j*v[2]
        return (a*p2 + np.abs(z - c)**2*p2/a).max()
    a0 = math.sqrt((np.abs(z - c0)**2*p2).max()/p2.max())
    best = None
    for start in ([math.log(a0), c0.real, c0.imag], [math.log(a0)+0.3, c0.real+0.05, c0.imag], [math.log(a0)-0.3, c0.real-0.05, c0.imag]):
        r = minimize(obj, start, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-14, 'maxiter': 6000})
        if best is None or r.fun < best.fun:
            best = r
    return logDeltaA(A) + 2*math.log(best.fun), best.x
