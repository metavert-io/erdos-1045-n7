# Numerical check of the path identity (note, section 8)
#   log Delta = 6 log 4 + sum_{j=1}^{4} phi(g_j, g_{j+1}) + U(c; g5, g6, g0, g1)
# with the closed forms for U from the note, on random valid configurations whose diameter graph contains P7.
import math, cmath, random
from itertools import combinations
def phi(x, y):
    return math.log(4*math.sin(x/2)) + math.log(4*math.sin(y/2)) + math.log(4*(3 - 2*math.cos(x) - 2*math.cos(y) + 2*math.cos(x+y)))
def U(c, g5, g6, g0, g1):
    s5, s1 = math.sin(g5/2), math.sin(g1/2)
    B40 = (4*s5 - c)**2 + 8*c*s5*(1 - math.sin(g6 + g5/2))
    B62 = (4*s1 - c)**2 + 8*c*s1*(1 - math.sin(g0 + g1/2))
    A50 = (2 - c)**2 + 8*c*math.sin(g6/2)**2
    A61 = (2 - c)**2 + 8*c*math.sin(g0/2)**2
    s, d = (g6 + g0)/2, (g6 - g0)/2
    B51 = (4*math.cos(s) - c*math.cos(d))**2 + (c*math.sin(d))**2
    return (math.log(4*s1) + math.log(4*s5) + math.log(c*c) + math.log(A50) + math.log(A61) + math.log(B40)
            + math.log(B51) + math.log(B62))
def angle_at(p, a, b):
    u, v = a - p, b - p
    return abs(cmath.phase(v/u))
def convex_position(P):
    # all points are vertices of the convex hull (strict)
    n = len(P)
    for i in range(n):
        # point i is not in the convex hull of others: check via angular gap > pi seen from i
        angs = sorted(cmath.phase(P[j]-P[i]) for j in range(n) if j != i)
        gaps = [angs[k+1]-angs[k] for k in range(len(angs)-1)] + [angs[0] + 2*math.pi - angs[-1]]
        if max(gaps) <= math.pi + 1e-12: return False
    return True
rng = random.Random(7); n_ok = 0; maxerr = 0; gsum_err = 0
g = math.pi/7
while n_ok < 2000:
    gam = [g + rng.uniform(-0.25, 0.25) for _ in range(5)]      # g1..g5
    P = [0j]; d = 0.0
    P.append(2*cmath.exp(1j*d))
    for k in range(1, 6):
        d += math.pi - gam[k-1]; P.append(P[-1] + 2*cmath.exp(1j*d))
    D = [abs(P[i]-P[j]) for i, j in combinations(range(7), 2)]
    if max(D) > 2 + 1e-12 or not convex_position(P): continue
    c = abs(P[6] - P[0])
    if c < 0.9638: continue
    g6, g0 = angle_at(P[6], P[5], P[0]), angle_at(P[0], P[6], P[1])
    direct = sum(math.log(x*x) for x in D)
    formula = 6*math.log(4) + sum(phi(gam[j], gam[j+1]) for j in range(4)) + U(c, gam[4], g6, g0, gam[0])
    maxerr = max(maxerr, abs(direct - formula)); gsum_err = max(gsum_err, abs(sum(gam) + g6 + g0 - math.pi))
    n_ok += 1
print('valid configurations', n_ok, ' max |direct - formula| = %.2e' % maxerr, ' max |sum of 7 vertex angles - pi| = %.2e' % gsum_err)
