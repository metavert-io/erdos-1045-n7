# arb (rectangle arithmetic) re-verification of the degree-4 envelope certificate, with independent arc localisation.
import sys, json, math
import numpy as np
from flint import arb
sys.path.insert(0, '.')
from verify_arb import iv, logup, CR, cos_iv, sin_iv, PI
from verify_peelmv import localise, outside, e2
from fractions import Fraction as Fr
LOGK = 7 * arb(7).log() - 42 * (PI / 14).cos().log()
def leaf(b, al, cr, ci, K=96):
    if not all(math.isfinite(x) for x in list(b) + [al, cr, ci]) or not al > 0:
        return False                                 # malformed leaf or witness
    ts = [iv(b[0], b[1]), iv(b[2], b[3]), iv(b[4], b[5])]
    A = [CR(arb(0), arb(0)), CR(arb(2), arb(0))] + [CR(2 * cos_iv(t), 2 * sin_iv(t)) for t in ts]
    tc = [0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3]), 0.5 * (b[4] + b[5])]
    Ac = [0j, 2 + 0j] + [2 * np.exp(1j * t) for t in tc]
    tt = [arb(0)] + ts
    lD = 4 * arb(4).log()
    for j in range(4):
        for k in range(j + 1, 4):
            v = logup(16 * sin_iv((tt[k] - tt[j]) / 2) ** 2)
            if v is None:
                return True
            lD = lD + v
    alpha = arb(al); c = CR(arb(cr), arb(ci))
    widen = 0.03 + 4 * max(b[1] - b[0], b[3] - b[2], b[5] - b[4])
    mx = None
    for own in range(5):
        u = A[own]; rel = [A[j] - u for j in range(5) if j != own]
        relc = [Ac[j] - Ac[own] for j in range(5) if j != own]
        win = localise(rel, relc, widen)
        if win == 'empty':
            continue
        lo, hi = win
        for k in range(K):
            w = e2(iv(lo + (hi - lo) * k / K, hi if k == K - 1 else lo + (hi - lo) * (k + 1) / K))
            if outside(w, rel):
                continue
            p2 = arb(4)
            for r in rel:
                p2 = p2 * (w - r).abs2()
            f = alpha * p2 + (w + u - c).abs2() * p2 / alpha
            up = f.upper()
            mx = up if mx is None or bool(up > mx) else mx
    if mx is None:
        return True
    return bool(lD + 2 * mx.log() < LOGK)
def leaf_split(b, al, cr, ci, depth):
    if leaf(b, al, cr, ci):
        return True
    if depth == 0:
        return False
    k = max(range(3), key=lambda i: b[2 * i + 1] - b[2 * i]); m = 0.5 * (b[2 * k] + b[2 * k + 1])
    lo_ = list(b); hi_ = list(b); lo_[2 * k + 1] = m; hi_[2 * k] = m
    return leaf_split(lo_, al, cr, ci, depth - 1) and leaf_split(hi_, al, cr, ci, depth - 1)
if __name__ == '__main__':
    C = json.load(open('cert_deg4.json')); a = int(sys.argv[1]) if len(sys.argv) > 1 else 0; z = int(sys.argv[2]) if len(sys.argv) > 2 else None
    bad = []; V = Fr(0)
    for L in C['leaves'][a:z]:
        b = L[1:7]; V += (Fr(b[1]) - Fr(b[0])) * (Fr(b[3]) - Fr(b[2])) * (Fr(b[5]) - Fr(b[4]))
        if L[0] == 'order':
            if not (b[0] > b[3] or b[2] > b[5]): bad.append(L[:7])
            continue
        if not leaf_split(b, L[7], L[8], L[9], 6):
            bad.append(L[:7])
    print(json.dumps(dict(leaves=len(C['leaves'][a:z]), failures=len(bad), first=bad[:3],
                          volume_equal=(V == Fr(C['T']) ** 3) if a == 0 and z is None else None)))
