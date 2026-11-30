# Cover of the degree-4 envelope lemma: for every fan v=0, a_k = 2e^{i t_k}, 0 = t1 <= t2 <= t3 <= t4 <= pi/3,
#   log E(A) = log Delta(A) + 2 log max_{dL_A} [alpha |p|^2 + |w-c|^2 |p|^2 / alpha]  <  log K.
import sys, numpy as np, math, time, json
sys.path.insert(0, '.')
from iv import I, CI
from arcs import arc_bound, bcast
from env import envelope, lens_boundary
LOGK = 7*math.log(7) - 42*math.log(math.cos(math.pi/14))
T = 1.0472   # > pi/3
LEAVES = []
def anchors_of(l, u):
    nb = len(l)
    zero = I(np.zeros(nb), np.zeros(nb)); two = I(np.full(nb, 2.0), np.full(nb, 2.0))
    A = [CI(zero, zero), CI(two, zero)]
    for k in range(3):
        t = I(l[:, k], u[:, k]); A.append(CI(t.cos()*2.0, t.sin()*2.0))
    return A
def logDA_hi(l, u):
    nb = len(l); tot = np.full(nb, 4*math.log(4.0))
    ts = [I(np.zeros(nb), np.zeros(nb))] + [I(l[:, k], u[:, k]) for k in range(3)]
    for j in range(4):
        for k in range(j+1, 4):
            d = ts[k] - ts[j]
            s = (d*0.5).sin()
            tot = tot + (s.sq()*16.0).log().hi
    return tot
def witness(lc):
    th = np.r_[0.0, lc]; A = np.r_[0j, 2*np.exp(1j*th)]
    val, x = envelope(A, 1500)
    if x is None: return 1.0, 0.0, 0.0
    return math.exp(x[0]), x[1], x[2]
def bound(l, u, wit, K=256):
    nb = len(l)
    A = anchors_of(l, u)
    al = np.array([w[0] for w in wit]); cr = np.array([w[1] for w in wit]); ci = np.array([w[2] for w in wit])
    def fvals(w, own):
        Kc = w.re.lo.shape[1]
        p2 = I(np.full(w.re.lo.shape, 4.0), np.full(w.re.lo.shape, 4.0))
        for j, a in enumerate(A):
            if j == own: continue
            p2 = p2 * CI(w.re - bcast(a.re, Kc), w.im - bcast(a.im, Kc)).abs2()
        c = CI(I(np.repeat(cr[:, None], Kc, 1)), I(np.repeat(ci[:, None], Kc, 1)))
        wc = CI(w.re - c.re, w.im - c.im).abs2()
        aI = I(np.repeat(al[:, None], Kc, 1))
        return p2*aI + wc*p2*aI.recip()
    mx = np.full(nb, -np.inf)
    for own in range(5):
        mx = np.maximum(mx, arc_bound(A[own], A, own, fvals, K))
    with np.errstate(divide='ignore', invalid='ignore'):
        return logDA_hi(l, u) + 2*np.log(np.nextafter(mx, np.inf))
def run(maxboxes=200000):
    t0 = time.time()
    lo = np.array([[0.0, 0.0, 0.0]]); hi = np.array([[T, T, T]])
    st = dict(order=0, certified=0, splits=0); worst = -np.inf
    while len(lo):
        B = min(len(lo), 256); l, u = lo[:B], hi[:B]; lo, hi = lo[B:], hi[B:]
        order = (l[:, 0] > u[:, 1]) | (l[:, 1] > u[:, 2])
        idx = np.where(~order)[0]
        ok = np.zeros(B, bool)
        if len(idx):
            wit = [witness(0.5*(l[i] + u[i])) for i in idx]
            b = bound(l[idx], u[idx], wit)
            ok[idx] = b < LOGK - 0.01
            if ok[idx].any(): worst = max(worst, b[ok[idx]].max())
        st['order'] += int(order.sum()); st['certified'] += int(ok.sum())
        for i in np.where(order)[0]: LEAVES.append(['order'] + [float(v) for v in (l[i, 0], u[i, 0], l[i, 1], u[i, 1], l[i, 2], u[i, 2])])
        for j, i in enumerate(idx):
            if ok[i]: LEAVES.append(['env'] + [float(v) for v in (l[i, 0], u[i, 0], l[i, 1], u[i, 1], l[i, 2], u[i, 2])] + [float(x) for x in wit[j]])
        r = ~order & ~ok
        if r.any():
            l, u = l[r], u[r]
            k = np.argmax(u - l, axis=1); m = 0.5*(l[np.arange(len(l)), k] + u[np.arange(len(l)), k])
            l2, u2 = l.copy(), u.copy(); u[np.arange(len(l)), k] = m; l2[np.arange(len(l)), k] = m
            lo = np.vstack([l, l2, lo]); hi = np.vstack([u, u2, hi]); st['splits'] += len(l)
            if st['splits'] > maxboxes: st['unresolved'] = len(lo); break
    st['leaves'] = st['order'] + st['certified']; st['worst_certified_bound'] = round(float(worst), 4); st['seconds'] = round(time.time() - t0, 1)
    print(json.dumps(st), flush=True)
    json.dump({'lemma': 'degree-4 envelope', 'T': T, 'K': 256, 'leaves': LEAVES}, open('cert_deg4.json', 'w'))
run()
