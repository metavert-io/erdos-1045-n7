# Driver for the independent verifier.  usage: run_av.py <cert> [workers]  (run in the folder with the certificates)
#   cert in tp2d, end3d, deg4, T1, T2, T4, T5
# Prints one JSON line: leaves, failures (with the first few failing leaves), tiling result, volume.
import sys, json, gzip, math, time
from multiprocessing import Pool
from fractions import Fraction as Fr
import av
from av import tiling, volume
import av_tp_end as TE
import av_deg4_peel as DP

T = 1.0472
DOMAINS = {
    'tp2d': (0.0, T, 0.0, T),
    'end3d': (0.9638, 2.0, 0.0, math.pi / 2, 0.0, math.pi / 2),
    'deg4': (0.0, T, 0.0, T, 0.0, T),
}
OCTANT = {'T1': (1, -1, 1), 'T2': (-1, 1, -1), 'T4': (1, 1, 1), 'T5': (-1, -1, -1)}
FILES = {'tp2d': 'cert_tp2d.json.gz', 'end3d': 'cert_end3d.json.gz', 'deg4': 'cert_deg4.json.gz',
         'T1': 'cert_peelmv_T1.json.gz', 'T2': 'cert_peelmv_T2.json.gz', 'T4': 'cert_peelmv_T4.json.gz',
         'T5': 'cert_peelmv_T5.json.gz'}

STATE = {}


def init(name, extra):
    STATE['name'] = name
    STATE['extra'] = extra
    if name in OCTANT:
        STATE['P'] = DP.PeelFamily(name)


def work(args):
    i, leaf = args
    name = STATE['name']
    try:
        if name == 'tp2d':
            ok = TE.check_tp_leaf(leaf, STATE['extra']['B0'], {})
        elif name == 'end3d':
            ok = TE.check_end_leaf(leaf, STATE['extra']['mono'])
        elif name == 'deg4':
            ok = DP.check_deg4_leaf(leaf)
        else:
            ok = DP.check_peel_leaf(STATE['P'], leaf)
    except Exception as e:          # any exception counts as a failure
        return i, False, repr(e)
    return i, bool(ok), ''


def box_of(name, leaf):
    if name in ('tp2d', 'end3d', 'deg4'):
        return leaf[1:1 + (4 if name == 'tp2d' else 6)]
    return leaf[0:6]


def main():
    name = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    t0 = time.time()
    C = json.load(gzip.open(FILES[name]))
    leaves = C['leaves']
    extra = {}
    report = dict(cert=name, leaves=len(leaves))
    if name == 'tp2d':
        gf = math.pi / 7
        B0 = (gf - 0.08, gf + 0.08)
        assert C['local_halfwidth'] == 0.08
        extra['B0'] = B0
        # concavity of phi on B0 (strict), and (g, g) strictly inside B0
        n = TE.prove_pd(B0[0], B0[1], B0[0], B0[1])
        report['pd_on_B0_subboxes'] = n
        report['g_inside_B0'] = bool(av.G > B0[0]) and bool(av.G < B0[1])
        if n is None or not report['g_inside_B0']:
            report['B0_ok'] = False
            extra['B0'] = None                      # then every local leaf counts as a failure
        else:
            report['B0_ok'] = True
    if name == 'end3d':
        assert C['CMIN'] == 0.9638 and C['AMIN'] == 0.2086 and C['local'] == [0.2, 0.15, 0.2]
        gf = math.pi / 7
        region = [TE.LOC_C, 2.0, TE.WIN[0], TE.WIN[1], gf - TE.LOC_A, gf + TE.LOC_A, gf - TE.LOC_A, gf + TE.LOC_A,
                  TE.WIN[0], TE.WIN[1]]
        cnt = [0]
        mono = TE.prove_mono(region, cnt=cnt)
        report['mono_region'] = region
        report['mono_ok'] = mono
        report['mono_subboxes'] = cnt[0]
        report['window_inside_(0,pi/3]'] = TE.WIN[0] > 0 and bool(av.arb(TE.WIN[1]) < av.PI / 3) and bool(av.arb(gf + TE.LOC_A) < av.PI / 3)
        extra['mono'] = mono and report['window_inside_(0,pi/3]']
    if name in OCTANT:
        assert C['margin'] == 0.01 and C['c_relative_to_u1'] is True
        sg = OCTANT[name]
        dom = []
        for s in sg:
            dom += [0.0, T] if s > 0 else [-T, 0.0]
        DOMAINS[name] = tuple(dom)
        assert C['orthant'] == ','.join(str(s) for s in sg), (C['orthant'], sg)
        report['octant'] = sg
        report['symswap'] = C.get('symswap')
    boxes = [box_of(name, L) for L in leaves]
    ok_t, msg = tiling(DOMAINS[name], boxes)
    report['tiling'] = msg if ok_t else 'FAIL: ' + msg
    vol = volume(boxes)
    dv = Fr(1)
    D = DOMAINS[name]
    for k in range(len(D) // 2):
        dv *= Fr(D[2 * k + 1]) - Fr(D[2 * k])
    report['volume_equals_domain'] = (vol == dv)
    fails = []
    with Pool(workers, initializer=init, initargs=(name, extra)) as pool:
        for i, ok, err in pool.imap_unordered(work, list(enumerate(leaves)), chunksize=64):
            if not ok:
                fails.append((i, err))
    fails.sort()
    report['failures'] = len(fails)
    report['first_failures'] = [(i, leaves[i], e) for i, e in fails[:5]]
    report['seconds'] = round(time.time() - t0, 1)
    print(json.dumps(report), flush=True)


if __name__ == '__main__':
    main()
