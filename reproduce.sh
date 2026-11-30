#!/usr/bin/env zsh
# Reproduce the verification of the n = 7 case of Erdős Problem #1045 from scratch.
#
#   ./reproduce.sh                SHA-256 check of the certificates, both Arb verifiers on all 97,971 boxes,
#                                 exact tiling checks, and the checks of the hand steps
#   ./reproduce.sh --regenerate   also reruns the certificate search (about 25 CPU-minutes, run in parallel) and
#                                 verifies the regenerated certificates with both verifiers
#
# Environment: PYTHON=<a Python with python-flint, numpy, scipy, networkx> (otherwise a virtual environment is
# created in .venv-repro), JOBS=<worker processes for the independent verifier> (default 6).
# Everything runs under nice -n 10 in a temporary directory.  Exit status 0 means every check passed.
set -eu
export PYTHONDONTWRITEBYTECODE=1
HERE=${0:A:h}
JOBS=${JOBS:-6}
REGEN=0
[[ ${1:-} == --regenerate ]] && REGEN=1

if [[ -z ${PYTHON:-} ]]; then
  VENV=$HERE/.venv-repro
  if [[ ! -x $VENV/bin/python ]]; then
    python3 -m venv $VENV
    $VENV/bin/pip install -q 'python-flint==0.9.0' numpy scipy networkx
  fi
  PYTHON=$VENV/bin/python
fi
$PYTHON -c 'import flint, numpy, scipy, networkx; print("python-flint", flint.__version__, "| numpy", numpy.__version__)'

if command -v sha256sum >/dev/null; then SHA=(sha256sum); else SHA=(shasum -a 256); fi
echo "== 1. SHA-256 of the certificates"
(cd $HERE/certificates && $SHA -c SHA256SUMS)

WORK=$(mktemp -d)
trap 'rm -rf $WORK' EXIT
prepare () {     # $1 = target directory: code copy in $1/code, uncompressed certificates in $1/code/certify
  mkdir -p $1/code/certify $1/indep
  cp $HERE/code/types.json $HERE/code/tree.py $1/code/
  cp $HERE/code/certify/*.py $HERE/code/certify/types.json $1/code/certify/
}
prepare $WORK
for f in $HERE/certificates/cert_*.json.gz; do
  gunzip -c $f > $WORK/code/certify/${${f:t}%.gz}
  cp $f $WORK/indep/
done
echo "== uncompressed certificates"
(cd $WORK/code/certify && $SHA -c $HERE/certificates/SHA256SUMS.uncompressed)

verify_all () {  # $1 = directory prepared as above; $2 = expected total number of boxes (0 = any)
  local dir=$1
  echo "== 2. independent verifier (code/verify_independent)"
  for c in tp2d end3d deg4 T1 T2 T4 T5; do
    (cd $dir/indep && PYTHONPATH=$HERE/code/verify_independent nice -n 10 $PYTHON $HERE/code/verify_independent/run_av.py $c $JOBS) | tee -a $dir/indep.out
  done
  echo "== 3. verifiers in code/certify"
  (cd $dir/code/certify && nice -n 10 $PYTHON verify_arb.py tp2d) | tee -a $dir/author.out
  (cd $dir/code/certify && nice -n 10 $PYTHON verify_arb.py end3d) | tee -a $dir/author.out
  (cd $dir/code/certify && nice -n 10 $PYTHON verify_deg4cr.py) | tee -a $dir/author.out
  for t in T1 T2 T4 T5; do
    (cd $dir/code/certify && nice -n 10 $PYTHON verify_peelmv.py cert_peelmv_$t.json > peel_$t.out) &
  done
  wait
  cat $dir/code/certify/peel_T*.out | tee -a $dir/author.out
  $PYTHON - $dir/indep.out $dir/author.out $2 <<'PY'
import json, sys
ok = True
ind = [json.loads(l) for l in open(sys.argv[1]) if l.startswith('{')]
aut = [json.loads(l) for l in open(sys.argv[2]) if l.startswith('{')]
total = 0
for d in ind:
    total += d['leaves']
    good = d['failures'] == 0 and d['tiling'] == 'exact tiling' and d['volume_equals_domain']
    good = good and d.get('B0_ok', True) and d.get('mono_ok', True)
    ok &= good
    print('independent %-6s boxes %6d failures %d  %s  %s' % (d['cert'], d['leaves'], d['failures'], d['tiling'], 'OK' if good else 'FAIL'))
for d in aut:
    good = d['failures'] == 0 and d.get('pd_on_B0', True) and d.get('constants_ok', True)
    ok &= good
    print('certify     %-14s boxes %6d failures %d  %s' % (d.get('tree', '-'), d['leaves'], d['failures'], 'OK' if good else 'FAIL'))
exp = int(sys.argv[3])
ok &= (len(ind) == 7 and len(aut) == 7 and (exp == 0 or total == exp))
print('total boxes', total, '->', 'ALL VERIFICATIONS PASSED' if ok else 'A CHECK FAILED')
sys.exit(0 if ok else 1)
PY
}

verify_all $WORK 97971

echo "== 4. hand steps, path identity, sign patterns and case split (code/checks)"
(cd $HERE/code/checks && $PYTHON hand_checks.py && $PYTHON path_identity.py && $PYTHON enum_orders.py)

if (( REGEN )); then
  echo "== 5. regenerating the certificates (code/certify)"
  R=$WORK/regen
  prepare $R
  cd $R/code/certify
  ( nice -n 10 $PYTHON tp2d.py > log_tp2d.txt 2>&1 ) &
  ( nice -n 10 $PYTHON end3d.py > log_end3d.txt 2>&1 ) &
  ( nice -n 10 $PYTHON deg4cover.py > log_deg4.txt 2>&1 ) &
  ( ORTH=1,-1,1 nice -n 10 $PYTHON peelmv.py 'T1[3222111]' 5 6 > log_T1.txt 2>&1 ) &
  ( ORTH=-1,1,-1 nice -n 10 $PYTHON peelmv.py 'T2[3222111]' 6 3 > log_T2.txt 2>&1 ) &
  ( ORTH=1,1,1 SYMSWAP=1,2 nice -n 10 $PYTHON peelmv.py 'T4[3321111]' 2 3 > log_T4.txt 2>&1 ) &
  ( ORTH=-1,-1,-1 nice -n 10 $PYTHON peelmv.py 'T5[3321111]' 2 3 > log_T5.txt 2>&1 ) &
  wait
  tail -n 1 log_*.txt
  for f in cert_*.json; do gzip -c $f > $R/indep/$f.gz; done
  echo "== regenerated vs shipped certificates (same boxes, order and witnesses?)"
  for f in cert_*.json; do
    $PYTHON - $f $HERE/certificates/$f.gz <<'PY'
import gzip, json, sys
a = json.load(open(sys.argv[1])); b = json.load(gzip.open(sys.argv[2]))
same = a['leaves'] == b['leaves']
meta = sorted(k for k in set(a) | set(b) if k != 'leaves' and a.get(k) != b.get(k))
print('%-24s %s%s' % (sys.argv[1], 'identical leaves' if same else 'DIFFERENT leaves (verified below on their own)',
                       '; header keys differ: ' + ', '.join(meta) if meta else ''))
PY
  done
  verify_all $R 0
fi
echo "== REPRODUCTION OK"
