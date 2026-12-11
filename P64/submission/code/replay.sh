#!/bin/sh
# Clean replay of every computation in the P64 write-up. Needs Python 3 with mpmath, numpy, scipy (python on PATH).
set -e
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
PY=${PY:-python}
echo "== moments sanity (expect 1/n, 1/n^2, 3/(n(n+2)))"; $PY moments.py
echo "== CGKS2 exact screens on K4"
$PY cgks_pair.py 3 2 2; $PY cgks_pair.py 4 2 2; $PY cgks_pair.py 3 3 3; $PY cgks_pair.py 5 3 3
$PY cgks_multi.py 3 2 3 2; $PY cgks_multi.py 4 2 3 2
echo "== real-n scan"; $PY realn.py 2 2
echo "== Lemma 1 (two-edge path kernel)"; $PY v1_twopath.py
echo "== TN consistency of bundle kernels"; $PY v2_tn.py
echo "== Theorem 2 instances: two evaluations"; $PY v3_cov.py
echo "== exact rational Taylor cross-check (orders 8,10,12)"; for K in 8 10 12; do $PY v3b_taylor.py $K; done
echo "== Proposition 4 (interval certificate)"; $PY v5_obstruction.py
echo "== evidence beyond the theorem (numerical only)"; $PY zeros3.py; $PY tp2mp.py 1
echo "PASS: all assertions held."
