#!/bin/sh
# R3 clean replay: exact (float-free) certificates, then the numerical cross-checks.
set -e
export PYTHONIOENCODING=utf-8 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
PY=${PY:-python}
echo "== exact_n2.py (Theorem A: EB_2 = L_2, exact)"; $PY exact_n2.py
echo; echo "== exact_n3.py verify (Theorem B: explicit EB_3 channel outside K_3 ⊇ L_3, exact)"; $PY exact_n3.py verify
echo; echo "== r2_reformulation.py (output = a∘b∘c, decoder form)"; $PY r2_reformulation.py
echo; echo "== ppt2_in_L2.py (PPT_1 = L_1; PPT_2 ⊄ L_2, exact)"; $PY ppt2_in_L2.py 1 2
echo; echo "== p2_lp.py (PPT_2 ∩ C_2 does not suffice, exact LP)"; $PY p2_lp.py
echo; echo "== l1_ceiling_test.py (PPT_2 ∩ C_2 ∩ l1-ceiling does not suffice)"; $PY l1_ceiling_test.py
echo; echo "== r2_redteam.py (independent numpy re-implementation)"; $PY r2_redteam.py
echo; echo "== sdp_ppt.py 1 (tripartite PPT relaxation gap at n=1)"; $PY sdp_ppt.py 1 facets_n1.json
echo; echo "== n3_search.py 3 15 1 (conjecture numerics at n=3; L_3 test)"; $PY n3_search.py 3 15 1 | grep RESULT
echo; echo "== n3_obstruction_numerics.py"; $PY n3_obstruction_numerics.py
echo; echo "== n3_facet_rank.py (exact: the n = 3 witness defines a facet of L_3)"; $PY n3_facet_rank.py
