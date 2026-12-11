#!/bin/sh
# Full replay of every check. Needs python3 with sympy==1.14.0 (requirements.txt). ~30 min, 1 core, <300 MB.
set -e
PY=${PYTHON:-python}
echo "== check_seed.py: family solves every safe colour equation; unsafe ones fail"; $PY check_seed.py
echo "== key_channels.py: channel content of (M) and (T)"; $PY key_channels.py
echo "== kt_check.py: K_T recomputed from scratch"; $PY kt_check.py
echo "== lemma_check.py: inputs of Lemma 2.4 (colour-by-colour remainder)"; $PY lemma_check.py
echo "== proof_check.py: each proof step with generic series"; $PY proof_check.py
echo "== orders.py 9 2: order-by-order solve vs 2610.12318 tables"; $PY orders.py 9 2
echo "== family_vs_paper.py: family expansion vs 2610.12318 tables"; $PY family_vs_paper.py
echo "== export_eqs.py"; $PY export_eqs.py
echo "== fastkernel.py MIX 12 (mixed alone)"; $PY fastkernel.py MIX 12
echo "== fastkernel.py TRIPLE 12 (triple alone)"; $PY fastkernel.py TRIPLE 12
echo "== fastkernel.py MIX,TRIPLE 40"; $PY fastkernel.py MIX,TRIPLE 40
echo "== ALL DONE"
