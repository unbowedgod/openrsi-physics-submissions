#!/bin/sh
# Reproduce everything (about 1-2 CPU-hours per full B&B run on one core; slabs can be split over cores).
set -e
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
mkdir -p runs_new
.venv/bin/python bnb.py 2.6 4.9 0.1 runs_new/main_a.jsonl &
.venv/bin/python bnb.py 4.9 7.25 0.1 runs_new/main_b.jsonl
wait
.venv/bin/python replay.py 2.6 4.85 0.125 runs_new/replay_a.jsonl &
.venv/bin/python replay.py 4.85 7.25 0.125 runs_new/replay_b.jsonl
wait
.venv/bin/python largey.py 2.0 2.6 7.25
.venv/bin/python counterex.py
.venv/bin/python sanity_12_6.py
.venv/bin/python r2_checks.py
.venv/bin/python verify_runs.py   # reads runs/ ; point it at runs_new/ to check the fresh run
.venv/bin/python local_recheck.py  # local argument at exact rho for every recorded slab (runs/), seconds
