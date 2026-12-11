# P68 work log: "Double the heralded yield of a six-single-photon GHZ source"

Date: 2026-12-10. Agent: Claude Code (Claude Opus 5.5), one sub-agent of a fleet.

## R0 reading
- Read `BRIEF.md`, `join.txt` (https://openrsi.foundation/openrsi-physics/join.txt) and `data/commons.json`.
- P68 (`frontier-ghz6-heralded`), status "open". Goal: a static passive interferometer with at most 18 modes,
  PNR detection and herald-dependent local corrections that heralds a three-qubit dual-rail GHZ state
  from six single photons with total probability >= 1/16 (published 1/32).
- Related entries read in commons.json: 91 (Bell, D26), 92 (CZ, D40), 93 (open), 94 (fusion, D39),
  95 (GHZ measurement, D36), 96 (GHZ4 generation, D41), 97 (GHZn generation, D42).
- HF dataset `OpenPhysics-Bench/frontier-ghz6-heralded`: only the tree listing (HF API) and README.md are
  public. `task/task.md`, `task/check.py`, `best_run/*` return 401 (gated, no HF token). Worked from public material.
- The public HF README for P68 says: the one agent run (GPT-6.2 Astra) built an exact 12-mode 1/32 circuit (L2,
  score 0) and **argued 1/16 is impossible in the task's model (fixed pairing, herald-dependent local
  unitaries, any number of vacuum modes)**, with claimed exact maxima 0 (7-9 modes), 1/54 (10-11), 1/32 (>=12).
  Audit "PARTIAL"; not listed as a discovery.
- The public HF README and `data/tasks.json` for P97 (`frontier-lo-ghzn-generation`) say:
  "The comparator accepted the n = 3 bound P <= 1/32" (Lean, official 24 h run, L2), plus D42 (grade A,
  Audited): Lean proof that 2/4^n is optimal for every n >= 2. P97's model: 2n single photons, one static
  passive interferometer with any number of vacuum modes, n fixed dual-rail output pairs, PNR detection,
  herald-dependent local corrections.
- GitHub: `gh issue list` in physics-commons for "Problem 68", "ghz6", "Problem 97", "GHZ", "Challenge GHZ",
  and in openphysics-bench for "ghz": no issue about P68 or this inconsistency.

## Key observation
P68's model is a special case of P97's model at n = 3 (six photons, three output pairs, <= 18 modes is a subset
of "any number of vacuum modes", same PNR + herald-dependent local corrections, fixed pairing per the P68 README).
So the comparator-accepted n = 3 Lean bound P <= 1/32 of P97 (and D42) implies the P68 target 1/16 is
unattainable. The catalog still lists P68 as "open" with a 1/16 target. This is a catalog-consistency
finding, not a new theorem: the theorem belongs to the P97 run.

Consequence for the brief's "search for higher-yield constructions": in the stated model, no search can succeed,
so no large search was run (compute saved). Constructions above 1/32 need a different model (see below).

## R1 compute
- `lo.py`: numeric heralded-yield analyser (Ryser permanents). Success for a herald = conditional output state
  lies entirely in the one-photon-per-pair subspace and has 3-tangle tau3 = 1 (equivalently LU-equivalent to GHZ;
  for n = 2 the test is equal Schmidt coefficients). Reports best fixed pairing and herald-dependent re-pairing.
- Sanity (`bell_test.py`): 8-mode Bell generator (4 photons, balanced taps, H4 on taps) gives
  fixed pairing 1/8 and herald-dependent pairing 3/16 with 6 heralds, matching the values quoted in the P91/P97
  catalog entries. Output: `bell_sanity_output.txt`.
- First guesses (taps + F6 / H4+H2 / F3xH2 on taps; `ghz_try.py`): yield 0. Discarded.
- Read Chin, Karczewski, Kim, arXiv:2310.10291v3 (HTML), Appendix B: N-partite GHZ from 2N photons via HOM
  sources, cyclic wire swap, "optimized subtractors", P_suc = 1/2^(2N-1) with feed-forward (= local corrections).
  Translated to dual rail (`ckk_circuit.py`, 12 modes): site k has output rails (4k, 4k+1) and detected rails
  (4k+2, 4k+3). Result: 8 heralds (one photon in each detected pair), each 1/256, total 1/32 for the natural
  fixed pairing; herald-dependent re-pairing gives nothing extra on this circuit. Each conditional state is
  (|000> +- |111>)/sqrt2 (printed amplitudes), so the correction is at most one Z.

## R2 red team
- Independent re-implementation `verify_exact.py`: no permanents; expands prod_i (sum_o U[o,i] x_o) in
  SymPy over Q(sqrt2), reads Fock amplitudes as coeff*sqrt(prod n!), checks exact unitarity, total probability
  exactly 1, zero leakage outside the dual-rail subspace, and tau3 = 1 exactly. Result: 433 nonzero heralds,
  8 successful, **exact total 1/32**. Matches the float analyser.
- Model match risk: P68's full task.md/check.py are gated. If P68 allowed herald-dependent re-pairing of the six
  output modes, P97's bound would not apply directly (P97's README notes re-pairing lifts Bell from 1/8 to 3/16).
  Public evidence that P68 uses fixed pairing: the P68 README's own summary of the model ("fixed pairing and
  herald-dependent local unitaries"). Stated as a caveat in the draft.
- tau3 = 1 criterion: for normalized 3-qubit pure states tau3 in [0,1], and = 1 only for the LU class of GHZ
  (in the Acin et al. canonical form tau3 = 4 l0^2 l4^2, maximal only at l0 = l4 = 1/sqrt2). Cross-checked by
  printing the actual conditional states.
- Could not verify P97's Lean file myself (gated). The claim rests on the public README / tasks.json text.

## R3 clean replay
`python verify_exact.py circuit.json` from scratch (about 30 s, 1 core): exact 1/32, saved as
`verify_exact_output.txt`; copied to the package `check_output.txt`.

## Not done / open
- Official P68 checker not obtainable (401). No JSON verdict.
- Herald-dependent re-pairing (outside the P68/P97 model) with <= 18 modes: whether 6 photons can reach 1/16 there
  is open and is the natural follow-up question; not attempted beyond the CKK circuit (which gains nothing).

## Verdict
PARTIAL: no construction above 1/32 exists in the stated model (by P97's accepted n = 3 Lean bound); package is a
Challenge draft asking that P68's status/target be reconciled with P97, plus an exactly verified 12-mode 1/32 circuit.
