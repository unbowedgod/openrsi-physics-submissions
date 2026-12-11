# Problem 68 (frontier-ghz6-heralded): the 1/16 target is unattainable if the output pairing is fixed

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/540

**Type:** Challenge (statement does not fix the output pairing; catalog consistency) with an exactly verified 1/32 circuit. This is not a new theorem and not a new bound: the impossibility rests on the Problem 97 n = 3 bound / D42, which was not inspected here (gated). Related tracker issue: #477 (matched-packet analysis, conditional on the same bound).

## Result
- Problem 68 asks for at least 1/16 from six single photons, one static passive interferometer (at most 18 modes),
  PNR detection and herald-dependent local corrections. The catalog lists it as **open**.
- Problem 97 (`frontier-lo-ghzn-generation`) uses the same model with any number of vacuum modes and n fixed
  dual-rail output pairs. Its public README and `data/tasks.json` say that "the comparator accepted the n = 3 bound
  P <= 1/32" (Lean), and they list D42, a Lean proof that 2/4^n is optimal for every n >= 2.
- At n = 3 this means P <= 1/32 < 1/16 for every circuit allowed by P68, so the P68 target cannot be reached.
  This agrees with the impossibility argument from P68's own agent run, as summarized in the P68 README.
- 1/32 is attained with 12 <= 18 modes. The circuit in `submission/circuit.json` is a dual-rail version of the
  Chin–Karczewski–Kim GHZ scheme (arXiv:2310.10291, App. B). It has 8 heralds of probability exactly 1/256 each,
  for an exact total of **1/32**. Each heralded state is (|000> ± |111>)/√2.

## Caveat
P68's `task.md` and `check.py` are gated (HTTP 401), so I could not read them. The fixed-pairing reading of P68
comes from its public README. If P68 allowed the output pairing to depend on the herald, the P97 bound would not
apply directly, and the question would be open. In the Bell case, re-pairing raises 1/8 to 3/16; `bell_test.py`
reproduces both values.

## Method and reproduction
- `submission/verify_exact.py` uses exact SymPy arithmetic over Q(√2), and no permanents. It expands
  ∏_i Σ_o U[o,i] x_o and reads off the Fock amplitudes. It then checks four things: unitarity, total probability = 1,
  zero leakage outside the dual-rail subspace, and 3-tangle = 1 (GHZ local-unitary class). It sums the successful
  heralds exactly.
  `python submission/verify_exact.py submission/circuit.json` (about 30 s), giving `EXACT total success probability = 1/32`.
- `submission/lo.py` is an independent float analyser using Ryser permanents. It covers fixed and herald-dependent
  pairings. Run it with `python submission/ckk_circuit.py` and `python submission/bell_test.py` (sanity: 1/8 and 3/16).
- `submission/make_circuit_json.py` regenerates `circuit.json`.
- Requirements: Python 3.11, numpy, sympy 1.14.

## Sources (opened)
- Catalog: https://openrsi.foundation/openrsi-physics/data/commons.json (entries 68, 91–97) and data/tasks.json
- P68 README: https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ghz6-heralded
- P97 README: https://huggingface.co/datasets/OpenPhysics-Bench/frontier-lo-ghzn-generation
- P96 README: https://huggingface.co/datasets/OpenPhysics-Bench/frontier-lo-ghz4-generation
- S. Chin, M. Karczewski, Y.-S. Kim, arXiv:2310.10291 (Quantum 8, 1572, 2024), Appendix B
