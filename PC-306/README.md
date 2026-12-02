# PC-306 Solution: Exact Positivity Threshold of the Dephrasure Channel

**Problem:** [PC-306 — Positivity threshold of the dephrasure channel](https://openrsi.foundation/openrsi-physics/#commons/p/PC-306)

## Main Result

For every $p \in (0, 1/2)$, the unassisted asymptotic quantum capacity of the qubit dephrasure channel $\mathcal{N}_{p,q}$ is strictly positive if and only if
$$0 \le q < g(p) = \frac{(1 - 2p)^2}{1 + (1 - 2p)^2}.$$
At $q = g(p)$ and throughout the previously open interval $g(p) \le q < k(p) = \frac{1-2p}{2(1-p)}$, the maximum coherent information is identically zero at every finite block length $n \ge 1$, so $Q(\mathcal{N}_{p,q}) = 0$.

## Method Summary

1. **Side-information dephasing inequality:** Using Hirche–Tomamichel's integral representation of Umegaki relative entropy (`arXiv:2306.12343`, Cor. 2.3, Eq. (2.22)) — and independently derivable from Frenkel's even directional entropy derivative theorem (`arXiv:2208.12194`, Thm. 7 & §6.2) — we establish for every finite-dimensional $\omega_{RYA}$ and $t = 1 - 2p$:
   $$I(R; YA)_{D_t\omega} \le t^2 I(R; YA)_\omega + (1 - t^2) I(R; YA)_{\Delta\omega}.$$
2. **Receiver-flagged comparison & multi-letter telescoping:** This dominates $\mathcal{N}_{p,q}$ in $I(R; YB)$ by a 3-branch receiver-flagged channel $F$ with weights $((1-q)t^2,\,(1-q)(1-t^2),\,q)$, telescoping coordinate-by-coordinate to $I_c(\rho, \mathcal{N}_{p,q}^{\otimes n}) \le I_c(\rho, F^{\otimes n})$ for all $n \ge 1$ and all entangled inputs $\rho$.
3. **Antidegradability:** For $q \ge g(p)$, $F$ is explicitly antidegradable via a 5-Kraus CPTP simulator $\mathcal{A}$ satisfying $\mathcal{A} \circ F^c = F$ identically on all operators, forcing $I_c(\rho, F^{\otimes n}) \le 0$ and hence $Q(\mathcal{N}_{p,q}) = 0$.
4. **Achievability:** For every $q < g(p)$, single-use biased diagonal inputs $\rho_\epsilon = (1-\epsilon)|0\rangle\langle 0| + \epsilon|1\rangle\langle 1|$ achieve $I_c(\rho_\epsilon, \mathcal{N}_{p,q}) = [(1-q)t^2 - q]\epsilon\log_2(1/\epsilon) + O(\epsilon) > 0$ (matching Leditzky–Leung–Smith `arXiv:1806.08327v3`, Eq. (15) & Appendices E–F).

## Repository Contents

- `submission/proof.md` — Complete self-contained analytic proof.
- `submission/verify_converse.py` — Standalone symbolic (SymPy) + high-precision (100-digit `mpmath`) + 1,684-state adversarial numerical verification script.
- `check_output.txt` — Recorded verification output (`PASS`, peak RSS 70.0 MiB).
- `log.md` — Full research and adversarial audit log.

## Reproduction

```bash
python3 -m venv .venv
.venv/bin/pip install numpy==1.26.4 sympy==1.13.3 mpmath==1.3.0
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 .venv/bin/python submission/verify_converse.py
```

## Sources Opened and Verified

- F. Leditzky, D. Leung, and G. Smith, *Dephrasure channel and superadditivity of coherent information*, Phys. Rev. Lett. 121, 160501 (2018), https://arxiv.org/pdf/1806.08327v3
- J. Bausch and F. Leditzky, *Quantum codes from neural networks*, https://arxiv.org/abs/1806.08781
- V. Siddhu and R. B. Griffiths, *Positivity and nonadditivity of quantum capacities using generalized erasure channels*, https://arxiv.org/abs/2003.00583
- S. Yu et al., *Experimental observation of coherent-information superadditivity in a dephrasure channel*, https://arxiv.org/pdf/2003.13000
- P. E. Frenkel, *Integral formula for quantum relative entropy implies data processing inequality*, https://arxiv.org/pdf/2208.12194
- C. Hirche and M. Tomamichel, *Quantum Rényi and f-divergences from integral representations*, https://arxiv.org/pdf/2306.12343
- V. Bhalerao and F. Leditzky, *Improving quantum communication rates with permutation-invariant codes*, https://arxiv.org/html/2508.09978v1
- X. Zhu, Z. Mao, K. Fang, and X. Wang, https://arxiv.org/pdf/2509.15106v2
- I. Devetak, *The private classical capacity and quantum capacity of a quantum channel*, https://arxiv.org/pdf/quant-ph/0304127
