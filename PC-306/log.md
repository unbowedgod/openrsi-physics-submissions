# PC-306 Work & Adversarial Audit Log

## Round 1 — Discovery & Analytic Converse Derivation (2026-12-01)
1. Read authoritative PC-306 problem statement from `data/commons_founding.json` and checked `OpenRSI-Foundation/physics-commons` issues (0 prior issues for `PC-306`, `PC-000306`, or `dephrasure`).
2. Opened and inspected listed sources (`arXiv:2508.09978v1`, `arXiv:1806.08781`, `arXiv:2003.00583`) plus primary references (`arXiv:1806.08327v3`, `arXiv:2003.13000`, `arXiv:2509.15106v2`, `arXiv:2306.12343`). Verified that no published code achieved positive coherent information at or above $g(p) = (1-2p)^2 / [1 + (1-2p)^2]$.
3. Derived the side-information dephasing inequality $I(R;YA)_{D_t\omega} \le t^2 I(R;YA)_\omega + (1-t^2) I(R;YA)_{\Delta\omega}$ via Hirche–Tomamichel Cor. 2.3 (Eq. 2.22), introduced the 3-branch receiver-flagged channel $F$, proved coordinate-by-coordinate telescoping to $I_c(\rho, \mathcal{N}_{p,q}^{\otimes n}) \le I_c(\rho, F^{\otimes n})$, and constructed the explicit 5-Kraus antidegrading map $\mathcal{A}$ proving $F = \mathcal{A} \circ F^c$ for all $q \ge g(p)$.
4. Cross-checked exact Stinespring dilations (45 tests), finite-block hybrid comparisons (60 tests), 12 unconstrained complex purification optimizations ($n=3\dots 8$, ranks 2–3 at $q = g(p) + 10^{-4}$, all nonpositive), and 85-digit interval-arithmetic controls on opposite sides of $q = g(1/4) = 1/5$.

## Round 2 — Independent Adversarial Red-Team & Priority Audit (2026-12-01)
1. Independently verified Hirche–Tomamichel (`arXiv:2306.12343`, §§2.1–2.3, Eq. 2.22) verbatim, singular-support kernel argument, both changes of variable, endpoint integrability bound $0 \le L(s) \le 1-s$, finite-dimensional entropy continuity as $u \uparrow 1$, hybrid telescoping, and Devetak Prop. 7 Eq. (53).
2. Identified two attribution refinements (applied in `submission/proof.md` and `README.md`):
   - Credit Leditzky–Leung–Smith `arXiv:1806.08327v3` Appendix E for the repetition formula and Appendix F for the threshold proof; clarify that published claims of threshold separation on $q=3p$ ($p \in [0.118, 0.1202]$) lie strictly below $g(p)$.
   - Credit P. E. Frenkel (`arXiv:2208.12194`, Theorem 7 and §6.2) for an earlier general entropy-derivative theorem that also implies Lemma 1.
3. Performed bounded literature priority screening (public arXiv search, 79 distinct OpenAlex works & forward citations to LLS 2018 through 2026-12-01, and direct full-text inspection of related 2020–2026 contraction/flag-extension/capacity papers); found no prior proof of the exact zero-capacity boundary at $q \ge g(p)$ and no positive witness at $q \ge g(p)$.
4. Executed standalone independent verifier `submission/verify_converse.py` (seed 30602):
   - Exact SymPy symbolic verification of $V$, both partial traces $F$ and $F^c$, CPTP completeness of $\mathcal{A}$, and $\mathcal{A}(F^c(H)) - F(H) = 0$ on arbitrary symbolic $2 \times 2$ operators.
   - 1,684 adversarial states across 12 families (1,196 near-singular) and 10,104 monotonicity checks; worst binary64 slack $-1.11 \times 10^{-14}$ nats; worst binary64 normalized increment replayed at 100 decimal digits gave $+1.05 \times 10^{-25}$.
   - 54 reference-extended dilation/simulator tests (max entry error $4.58 \times 10^{-16}$), 30 dense 2- and 3-use hybrid telescoping checks, and 100-digit single-use achievability checks at $\epsilon = 10^{-10000}$.
   - Verdict: `PASS` (peak RSS 70.0 MiB; full output in `check_output.txt`).
