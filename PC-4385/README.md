# PC-4385: all-order master identities for the mixed and triple-trace sectors

**Result.** We applied the collinear-limit scalar-parity projection of arXiv:2610.02124 to each SO(N) colour structure
of the six-gluon amplitude of N=4 Yang-Mills coupled to N=4 supergravity. This gives two closed functional master
identities, one for the mixed tr(T^2)tr(T^4) sector and one for the triple-trace tr(T^2)^3 sector:

    (M)  (a+c) F^DT(s,a+c) F^ST(a,c) = (s+a) F^DT(s,a) F^ST(s+a,c) + (s+c) F^DT(s,c) F^ST(s+c,a)
    (T)  (x2+x3) F^DT(x1,x2+x3) F^DT(x3,x2) - (x1+x2) F^DT(x1,x2) F^DT(x3,x1+x2)
           + (x1+x3) [F^DT(x3,x1) - F^DT(x1,x3)] F^DT(x1+x3,x2) = 0

The other 38 admissible colour structures give 38 further identities of the same type (`submission/equations.txt`).

On the gravitational branch (g, kappa != 0), (M) and (T) force, to all orders in the low-energy expansion:

    F^ST = -(g^2/(st)) e^E,   F^DT = -kappa^2/(s(1+bhat00 s)) e^E,   E = sum_r 4^r bhat_{2r,2r}/(2r+1) (s^{2r+1}+t^{2r+1}+u^{2r+1}).

This is the common exponential form that arXiv:2610.12318 found through a_{7,q} and b_{8,q}. Conversely, every member of
the family satisfies all of the identities. The proof takes three steps, each checked symbolically:

1. Differentiating (M) in s at s=0 gives an Euler-operator identity that makes S exponential, and the exponent is
   exactly 2610.12318's E.
2. Given that, (M) reduces to a Cauchy additivity equation, so D(s,t) = D(s,0) e^E.
3. (T) at x2=0 gives the Riccati equation s h' = h(h-1), whose solution is h = 1/(1+bhat00 s).

The step from the six-point amplitude to (M) and (T) applies the 2610.02124 regular-remainder argument to each colour
structure separately. It is proved as Lemma 2.4 of `submission/proof.md`. For every admissible colour structure, the
subtracted remainder is regular (not just bounded) at a generic locus point, even where up to four dependent channel
coordinates vanish together. The proof uses a unique-factorisation argument: each channel invariant is a smooth prime
germ there, and no two are associate. The subtractions in the non-planar channels 134, 135 and 146 are supersymmetric
and R-invariant by the same Schouten and sign arguments as the planar ones. `lemma_check.py` checks the geometry, the
Grassmann algebra and the divisibility s_T | PP(U_T) exactly.

**Checks.**
- The six channel weights of 2610.02124 were recomputed from scratch with explicit Grassmann projections.
- Every safe colour equation vanishes on the family, and only the structures excluded a priori (an s36 gluon pole) fail.
- An exact order-by-order solve with no ansatz leaves exactly bhat00, bhat22, bhat44, bhat66 and bhat88 free. In
  terms of these 5 seeds it reproduces all 40 non-trivial printed coefficients of 2610.12318 (20 a_{k,q}, k<=7;
  20 b_{k,q}, k<=8). The scripts compare 45, but 5 of those are the seeds, which match by construction. The second
  referee re-expanded all 40 independently, and at the heterotic seeds they give the heterotic string's values
  (2610.12318 eq:heterotic_coefficients).
- Lemma 2.4 inputs (`lemma_check.py`), checked exactly:
  - the six channel gradients are nonzero and pairwise independent (total rank 5);
  - every other invariant except s36 is nonzero at the locus;
  - R U_T = U_T and the Schouten annihilations hold for all six channels;
  - s_T divides PP(U_T) in the chart polynomial ring.
  - `lemma_check_symbolic.py` (the second referee's code) re-checks parts (1) and (2) symbolically on the whole locus.
- The linearised kernel is exactly the family's count at every degree n = 1..40. This is a rigorous modular upper
  bound and is independent of the analytic proof.

**Referees** (`referee_report.md`, `referee_report2.md`). First referee: SOUND, with one gap (the colour-by-colour
transfer of the 2610.02124 remainder lemma was assumed, not proved); Lemma 2.4 was added to close it. Second referee:
SOUND; the lemma closes the gap, and all 40 non-trivial coefficients were re-derived independently (40/40).

**Assumptions and limits** (see `submission/proof.md` Sec. 5).
- We assume what 2610.12318 assumes, plus the discrete R-symmetry of 2610.02124, plus scalar parity for every
  mixed and triple-trace colour structure.
- No further hypothesis is needed for the colour-by-colour step: Lemma 2.4 proves it, using only tree-level locality
  and factorization.
- We prove necessity only: these assumptions force the form. We do not prove that every family member has a full
  six-point completion.
- Not covered: the type-I branch (kappa=0), the tr(T^3)tr(T^3) sector, and U(N) colour.

**Novelty.**
- 2610.12318 solved the system through a_{7,q} and b_{8,q} only, combining its mixed and triple-trace constraints with
  the single-trace relations of Elvang et al. (its Sec. 4). It names the all-orders extension of the 2610.02124
  methods to these sectors as future work (Conclusions).
- Here the mixed identity (M) alone fixes the single-trace function F^ST = -(g^2/(st)) e^E (Step 1). No single-trace
  relation is used.
- The method is a direct extension of 2610.02124. What is new is carrying it out colour structure by colour structure.

**Files.**
- `submission/proof.md`: full derivation and proof.
- `submission/equations.txt`: all 40 nonzero safe mixed and triple-trace identities, in raw and normalised form.
- `submission/code/`: scripts (`lemma_check.py` checks the inputs of Lemma 2.4).
- `submission/lemma_check_symbolic.py`: symbolic re-check of Lemma 2.4 parts (1) and (2), about 1 min
  (`python lemma_check_symbolic.py`).
- `check_output.txt`: full replay output.
- `referee_report.md`, `referee_report2.md`: the two referee reports.
- `log.md`: work log.

**Reproduce** (Python 3.11, sympy 1.14.0; about 30 min on 1 core, under 300 MB):

    cd submission/code
    python -m venv .venv && .venv/Scripts/python -m pip install -r requirements.txt   # or .venv/bin/python
    PYTHON=.venv/Scripts/python sh run_all.sh

**Sources** (both opened; TeX sources read):
- arXiv:2610.02124, https://arxiv.org/abs/2610.02124
- arXiv:2610.12318, https://arxiv.org/abs/2610.12318

No earlier submission for PC-4385 was found: the GitHub search API on OpenRSI-Foundation/physics-commons for "4385"
returned 0 results on 2026-12-10. The problem has verification "expert", so there is no checking program and no
Hugging Face package was needed.
