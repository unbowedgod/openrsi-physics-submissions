# PC-90010 work log

**R0: scope**
- Catalog entry PC-090010: status open, no checker, no `page`/`files`, so there is no Hugging Face task to fetch.
- Read issue #299 (the problem) and #419 (accepted, AI-checked partial solution).
- Downloaded #419's proof.md. It works at fixed $A=V/T$ with $y\to0$. It fixes the rates $D_1,D_2$ by matching the known FL current, then derives the noise by tilted counting.
- #419 already covers the "expand at low bias/T" task. Our plan is therefore to (i) derive the rates microscopically, (ii) compare with the primary MLR formula and its erratum, (iii) generalize to arbitrary Wilson ratio, and (iv) state a threshold uniform in $A$.

**Literature (all opened)**
- MLR arXiv:0709.2089v3, Eqs. (5)–(14), transcribed into the script. Note that v3 predates the erratum.
- MLR erratum PDF (APS, bronze OA): "the predictions for the SU(2) case are still correct". The new terms are $\propto\alpha_2,\phi_2$, which vanish at particle-hole symmetry.
- MMvDZ arXiv:1409.3451:
  - Eq. (4) gives $E=\pi/(4\alpha_1)$.
  - Eq. (5a) gives $\alpha_1/\pi=\chi_s+\chi_c/4$ and $\phi_1/\pi=\chi_s-\chi_c/4$.
  - Eq. (9) gives $c_V^K=0.925$.
  - The pdftotext output for $c_T^K$ reads "6.009", with the symbols lost. Our derived $\pi^4/16=6.088$. This was not resolved from the text extraction, and the README reports only the derived value.
- GK cond-mat/0604287 abstract: $C_n/2I_{bs}=(-1)^n(1+2^n)/6$.
- Svensson thesis Sec. 3.4: Eq. (3.11) vs (3.12) differ only in the $T(eV)^2$ term, by a factor of 3/2. The author writes that "the most likely reason is some calculation error on our part".

**R1: `fl_fcs.py`**
- First run: 7 quadrature checks failed because the tolerance of 1e-20 was below mpmath quad accuracy. The printed agreement was about 1e-19, so the tolerance was relaxed to 1e-14.
- `iv.cosh` does not exist; it was replaced by a coth written with `iv.exp`.
- After the fixes, 26/26 checks pass.
- Added item 8 (uniform-in-A threshold): series coefficients plus an interval bisection on [0.3, 3.00846358]. Total 29/29.
- Extracted $g_r(A)$ for general $r$; it appears in the README.

**R2: red team**
- Lead-index counting:
  - It is enumerated in code rather than by hand.
  - At $T=0$, total inelastic single-backscatter rate $4\Gamma_1$ and pair rate $\Gamma_2$ match MLR's process rates ($\Gamma_2=8\Gamma_1$; Eq. (12) uses $8\Gamma_1$ and $2\Gamma_2$ with $S_{MLR}=2\times$variance).
  - Our $R_2^+(T{=}0)=\phi^2V^3/(6\pi)=\Gamma_2$, and the inelastic part of $R_1^+=\phi^2V^3/(12\pi)=4\Gamma_1$.
- Counting method:
  - Elastic sector: equal to exact Levitov–Lesovik, which is a non-perturbative check of the tilting.
  - Interaction sector: equal to the Keldysh diagrams of MLR, a different method. The equality is identical as a function of $(V,T)$.
- Fluctuation symmetry: $\delta L(k)=\delta L(-A-k)$ was shown analytically from $R^+(u)=e^{ju}R^-(u)$ and $R^\pm(-u)=R^\mp(u)$. It does not fix the $TV^2$ term.
- Normalization: $T_K=1/(4\chi_s)$ is equivalent to $\alpha_1=\pi/(4T_K)$ via MMvDZ Eqs. (4) and (5a) with $\chi_c\to0$. It is consistent with $c_T$ and $c_V$.
- Weak points:
  - The series bound on (0, 0.3] uses 4 coefficients with no rigorous tail estimate. Radius of convergence: the nearest singularities are at $A=\pm i\pi$ (from $\coth A$), so the radius is $\pi$.
  - $y_c\approx0.436$ is outside FL control.
  - The general-$r$ results use $E=\pi/(4\alpha_1)$, which is not $1/(4\chi_s)$ when $\chi_c\ne0$.

**R3: replay**
- Clean run of `submission/fl_fcs.py` from the package directory, using `python -I`.
- Result: 29/29 PASS, exit 0, recorded in `check_output.txt`.

**Verdict:** PARTIAL. This is an independent confirmation and extension of #419. The global question remains open.
