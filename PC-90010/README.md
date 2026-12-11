# PC-90010: Fermi-liquid counting statistics and the coherent TUR at low energy (partial result)

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/536

**Status:** partial result. It independently confirms and extends tracker issue #419 (Jacob Damböck, `misterjac`, accepted, status AI-checked): #419 works at fixed $A=V/T$, and this package adds a derivation of the rates, a general-Wilson-ratio $C_4/C_2$ and a threshold uniform in $A$ at leading order. The rate/counting framework and $g(A)$ are due to #419. It does **not** decide $Q_K\ge1$ throughout the crossover.

Conventions are those of the problem: $\hbar=k_B=1$, $h=2\pi$, particle-number cumulant rates, $A=V/T$, $y=T/T_K$, $T_K=1/(4\chi_s)$. The Nozières Fermi-liquid parameters are $\alpha_1$ (elastic) and $\phi_1=r\alpha_1$ (interaction). The Kondo scaling limit has $r=1$ (Wilson ratio 2) and $\alpha_1=\pi/(4T_K)$. These follow from Mora, Moca, von Delft and Zaránd, Eqs. (4) and (5a), with $\chi_c\to0$.

## Results

1. **Rates derived microscopically instead of fitted.** We take Golden-rule rates directly from $H_\alpha=-(\alpha_1/2\pi)\sum(\epsilon+\epsilon')b^\dagger b$ and $H_\phi=(\phi_1/\pi):n_\uparrow n_\downarrow:$, with $b=(a_L+a_R)/\sqrt2$. The code enumerates the lead-index assignments; they are not counted by hand. This gives the net one- and two-particle backscattering rates
   $$D_1=\frac{\alpha_1^2+\phi_1^2}{12\pi}V(V^2+4\pi^2T^2),\qquad D_2=\frac{\phi_1^2}{6\pi}V(V^2+\pi^2T^2).$$
   They hold for any $(\alpha_1,\phi_1)$. #419 obtained the $r=1$ values by fitting to the known current. Here the current is an output, and it reproduces $c_T=\pi^2(\alpha_1^2+2\phi_1^2)/3$ and $c_V=(\alpha_1^2+5\phi_1^2)/4$. In the Kondo limit these become $c_T=\pi^4/16$ and $c_V=3\pi^2/32\approx0.925$, the latter matching MMvDZ Eq. (9).
2. **Comparison with the primary noise formula.** The tilted-Fermi counting generator gives a noise $S(V,T)$ that equals $S_{\rm MLR}/2$ **identically**. Here $S_{\rm MLR}$ is the full Mora–Leyronas–Regnault expression, Eqs. (5), (6) and (9)–(11), at $N=2$ and $\delta_0=\pi/2$; the identity is a symbolic simplification to 0. The MLR erratum (PRL 102, 139902, read in full) states that the SU(2) predictions are unchanged. It adds terms $\propto\alpha_2,\phi_2$, which vanish at particle-hole symmetry. Our result therefore supports the $-\tfrac34TV^2$ coefficient over Svensson's Eq. (3.11) value $-\tfrac12TV^2$. Svensson (Sec. 3.4) also suspects an error on his own side.
3. **Exact check of the counting method.** In the elastic sector, the tilted counting generator equals the $O(\alpha_1^2)$ term of the exact Levitov–Lesovik generator with $\mathcal T(\epsilon)=\cos^2(\alpha_1\epsilon)$. This holds for all tested $(k,V,T)$, including $V\ne0$ and large $k$. The unitary generator is exactly $L_0=(2T/2\pi)(k^2+kV/T)$.
4. **Zero-temperature limit.** The Gogolin–Komnik law $C_n/(2I_{\rm bs})=(-1)^n(1+2^n)/6$ is reproduced for $n=1,\dots,6$. This includes $e^*/e=5/3$.
5. **Fourth equilibrium cumulant at general Wilson ratio.**
   $$\frac{C_4}{C_2}=\frac{\pi^2(\pi^2-12)(1+5r^2)}{48}\Big(\frac{T}{E}\Big)^2+o(T^2),\qquad E=\frac{\pi}{4\alpha_1}.$$
   This is negative for every $r$, so $C_4$ is negative at low $T$ throughout the symmetric Anderson model. At $r=1$ it gives #419's $-2.62827022\,y^2$. At $r=0$ (noninteracting) it gives $-0.43804504\,(T/E)^2$. The general classical-ratio coefficient is
   $$192\,g_r(A)=\tfrac{1+r^2}{2}A(A^2+4\pi^2)\coth\tfrac A2+4r^2A(A^2+\pi^2)\coth A-5(1+5r^2)A^2-4\pi^2(1+2r^2).$$
   At $r=1$ this is #419's $g(A)$, checked symbolically.
6. **Leading-order threshold, uniform in $A$ (the new part relative to #419).** Write $Q_K^{\rm LO}=\frac{\sinh z}{z}\,[1+\pi^2y^2g(A)]$ with $z=A/2$. Then $Q_K^{\rm LO}>1$ for **every** $A>0$ if and only if
   $$y\le y_c=\frac{2}{\pi\sqrt{12-\pi^2}}=0.43616417858651.$$
   At $y=y_c$ exactly the inequality is still strict for every $A>0$; its infimum 1 is approached only as $A\to0$. For $y>y_c$ it fails at small enough $A$. $y_c$ is the same $y$ at which the leading-order $1+2C_4/C_2$ vanishes. #419 notes that extrapolating its $C_4/C_2$ coefficient to the $-1/2$ threshold leaves the controlled expansion; it does not state this value or a statement uniform in $A$. The proof writes $H(A)=1-z/\sinh z+\tfrac{4}{12-\pi^2}g(A)$. Its $A^2$ term vanishes and $c_4=(96-5\pi^2)/(5760(12-\pi^2))>0$. **Rigor status.** (i) On $(0,0.3]$: a four-term series bound with **no tail bound** (the series in $A$ has radius $\pi$, and the next coefficients are small and alternating, but this is not proved). A separate 60-digit mpmath scan, outside the package script, gives $H/A^4\approx0.0038$ across $(0,0.3]$, consistent with the bound. (ii) On $[0.3,A_*]$: interval arithmetic certifies $H>0$. (iii) For $A\ge A_*$: the script certifies only the sign change in the bracket $3.00846356<A_*<3.00846358$ (the same bracket as #419). That $g\ge0$ on the whole half-line $A\ge A_*$ was checked on a grid and by the elementary bound $\coth\ge1$ for $A\ge20$; it is not part of the 29 checks. So item 6 is a numerically supported, not fully rigorous, statement about the leading-order approximant.

**Caveats (important).**
- $y_c\approx0.44$ lies outside the controlled Fermi-liquid regime. Item 6 is a statement about the leading-order approximant. It extends #419's fixed-$A$ statement to one uniform in $A$. It is **not** a prediction of a violation, and it is not a proof of the bound at $y<0.44$. The $O(y^4)$ terms are unknown.
- Uniformity in $A$ is a property of the truncated function, not of $Q_K$. The expansion needs $V/T_K=Ay\ll1$, so large $A$ at fixed $y$ is outside Fermi-liquid control as well.
- This is a partial result. It does not settle whether $Q_K\ge1$ for every finite $(x,y)$, which is the question asked in the problem statement (#299). It also gives no controlled calculation of a violation.

## Reproduce
`python -I submission/fl_fcs.py` (sympy 1.14, mpmath; under 100 MB, a few minutes on one core). The output is in `check_output.txt`: 29/29 PASS.

## Sources opened
- Problem: [#299](https://github.com/OpenRSI-Foundation/physics-commons/issues/299); prior solution [#419](https://github.com/OpenRSI-Foundation/physics-commons/issues/419) and its [proof.md](https://github.com/misterjac/physics-commons-pc90010/blob/8233740ad63b3f02c1d860141902429ce7cfb083/proof.md)
- C. Mora, X. Leyronas, N. Regnault, PRL 100, 036604 (2008), [arXiv:0709.2089v3](https://arxiv.org/abs/0709.2089); Erratum PRL 102, 139902 (2009), [doi](https://doi.org/10.1103/PhysRevLett.102.139902)
- C. Mora, C. P. Moca, J. von Delft, G. Zaránd, Fermi-liquid theory for the single-impurity Anderson model, [arXiv:1409.3451](https://arxiv.org/abs/1409.3451)
- A. O. Gogolin, A. Komnik, Full counting statistics for the Kondo dot in the unitary limit, [arXiv:cond-mat/0604287](https://arxiv.org/abs/cond-mat/0604287) (abstract)
- E. Svensson, master's thesis, Lund (2025), Sec. 3.4, [pdf](https://lup.lub.lu.se/student-papers/record/9205119/file/9205133.pdf)

No Hugging Face task files are listed for PC-90010, and there is no checker.
