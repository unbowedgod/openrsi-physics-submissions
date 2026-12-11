# PC-432 · Which dressed-cluster weights can be measured?

**Finite-volume partial result, 3 December 2026.** At fixed bath number, a complete count of atoms outside a specified Fermi sea measures its zero-hole weight. The overlap with a specified internal cluster state also depends on coherences. For a trimer or tetramer of fixed total momentum, two phase settings per pair of determinants recover each complex coherence. One phase setting per pair and one shared occupation measurement recover one chosen channel weight. These statements include mixed states within the momentum sector.

An independent exact calculation certifies the following obstruction in the interacting eleven-mode box defined below. Each listed eigenspace has dimension exactly two. A chiral state and its conjugate have identical configuration-by-configuration ejection spectra. Their overlaps with the same polarized source differ. Interval endpoints in the table are outward rational bounds.

| Quantity | Two bath constituents (trimer trial) | Three bath constituents (tetramer trial) |
|---|---:|---:|
| Energy of strongest source line | [−10.95460047744, −10.95460047743] | [3.20573558800, 3.20573558801] |
| Channel weight of the state selected by the source | [0.31444829283, 0.31444829284] | [0.40584231731, 0.40584231732] |
| Channel weight of its conjugate | exactly 0 | exactly 0 |
| Zero-hole weight of either member | [0.76931594002, 0.76931594003] | [0.81101022647, 0.81101022648] |
| Vacuum energy variance of the source trial | $242816/1089$ | $244976/1089$ |

**Scope for PC-432.** This is a partial operational construction for the public problem. The two positive vacuum variances disqualify the trial functions as vacuum eigenchannels. The doublets certify loss of phase information in one Hamiltonian. Identification of a physical 3D bound trimeron or tetrameron, its continuum residue, and realization of the coherent readout in a gas remain open in this package. [Public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-432) · [Exact program](r3_verify.py) · [Run output](../check_output.txt)

## Reference, preparation and zero-hole count

Fix a periodic box, one impurity and $N$ identical spin-polarized bath atoms. Their momenta add as vectors in $(2\pi/L)\mathbb Z^3$. Choose a determinant sea $S$ of $N-n$ atoms, including the orbitals on any partially filled shell. Here $n=0,1,2,3$ gives impurity, dimer, trimer and tetramer references. At total momentum $K$, canonical determinants are $|p,C\rangle$ with $C$ an ordered set of $N$ bath momenta and $p=K-\sum_{q\in C}q$. Put the impurity first. This keeps the exchange signs entirely in the bath determinant.

For an internally specified, normalized vacuum wavefunction $\phi$ at center-of-mass momentum $K-P_S$, $P_S=\sum_{q\in S}q$, let $A$ run over ordered $n$-element sets. Its impurity momentum is implicit. With increasing bath labels in each product, the source operator is
$$
 C^\dagger_\phi=\sum_A\phi(A)d^\dagger_{K-P_S-\sum_{q\in A}q}
                    \prod_{q\in A}^{\rm ordered}c^\dagger_q .
$$
Terms with occupied sea orbitals vanish by exclusion. The surviving determinants are orthogonal. For $D_\phi>0$ the normalized vector $C^\dagger_\phi|S\rangle/\sqrt{D_\phi}$ is

$$
 r_\phi=\frac1{\sqrt{D_\phi}}\sum_{A\cap S=\varnothing}
 \epsilon(A,S)\,\phi(A)\,|K-P_S-\textstyle\sum_{q\in A}q,\ A\cup S\rangle,\qquad
 D_\phi=\sum_{A\cap S=\varnothing}|\phi(A)|^2 .
$$

Here $\epsilon(A,S)$ sorts the concatenation of the ordered lists $(A,S)$ into canonical bath order. Ordered-set coefficients absorb the usual factorial. $D_\phi$ is the surviving norm, and complete blocking gives zero source strength. Specifying the level and polarization matters. For a density matrix $\rho$, the rank-one weight is $Z_\phi=\langle r_\phi|\rho|r_\phi\rangle$. For several blocked bound states arranged as columns of $B$, the weight of their span is $\operatorname{Tr}\{\rho B(B^\dagger B)^+B^\dagger\}$, since a singular value decomposition gives the orthogonal projector onto the nonzero left singular directions, including when blocking makes the columns dependent.

Let $P_0=\prod_{q\in S}n_q$ on the chosen number sector. For every determinant, with $h=|S\setminus C|$ holes,
$$
 N_{\rm out}=|C\setminus S|=N-|C\cap S|=n+h,\qquad
 {\bf1}_{\{N_{\rm out}=n\}}=P_0 .
$$
Equality on the full occupation basis proves an operator identity, hence $W_n=\operatorname{Tr}(\rho P_0)=\Pr(N_{\rm out}=n)$ for every state and $0\le Z_\phi\le W_n$. The zero-hole space includes scattering configurations. At $n=0$ and fixed $K$ it has only one state. If the preparation spans several total momenta, the count alone sums their zero-hole weights. A conditional weight in sector $K$ also requires its sector tag and population.

A recoil-free flip $T=\sum_p s^\dagger_p d_p$ into an empty, free spectator channel preserves the bath occupations and is an isometry on the addressed one-impurity sector. A sudden coherent swap permits this count for an arbitrary preparation. For a stationary input and a weak frequency scan, sum all tagged counts over the full detuning range and divide by the total calibrated transfer strength. Uniform tagging, complete counting, or a validated response correction is required. For an eigenstate of energy $E$ the resolved probability measure has mass $|\psi_{p,C}|^2$ at detuning $E_f(p,C)-E$, after subtracting the internal splitting. Resolving final energy before the phase-sensitive rotations can dephase the outgoing state. The coherent protocol below uses a fresh preparation and a transfer that preserves its phases. [Liu, Shi, Parish and Levinsen, RF spectral functions and sum rules](https://arxiv.org/pdf/2002.01211)

Injection gives a second operational definition. A calibrated entrance operator with $O|i\rangle\propto r_\phi$ has normalized line weight $\langle r_\phi|\Pi_E|r_\phi\rangle$, by the spectral decomposition. For a window use its spectral projector, and for a simple line this equals that eigenstate's $Z_\phi$. At a degenerate line the area sums over the eigenspace. A precursor must supply the constituents, momentum and angular symmetry of the specified reference, with a known transfer form factor. Qu, Dolgirev, Demler and Shi worked out a molecular entrance of this kind in 2D. Lan and Lobo posed the complex-residue question and described the vacuum references and their dressing in 3D. [Qu et al., Eqs. 33 and 37–38, Appendix A](https://arxiv.org/html/2209.10998) · [Lan and Lobo, §II and note 30](https://arxiv.org/html/1404.3220v1)

## Why equal-energy ejection can lose the channel weight

Let $H$ be real symmetric in the canonical momentum determinants. Let $R$ be a real signed quarter-turn preserving the cutoff and momentum sector, with $[H,R]=0$. Coefficient conjugation $J$ fixes each determinant. Physical time reversal can also reverse its momentum. For a normalized $Rr=-ir$, choose an energy with $a=\|\Pi_Er\|^2>0$ and put $\psi=\Pi_Er/\sqrt a$. At least one such energy exists by completeness in finite dimension. $J\psi$ is another eigenstate of the same $H$ at the same $E$. Its quarter-turn eigenvalue is $+i$, so it is orthogonal to $r$ and to $\psi$. Thus $Z_r(\psi)=a$ and $Z_r(J\psi)=0$. Each outgoing occupation probability, kinetic energy and initial energy agrees. Unrotated measurements can retain every momentum and detuning and still give identical data. A real reference up to phase, the no-hole projector, and a conjugation-invariant multiplet projector give equal weights to these particular partners. Preparation of a particular member needs polarization information.

### Exact certificate for the eleven-mode regulator

The bath modes are the nine $(x,y,0)$ with $x,y\in\{-1,0,1\}$ and $(0,0,\pm1)$. Take $K=0$, $m/M=10$, $g_\Lambda/V=-2$ and $S=\{0\}$ in medium, with $m$ the bath mass and $M$ the impurity mass. The impurity carries the determined recoil without an independent momentum cutoff. In bath kinetic units $T(C)=\sum_{q\in C}|q|^2+10|\sum_{q\in C}q|^2$. A bath collision fixes the opposite impurity recoil. On ordered bath determinants the contact term is $-2\,\mathrm d\Gamma(ee^T)$, with $e$ the eleven-component vector of ones. To compute the fermionic signs, take the exterior power of $I+t ee^T$. In every minor all terms of degree at least two vanish by proportional columns. The linear coefficient is the one-body operator lifted to the exterior power. Hence the full matrix is
$$
 H_{CD}=(T(C)+2)\delta_{CD}-2\det[(I+ee^T)_{C,D}] .
$$
The verifier evaluates these integer minors, verifies symmetry and the signed rotation on every row, and verifies $R^4=I$ for the rotation $(x,y,z)\mapsto(-y,x,z)$. In vacuum the trial is $f=(k_1-k_2)_x+i(k_1-k_2)_y$ or the $x+iy$ component of $(k_2-k_1)\times(k_3-k_1)$. Their real and imaginary parts are determinants of coordinate columns including the constant orbital. Since the normalized constant orbital is occupied exactly once, $\mathrm d\Gamma(ee^T)f=11f$ for both functions. The verifier also checks $Hf(C)=(T(C)-22)f(C)$ at every configuration. On nonzero entries, $Hf/f$ ranges from $-20$ to $31$ for two constituents and from $-9$ to $42$ for three. An eigenfunction would have a single ratio.

| Exact vacuum test | Two constituents | Three constituents |
|---|---:|---:|
| Vacuum dimension | 55 | 165 |
| $\langle f,f\rangle$ | 132 | 264 |
| $\langle f,Hf\rangle$ | −76 | 1792 |
| $\langle Hf,Hf\rangle$ | 29476 | 71552 |
| $\lVert f\rVert^2\lVert Hf\rVert^2-\lvert\langle f,Hf\rangle\rvert^2$ | 3885056 | 15678464 |

Dividing the last row by $\|f\|^4$ gives the two variances in the opening table. The same polynomials extended to unrestricted momenta also lack decay for continuum normalization. Pauli blocking the finite trials gives $D_\phi=10/11$ in both cases. The resulting references have 44 and 64 nonzero components in medium dimensions 165 and 330.

For the spectral certificate write the unnormalized blocked trial as $u+iv$. The integer rotation obeys $Ru=v,\ Rv=-u$. Elimination on $u,Hu,H^2u,\ldots$ computes the first monic annihilating polynomial $p$ and checks $p(H)u=0$ componentwise. It has degree 32 in each sector. By the spectral theorem a minimal annihilator of a vector has as its roots precisely the distinct energies onto which that vector projects. The product of the corresponding distinct linear factors annihilates it. Exact grid zeros and sign changes on a rational mesh isolate all 32 roots, exhausting the degree. For each root $E$, compute the vector-valued polynomial
$$
 V(E)=\left[\frac{p(t)-p(E)}{t-E}\right]_{t=H}u=p'(E)\Pi_Eu .
$$
On each other source-visible eigenspace the divided difference vanishes, while on the selected one it equals $p'(E)$. Since the projected real and imaginary parts are related by $R$, they have equal norm. The normalized complex source line area is $\langle u,V(E)\rangle/(\|u\|^2p'(E))$. Integer bisection and outward polynomial interval evaluation bound every area. The program selects the unique largest area from these bounds alone. The next-largest areas lie in $[0.25324144129,0.25324144130]$ and $[0.38575755137,0.38575755138]$. At the chosen root it also bounds the squared overlaps and zero-hole mass directly from the coordinates of $V(E)+iRV(E)$. The conjugate overlap vanishes exactly by orthogonality of the two quarter-turn characters.

Full-space multiplicities can be certified without an eigenvalue-gap tolerance. Each of the 32 roots has two independent eigenvectors by the rotation and conjugation argument. For the complementary bound, independent vectors in the image of $p(H)$ modulo the prime 1009 give ranks at least 101 and 266 in dimensions 165 and 330. The verifier constructs them from $H^jp(H)e_k$ and checks independence by modular elimination. A nonzero minor modulo a prime is nonzero over the rationals, so the full kernel has dimension at most 64 in each case. Each of the 32 source-visible energies therefore has multiplicity exactly two.

## From rotated occupations to a matrix element

Choose distinct no-hole endpoints $a,b$ in the same $K$ sector. Match each exclusively occupied bath mode $u_j$ of $a$ to one $v_j$ of $b$. Their number is $r\le n$. Include an impurity link only when $p_a\ne p_b$, giving $d=r+{\bf1}_{p_a\ne p_b}$. Act with disjoint balanced orbital rotations in the full outgoing space. A shared *spatial* momentum between species is allowed. The common bath modes, including the sea, are spectators. Score a shot only if all common occupations are present, including the unchanged impurity when applicable, and exactly one output of every active link is occupied in its species. The particle numbers then fix the remaining occupations. All other shots score zero. Probabilities below use the denominator of all preparations.

Take each back-propagated measured port to have orbital $(|u_j\rangle+\sigma_j e^{i\theta_j}|v_j\rangle)/\sqrt2$, $\sigma_j=\pm1$. Let $x$ indicate which inputs came from the $v$ end of each link. In the wedge of output orbitals keep the bath columns in the order of $a$, then sort the chosen bath labels. The resulting permutation sign is $s_x$. Multilinearity of the determinant gives the coefficient
$$
 2^{-d/2}s_x\,\prod_j\sigma_j^{x_j}\exp(i\textstyle\sum_j x_j\theta_j).
$$
The unchanged impurity contributes one factor of one, and an active impurity contributes one ordinary two-port amplitude. In $\langle v_\sigma|\rho|v_\sigma\rangle$ the coefficient of $\rho_{xy}=\langle x|\rho|y\rangle$ has phase $\exp[i(y-x)\cdot\theta]$. This convention fixes the sign of the imaginary quadrature.

Let $Q=\sum_{\sigma}(\prod_j\sigma_j)P_\sigma$ be output parity. For each link, summing $\sigma_j^{1+x_j+y_j}$ over both signs gives two exactly when $x_j\ne y_j$, and zero otherwise. Thus in the full space
$$
 Q(\boldsymbol\theta)=\sum_x s_xs_{\bar x}\,
       e^{i\sum_j(1-2x_j)\theta_j}\rho_{x,\bar x}.
 \tag{1}
$$
Here $\bar x$ is the bitwise complement. This identity explains why absolute joint counts, both ports of each pair, and the signs from common occupied modes matter. The certificate expands actual Slater minors and checks every matrix-unit coefficient, including outcomes with an unchanged impurity, negative endpoint signs and occupied spectator modes interleaved in the ordering.

### Which matching works for every pair with $r\le3$?

Orient the bath kicks as $\delta_j=v_j-u_j$, and let $D=\sum_j\delta_j$. If $D\ne0$, the impurity moves by $-D$. If $D=0$, it stays put, and there is no zero-kick link. All included kicks are nonzero and their sum is zero. A hybrid with switched set $x$ has total momentum $K+D_x$, where $D_x$ sums its switched kicks. Fixed $K$ admits only the two endpoints precisely when every nonempty proper switched subset has nonzero sum.

| Exclusive bath modes | Reason |
|---|---|
| $r=0$ | The endpoints coincide, including the impurity. Direct occupation gives the diagonal. |
| $r=1$ or $2$ | Disjoint endpoints exclude $D=0$ for $r=1$. With two or three active links, each proper nonempty subset or its complement is a singleton. Its sum is nonzero. This also handles $r=2,D=0$. |
| $r=3,D=0$ | There are three nonzero bath kicks. The same singleton argument applies, even for two identical kicks. |
| $r=3,D\ne0$ | Four active links permit an interior zero sum only as a pair with zero sum. In that pair or its complement, $-D$ must cancel one bath kick. Thus failure is equivalent to some matched edge $u_j\mapsto u_j+D$. |

To repair the last case, mark the edges $u\mapsto u+D$ present in the target set. Addition by $D$ is injective, so these edges use each source and each target at most once. Complete them arbitrarily to a bijection of the two triples. Cyclically shift the three assigned targets by one place. Every marked source now has a different target, and $D$ is unchanged since it depends only on the endpoint sets. This proves the rule for arbitrary momenta, in arbitrary dimension, including repeated bath kicks or equality of a bath and impurity kick.

The verifier classifies all proper subset coefficient vectors symbolically and checks every one of the 34 partial injections on three labels, including every completion. Two nine-mode grids provide independent concrete tests. Across a collinear grid and a three-dimensional grid, 23,328 oriented matchings were tested. For $r=3$ the uncorrected choices admitted interior fixed-$K$ hybrids in 2,402 and 924 cases, respectively. After repair the count was zero. The tests include 564 triple matchings with equal impurity momentum and 4,210 triple matchings with repeated kicks.

For an explicit failure take $S=\{0\}$ on a line, $A=(1,2,7)$ and $B=(3,4,5)$ at $K=0$. Pairing in the displayed order gives kicks $(2,2,-2,-2)$, with impurity last. The equal-amplitude superposition of $(p,C)=(-10,\{0,2,3,5\})$ and $(-12,\{0,1,4,7\})$ has $\rho_{ab}=0$ but $Q(0)=-1$ in canonical order. The cyclic construction gives targets $(4,5,3)$ and $Q(0)=0$. Round 2's other allowed choice $(4,3,5)$ also passes the matrix-unit test. [Independent numerical matching check](r2_verify.py)

### One and two phase settings

Under a valid matching and fixed input $K$, only $a,b$ survive in the selected port patterns. Set $s=s_0s_{\bf1}$ and $\Phi=\sum_j\theta_j$. Equation (1) reduces to $Q(\Phi)=2s\operatorname{Re}(e^{i\Phi}\rho_{ab})$. Here $Q(\Phi)$ denotes this reduced expression. The two settings therefore give
$$
 \boxed{\displaystyle \rho_{ab}=\frac{s}{2}\,[Q(0)-iQ(\pi/2)].}
$$
For common link phase $\theta$, use $\theta=0,\pi/(2d)$. Equivalently put the whole phase on a single calibrated link. The code checks the equal-phase Laurent polynomial and the single-link implementation independently. One setting within this balanced scheme cannot determine both quadratures. Opposite coherences $\pm i e^{-i\Phi}/2$ on equally populated endpoints give the same probability in every port at that setting.

For a chosen $r_\phi$, write $r_a=\langle a|r_\phi\rangle$ and $w_{ab}=r_a^*r_b$. The pair contribution is
$$
 2\operatorname{Re}(w_{ab}\rho_{ab})=s|w_{ab}|\,Q(\arg w_{ab}).
$$
Skip zero coefficients. Add the contributions over unordered pairs to the shared diagonal $\sum_a |r_a|^2\rho_{aa}$ from one unrotated joint occupation measurement. A reference supported on $L_s$ determinants may require $\binom{L_s}{2}$ pair geometries and repeated shots at each geometry. The setting count is per pair. As an exact end-to-end test, a mixed input carrying weight on a rejected hole state and a three-determinant reference give
$$
 \frac{313}{1320}+\frac1{165}+\frac7{110}-\frac1{30}=\frac{361}{1320}.
$$
Direct evaluation of $\langle r_\phi|\rho|r_\phi\rangle$ gives the same rational value for each constituent count. The two fixtures use the same amplitudes on different determinants.

The finite setting count assumes finite reference support. If the retained configurations omit squared reference norm $\eta<1$, let $r'$ be the normalized projection of $r_\phi$. Their overlap is $\sqrt{1-\eta}$. On their span the difference of the two rank-one projectors is traceless and has operator norm $\sqrt{\eta}$, as follows by diagonalizing in the plane containing the two vectors. It vanishes on the orthogonal complement. Thus the change in the reported weight is at most $\sqrt{\eta}$ for every density matrix.

### Momentum mixtures and a recovery when sectors remain coherent

For an incoherent mixture of total momenta, $\rho_{x,\bar x}$ can contribute only when $K+D_x=K-D_x$. In the ordinary box $2D_x=0$ implies $D_x=0$. The repaired matching therefore isolates the endpoints in the **all-port parity** even if other sectors have populated hybrids. The result is the unconditioned matrix element of the full density matrix. To quote the result per preparation in $K$, divide by its nonzero sector probability. A single positive port can contain other sectors' populations. Its two-endpoint diagonal baseline is justified only when the preparation excludes those populations.

For a general ensemble the precise nuisance term is the sum in (1) over $x\notin\{0,\mathbf1\}$. Vanishing of these unwanted complementary coherences suffices even if unrelated coherences span different momenta. Their net contribution at a given phase can also cancel. As a counterexample take one bath link $0\to2$ and the impurity link $0\to-2$. The endpoints have $K=0$. The two interiors $(p,k)=(0,2),(-2,0)$ have total momenta $+2,-2$. Their equal coherent superposition has $\rho_{ab}=0$ and $Q(0)=1$. Dephasing in total momentum gives $Q(0)=0$. Common occupied modes can be appended to embed the example in either constituent count. This also exposes the assumption on momentum addition. Modulo four the two interiors have identical crystal momentum, so even a momentum-diagonal state on such a lattice can give the spurious unit signal.

There is a phase-cycling alternative for arbitrary cross-sector coherence. With equal link phases $\theta$, every term of (1) is a harmonic $h=d-2|x|$. Only $x=0$ gives $+d$. Sampling $\theta_j=\pi j/(d+1)$, $0\le j\le d$, gives
$$
 \rho_{ab}=\frac{s}{d+1}\sum_{j=0}^d e^{-id\theta_j}Q(\theta_j).
$$
The factors $e^{-2\pi i j|x|/(d+1)}$ annihilate every other term. For one selected real contribution, average $s|w|(-1)^jQ((\arg w+\pi j)/d)$ over $0\le j<d$. The alternating sign leaves the root-of-unity sum over $e^{-2\pi i j|x|/d}$, so exactly $|x|=0,d$ survive. This is the phase-shifted GHZ endpoint-coherence decomposition applied to the Slater ports. Round 1's $2d+1$ equal-spaced phases over $2\pi$ also extract the highest harmonic using just the all-positive port and its $2^{-d}$ scale. Indeed the single-port probability has harmonics $|y|-|x|$ and only $x=0,y=\mathbf1$ gives $+d$. Multiplying the extracted coefficient by $2^d s$ gives $\rho_{ab}$. The program verifies all three harmonic filters by integer exponent arithmetic. [Gühne, Lu, Gao and Pan, Eqs. 4–6](https://arxiv.org/pdf/0706.2432) · [Single-port simulation](verify.py)

## Physical interpretation and experimental feasibility

A physical trimer or tetramer reference needs a normalizable 3D vacuum solution for specified masses, scattering parameters, short-distance condition, total momentum and angular channel. Its energy must lie below the lowest allowed breakup threshold, including dimer plus atom for a trimer and trimer plus atom when that channel is open for a tetramer. The eleven bath modes implement an anisotropic laboratory-frame cutoff. A physical calculation would require matching the regulated interaction to two-body scattering, controlling cutoff and volume errors for the wavefunction and its thresholds, applying Pauli blocking at the specified density, and tracking the in-medium pole against continua. An unresolved energy window gives a window weight. The physical 3D bound residues remain undetermined.

The parity protocol assumes repeatable preparation, a phase-preserving broadband transfer or calibrated quench, individually addressable disjoint rotations, and joint detection of both output ports and the common occupations. For a free-gas Bragg drive of momentum $q$, the transition frequency is $(2k\cdot q+|q|^2)/(2m)$. At $q=(1,0,0)$ the links starting at $(0,0,0)$ and $(0,1,0)$ are frequency degenerate. Translating all drive phases by a common displacement contributes $\sum_j\delta_j\cdot x_0=0$ to the endpoint phase, including the impurity kick. The experiment therefore needs control of a phase sum that actually changes. It also needs calibration of transfer, crosstalk and loss. Holten et al. demonstrated spin-resolved momentum detection in a mesoscopic 2D gas. Meier, An and Gadway controlled Bragg links on a synthetic momentum lattice. An implementation of the full protocol for the dressed 3D complex remains open. [Holten et al.](https://arxiv.org/abs/2109.11511) · [Meier, An and Gadway](https://arxiv.org/abs/1601.05785)

## Precedents and scope of the contribution

Lan and Lobo motivate the dressed few-body references. Qu et al. derive a molecular entrance in two dimensions. Liu, Peng and Cui analyze sector weights and momentum correlations on a common sea in two dimensions. They provide context for the distinction between a sector count and a specified internal channel. [Lan and Lobo](https://arxiv.org/html/1404.3220v1) · [Qu et al.](https://arxiv.org/html/2209.10998) · [Liu, Peng and Cui](https://arxiv.org/pdf/2202.03623)

Leibfried et al. used phase-dependent parity to measure many-ion coherence. Gühne, Lu, Gao and Pan decomposed endpoint coherence into local rotated measurements. Zhao, Rubin and Miyake developed fermionic partial tomography with orbital transformations. The construction here uses the entire specified sea and its common spectators, a momentum-dependent matching, and the equality of initial energies in the ejection obstruction. [Leibfried et al.](https://qudev.phys.ethz.ch/static/website-2008-2015/content/courses/QSIT11/pdfs/Leibfried2005.pdf) · [Gühne et al.](https://arxiv.org/pdf/0706.2432) · [Zhao et al.](https://arxiv.org/abs/2010.16094)

The [work log](../log.md) traces the local derivations and independent checks. The [README](../README.md) gives commands and the catalog's verification status.
