# Partial bounds on long-time mean energy for the periodic Kuramoto–Sivashinsky equation

PC-695 · 3 December 2026

For the full real, mean-zero periodic Kuramoto–Sivashinsky equation, the time-averaged energy satisfies **$M(L)<7.3$ for $1\le L\le3/2$** and **$M(L)<9.6$ for $1\le L\le31/20$**. Both estimates include infinitely many Fourier modes. Near onset the maximal energy has the expansion $48h-284h^2+(14434/15)h^3+O(h^4)$, $h=L-1$. On this sufficiently small right neighborhood, every solution converges either to zero or to a translate of the primary steady wave.

The primary branch has a strict local energy maximum $E_*$. The certified endpoints below enclose the same saddle-node periodic orbit that Kokubu, Wilczak and Zgliczyński proved in 2007. Their published Newton image already gives a rigorous energy floor within $1.055\times10^{-11}$ of $E_*$. For **every real $L\ge336$**, a repeated steady wave gives $M(L)\ge E_*-20/L^2$. The unrestricted length-independent upper bound on total energy remains open in this work. [Kokubu–Wilczak–Zgliczyński, §7, Lemma 9 and Theorem 12](https://www.math.kyoto-u.ac.jp/~kokubu/preprints/cocoon_piotr.pdf#page=18)

| Quantity | Lower endpoint | Upper endpoint |
| --- | ---: | ---: |
| Peak wavenumber $k_*$ | 0.8370522605834079151964764148634 | 0.8370522605834079151964764148635 |
| Length parameter $L_*=1/k_*$ | 1.194668537545100134082416456413 | 1.194668537545100134082416456414 |
| Physical energy $E_*$ | 3.2066886628794510576139695782403351957273146670 | 3.2066886628794510576139695782403351957273146671 |
| Michelson parameter $c_\infty=\sqrt{E_*/2}$ | 1.26623233706919897505436882985385028840288955 | 1.26623233706919897505436882985385028840288956 |

Decimals in the table are outward enclosures. In particular $E_*>3.206688662879451057613969578$. The peak is local along the branch. Whether another solution at the peak length, or another length, has larger average energy is unresolved.

## Statement, attribution and verification scope

Use physical period $\ell=2\pi L$, normalized spatial integral $\langle g\rangle=\ell^{-1}\int_0^\ell g(x)\,dx$, and time average $[g]_T=T^{-1}\int_0^T g(t)\,dt$. The public question asks whether $\sup_{L\ge1}M(L)$ is finite, where
$$
 u_t+uu_x+u_{xx}+u_{xxxx}=0,\qquad E(t)=\langle u^2\rangle,\qquad
 M(L)=\sup_{u_0}\limsup_{T\to\infty}[E]_T .
$$
Every smooth real mean-zero datum of period $\ell$ is admissible, including one with a smaller fundamental period. Both averages and the order of supremum and limsup matter. [OpenRSI public statement, PC-000695](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [AIM problem 225](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/225-kuramoto-sivashinsky-energy-density.md)

The stationary profiles in §§4–6 are admissible examples for the lower bound. Sections 1–2 allow arbitrary phases and time dependence. Section 3 controls every fixed positive physical wavenumber uniformly in the period. The [exact checker](r3_check.py) contains the input parameters and regenerates the certificate data. It uses integers and rational numbers to establish the finite inequalities in the proof. The functional-analytic deductions below use the cited theorems. The [complete local output](../check_output.txt) records the bounds and numerical enclosures.

Michelson analyzed the steady spatial ODE and its small-amplitude periodic solutions. Arioli and Koch rigorously continued odd stationary branches. Kubica, Zgliczyński and Kalita verified an odd-space pitchfork and connecting orbits. Cubillos, Granero-Belinchón and Sampedro also constructed local odd branches. Goluskin and Fantuzzi computed a primary energy peak near 3.2067 at $L\simeq1.1947$, described its repetitions, and bounded averages for odd solutions with numerical semidefinite programs, including full-PDE tail estimates for part of their study. These contributions precede the computations here. [Michelson, §3](https://chaosbk.physics.gatech.edu/library/Michelson.SteadyKS.pdf) · [Arioli–Koch](https://re.public.polimi.it/handle/11311/571740) · [Kubica–Zgliczyński–Kalita](https://arxiv.org/html/2312.08125v2) · [Cubillos–Granero-Belinchón–Sampedro, §3](https://arxiv.org/html/2602.08107v2) · [Goluskin–Fantuzzi, §3 and Fig. 1](https://arxiv.org/pdf/1802.08240#page=15)

## 1. A strict cap for arbitrary phases and the entire tail

Put $k=L^{-1}$ and $c_n=\langle u e^{-inkx}\rangle$. Then $c_0=0$, $c_{-n}=\bar c_n$. Write $a=c_1,b=c_2,A=|a|,B=|b|,\ H_j^2=\sum_{n\ge j}|c_n|^2$. For $1\le L<2$ let $\lambda=k^2(1-k^2)$, $\mu_n=n^2k^2(n^2k^2-1)$ and $J=\sum_{n\ge2}\mu_n|c_n|^2$. The positive rates increase for $n\ge2$. Parseval on both Fourier signs and integration by parts give
$$
 E=2(A^2+H_2^2),\qquad E'=4(\lambda A^2-J),\qquad
 [J]_T=\lambda[A^2]_T+(E(0)-E(T))/(4T).
$$
Ingimarson, Kukavica and Xu (IKX) give eventual boundedness for each fixed length, including a common absorbing bound over compact sets of lengths. Consequently the endpoints vanish after division by $T$ for each datum. The supremum over data comes later. [IKX, Theorem 2.1](https://arxiv.org/html/2611.04134v1)

The nonlinear Fourier coefficient is $-ink\sum_j c_jc_{n-j}/2$. Pairing the negative and positive indices gives
$$
 a'=\lambda a-ik\bar a b-ik\sum_{j\ge2}\bar c_jc_{j+1},\qquad
 b'=-\mu_2 b-ik a^2-2ik\sum_{j\ge1}\bar c_jc_{j+2}.
$$
The last sums with their factors have norms at most $kH_2H_3$ and $2k(A|c_3|+H_2H_4)$, respectively. For $S=A^2+B^2$ set $G=-\operatorname{Im}(b\bar a^2)/S$ and $G(0,0)=0$. Its separate real gradient norms are at most $2AB/S$ and $A^2/S$. One way to verify the derivatives is to rotate and scale to $a=1,\ b=x+iy$. The gradient numerator $S^2DG$ then has components $(-2y|b|^2,2xS,2xy,-S+2y^2)$. The checker verifies the squared-norm identities and both directional derivatives by polynomial interpolation on nine distinct values of each of $x,y$. The degrees in each variable are at most eight. Homogeneity and rotation give the general formulas at $A>0$, and direct evaluation handles $A=0,B>0$.

These bounds make the continuous extension globally Lipschitz by integrating on line segments, splitting at the origin if necessary. Its composition with a smooth trajectory is absolutely continuous on compact time intervals. On the set $a=b=0$ this composition is zero and its derivative vanishes almost everywhere there. The lower differential inequality below holds there as well. For $S>0$, write $p=B^2/S$. The linear contribution to $G'$ is $(-\mu_2+2(\mu_2+\lambda)p)G$, bounded below by $-\mu_2 B$ when $\lambda/\mu_2\le1$. Indeed $|G|\le(1-p)B$ and $(4p-1)(1-p)\le9/16$. The two low-mode nonlinear terms conserve $S$ and contribute $k(A^2-3A^2B^2/S)$. Since $|G|\le B$, its averaged derivative tends to zero. Thus
$$
 G'/k\ \ge\ A^2-3A^2B^2/S-(\mu_2/k)B-H_2H_3-2A|c_3|-2H_2H_4 .
$$

Choose a subsequence attaining the **total** energy limsup for one datum. Pass to a further subsequence with $[A^2]_T\to X$. If $X=0$, the energy identity and $H_2^2\le J/\mu_2$ give zero total mean. At $L=1$, $[J]_T\to0$, the $G'$ inequality gives $X=0$ by Cauchy–Schwarz and boundedness of $[A^2]_T$. Otherwise define $x=L^2$ and $r_j=\lambda/\mu_j=(x-1)/(j^2(j^2-x))$. Let $r=r_2,\ s=r_3,\ v=r_4$. Extract limits $\theta_3,\theta_4$ for the contributions of $n=3$ and $n\ge4$ to $[J]_T/(\lambda X)$, and put $t^2=\theta_3+\theta_4$. Then
$$
 0\le t\le1,\quad [B^2]_T\longrightarrow X\beta,\quad
 \beta=r(1-t^2),\quad \limsup[H_2^2]_T\le X U,\qquad U=\beta+s t^2 .
$$
In particular the dissipation spent above mode two reduces the allowance for the total tail. Cauchy–Schwarz on $A^2/\sqrt S,\sqrt S$ gives $[A^2B^2/S]_T\le [A^2]_T[B^2]_T/[S]_T$ with the continuous zero convention. Also $\limsup[H_2H_3]_T\le Xt\sqrt{Us}$. Combining the separate dissipation shares for the remaining two products gives
$$
 \limsup([A|c_3|]_T+[H_2H_4]_T)
 \le X(\sqrt{s\theta_3}+\sqrt{Uv\theta_4})\le Xt\sqrt{s+Uv}.
$$
Consequently, with $D=1-3\beta/(1+\beta)-t(\sqrt{Us}+2\sqrt{s+Uv})$,
$$
 \sqrt X\,D\ \le\ k^{-1}\sqrt{\lambda\mu_2}\sqrt{1-t^2},\qquad
 \limsup[E]_T\le2X(1+U).
$$
All three dissipation shares sum to one. Every tail estimate above follows from the ordered rates and includes the full infinite sum.

For a candidate cap $C$, the exact two-variable comparison is
$$
 D>\sqrt{8(x-1)(4-x)(1+U)(1-t^2)/(C x^3)} . \tag{1}
$$
Here $\lambda\mu_2/k^2=4(x-1)(4-x)/x^3$. On a closed rectangle $[a,b]\times[t_0,t_1]$, the increasing rates $r_j$ are bounded at $b$. Both $\beta$ and $U$ are bounded above using $t_0$, since $s\le r$. Multiply the loss by $t_1$, and bound $(x-1)(4-x)/x^3$ by $(b-1)(4-a)/a^3$. Integer squares prove every upper square-root enclosure on a $2^{-50}$ grid. The checker starts each block with $[L_{\min}^2,L_{\max}^2]\times[0,1]$ and bisects each undecided rectangle along alternating axes until its entire closed box satisfies (1). Its child endpoints coincide. No gaps depend on rounding.

| Length block | Cap $C$ | Accepted rectangles | Smallest margin, rounded down |
| --- | ---: | ---: | ---: |
| $[1,3/2]$ | 7.3 | 383 | 0.000008038380 |
| $[3/2,31/20]$ | 9.6 | 707 | 0.000005678366 |
| $[31/20,8/5]$ | 15.5 | 1,075 | 0.000001093255 |
| $[8/5,5/3]$ | 81 | 436 | 0.000001795900 |
| $[5/3,169/100]$ | 560 | 1,375 | 0.000000720707 |

The strict inequalities survive the supremum. On a block let $m>0$ be its smallest certified margin. Since $D\le1$, (1) and the averaged inequalities give $\limsup[E]_T\le C(1-m)^2<C$. If $t=1$, $D>0$ already contradicts $X>0$. Each cap therefore also holds from $L=1$ up to its listed right endpoint, using the smaller preceding caps.

## 2. Which initial data attain the maximum near onset

Use $y=kx,\ \theta=k^4t,\ u=k^3 w,\ \delta=L^2-1$. On the fixed $2\pi$ circle,
$$
 w_\theta=-w_{yyyy}-(1+\delta)w_{yy}-ww_y,\qquad
 [E]_T=k^6[\langle w^2\rangle_y]_{k^4T}.
$$
The rescaling of the averages follows by substitution at both integration endpoints.

**Uniform localization.** For $\delta$ near zero, IKX gives a common $L^2$ absorbing bound after a common time, including when initial data vary without an amplitude restriction. For $|n|\ge2$, the linear damping is at least $c n^4$. In Duhamel's formula over one time unit the convolution coefficient of $w^2$ is bounded by $\langle w^2\rangle_y$. Thus $|w_n|\le C(e^{-cn^4}+|n|^{-3})$, giving a uniform $H^2$ bound. If $w$ is bounded in $H^j$, $j\ge2$, the algebra inequality bounds $|(w^2)_n|\le C_j(1+|n|)^{-j}$. The same integral gains another three powers per coefficient and bounds $H^{j+2}$ after one more unit. Finitely many low-mode derivatives are bounded by their equations. Uniform tails and diagonal extraction give convergence of time-translated solutions on compact time intervals in $H^4$, or in any fixed higher norm after further smoothing. The time translates pass to the limiting Fourier equations. This also constructs bounded complete trajectories through limit points. [IKX, Theorem 2.1](https://arxiv.org/html/2611.04134v1)

At $\delta=0$, energy on every bounded complete orbit is nonincreasing. Translate to times tending to $-\infty$ and extract a limiting complete orbit. Its energy is constant at the original past energy limit. Critical dissipation forces all modes $|n|\ge2$ of this limit to vanish. Its second equation gives $0=-i w_1^2$. The past energy limit is zero, hence the original entire orbit is zero. Consequently for every sufficiently small fixed neighborhood of zero in $H^4$, all long-time limit sets and all bounded complete states lie in that neighborhood for sufficiently small $\delta>0$. Otherwise a sequence $\delta_j\downarrow0$ and away-from-zero long-time states would yield a nonzero bounded complete state at criticality. Complete solutions have the same uniform absorbing bounds by starting them arbitrarily far back. Precompactness also gives eventual confinement of each forward orbit, by first localizing its limit set in a strictly smaller neighborhood. This argument gives no numerical right endpoint.

**Reduction for general data.** On the real mean-zero spaces $X=L^2,\ Y=H^2,\ Z=H^4$, the critical linear operator $A$ has domain $Z$, center modes $\pm1$, and remaining spectrum at most $-12$. The nonlinear and parameter terms map $Z$ smoothly to $Y$ and have zero linearization in the state at the critical origin. The diagonal resolvent has $X\to X$ norm at most $1/|\omega|$ at $i\omega$ and $Y\to Z$ norm $O(|\omega|^{-1/2})$, from $(1+n^2)/|i\omega+n^4-n^2|$. The stable semigroup has $Z\to Z$ norm at most $e^{-12t}$ and $Y\to Z$ norm at most $C(1+t^{-1/2})e^{-6t}$, so the stable Duhamel convolution is bounded also with exponential time weights of rate less than 6. These verify the spectral, regularity and stable-tracking hypotheses of the parameter-dependent center-manifold theorem. A cutoff depending on a squared Sobolev norm commutes with every translation and with $w(y)\mapsto-w(-y)$. Uniqueness in the cutoff graph construction gives a single equivariant graph. It contains all complete small orbits. Every orbit eventually confined to the local neighborhood exponentially tracks an orbit on that graph. [Haragus–Iooss, Ch. 2, Theorems 2.9, 2.17, 3.3, 3.13 and 3.23](https://link.springer.com/book/10.1007/978-0-85729-112-7)

For $a=w_1,\ p=|a|^2$, translation acts by $e^{i\phi}a$ and reflection by $-\bar a$. The reduced field takes the form $a_\theta=a f(p,\delta)$ with $f$ real. This follows by restriction to a reflection axis and rotation back, taking the graph smooth to sufficiently high finite order. At each small parameter the higher-mode graph has no constant or linear part by rotation equivariance. Thus $f(0,\delta)=\delta$. At criticality, the quadratic mode-2 invariance equation gives $w_2=-ia^2/12+O(|a|^3)$. Its contribution $-i\bar a w_2$ to mode 1 gives $f_p(0,0)=-1/12$. There is a unique small positive root $p_*(\delta)$ and $f_p<0$ in a common smaller neighborhood. The phase is constant. A complete orbit starting at $p>p_*$ must exit backwards because its backwards radial speed is bounded below away from zero between its starting radius and the outer boundary. Conversely the disk $0\le p\le p_*$ lifts to complete bounded solutions by solving $p_\theta=2pf$ in both directions. These are precisely the bounded complete states, which form the fixed-period global attractor by absorption and the precompactness above.

The energy on the graph is $k^6(2p+O(p^2))$ and increases strictly on this disk for small $\delta$. The higher-mode graph and its radial derivative are $O(|a|^2)$ and $O(|a|)$, and its squared norm is rotation invariant. The outer circle consists of stationary solutions. Only its translates attain the **instantaneous** energy maximum on the attractor. Each connecting orbit with $0<p<p_*$ approaches this circle at a fixed phase and attains its energy as a time average. Positive-time states on it supply smooth nonstationary maximizing initial data. More generally, by stable tracking and the scalar radial equation, every forward trajectory converges either to zero or to one translate. The energy then has an ordinary limit, hence so does its time average. Thus the maximizing initial data are exactly those outside the basin of convergence to zero at this length. An invariant probability measure with maximal mean energy must be supported on the equilibrium circle, by integration of the continuous nonnegative energy deficit.

**Physical coefficients.** Select the odd representative by rotating its first complex coefficient onto the imaginary axis, the fixed line of reflection. For steady solutions write $u=k v(y),\ \epsilon=k^2$. In $v v_y+v_{yy}+\epsilon v_{yyyy}=0$ let $t$ denote the first sine amplitude. Solve the higher odd modes by the analytic implicit function theorem $H^4_{\rm odd}\to L^2_{\rm odd}$ on the complement of mode 1. Dividing the remaining equation by $t$ gives derivative 1 in $\epsilon$ at $t=0,\epsilon=1$, hence an analytic $\epsilon(t)$. The half-period shift makes $\epsilon$ even and harmonic $n$ has parity $n$ in $t$. Induction on the product in $v v_y$ shows that harmonic $n$ starts no earlier than $t^n$. Thus knowing degrees 1 through 7 suffices through $\epsilon$'s sixth degree.

The checker multiplies $\sin(my)\cos(ny)$ directly, solves each nonsingular diagonal $n^4-n^2$, and uses mode 1 to obtain the next coefficient of $\epsilon$. With physical energy $e=\epsilon\sum v_n^2/2$, it gives
$$
 \epsilon=1-\frac{t^2}{48}-\frac{31t^4}{55296}-\frac{1069t^6}{35389440}+O(t^8),
 \qquad e=\frac{t^2}{2}-\frac{11t^4}{1152}-\frac{671t^6}{2654208}+O(t^8).
$$
Equating coefficients at $h=\epsilon^{-1/2}-1$, whose $t^2$ coefficient is positive, yields
$$
 \boxed{M(1+h)=48h-284h^2+\tfrac{14434}{15}h^3+O(h^4).}
$$
The equality with $M$ uses the global localization for all data. The same steady series alone gives the branch energy.

## 3. Heat-scale inequality for every length

Otto bounded normalized positive fractional derivatives with a logarithmic loss. Goldman, Josien and Otto obtained improved estimates on cubic spatial increments. IKX Theorem 2.1 gives $\|u(t)\|_{L^2(0,\ell)}\le C\ell^{5/6}$ for $t\ge\ell^{2/3}$. Squaring and dividing by $\ell$ already yields $M(L)=O(L^{2/3})$ with a stronger eventual pointwise time statement. For stationary profiles there are period-independent bounds. Cheskidov and Foias also give a conditional time-dependent estimate assuming pointwise control of fluctuations relative to spatially averaged energy. The arbitrary data in PC-695 carry no such hypothesis. [Otto, main bound](https://webdoc.sub.gwdg.de/ebook/serien/e/sfb611/386.pdf) · [Goldman–Josien–Otto, Theorem 1.1](https://arxiv.org/pdf/1503.06059) · [IKX, Theorem 2.1 and Proposition 3.2](https://arxiv.org/html/2611.04134v1) · [Cheskidov–Foias, Theorem 5.3 and Corollary 6.1](https://homepages.math.uic.edu/~acheskid/papers/Kuramoto-Sivashinsky.pdf#page=16)

Let $P_\sigma=e^{\sigma\partial_x^2},\ w=\partial_xP_\sigma u,\ X_\sigma=[\langle w^2\rangle]_T,\ Y_\sigma=[\langle w_x^2\rangle]_T,\ C_S=[\langle|\partial_xP_S u|^3\rangle]_T$, with $X=X_0,\ Y=Y_0$. Then $Y-X=(E(0)-E(T))/(2T)$ and $X^2\le[E]_T Y$ by space-time Cauchy–Schwarz. Hence $X,Y$ stay bounded for fixed data and length.

Here is a direct check of the terms retained from IKX's heat identity. Put $\tau=P_\sigma(u^2)-(P_\sigma u)^2$, $\Phi(z)=z|z|/2$, and regularize with $g(z)=\Phi_\eta'(z)=\sqrt{\eta^2+z^2}-\eta,\ \Phi_\eta(0)=0$. Then $|g'|\le1,\ g''>0$. In normalized space-time units, testing the smoothed differentiated equation with $g(w)$ and integrating over $0\le\sigma\le S$ gives transport $I_1$ and the linear terms
$$
 I_2=\int_0^S[\langle g'(w)w_x^2\rangle]_T\,d\sigma\le(X-X_S)/2,
$$
$$
 I_3=\left.[\langle g'(w) w_x^2\rangle]_T\right|_0^S+
        \int_0^S[\langle g'(w)w_{xx}^2\rangle]_T\,d\sigma
       \le Y+Y_S+(Y-Y_S)/2.
$$
Indeed $w_\sigma=w_{xx}$. For $I_2$ integrate $-g(w)w_{xx}$ in space. For $I_3$ integrate $-g(w)w_{\sigma\sigma}$ once in $\sigma$, then integrate each boundary term in space. The integrals of $w_x^2$ and $w_{xx}^2$ over heat time are half the corresponding energy drops.

For the transport, write $b=P_\sigma u$. Its differentiated flux is $(bw)_x+\tau_{xx}/2$, and $\tau_\sigma=\tau_{xx}+2w^2$. Two spatial integrations give
$\partial_\sigma\langle\tau g(w)\rangle
 =2\langle\tau_{xx}g(w)\rangle+2\langle w^2g(w)\rangle-\langle\tau g''(w)w_x^2\rangle$.
Thus $I_1$ consists of the negatives of the heat integrals of $w^2g(w)/2-w\Phi_\eta(w)$ and $\tau g''(w)w_x^2/4$, plus the endpoint $-[\langle\tau(S)g(w(S))\rangle]_T/4$. The first integrand is nonnegative because $zg(z)-2\Phi_\eta(z)$ vanishes at zero and has derivative $\eta-\eta^2/\sqrt{\eta^2+z^2}\ge0$. The second is nonnegative by the heat variance identity. In fact $\tau(S)=2\int_0^S P_{S-\sigma}(w(\sigma)^2)d\sigma\ge2S w(S)^2$ by Jensen and the semigroup law. For each finite $S,T$, smoothness and $|g(z)-|z||\le\eta$ allow $\eta\downarrow0$ in the time derivative and the boundary term. The latter contributes at most $-SC_S/2$. The limiting heat functional $H_S=\int_0^S\langle\Phi(w)\rangle d\sigma$ obeys $|H_S|\le E/4$ by the heat energy identity, uniformly in $S$. These steps use the regularization and variance mechanism of IKX. [IKX, Lemmas 4.1–4.2, Eqs. (4.4)–(4.14) and §4.3](https://arxiv.org/html/2611.04134v1#S4)

Multiplying by two and integrating in physical time gives
$$
 SC_S\le X-X_S+3Y+Y_S+2(H_S(0)-H_S(T))/T
       \le 4X+C_{u_0,L}/T. \tag{2}
$$
For the last step, $(q^2-1)e^{-2Sq^2}\le(q^2-1)e^{-2S}$ for both $|q|\le1$ and $|q|\ge1$, including equality at $|q|=1$. Multiply by $q^2[|c_n|^2]_T$ at $q=n/L$ and sum to bound $Y_S-X_S$ by $e^{-2S}(Y-X)$. The error in (2) can therefore be taken uniform at every positive heat scale for the fixed trajectory.

When $X>0$, Jensen with weights $q^2[|c_n|^2]_T/X$ gives $X_S\ge X e^{-2SY/X}$ and space-time Hölder gives $C_S\ge X_S^{3/2}$. Take $S=1/3$ on a sequence attaining a positive $\limsup X$, where $Y/X\to1$. Equation (2) gives $\limsup X=\limsup Y\le144e^2$. Zero upper limit is immediate. On the finite time interval,
$$
 (1-e^{-2S\kappa^2})[E_{\ge\kappa}]_T/2\le
 \int_0^S X_\sigma\,d\sigma\le3 S^{1/3}(4X+C_{u_0,L}/T)^{2/3}.
$$
The first inequality integrates the exact Fourier heat multiplier, counting both signs with $|q|\ge\kappa$. Also $[E_{\ge\kappa}]_T\le\kappa^{-4}Y$. For $S=a/\kappa^2$ the limiting first coefficient is bounded by $6(576e^2)^{2/3}a^{1/3}/(1-e^{-2a})$. The checker bounds exponentials by 19 Taylor terms with a geometric remainder and cubes the positive comparison. R2's $a=1$ gives a coefficient below 1830 and $a=19/20$ gives
$$
 \boxed{\limsup_T[E_{\ge\kappa}]_T\le
 \min\{1822\,\kappa^{-2/3},\ 144e^2\,\kappa^{-4}\}.}
$$
For $1/3<\alpha<2$, integrate the **finite-time** pair of bounds against $2\alpha\kappa^{2\alpha-1}$ on $(0,1)$ and $(1,\infty)$, then take the limsup of their coefficients. Positivity and the layer-cake identity yield
$$
 \limsup_T[\langle |\,|\partial_x|^\alpha u|^2\rangle]_T
 \le2\alpha\left(\frac{1822}{2\alpha-2/3}+\frac{144e^2}{4-2\alpha}\right).
$$
At $\alpha=2$ use the $Y$ bound directly. At $\alpha=1/3$ the low-frequency integral diverges logarithmically. At $\kappa=1/L$ the total bound is $1822 L^{2/3}$. A uniform bound on energy at wavenumbers tending to zero is still missing.

## 4. Validating an analytic family of steady waves

For $u=k v(kx),\ \epsilon=k^2$, write $v=\sum_{n\ge1} v_n\sin(ny)$. Dividing the steady equation of harmonic $n$ by $n$ gives
$$
 F_n=d_n(\epsilon)v_n+Q_n(v,v),\qquad d_n=\epsilon n^3-n .
$$
In the symmetric bilinear $Q$, each ordered pair $i,j$ contributes $v_i w_j/4$ to $i+j$ and its negative to the nonzero difference $|i-j|$. This sign follows by differentiating $v^2/2$. Equivalently, extend a coefficient vector by $v_{-j}=-v_j,v_0=0$. Then
$Q_n(v,v)=\frac14\sum_{j\ge1}v_j(v_{n-j}-v_{n+j})$
and $DQ(v)_{nj}=(v_{n-j}-v_{n+j})/2$, where $DQ(v)$ denotes the derivative of the quadratic map. The physical energy is $e(\epsilon)=\epsilon\sum v_n^2/2$.

Use the real norm $\|v\|_\nu=\sum_{n\ge1}\nu^n|v_n|,\ \nu=9/8$. Since $\nu^{|i-j|}\le\nu^{i+j}$, $\|Q(v,w)\|_\nu\le\|v\|_\nu\|w\|_\nu/2$. A solution in this space is a smooth periodic odd profile, analytic on each narrower strip $|\Im y|<\log\nu$.

**Full residual and all columns.** At $k_0=50000000/59733427,\ \epsilon_0=k_0^2$, the checker generates a 40-mode center $c$ on grid $2^{-184}$ by projected iteration. $B$ uses an eight-row inverse rounded to $2^{-80}$ and $1/d_n(\epsilon_0)$ for $n\ge9$. The map $T=I-BF$ is a bounded analytic expression on the sequence space after cancelling the tail diagonal or writing it as a bounded diagonal parameter perturbation. The residual is recomputed by signed convolution through **row 80**. The first discarded row 41 is nonzero, and $F_{80}(c)=c_{40}^2/4>0$. Beyond 80 the center residual is exactly zero. For $Z=\|I-BD_vF(c,\epsilon_0)\|$, columns $1$ through $48$ are counted to their full support $j+40$, using the weighted column norms $\sum_n|M_{nj}|\nu^{n-j}$. For every $j\ge49$ all nonlinear contributions lie above the dense head. Their preconditioned norm is at most $\|c\|_\nu/d_9(\epsilon_0)$, since $d_n>0$ and increases for $n\ge9$. The identity contribution cancels exactly there. The head compression of $I-BD_vF$ also has norm $<1$, so the square head product is invertible and $B$ is coordinatewise injective. A fixed point solves every original equation.

Put $Y_0=\|BF(c,\epsilon_0)\|_\nu,\ \beta=\|B\|,\ K=\|B D_3\|,\ H=\|B D_3 c\|_\nu$ with $D_3=\mathrm{diag}(n^3)$. The head maxima for $K$ are the $B$-column norms times $j^3$, and the infinite tail maximum is $1/(\epsilon_0-1/81)$. The following entries round upwards.

| Weighted estimate | Upper bound |
| --- | ---: |
| $Y_0$ | $5.4\times10^{-50}$ |
| $Z$, finite / all other columns | 0.007721802 / 0.008303871 |
| $\beta,\ K,\ H$ | 2.56510229, 5.10120085, 4.94796652 |
| $q=Z+\beta R+K\Delta$ | 0.14931199 |
| $Y_0+H\Delta+qR$ | 0.01983552 |

Take $\Delta=1/400,\ R=1/20$. On the closed parameter interval $|\epsilon-\epsilon_0|\le\Delta$, $T$ contracts the closed ball $\|v-c\|_\nu\le R$ into its interior. The implicit function theorem applies to $BF$ since its derivative is $I-DT$. This gives one analytic branch with unique profiles in the tube. A separate calculation with unit weights and radius $0.051$ gives contraction factor at most 0.14763655 and image radius at most 0.01768947. It supplies uniqueness also among unweighted $\ell^1$ profiles in that larger ordinary ball.

At the reference parameter the exact inequality $Y_0+(Z+\beta\rho)\rho<\rho$ holds with $\rho=10^{-48}$. Radius $10^{-53}$ fails already on the center residual with this preconditioner. The center lies within $4.4700\times10^{-17}$ in ordinary $\ell^1$ of the 14-mode center in the [first checker](check_r1.py). Its validated root lies in the original $10^{-16}$ ball. For any small sample ball about $b$ of weighted radius $\rho$, the physical energy error obeys
$$
 |e-\epsilon\|b\|_2^2/2|\le
 \epsilon\left(\max_n |b_n|\nu^{-n}\rho+\rho^2/(2\nu^2)\right).
$$
In particular the fixed-length wave energy is in $[3.20668866287945083211306466732129809,\ 3.20668866287945083211306466732129810]$. This wave falls below $3.206688662879451$. The stronger floor in this report uses the actual branch peak.

**Parameter derivatives.** Put $N=(1-q)^{-1}$. The bounds $\|\partial_\epsilon^j v\|_\nu\le A_j$ follow by differentiating the preconditioned equation at its exact solution, with
$$
\begin{aligned}
 A_1&=N(H+KR),\\
 A_2&=N(\beta A_1^2+2KA_1),\\
 A_3&=3N(\beta A_1+K)A_2,\\
 A_4&=N\{\beta(4A_1A_3+3A_2^2)+4KA_3\}.
\end{aligned}
$$
Here $D_v^2(BF)=2BQ$ has norm at most $\beta$, and differentiating the parameter-linear diagonal gives $jBD_3v^{(j-1)}$. The four bounds are at most $6.116258,\ 186.152144,\ 13648.157069,\ 1647660.102759$. For the energy pairings set $V=\|c\|_2+R/\nu,\ b_j=A_j/\nu,\ \bar\epsilon=\epsilon_0+\Delta$. Upper bounds for the first four absolute derivatives of $e$ are
$$
\begin{aligned}
 D_1&=V^2/2+\bar\epsilon V b_1,\\
 D_2&=2V b_1+\bar\epsilon(b_1^2+V b_2),\\
 D_3^{e}&=3(b_1^2+V b_2)+\bar\epsilon(3b_1b_2+V b_3),\\
 D_4^{e}&=4(3b_1b_2+V b_3)+\bar\epsilon(4b_1b_3+3b_2^2+V b_4).
\end{aligned}
$$
These follow by differentiating $\epsilon(v,v)/2$. For $f(k)=e(k^2)$, differentiation gives $f''=2e'+4k^2e''$, $f'''=12ke''+8k^3e'''$ and $f''''=12e''+48k^2e'''+16k^4e''''$. Using $0<k\le\sqrt{\bar\epsilon}$ gives uniform absolute bounds $1189.862069,\ 144225.277224,\ 29205731.059366$, respectively.

**Local maximum.** Put $k_c=0.8370522605834079152$. At $k_c$ and at $k_c\pm h$ with each $h=10^{-14},10^{-17}$, a fresh 40-mode center $b$ has $\|BF(b,k^2)\|_\nu+q\rho<\rho$ and $\|b-c\|_\nu+\rho<R$. The strict center-minus-endpoint energy gaps exceed $7.6220\times10^{-27}$ and $7.6166\times10^{-33}$, respectively. Each gap compares the lower central energy with the larger upper endpoint. For each spacing the second difference divided by $h^2$ is $f''$ at an interior point. Allowing $2h\sup|f'''|$ gives $-153<f''<-152$ throughout both brackets. Strict concavity and the two endpoint comparisons give a unique interior peak common to the nested intervals.

The checker first bounds the peak above by the larger endpoint energy plus $\sup|f''|h^2/2$ using linear interpolation. The central first difference at $h=10^{-17}$ sharpens the peak location and energy. Its error for $d=f'(k_c)$ is bounded by $h^2\sup|f'''|/6$. The resulting interval for $d$ is strictly negative. If $0<m\le-f''\le M$ on that bracket, the mean value theorem gives $k_*-k_c=d/A$ for $A\in[m,M]$. Taylor's quadratic bounds give
$$
 f(k_c)+d^2/(2M)\le E_*\le f(k_c)+d^2/(2m).
$$
For the lower bound, evaluate at $k_c+d/M$ inside the bracket. The upper bound maximizes the upper bounding quadratic. The exact interval operations use the correct endpoint for the negative slope before division. The receipt gives all sample intervals and the refined peak box.

## 5. Identifying the branch and the 2007 periodic orbit

**Continuation from zero amplitude.** In the $w$ variables of §2 write $w=\sigma b,\ b=e_1+z$, where $\sigma\ge0$ is the first sine amplitude of $w$, $e_1=\sin y$, and $z$ contains modes $n\ge2$. Write $g=Q_1(b,b)=-\frac12\sum_{j\ge1}b_j b_{j+1}$. The first steady equation gives $\delta=\sigma g$. The other equations take the regular form $z=\sigma P(z)$,
$$
 P_n(z)=\frac{n g z_n-Q_n(b,b)}{n^3-n}\quad(n\ge2).
$$
This equation extends to $\sigma=0$, where its unique solution is $z=0$. It has no division by a small amplitude.

A second, unweighted $\ell^1$ certificate covers $0\le\sigma\le9/2$ in 36 adjoining closed intervals of width $1/8$. Each uses a nine-mode center $z_0$, radius $r=1/40$ and the exact residual through row 18. For clarity, let $S=\mathrm{diag}(n/(n^3-n))$ and $D^{-1}=\mathrm{diag}(1/(n^3-n))$ on $n\ge2$. Their norms are $1/3$ and $1/6$. Then
$$
 P'(z)h=gSh+2Q_1(b,h)Sz-D^{-1}\Pi_{\ge2}2Q(b,h).
$$
At the center the checker sums columns $2\le j\le13$ to their full support. For $j\ge14$ the scalar derivative of $g$ vanishes, and all convolution outputs have $n\ge5$. The column norm is at most $|g|/(14^2-1)+\|b\|_1/(5^3-5)$. A further differentiation gives $\|P''(z)\|\le\|z\|_1/3+2(1+\|z\|_1)/3+1/6=5/6+\|z\|_1$. This accounts for both derivatives of $g$, both mixed terms and the quadratic tail map.

For an interval $[l,u]$ with midpoint $s$, the uniform residual bound is $Y=\|sP(z_0)-z_0\|_1+(u-s)\|P(z_0)\|_1$. Its slope allowance is $q=u(\|P'(z_0)\|+(5/6+\|z_0\|_1+r)r)$. Across all slabs, $q\le0.56771034,\ Y/(1-q)\le0.00759050$. At each shared endpoint the distance between the centers plus the preceding root radius is at most 0.01661698, strictly below $r$. The two unique roots therefore coincide. Also $1+\delta>0$ throughout by the checked bound $u(\|z_0\|_1+r)(1+\|z_0\|_1+r)/2<1$. The roots solve the full steady equation and are smooth by bootstrapping its $n^3$ diagonal with polynomially weighted convolution. As $\sigma\to0$, $w\to0$ in $H^4$ by the same bootstrap and bounded inverses for the higher modes. Local bifurcation uniqueness identifies this path at its start with the primary family. Each nonzero solution has $L>1$ by the stationary energy identity, since at $L=1$ the sole neutral Fourier pair alone cannot solve the second-mode equation.

For the peak bracket the first-mode amplitude is $\sigma=v_1/\epsilon$. If $b_c$ is the validated middle center, then $\|v(k)-b_c\|_\nu\le d=\rho+A_1h(2k_c+h)$ throughout the smaller bracket. Its normalized higher modes differ from $(b_c)_{\ge2}/(b_c)_1$ in ordinary norm by at most
$d(1+\|(b_c)_{\ge2}/(b_c)_1\|_1)/((b_c)_1-d)$.
The entire bracket has $\sigma\in[33/8,17/4]$, and its normalized profile lies within 0.00340913 of that slab's center. Uniqueness identifies the peak on the onset-connected branch. This verification labels the branch without assuming that a branch diagram enumerates all odd profiles.

**Common return section.** In physical position $\xi$, let $(X,Y,Z)=(u,u_\xi,u_{\xi\xi})$. Taking a spatial antiderivative of the steady PDE and averaging to fix its integration constant gives the Michelson system
$$
 X'=Y,\qquad Y'=Z,\qquad Z'=c^2-Y-X^2/2,\qquad c^2=E/2 .
$$
Kokubu, Wilczak and Zgliczyński (KWZ) use $\Theta=\{Z=0\}$. Their $P$ returns at the very next crossing in either direction, so $P^2$ counts two crossings. Their reversor sends $(X,Y,Z)$ to $(-X,Y,-Z)$. KWZ Lemma 9 proves uniqueness on the rectangle
$$
 C=[1.2662323370670545,1.2662323370713253],\quad
 Y_{\rm box}=[1.3591065061611036,1.3591065061634906]
$$
of the simultaneous equations $P_1^2(c,(0,Y))=0,\ \partial_Y P_1^2(c,(0,Y))=0$. The subscript denotes the first coordinate of the second iterate. The first coordinate of their interval Newton image is $[1.2662323370671162,1.2662323370712558]$, giving $2c^2$ in $[3.20668866286890194911524676860488,3.20668866288986873064537317806728]$. Symmetry about a crossing on the reversor line gives mean zero. Thus their orbit already supplied a rigorous lower bound for PC-695. [KWZ, §7, Eqs. (28)–(35), Lemma 9, printed pp. 15–19, and Theorem 12](https://www.math.kyoto-u.ac.jp/~kokubu/preprints/cocoon_piotr.pdf#page=16)

Here the return sequence can be verified directly from the Fourier certificate. Set $\phi=k\xi,\ t=\cos\phi$ and $H(t)=\sum_{n\ge1}n^2v_n U_{n-1}(t)$, with $\sin(n\phi)=\sin\phi\,U_{n-1}(\cos\phi)$. Then $Z=-k^3\sin\phi\, H(\cos\phi)$. The finite cosine sum for $U_{n-1}$ gives $\sup|U_{n-1}|\le n$ and $\sup|U'_{n-1}|\le n^3$, since $|\sin(j\phi)/\sin\phi|\le j$ and there are $n$ terms of order at most $n-1$. The weighted tail and the parameter drift $d$ therefore control the differentiated series up to the endpoints $t=\pm1$. For $p=1,3,5$, $\sup_{n\ge1}n^p/\nu^n$ is computed by advancing until the decreasing successive ratio $(1+1/n)^p/\nu$ reaches one or below.

The endpoint sums use the full center. For $H'$, nine center terms are converted to Bernstein coefficients on eight closed intervals of $[-1,1]$. Bound the rest by $\sum_{n>9} n^5|(b_c)_n|+d\sup_n n^5/\nu^n$. Throughout $|k-k_c|\le10^{-17}$ this gives
$$
 H(1)\le-0.4975109,\qquad H(-1)\ge9.4372782,\qquad \sup H'\le-1.8609031.
$$
Hence there is exactly one transversal $Z=0$ crossing strictly between phases 0 and $\pi$. At the two endpoints $Z=0$ transversally and $X=0$ by oddness. The orientation of the interior crossing is opposite to that of both endpoint crossings. Thus $P^2$ sends phase 0 to $\pi$. At phase zero $Y(k)=k^2\sum n v_n$ is in $[1.35910650616231424,1.35910650616231476]$, strictly inside $Y_{\rm box}$. The energy verifies $c(k_*)=\sqrt{f(k_*)/2}\in\operatorname{int} C$, which also puts nearby $c(k)$ in $C$ by continuity.

It remains to verify the derivative equation in Lemma 9. The just-proved crossing identity gives $P^2_1(c(k),(0,Y(k)))=0$ near $k_*$. At the energy maximum $c'(k_*)=0$. If also $Y'(k_*)=0$, differentiating the physical ODE solution at **fixed** $\xi$ gives a homogeneous variational equation with zero initial condition. Its solution vanishes. But differentiating $X(2\pi/k,k)=0$ at the moving period then gives $0=Y(k_*)(-2\pi/k_*^2)$, impossible since $Y(k_*)>0$. Therefore $Y'(k_*)\ne0$, and the differentiated return identity forces $\partial_Y P_1^2=0$ there. The pair lies in the uniqueness rectangle, so it is $(c_\infty,Y_\infty)$ of Lemma 9. ODE uniqueness identifies the actual spatial orbit. The identification takes the authors’ published interval-Newton uniqueness theorem as an input. The enclosed energy improves their published lower endpoint by an amount in $[0.0000000000105491084987228096,\ 0.0000000000105491084987228097]$. The original existence, symmetry and saddle-node certification belong to KWZ. [KWZ, Lemma 9 and Newton image](https://www.math.kyoto-u.ac.jp/~kokubu/preprints/cocoon_piotr.pdf#page=19)

## 6. A lower bound for every real length at least 336

For any real $L\ge336$, let $j$ be a nearest integer to $k_*L$. Both choices work at a tie, and $j\ge1$. Set $k=j/L$ and $d=k-k_*$, so $|d|\le1/(2L)\le1/672$. The interval with endpoints $k_c\pm(10^{-17}+1/672)$ is positive and its squared endpoints lie strictly inside $[\epsilon_0-\Delta,\epsilon_0+\Delta]$, as checked with rational squares. Thus the entire Taylor segment is in the certified branch. The steady profile has $j$ copies in physical length $2\pi L$. Both the spatial energy density and its time average equal $f(j/L)$.

Four additional waves at $k_c+j'10^{-8}/2,\ j'\in\{-3,-1,1,3\}$ were each certified by the same residual, ball and tail tests. Their third difference divided by $(10^{-8})^3$ equals $f'''$ at a point of that stencil. The fourth-derivative allowance over distance $3\cdot10^{-8}/2+10^{-17}$ gives $|f'''(k_*)|\le1352.83241$. Taylor with fourth-order remainder now gives
$$
 M(L)\ \ge\ E_*-\frac{1}{L^2}\left(
 \frac{152.44052292}{8}+\frac{1352.83241}{48L}+
 \frac{29205731.059366}{384L^2}\right)
 \ \ge\ E_*-\frac{20}{L^2}.
$$
The coefficient decreases with $L$. Its upper bound from the exact arithmetic is 19.812634 at $L=336$ and 19.600880 at $L=400$. Consequently $\liminf_{L\to\infty}M(L)\ge E_*$, and any universal upper constant must be at least $E_*$.

The derivative calculations also establish uniqueness of this energy maximum on the entire positive-$k$ tube. Its distance in $k$ from $k_*$ is everywhere below $w=3/2000$, by rational squaring of the endpoints. Taylor's theorem for $f''$ gives $f''(k)\le f''(k_*)+1352.83241w+29205731.059366 w^2/2\le-117.55482$ using the unrounded inputs. Strict concavity therefore holds throughout this parameter interval. The comparison with competing branches and nonstationary solutions at those lengths is open.
