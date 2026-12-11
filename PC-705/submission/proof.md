# Global attraction for delayed feedback with negative Schwarzian derivative

## Claim and credit

For every $\phi\in C([-1,0],\mathbb R)$, take the solution $u=\phi$ on the history interval and $u'(t)=f(u(t-1))$ for $t\ge0$, with a right derivative at zero. Assume $f:\mathbb R\to\mathbb R$ is $C^3$, $f(0)=0$, $x f(x)<0$ for every $x\ne0$, and $f$ has a finite global lower bound. It has at most one critical point, which is a local extremum if present. At every point where $f'\ne0$ assume $Sf=f'''/f'-(3/2)(f''/f')^2<0$. Write $a=-f'(0)$ and $b=\pi/2$.

**Reviewed conclusion.** If $0<a<b$, then $\lim_{t\to\infty}u(t)=0$ for every such history. The linearization supplies the local threshold. The result reviewed here is nonlinear global attraction. The equality case $a=b$ is outside the claim. [Commons catalog, entry PC-000705](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Pinned AIM 322 statement](https://raw.githubusercontent.com/MColbrook/AIM/b2ec0fac559f532fc0ed04fce81deea0ce07c68b/problems/322-generalized-wright-global-attraction.md)

Kaiwen Jin made the earlier full strict-interval claim. The four sign-excursion inequalities, comparison of amplitude ratios and small-depth perturbation argument below come from his manuscript. This review supplies a different flat-case derivation, independent certified arithmetic for all positive depths, and seven local Lean checks of individual implications. The exact rational gain bound measures slack within Jin’s construction. It makes no additional claim about the slope range. [Original PR 218](https://github.com/MColbrook/AIM/pull/218) · [Jin’s pinned manuscript](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/paper/manuscript.tex) · [Jin’s comparison with the target](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/TARGET_COMPARISON.md)

## From continuous histories to two extrema

On $[0,1]$, integrate the given continuous history in the right-hand side. Repeating this construction gives the unique global solution and a right derivative at zero. Write $f\ge-L$, $L\ge0$. A negative component starting at a zero drops by at most $L$ in its first unit. If the component lasts longer its delayed input thereafter is negative and its derivative is positive. A component meeting time zero uses $u(0)-L$ as an initial lower bound. Include the history minimum in this bound. The negative delayed arguments now lie in a compact interval, giving a finite upper bound on positive velocities. A positive component rises by at most this bound in its first unit, and decreases thereafter. This proves a common state bound along the given trajectory and a derivative bound for $t\ge0$.

Write $g_0=-f$. At nonzero curvature put $s=-g_0''(0)/(2a)$, $x=su$, $g(x)=s g_0(x/s)$. This also covers $s<0$ because boundedness was proved before the change of variables. Now $x'=-g(x(t-1))$, $g'(0)=a,\ g''(0)=-2a$, and $Sg(x)=Sg_0(x/s)/s^2$. At zero curvature use $x=u,\ g=g_0$. All points with $g'>0$ belong to the increasing component of zero. At a sole critical extremum the continuous derivative has opposite signs on its two noncritical sides. On that component $q=(a/g')^{1/2}$ satisfies $q''=-q Sg/2>0$. Its tangent at zero is $1+x$ in the curved case and $1$ in the flat case. Where the curved tangent is positive this gives $g'\le a/(1+x)^2$. Outside the component the same bound follows from $g'\le0$. Integration on each side of zero gives $0<g(x)/x<a/(1+x)$ for $x>-1,\ x\ne0$, with strictness from the increasing segment next to zero. The flat bound is $g'\le a$ everywhere and $0<g(x)/x\le a$.

Locally uniform limits of translates by times tending to infinity exist by diagonal compactness and the common Lipschitz bound. The integrated equation on compact intervals passes to each limit, giving complete $C^1$ paths. All lie in $[-v,M]$, the interval between the liminf and limsup of $x$. Choosing sequences for either endpoint gives paths attaining each, possibly different paths. If all these paths are nonnegative, each is nonincreasing. A positive value implies a positive bounded past limit, so the derivative stays below a negative constant on a past ray. This contradicts boundedness. The sign-reversed reasoning treats a nonpositive hull. Thus failure of attraction forces $v,M>0$.

At a curved minimum placed at time one, zero derivative gives $x(0)=0$. Since $g\le a$ globally, $x(-r)_+\le ar$ for $0\le r\le1$. The restoring sign, the positive graph bound, and Jensen's inequality for the concave function $t/(1+t)$ give

$$
 v=\int_0^1 g(x(-r))\,dr
 \ \le\ a\int_0^1\frac{ar}{1+ar}\,dr
 \ \le\ a\frac{a/2}{1+a/2}=\frac{a^2}{2+a}.
$$

Even at $A=157079633/10^8>b$ this is below $7/10$. Set $y=v,\ z=x/v,\ R=M/v$. In original coordinates the liminf is taken **after** multiplication by $s$. For $y\in[\ell,h]$ and comparison slope $A\ge a$, the visited radial feedbacks $G_\pm(w)=\pm g(\pm vw)/v$ and their first derivatives have upper bounds given by the corresponding values and derivatives of

$$
H_+(w)=Aw/(1+\ell w),\qquad H_-(w)=Aw/(1-hw).
$$

The negative side has cap one. Integration to a maximum at time one gives $R\le H_-(1)$. On the positive side $G_+'(w)=g'(vw)\le a/(1+yw)^2\le H_+'(w)$. On the negative side $G_-'(w)=g'(-vw)\le a/(1-yw)^2\le H_-'(w)$. Integrating from zero also bounds each $G_\pm$ by its graph. The comparison uses only the upper derivative bound, including where the feedback has reversed direction.

## Excursions and unit-time gains

On a complete path with positive cap $P$ and negative cap one, let $w=|z(t)|$. Suppose first that $z(t-1)=u>0$ and let $(\alpha,\beta)$ be the positive sign interval of the delayed state. The shifted path decreases on $(\alpha+1,\beta+1)$. Its drop up to time $t$ is $\int_\alpha^{t-1}G_+(z(s))\,ds\le P-z(t)$. Its drop after $t$ up to the shifted end is bounded by $z(t)+1$. For a driving radial speed bound $V$ put $L(u)=\int_0^u G(v)/V(v)\,dv$. On the preceding segment the chain rule gives $(L(z))'\le G_+(z)$ with the outward speed bound. On the following segment it gives $-(L(z))'\le G_+(z)$ with the inward speed bound. Thus $L(u)$ cannot exceed the respective drop, even if the driving radius reverses. For a negative driver the shifted path rises and the two cap distances exchange roles. Keeping the inequality measured from the cap on the current side gives the four rows below.

A strict sign interval extending into the infinite past is impossible by the past-limit argument. A future ray of one strict sign is eventually monotone and tends to zero, so its endpoint in the primitive may be taken by a limit. For step speeds, the path derivative vanishes almost everywhere on each cell boundary level set. For a vanishing endpoint speed, use $\max(V,\epsilon)$ then take $\epsilon\downarrow0$. A zero current velocity already satisfies the desired upper bound.

| Current side, direction | Driving graph | Input speed on driver | Distance |
|---|---|---|---|
| positive, outward | $H_-$ | negative, inward | $P-w$ |
| positive, inward | $H_+$ | positive, outward | $P-w$ |
| negative, inward | $H_-$ | negative, outward | $1-w$ |
| negative, outward | $H_+$ | positive, inward | $1-w$ |

Let $B=G(u)>0$ be the present speed, let $H$ be its driving graph, and put $\delta=H(u)-B\ge0$. Backward integration of $G'\le H'$ gives $G(v)\ge[H(v)-\delta]_+$ on $[0,u]$. Write $J=(H^{-1})'/(V\circ H^{-1})$ and $L_H=H(C)$ for the driving ceiling. On the positive part of this lower graph substitute $t=H(v)-\delta$. If $D$ is the distance in the table, then

$$
 K(B):=\int_0^B t\,\inf_{t\le s<L_H}J(s)\,dt
 \ \le\ \int_0^B tJ(t+\delta)\,dt
 \ \le\ \int_0^u G(v)/V(v)\,dv\ \le\ D .
$$

The suffix infimum is nondecreasing. For the positive graph and a nonincreasing speed the function $J$ is already nondecreasing. Excluding the far endpoint from the suffix accommodates a vanishing continuous speed there. A single endpoint does not change the integral. The local Lean theorem `shiftedCost` checks the first inequality even for $B+\delta=L_H$. With $J(t)=1-t/2$, $B=1/2$ and $\delta=1/4$, the unshifted integral exceeds the shifted one by $1/64$, demonstrating why the shift matters.

Backward from the zero one delay before the minimum, the positive part starts at zero and rises in backward time at most at the positive inward speed. A primitive of $1/V$ bounds the earliest time of any first hit. This also covers returns and intervals of the opposite sign. Integrating $H_+$ on the fastest such ramp, continued on its plateau, gives the necessary $1\le\Gamma_+$. The negative inward ramp from the zero one delay before the maximum gives $R\le\Gamma_-$. These inequalities concern one common limit set.

At a fixed ratio a finite number of upper updates is valid by induction. For continuous proposed profiles comparable to square roots of the distance to their cap, the first update of constant ceilings gives a multiple of the proposed profiles. Indeed, on each bounded chart the initial inverse-derivative weight has a positive lower bound $j_0$. Thus $j_0 B^2/2\le D$ bounds the speed by a constant times $\sqrt D$. If all speeds are bounded by $\lambda V$, the costs for those inputs divide by $\lambda$. For a nondecreasing lower weight, $K(dB)\ge d^2K(B)$ by substitution for $d\ge1$. Consequently a proposed output satisfying $K(V)\ge D$ needs at most the factor $\sqrt{\lambda}$, using strict increase of $K$ on positive attainable speeds. An output reaching or exceeding the generating ceiling is automatic. Repeated square roots give the proposed bounds. `dilationCost` formalizes the integral substitution with interval-integrability hypotheses.

## Zero curvature

Here the horizontal tangent gives both $0<g(x)/x\le a$ and the one-sided derivative bound $g'(x)\le a<b$. A local alternative to Jin’s frequency-domain sector argument uses the four rows with the larger extremal magnitude scaled to one and unit comparison caps on both sides. Use $H(w)=aw$. Constant initial speeds give $B\le a\sqrt{2(1-w)}\le\sqrt2\,V(w)$, $V(w)=a\sqrt{1-w^2}$. Its exact lower cost $K(B)=1-\sqrt{1-(B/a)^2}$ satisfies $K(V(w))=1-w$. Square-root iteration therefore gives $V$. The fastest backward inward ramp for $t\le1$ is $\sin(at)$. The gain on each side is at most $1-\cos a<1$, contradicting attainment of a unit endpoint. An artificial extension on the shorter side only increases the available distance and set of driving levels.

## Transport from one trial ratio to every ratio

For $R\le P$ the positive-side test $\Gamma_+(P)<1$ suffices, using the enlarged positive hull. For $R=kP>P$ let $d=k^{1/4}$. Dilate positive radii by $k$, retain negative radii, and multiply the four speed rows, in the table's order, by $d^3,d^4,d^2,d^4$. Negative-driver costs scale by at least $d^6/d^2=k$ and $d^4/d^4=1$, from the quadratic growth of the suffix cost. Those are exactly the two distance factors.

For the positive driver let $z=\ell u$ with $3d^4z\le1$. The polynomial inequality $d(1+z)\ge1+d^4z$ follows by factoring its difference as $(d-1)[1-z(d^3+d^2+d)]$. Thus $d^3H_+(u)\le H_+(ku)\le kH_+(u)$. This separate proof of the elasticity estimate uses no differentiation and holds at $u=0,\ell=0$ and equality in the cap condition. `positiveDriver` checks the factor estimate. At level $kB$ within the new ceiling, integration in the radial variable extends at least to $kH_+^{-1}(B)$. The integrand is $H_+/V$. Rescaling $u$ gives factors at least $d^7/d^3=k$ in row two and $d^7/d^4=d^3\ge1$ in row four. A new test level above the generating ceiling bounds the velocity immediately.

For continuous profiles this proves the transported supersolution inequalities. For step profiles, transport each previously justified exact cost test before any upward rounding. Enlarging a passing test level preserves it until the ceiling, and a retained old cap uses the preceding induction step. Nonincreasing trial speeds on the positive side ensure that its unshifted cost applies. The negative inward ramp is now at most the trial ramp run $\sqrt{k}$ times faster. The extra time contributes at most the negative plateau $H=H_-(1)$. With $\Gamma_-(P)\le P,\ H\le3P$, the averaged gain is at most $[\Gamma_-(P)+(\sqrt{k}-1)H]/\sqrt{k}<kP$. The slack at $H=3P,\Gamma_-=P$, before division by $\sqrt{k}$, is $P(\sqrt{k}-1)^2(\sqrt{k}+2)>0$. `transportedGain` formalizes this strict inequality. The middle boxes check $\ell A/(1-h)<1/3,\ A/(1-h)<3P$, so all physically possible $R\le A/(1-h)$ are covered. For $0<y\le1/100$, $P=(1-6y/5)^{-1}$ gives the same checks with $A=b,\ell=h=y$.

## Independent exact check of the small-depth profiles

For $0<y\le1/100$, use $A=b,\ \ell=h=y,\ C_+=P,\ C_-=1,\ \beta_+=b/(1-y/5),\ \beta_-=b/(1-y)$. In fractional feedback level $t=H_\tau(w)/\beta_\tau$, both inverse charts are $r_\tau(t)=t/[1-(e_\tau+\tau t)y]$, with $e_+=1/5,\ e_-=1$. Interpret both signs as the numbers $+1,-1$. Let $d_\tau=e_\tau+\tau$. Then $C_\tau=(1-d_\tau y)^{-1}$,

$$
 H_\tau^*(t)=r'_\tau(t)/C_\tau
 =\frac{(1-e_\tau y)(1-d_\tau y)}{[1-(e_\tau+\tau t)y]^2}.
$$

For current sign $\tau$, driver $\sigma$ and input row $j$, divide $(C_\tau-r_\tau(s))/(1-s)$ by $C_\sigma\beta_\sigma/\beta_{\sigma_j}$. This gives a distance factor $D_i$ whose numerator factors have coefficients $e_\tau,d_\sigma,e_\sigma$ and denominator factors $d_\tau,e_\tau+\tau s,e_{\sigma_j}$, each factor of the form $1-\alpha y$. This reconstructs the four rational distances from the signs. The input rows are $3,1,4,2$, numbering the table from one. More explicitly, the proposed physical speed is $\beta_{\sigma_i}v_i(s)$ with $v_i(s)=\sqrt{1-m_i(s)^2}$. Before the suffix correction the required cost is

$$
 \frac{C_{\sigma_i}\beta_{\sigma_i}}{\beta_{\sigma_j}}
 \int_0^{v_i(s)} t\,\frac{H^*_{\sigma_i}(t)}{v_j(t)}\,dt .
$$

Dividing $C_{\tau_i}-r_{\tau_i}(s)$ by this prefactor and $1-s$ yields $D_i$. In the sum below, $F_{1i}=h_{1i}+qU_j$, $F_{2i}=h_{2i}+qZ_j+kU_j^2+h_{1i}qU_j$, and $h_{1i}(t)=\sigma_i(2t-1)$.

Write $c(t)=\sqrt{1-t^2}, q(t)=t/(1+t), k(t)=(1-2q+3q^2)/2$. The raw output parameter is $m_i^0=s+(1-s)\theta_i^0$, $\theta_i^0=yU_i+y^2Z_i$, giving normalized speed $\sqrt{1-(m_i^0)^2}$. Substitution $p=c(t)$ changes the divided smooth cost to a tail integral of the weight

$$
 B_i^0(t)=H^*_{\sigma_i}(t)[1-2q\theta_j^0-(1-2q)(\theta_j^0)^2]^{-1/2}.
$$

Specifically it is $\int_{m_i^0}^1 B_i^0(c(p))\,dp/(1-s)$ for $s<1,\ m_i^0\ge0$. The two inward traversal densities use the same weight formula with the inward profile’s **own** parameter. At $y=0$ the cost is exactly one in this normalization.

Let $\mathcal A F(s)=\int_s^1 F(c(p))\,dp/(1-s)$, continuously completed at one. The given formula $U_i=-\frac25[\tau_i(2+3s)+\sigma_i s(1+s)/(1+c(s))]$ satisfies first-order matching. In detail $D_{1i}=\tau_i(1+s)-\sigma_i/5$. Differentiating $(1-s)(U_i+D_{1i})$ with a minus sign gives

$$
 F_{1i}(c(p))=\sigma_i[4c(p)/5-1+2q(c(p))/5]+2\tau_i(1-p)/5.
$$

The primitive vanishes at one. Equating the second coefficient gives

$$
 Z_i=\mathcal A(q Z_j)+\mathcal A(h_{2i}+kU_j^2+h_{1i}qU_j)
      -U_i F_{1i}(c(s))-D_{2i}.
$$

Here $h_{ri},D_{ri}$ denote coefficients of $H^*_{\sigma_i},D_i$. The product with $U_i$ is the moving **lower** limit contribution. At $s=0$ in a negative current row the term $-U_iF_{1i}(c(0))$ is $+8/25$. Dropping it already changes the equation at order two.

The local graded-mesh checker uses a graded mesh with nodes $s_i=3(i/N)^2-2(i/N)^3,\ N=4096$, all represented exactly on an integer lattice of scale $2^{54}$. Only the Python standard library is used. Its fixed-point and remainder calculations differ from those in Jin’s verifier and the local uniform-mesh implementation. [Graded-mesh code](r3_inner.py) · [Uniform-mesh code](r2_inner.py)

1. A piecewise constant candidate $z_*$ is constructed using 17 midpoint-of-enclosure updates. Its error is certified afterward. If $F$ is the affine right side of the four equations above, then $\|Z-z_*\|_\infty\le2\|F(z_*)-z_*\|_\infty$ since $\|\mathcal A(q\,\cdot)\|\le1/2$. The residual is evaluated on **whole** cells, including every cell touched by the reflected interval. This proof works for a step candidate by the sup norm estimate, even though the exact fixed point is continuous. Partial first cells in a tail average use the hull of the two endpoint averages. For each bound the varying average is a ratio of affine functions of the remaining cell length, with positive denominator. At the last cell use its range for the limiting average.
2. For a rational geometry factor, subtract the denominator times the degree-two quotient polynomial, discard the identically zero low coefficients, and divide its polynomial tail by the enclosed denominator. For the inverse root write $D=1-2q\theta-(1-2q)\theta^2,\ S=D^{-1/2},\ P_2=1+qU y+(qZ+kU^2)y^2$. Instead of differentiating $S$, multiply the polynomials forming $1-DP_2^2$. Its first three coefficients vanish identically. Its tail starting at degree three divided by $\sqrt D(1+\sqrt D P_2)$ encloses the divided remainder of $S$, including its limit at $y=0$. This direct algebraic identity avoids division by $y$. Integer square roots enclose both endpoints, all interval products take the extreme corner products, and every division requires a strictly positive denominator.
3. With $B_i^0=1+yF_1+y^2F_2+y^3B_3,\ X_i=U_i+y Z_i$, moving the lower endpoint in the first-order term costs an error at most $y^3 X_i^2/(2\cdot0.97)$. Indeed $(1-p)|(F_1\circ c)'|\le1$ by the displayed first-order identity and $p(1-p)/c(p)\le1/2$, and all intermediate $1-p\ge0.97(1-s)$. The signed upper residual is

$$
 -(1-yX_i)\overline{B_3}+Z_i F_1(c(s))+X_i\overline{F_2}+D_{3i}
       +X_i^2/(2\cdot0.97).
$$

The two overbars refer to the tail starting at $m_i^0$ and the interval between $s$ and $m_i^0$, respectively, after composition with $c$. The program encloses them on $[s-.03(1-s),s+.03(1-s)]\cap[0,1]$. Its resulting bound on $\|Z\|$, derived independently of these residual windows, justifies $|yX_i|\le3y$. The coefficient enclosures include zero. Strictness of the final deficit is used only at $y>0$.

The calculated supremum defect is at most $93533889369445/18014398509481984$. The largest of the four resulting upper bounds on $|Z_i|$ is $24722427032609971/4503599627370496<6$. With those enclosures, the largest of the four upper bounds on the negative divided smooth-cost residual is $240897193976330325/18014398509481984<14$. Equivalently the raw divided cost exceeds $D_i-14y^3$ whenever its lower endpoint $m_i^0$ is nonnegative. [Exact printed intervals](../check_output.txt)

### From the smooth computation to a genuine lower cost

Use $M=\min(1,3y^2/(1-s))$, with $M(1)=1,\ E=100y+3M/2,\ \theta=\theta^0-y^2 E$, and clip $m=[s+(1-s)\theta]_+$. Clipping makes a zero lower endpoint correspond to the global ceiling. The following bounds establish the comparison for the other outputs.

- $|U|\le14/5$ and $|[(1-s)U]'|\le14/5$. For the second inequality, the derivative of $s c^2/(1+c)$ lies between $-2$ and $1/2$. In the differentiated equation for $(1-s)Z$, $|F_2|\le2.2+3+3.92+1.4=10.52$. The four $D_2$ polynomials in row order are $s^2+7s/5+36/25,\ s^2+s+4/5,\ s^2-s/5-4/25,\ s^2+s/5$, giving $|[(1-s)D_2]'|\le3.84$. Therefore $|[(1-s)Z]'|\le10.52+(14/5)(7/5)+14/5+3.84<22$. The weighted layer has derivative bounded by $5/2$ almost everywhere. The unclipped $m'\ge1-(14/5)y-(22+5/2)y^2>19/20$. Lipschitz continuity of the weighted terms and the same upper derivative bounds justify integration through the layer kink. The output speed is nonincreasing and comparable with $\sqrt{1-s}$ at the cap.
- The Jacobian satisfies $1-1.02y\le H^*\le1+1.1y$, from its two endpoints. Since $2q+(1-2q)|\theta|\le1$ when $|\theta|\le3y$, one has $1-3y\le D\le1+3y$. Thus the raw transformed weight is at least $1-3y$. For the input change, $H^* \partial_\theta S\le(1+1.1y)(q+3y)(1+5y)\le q+7y$. The middle factor bounds $q+(1-2q)\theta$, and $(1-3y)^{-3/2}\le1+5y$ follows by squaring on this interval (or by convexity and the endpoint chord). Only an upper bound for this signed derivative is needed.
- On the positive side $|U(t)|\le4/5+2t$. Before clipping $m\ge(1-2y)t-(4/5+8.5y)y$. Thus clipping costs only at $t<y$ and $|m|\le y$ there when negative. The transformed weight drops by at most $(3/5)y^2$, using $c(t)\le1$ and $(1-y^2)^{-1/2}-1\le0.501y^2$. On the negative side $U\ge4/5$, so $m\ge t+.7(1-t)y$ and clipping is inactive.
- For $J=H_-^*/\sqrt{1-m^2}$ on the negative side, $(\log J)'\ge-2y/(1-y)+(19/20)[t+.7(1-t)y]\ge .94t-1.36y$ almost everywhere below one. Thus $J$ is nondecreasing from $2y$ onward. For any $t\le v<1$, the logarithmic drop is at most $(1.36)^2y^2/(2\cdot.94)<y^2$, by completing the square in $v-t$. In particular $\inf_{v\ge t}J(v)\ge(1-y^2)J(t)$. `suffixLoss` proves this conclusion in Lean from the integrated derivative on compact subintervals, allowing the kink. Multiplication by $c(t)$ bounds the transformed loss by $1.1y^2$ since $c(t)J(t)\le(1+1.1y)/\sqrt{1-3y}<1.1$. The singular endpoint is treated by a limit. Both this loss and positive clipping lie in $1-p\le3y^2$, since $t\le2y$ and $1-c(t)=t^2/(1+c(t))$. In the divided cost they consume at most $(6/5)y^2M(s)$ because $(1-m)/(1-s)=1-\theta\le1.03$ when $m>0$.
- On the interval from $s$ to one, the tail mean of $M(c(p))$ is at most $5y$. Its decreasing majorant $\min(1,6y^2/p^2)$ has mean over any such tail at most its full integral, bounded by $2\sqrt6\,y$. If $m<s$, the extra part has relative length at most $3y$. Using $q+7y\le.57$, the divided loss on changing the input is at most $[57+.57(1.5)(5)+3(.57)(2.5)]y^3<66y^3$. The clipping or suffix allowance is additional to this input estimate.
- When $m>0$, $m^0-m=(1-s)y^2E$ and $m^0>0$. Restoring the missing left slice for the raw output thus **increases** its divided integral by at least $(1-3y)y^2E$. After subtracting the raw $14y^3$, the input $66y^3$ and the localized $(6/5)y^2M$, the surplus over $D_i$ is at least $17y^3$. The leftover after this last allowance is $y^3(3-300y)+y^2M(3/10-9y/2)\ge0$. `leftCost` verifies the orientation, split of the actual interval integral, division by $1-s>0$ and the final inequality. For $s=1$ the actual velocity at an attained endpoint is zero. These arguments make the proposed profiles supersolutions to the true four rows.

### From the corrected profiles to the two strict gains

For each inward profile the full traversal loss below the plateau is $C_\sigma\int_0^1 W_0(t)B(t)\,dt$ with $W_0=(1-t)/c(t)$. Setting $t=\sin\alpha$ gives $\int W_0=b-1,\ \int W_0 q=2b-3$, using $\int_0^b(1+\sin\alpha)^{-1}\,d\alpha=1$. Write $B=H^*_\sigma c/\sqrt{1-m^2}$. The time spent in fractional level $dt$ is $(C_\sigma/\beta_\sigma)B(t)\,dt/c(t)$. Multiplying this by the missing height $\beta_\sigma(1-t)$ explains the loss integral. The positive inward first coefficient is $4t/5-7/5+2q/5+2c/5$, the negative its opposite. For the positive side, the integrals of that coefficient against $W_0$ and $1/c$, respectively equal $6/5-b$ and $4/5-b$. Consequently both linear gain terms cancel at the stated trial ratio. For $r=6/5,\ I_0=b-1,\ I_{j,\pm}=\int W_0 F_{j,\pm}$, set $P_2=I_{2,+}+r I_{1,+}+r^2I_0$. The quadratic coefficients are $b/25-P_2$ and $b-r^2-I_{2,-}$. The checker bounds $I_2$ as an integral of whole-cell products with the actual graded-cell widths. If $J_\pm=\int_0^1 W_0 B_{3,\pm}$, the two raw cubic remainders of the gain differences are

$$
 \frac{b}{125(1-y/5)}-P(rP_2+J_+),\qquad
 \frac{b}{1-y}-r^3P-J_- .
$$

These follow by expanding $\beta_+-P\int W_0B^0_+-1$ and $\beta_- -\int W_0B^0_- - P$ to second order, leaving rational denominators intact. The same cells enclose $F_{2,\pm}+yB_{3,\pm}$ in the time-density integral. The two raw traversal excesses $(T_\pm^0-1)/y$ have upper bounds $4696728092609803/9007199254740992$ and $-9022008198434375/18014398509481984$.

The corrected, clipped $|m|$ is at most $|m^0|$, so the full traversal time stays below the raw bound $1+y$. Also its density is at least $(3/5)/c(t)$. This follows from $C_\sigma/\beta_\sigma\ge(1-y)/b$, the weight lower bound $1-3y$, and the clipped-region bound $H^*c(t)\ge(1-1.02y)\sqrt{1-y^2}$. At time $s<T$ the remaining width is at most $(T-s)^2/(2(3/5)^2)$, since the remaining time is at least $(3/5)\arccos t$. Thus the omitted loss for $T>1$ is at most $(8/5)y^3/[6(3/5)^2]=(20/27)y^3<(3/4)y^3$. Earlier arrival contributes the plateau. The reduction of full traversal loss from the input change is at most

$$
 C_\sigma y^3\{100[(2b-3)+7y(b-1)]+(9/2)y[(b-1)+7yb]\}
$$

plus $C_+(3/5)y^3$ on the positive side. Here $M(t)\le3y^2/(1-t)$ and $\int q/c=b-1$. The negative suffix adjustment enters the costs only. These allowances are included in the printed cubic upper bounds.

The resulting bounds on the two signed **unit-time** gain differences are as follows. Entries in the last column bound the corresponding gain difference divided by $y^2$ from above, using $0<y\le1/100$.

| Difference | Quadratic coefficient, upper | Corrected cubic remainder coefficient, upper | Uniform upper bound after division by $y^2$ |
|---|---:|---:|---:|
| $\Gamma_+(P)-1$ | $-782375287011803/2251799813685248$ | $343226257251868307/18014398509481984$ | $-282673972357574093/1801439850948198400$ |
| $\Gamma_-(P)-P$ | $-6258187355072573/18014398509481984$ | $163527896019790657/9007199254740992$ | $-149381471733837993/900719925474099200$ |

Both upper bounds are strictly below $-3/20$. Thus $\Gamma_+(P)-1<-3y^2/20$ and $\Gamma_-(P)-P<-3y^2/20$ on the entire positive strip. Jin’s manuscript uses the common allowance $-7y^2/50$ at this step. The local arithmetic sharpens that allowance on the same interval. At depth zero the strict deficit vanishes and the flat-case argument supplies convergence. [Jin’s gain calculation](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/paper/manuscript.tex)

A second local implementation uses 4,111 uniform cells, 39 fractional bits, 30 enclosure iterations and a different Taylor remainder for the inverse square root. Its respective upper coefficients are $-8672874714699/54975581388800$ and $-4585522145591/27487790694400$. Both versions were rerun. [Uniform computation](r2_inner.py) · [Graded computation](r3_inner.py) · [Full stdout](../check_output.txt)

## Closed middle and outer bands

In the local state mesh, cell $i$ has $w_i=iC/N,\ h_i=H(w_i)$. For $H=Aw/(1+cw)$ the cell lower weight is $\min_{[w_i,w_{i+1}]}(1+cw)^2/(AV_i)$. Apply the suffix minimum, multiply by $(h_{i+1}^2-h_i^2)/2$ and sum downwards-rounded increments. The program bounds the positive height difference without cancellation by $A\Delta w/[(1+cw_i)(1+cw_{i+1})]$. The first prefix **strictly** above the upward-rounded distance at the left state endpoint excludes its right-hand test level. Exhaustion retains the ceiling. Previous caps remain valid. Positive level order and decreasing distance order ensure nonincreasing state profiles on each middle chart.

For gains, reducing each travel time produces a pointwise faster linear traversal, with a plateau after arrival. A prefix of an increasing cell height has mean at most the full-cell mean. On a positive chart concavity bounds that mean by $H$ at the midpoint. On a negative chart convexity bounds it by the endpoint average. Speed/height, time, distance and inverse-slope lattices in the archived local code are $2^{24},2^{34},2^{38},2^{18}$. Products and prefix sums have range guards before signed 64-bit arithmetic. The gain dot product uses nonnegative durations whose sum is at most $2^{34}$. Scalar cap updates, box decisions and comparison-slope bounds are rational.

On a closed middle box $[\ell,h]$, take $d=(\ell+h)/2,\ P=(1-6d/5)^{-1}$. The code checks $\ell A/(1-h)<1/3$ and $A/(1-h)<3P$, together with both gain inequalities. It makes 28 simultaneous sweeps on each trial chart. Two hundred consecutive boxes $[4/j,4/(j-1)]$, $201\le j\le400$, seed the cover. The test bisects four boxes once. The 204 rows give both strict gaps for every passing box, including its ends. The finest grid has 65,536 radial cells.

On an outer box start with $P=A/(1-h)$ and make 20 simultaneous sweeps. If the positive gain is below one, the box is excluded. Otherwise $R\le\Gamma_-$ permits replacing $P$ with $\lceil 2^{23}\overline\Gamma_-\rceil/2^{23}$ when this is smaller. Rebuild the positive chart and repeat. If no exclusion results, bisect in the depth variable and try both closed children. This covers the unknown ratio without transporting profiles. The outer rows give the number of cap evaluations and the strict gap at the final cap. Both partitions have exact endpoints, positive widths, pairwise adjacency and total lengths checked with rational arithmetic. [State-mesh kernel](check_r1.py) · [Middle trial](r2_kernel.py) · [Record generator and verifier](band_records.py)

| Local depth band | Comparison slope | Boxes tested / accepted | Minimum certified gap |
|---|---:|---:|---|
| $[1/100,1/50]$ | $157079633/100000000$ | 208 / 204 | $1-\overline\Gamma_+\ge173775317983/288230376151711744$. $P-\overline\Gamma_-\ge3405976406031/36244969801077751808$. |
| $[1/50,7/10]$ | $3927/2500$ | 373 / 187 | $1-\overline\Gamma_+\ge144879597101/288230376151711744$. |

Both middle minima occur on $[1/99,4/395]$. The outer minimum occurs on $[15/512,1517/51200]$. Each CSV uses one header and one row per accepted box in increasing depth order, with exact rational values. The data rows alone have SHA-256 `a6a8d239dd90bf9836282188663e6a870766823befc9f73307d179564a163313` and `410943a3e4990f94d2f8f0b8f7e6f3de081ad943f73295e7bf0764ac1669e94c` respectively. The manifest hashes include each header. [204 middle records](middle.csv) · [187 outer records](outer.csv) · [Package hashes](../SHA256SUMS)

## Conclusion and extent of formal verification

Machin’s formula and alternating rational bounds place $b$ between $14148475504056877/9007199254740992$ and $7074237752028441/4503599627370496$, below both comparison slopes. Even at the larger slope $A=3927/2500$ the depth bound $A^2/(2+A)=15421329/22317500<7/10$ holds. A nonconvergent curved trajectory would therefore have $0<y<7/10$. The inner estimates and the two closed covers exclude every such depth with overlap at both joins. The flat argument excludes a nonzero limiting amplitude for $a<b$. Inverting the original change of state proves convergence for every history in the public statement.

Lean 4.33.1 checked the following local mathematical implications. Each declaration’s exact report is `[propext, Classical.choice, Quot.sound]`. The source gives its premises and the transcript contains the seven kernel reports. [Lean declarations](r3_bridges.lean) · [Transcript](../check_output.txt)

| Declaration in `PC705` | Scope |
|---|---|
| `shiftedCost` | A suffix infimum bounds the shifted cost for integrable weights up to the open far endpoint. |
| `dilationCost` | Dilation gives at least quadratic growth for the integral with a nondecreasing weight. |
| `positiveDriver` | A polynomial inequality gives the lower graph bound after enlarging the positive cap. |
| `transportedGain` | The time-rescaled negative gain lies strictly below the enlarged amplitude ratio. |
| `movingEndpoint` | A bound on the first weight gives the stated quadratic error in either orientation of the moving slice. |
| `suffixLoss` | A compact-interval integral formula for the logarithmic derivative and its affine lower bound imply the multiplicative suffix estimate. |
| `leftCost` | The bound on the recovered integral, raw cost and adjustment allowances leaves at least $17y^3$. |

The trajectory reduction, construction of the four supersolutions, interval arithmetic, and final assembly are mathematical and computational evidence for review. The official files that would specify and check the whole Lean theorem returned HTTP 401 on anonymous requests. There is no official Lean acceptance, milestone or score. [Pinned official file tree](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000705?recursive=true)
