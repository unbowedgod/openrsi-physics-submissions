# Partial results on spatial mixing for proper five-colorings of the square lattice

Let $\Lambda$ be a finite induced subgraph of the nearest-neighbor square lattice. Its exterior vertex boundary $\partial\Lambda$ consists of sites outside $\Lambda$ with a neighbor in it. Write $\mu^\tau$ for the uniform law on proper five-colorings of $\Lambda$ compatible with an extendible coloring $\tau$ of its exterior boundary. A pin specifies one color at a vertex for all its active neighbors. Write $d_1$ for ambient lattice distance, $d_{\rm TV}$ for the supremum over events of the absolute probability difference, and $W_1$ for the minimum expected Hamming distance over couplings. For nonempty $U\subseteq\Lambda$, the subscript $U$ denotes the joint marginal.

PC-657 asks whether a change at one exterior vertex $y$ gives $d_{\rm TV}(\mu_U^\tau,\mu_U^{\tau'})\le C|U|e^{-c d_1(y,U)}$ with the same positive constants for every $\Lambda,U,y,\tau,\tau'$. This unrestricted strong spatial mixing (SSM) question remains open. [Official catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json)

## Results and dependencies

1. The two-step transfer across a width-two strip has conditional row TV at most $5/9$, sharp over arbitrary nonzero suffix reweightings. This gives SSM in arbitrary subregions of a fixed-width strip, with width-dependent constants.
2. Assuming Platnick and Randall’s Lemma 3.1, the aggregate weighted influence of a fully surrounded $2\times 2^{25}$ block leaves an area-minus-surface margin of at least $13777217054/48828125$. A stationary coupling gives exponential weak spatial mixing (WSM), uniform over arbitrary finite domains and arbitrary pairs of extendible boundaries, with distance from $U$ to the **entire** exterior vertex boundary. It also yields existence and uniqueness of the full-lattice Gibbs measure. [Platnick–Randall, Lemma 3.1 and Appendix A](https://arxiv.org/html/2611.35288v1#S3.SS1)
3. If at most $m$ sites within strict distance $d_1(y,U)$ of $U$ are absent, WSM implies defect-distance decay with constants depending on $m$. Section 4 gives both the proper-pin conditioning argument and the reweighting argument for incompatible common pins under the crossing-edge convention.
4. The worst optimal Hamming transport for a one-pin change on a full plaquette is exactly $13/16$. On a specific $31\times31$ square, the unconditional laws of one uniformly selected $2\times6$ update from two configurations at Hamming distance one satisfy $W_1>1+1/720000$. Section 5 specifies both initial states, the common exterior, observable and kernel. These two computations are independent of Lemma 3.1.

The coupling constructions, disintegrations, limit arguments and geometric reductions below are written proofs. Four Python programs enumerate finite cases or check exact rational arithmetic. Ten Lean declarations verify a sharp minor, the cleared chord bound, a telescoping coefficient, several rational costs and margins, and the final arithmetic on sixteen rows. The replay matches those rows to independent counts before invoking Lean. [Lean source](r3_cert.lean) · [Commands, computed values and axiom reports](../check_output.txt)

## Attribution

Achlioptas, Molloy, Moore and Van Bussel obtained the six-color result and discussed unequal rim charges and long two-row blocks as possible approaches for five colors. Goldberg, Jalsenius, Martin and Paterson proved six-color spatial mixing at zero temperature as part of their Potts-model result. Peled and Spinka discuss the five-color question. Weitz gives block influence criteria with weighted metrics and discusses intersecting blocks at a finite boundary. [Achlioptas et al., §§3 and 5](https://arxiv.org/pdf/cond-mat/0508737) · [Goldberg et al.](https://arxiv.org/pdf/math-ph/0507067) · [Peled–Spinka, §1.3](https://arxiv.org/html/2001.11566v2) · [Weitz, §§2 and 4.2](https://www.ias.edu/sites/default/files/math/csdm/04-05/dweitz_combinatorial_criteria_for_uniqueness.pdf)

Jacob Platnick and Dana Randall proved the free-end strip estimate and a mixing-time theorem for free-boundary rectangles. Denis Titov (DTitovAI) brought that preprint and the scope of its rectangle result to the Commons in issue #100. The use made of the paper here starts with its free-end lemma and derives a fixed-end estimate. The ancillary calculation was replayed separately in the development rounds. [Preprint, §§3–4](https://arxiv.org/html/2611.35288v1) · [Commons issue #100](https://github.com/OpenRSI-Foundation/physics-commons/issues/100) · [Ancillary guide](https://arxiv.org/src/2611.35288v1/anc/README.txt)

## 1. Transfer, missing rows and conditional laws

Consider three consecutive columns. Let $a,b$ be their active endpoint states, including all restrictions at those sites from prescribed missing neighbors. A horizontal neighbor of an active middle site supplies its actual endpoint color if active and its prescribed exterior color otherwise. An absent middle site can place unary restrictions on $a$ and $b$. It creates no interaction between them. With the exterior fixed, each vertical run in the middle column contributes its own number of proper fillings. These counts multiply even if successive runs read the same missing vertex. Endpoint-only restrictions give indicators on their states. A positive row factor cancels on normalization, a column factor enters the suffix weight, and forbidden endpoint states can be deleted.

For a run with its two vertical caps fixed, form the set of legal vertically proper middle words. For each horizontal word $a$ let $S_a$ be the subset differing from it in every constrained coordinate. The run matrix is exactly $K(a,b)=|S_a\cap S_b|$. The strip checker computes these intersections as integer bitsets. It includes all horizontal words, even vertically improper ones, and for lengths 1 and 2 independently allows each horizontal constraint to be absent. Symmetry reduces the caps to the following cases. Each entry is the largest multiplicative cross ratio, obtained by taking the maximum and minimum of an entrywise row ratio over columns. Explicitly, the cross ratio is the maximum of $K(a,b)K(a',b')/[K(a',b)K(a,b')]$ over allowed indices. [Strip checker](r3_strips.py)

| Active run | Equal caps | Distinct caps | One cap free | Both caps free |
|---|---:|---:|---:|---:|
| 1 | $9/4$ | $4$ | $9/4$ | $16/9$ |
| 2 | $49/4$ | $49/4$ | $25/4$ | $169/36$ |
| 3, both horizontal words fully specified | $21$ | $25$ | — | — |

The four active masks at height two are empty, either singleton, or the whole pair. The empty mask has constant kernel 1. All remaining entries are positive by greedy filling. At height two, a nonempty mask consists of just one run. These observations bound every physical width-two cross ratio by $49/4$. They apply when the active masks in the two endpoint columns differ. For general width $w$ in a region with a prescribed exterior, at most four incident colors are forbidden at each greedy step. Each active middle site sees at least one horizontal color, so $1\le K\le4^w$.

For any realizable left state and any common nonnegative, nonzero suffix weight $h$, the conditional two-step probabilities are $P_a(b)=K(a,b)h(b)/\sum_z K(a,z)h(z)$. This follows by counting the bridge and then the entire future for each endpoint. On the support of $h$, put $X=K(a,b)/K(a',b)$, $s=\mathbb E_{P_{a'}}X$, $m\le X\le M$. Total variation is $\mathbb E(X-s)_+/s$. The chord of the positive part bounds this by $(M-s)(s-m)/(s(M-m))$ when $M>m$. Maximizing in $s$ gives $(\sqrt{M/m}-1)/(\sqrt{M/m}+1)$. The maximum occurs at the geometric mean of the endpoints, as follows from minimizing $s+mM/s$. A constant ratio gives zero. For the width-two cross-ratio ceiling, $\sqrt{49/4}=7/2$. Thus $\rho=5/9$ works, including zero suffix weights. It is sharp over arbitrary reweightings. With caps $0,0$, the words $12,21$ give the minor $\left(\begin{smallmatrix}7&2\\2&7\end{smallmatrix}\right)$. Weighting those two outputs equally and all others zero attains $5/9$. Sharpness for physical suffixes is unproved. The Lean chord inequality is the cleared-denominator square $225ab-9(49b-4a)(a-b)=9(2a-7b)^2$. [Lean sublemmas](r3_cert.lean)

Draw the even skeleton columns with the *true* suffix weights. At each step maximally couple until the two columns agree. From that column on use one common future. Conditional on a skeleton, draw each intervening column uniformly among its compatible bridges, independently across intervals in each marginal. Draw any final odd column conditionally on the last skeleton state, including its terminal pins. The odd bridge immediately preceding a meeting may differ. At distance $d$ from the incoming column, agreement at or before column $2\lfloor d/2\rfloor$ suffices. Hence the disagreement probability at a site is at most $\rho^{\lfloor d/2\rfloor}$. If both incoming states coincide the whole conditional tail may be shared. Otherwise its total expected Hamming cost in two rows is at most
$$
B=2\sum_{d\ge1}\rho^{\lfloor d/2\rfloor}
 =2\left(1+\frac{2\rho}{1-\rho}\right)=7.
$$
As a finite conditional-law check, separate graph enumeration on all $2^8$ masks of a two-by-four window under each of two pin patterns verified 8,713 endpoint pairs and 90,825 fillings. It checked endpoint counts $Kh$, individual bridge multiplicities $h$, and individual terminal multiplicities $K$. One pin pattern was monochrome to exercise the crossing-edge-only convention. [Counts](../check_output.txt)

For an arbitrary finite region in $w$ consecutive rows the bound $1\le K\le4^w$ gives a cross ratio at most $4^{2w}$. Thus we may take $\rho_w=(4^w-1)/(4^w+1)<1$, or $1/3,5/9,2/3$ at widths 1, 2, 3. At width three the only separated two-run mask has cross ratio at most $4^2$. Sample the three-column band centered at the abscissa of $y$ under any coupling of its true marginals. It contains every active neighbor of $y$. Conditional on each band, its two outer tails are independent and subsequent pins are common. The vertical separation from $y$ is at most $w$. For $\ell=d_1(y,U)$, the coupling and a union bound give $|U|\rho_w^{\max(0,\lfloor(\ell-w-1)/2\rfloor)}$ for joint TV. In exponential form one may take $c_w=-\tfrac12\log\rho_w$ and $C_w=\rho_w^{-(w+3)/2}$. Empty columns, holes and disconnected components cause no additional condition.

## 2. Fixed/free comparison and the $2^{25}$ block

Write $c_0=999970/10^6$. The external lemma bounds expected Hamming transport after one wall change when both physical ends are free. In a top wall change at $k$, old $s$ to new $t$, the wall on either side of $k$ must be proper. The left neighbor, if present, must differ from $t$, and the right neighbor must differ from $s$. The opposite wall is proper or absent. In this application it is proper. Reflect vertically to exchange walls. The authors handle arbitrary lengths by enclosing the possible continuation counts and inducting on suffix costs. The Round 3 ancillary replay rebuilt both numerical half tables from zero and checked every canonical central class. [Lemma and Appendix A](https://arxiv.org/html/2611.35288v1#S3.SS1) · [Authors’ verification guide](https://arxiv.org/src/2611.35288v1/anc/README.txt) · [Replay evidence and table hashes](../log.md)

For the fully pinned block, any one changed rim site touches one column. Couple that column arbitrarily according to its two marginals. Conditional on it, use the preceding tail couplings independently on the left and right. Each conditional marginal on a side depends only on its own cut and external pins. This gives the coarse cost $2+2B=16$, including physical ends and temporarily improper wall edges.

**Localization of the free optimal coupling.** Keep the joint marginal of an optimal free pair on the entire radius-$j$ interval around the change, $j\ge1$, with cuts on both sides. Let $D_j$ be its expected number of site discrepancies at the two cut columns and $T_j=\sum_{i\ge j}D_i$, using existing columns only. Conditional on the retained *pair*, attach a coupling of the two left tails with marginals given by their respective left cuts. Attach an independent such right-tail coupling given the two right cuts. In each copy the product is its exact two-sided conditional law given its own window, for every retained pair. This disintegration keeps both full marginals, including in an optimal coupling that originally correlated the two tails. The expected replacement cost past the cuts is at most $B$ times the sum of the cut mismatch probabilities, which is at most $BD_j$. Optimality now gives $T_{j+1}\le BD_j=B(T_j-T_{j+1})$. Since $T_1\le c_0$, we have $D_r\le c_0\beta^{r-1}$ with $\beta=7/8$ whenever the cuts through radius $r$ exist.

**Comparison on a whole window.** Let $I$ have radius $r\ge1$ and be at least $g$ columns from each physical end column. Within either wall prescription first release the left end while holding the right end common. Draw the two first-column states with their true marginals. Conditional on those states, the remaining wall and right end give the same future specification. Meeting by the last even skeleton column at or before the near edge of $I$ couples *all* of $I$, with failure probability at most $\rho^{\lfloor g/2\rfloor}$. Reverse the construction to release the right end with the left now free. Thus TV between the fixed and free window laws is at most $\delta=2\rho^{\lfloor g/2\rfloor}$ in each wall prescription.

Start from the free optimal window pair. Given its two coordinates, draw each fixed window from the conditional kernel fixed-given-free of a maximal window coupling for that prescription. Each fixed marginal is correct and the probability of changing either window is at most $2\delta$. The window Hamming cost increases by at most $2(2r+1)\cdot2\delta$. The sum of the two cut mismatch probabilities increases by at most $2\cdot2\delta$. Attach the fixed tails using their **fixed-end** conditional laws as above. The expected total interior cost is bounded by
$$
 c_0+4(2r+1)\delta+7\big[c_0\beta^{r-1}+4\delta\big].
$$
A separate eleven-column fixture tested both seam directions with free, one-fixed-end and two-fixed-end measures on the entire three-column window. It counted full partitions and exact window TVs for each one-end replacement. [Window counts and TVs](../check_output.txt)

**Interpolation between proper rims.** Between two proper rims, process the top wall left to right, then the bottom wall left to right, then the four end pins. Skip equal entries. A prefix of the destination wall and suffix of the original wall give exactly the two directional neighbor tests above. Either complete opposite wall is proper at every wall step. Temporary equality on an exterior seam is allowed in the intermediate crossing-edge specification. Greedy coloring of the active rectangle works because each step has at most four forbidden colors. A greedy extension that also enforces edges *between precolored vertices* requires those fixed colors to be proper on those edges. Actual endpoint rims and the negative witnesses below satisfy this. Gluing successive update couplings over their shared intermediate laws proves the transport triangle bound, charging only the positions that differ.

**The sum over rim positions.** Let $s$ be a wall column’s distance to the nearer end column, numbered $0,\ldots,L-1$. Use cost 16 for $s<12$. Otherwise $s=3m+j,\ 0\le j\le2,\ m\ge4$. Take $r=m,\ g=2m+j$. The excess over $c_0$ is bounded by
$$
 e_m=(16m+64)\rho^m+7c_0\beta^{m-1}.
$$
For an independent summation set $F_m=(36m+189)\rho^m+56c_0\beta^{m-1}$. Then $F_m-F_{m+1}=e_m$, with $F_m\to0$. At most four positions in the two walls have any given $s$. Each $m$ accounts for at most three values of $s$. The excess for one wall and one end, before multiplying by four, is at most
$$
12(16-c_0)+3F_4=\frac{120592841777}{311040000}<400.
$$
The four end pins cost at most 64 in total. At $L=2^{25}$, put $A=2L$ and $t=1000001/10^6$. The surface ceiling and margins are
$$
 S_*=A c_0+4\cdot400+64=\frac{209714108544}{3125},\qquad
 A-S_*=\frac{1091456}{3125},\qquad
 A-tS_*=\frac{13777217054}{48828125}>0.
$$
These are exact arithmetic values for the chosen ceiling. The true surface cost could be smaller. [Independent arithmetic and telescoping check](r3_strips.py) · [Lean certificate](r3_cert.lean)

## 3. Stationarity on finite domains and Gibbs uniqueness

For two arbitrary extendible boundary prescriptions on finite $\Lambda$, use all translates $B$ with $B\cup\partial B\subseteq\Lambda$. Conditional on the rest, either Gibbs marginal refreshes $B$ uniformly given its rim. The rim lies inside an actual proper coloring, so Section 2 applies to any pair of states. Let $R=L+3$, $D=\{v\in\Lambda:d_1(v,\partial\Lambda)>R\}$, and $E=\Lambda\setminus D$. Each $v\in D$ is covered by all $A$ possible translates. Every point of any such block and rim is within $L+1$ of $v$. A shortest lattice path to a missing point would first reach the exterior vertex boundary within that distance. For a fixed $v$, each relative rim position determines one translate, so the sum of its incoming charges over available translates is at most $S_*$.

Use the weighted Hamming metric with $w(v)=e^{-\lambda d_1(v,U)}$ and $\lambda=\log(t)/(L+2)$. For $v$ on a rim and $z$ in its block, $w(z)\le t w(v)$. A one-pin coupling of unweighted cost $K_v$ thus has weighted interior cost at most $t w(v)K_v$. Glue the ordered pin couplings in the weighted metric. For any configuration pair let $I_v$ indicate a discrepancy. An update erases the previous cost of every covered site before installing the new block. Summing expected changes over translates gives a deep-site loss of $A w(v)I_v$, and incoming cost at most $tS_* w(v)I_v$ at every site. Discard the shallow losses.

If at least one translate is available, select it uniformly, and for each finite state pair and translate choose one of the above couplings. For each copy its transition marginal given the **pair** is its own heat-bath transition. Start with any joint law having the desired Gibbs marginals. Every iterate retains them. Compactness of the finite probability simplex gives a convergent subsequence of Cesàro means. The difference between a mean after one transition and the same mean is the difference of two probability vectors divided by the number of iterates. Its limit is zero. The limiting coupling is stationary with the prescribed marginals even if the chain has many closed classes. Multiplying its zero expected drift by the number of translates gives
$$
 (A-tS_*)\mathbb E\sum_{v\in D}w(v)I_v
       \le tS_*\sum_{v\in E}w(v).
$$

Put $d=d_1(U,\partial\Lambda)$. If $d>R$, the left controls the probability of any disagreement on $U$, and $d_1(v,U)\ge d-R$ on $E$. At distance $j$ from $U$ there are at most $4|U|(j+1)$ vertices. Split the exponent into two equal parts, bound the first by $e^{-\lambda(d-R)/2}$, and sum the second. For $d\le R$ use TV $\le1$. If no translate is available then $D$ is empty and this latter case applies. In every finite domain we obtain $d_{\rm TV}(\mu_U^\tau,\mu_U^{\tau'})\le C|U|e^{-cd}$ with
$$
 c=\lambda/2,\qquad
 C=e^{cR}\max\!\left(1,\frac{4tS_*}{(A-tS_*)(1-e^{-c})^2}\right).
$$
The argument also covers the convention imposing constraints only on edges with at least one active endpoint, even if some adjacent exterior pins agree.

For existence on the full lattice, extend finite square samples by the checkerboard boundary and take a weak subsequential limit on the compact product space. Each nearest-neighbor constraint holds in the limit. For each fixed finite set its heat-bath kernel depends on finitely many neighboring colors and preserves each sufficiently large square law. Its identities against cylinder tests, including multiplication by exterior cylinder indicators, pass to the limit and give the Gibbs conditional laws. For uniqueness, condition any two infinite-volume Gibbs laws on the exteriors of increasing squares around a fixed finite $U$. The preceding bound holds uniformly over each pair of such exteriors. Average, let the squares grow, and conclude equality of all cylinder probabilities. These are analytic deductions from the external lemma.

## 4. Defect distance with boundedly many missing vertices

Let $\ell=d_1(y,U)$ and suppose at most $m$ vertices of $\{x:d_1(x,U)<\ell\}$ are missing from $\Lambda$. Adjoin 0 and $\ell$ to the distinct distances to these sites. Some consecutive pair $a<b$ has $b-a\ge\ell/(m+1)$. If its length is one, TV $\le1$ suffices for the constants below. Otherwise let $\Omega=\{x:d_1(x,U)<b\}$ and $H=\Omega\setminus\Lambda$. Every $h\in H$ has distance at most $a$ from $U$. Every vertex of $\partial\Omega$ has distance $b$. In particular $H$ has no neighbor on $\partial\Omega$.

**The induced shell.** Condition separately in each original law on the coloring of $\Lambda\setminus\Omega$. A site of $\partial\Omega\cap\Lambda$ takes its sampled color. A site of $\partial\Omega\setminus\Lambda$ has an inner neighbor at distance $b-1>a$, which is active. Thus this missing shell site is in $\partial\Lambda$ and must use its actual original boundary color. If $b=\ell$, the shell may contain $y$ and its two pins may differ. Use WSM on the *filled* $\Omega$ with each such shell. Its uniform estimate allows arbitrary pairs of shells and hence different mixing weights when averaging the original exteriors.

**Proper common missing-site pattern.** Suppose the prescribed colors on $H\cap\partial\Lambda$ extend to one proper coloring $\alpha$ of $H$. This follows by greedy completion if the prescribed pins are proper on their mutual edges. The two prescriptions agree there because $d_1(U,h)<\ell$. Under any filled-window law, the common event $F=\{\sigma_H=\alpha\}$ has
$$
 \Pr(F)\ \ge\ 5^{-|N[H]|}\ \ge\ 5^{-5m},
$$
where $N[H]$ is the closed lattice neighborhood of $H$ in $\Omega$. To see this, condition on everything outside $N[H]$. Install $\alpha$ first. It clashes neither with itself nor with a conditioned neighbor, because all neighbors of $H$ are in $N[H]$. Greedily assign the rest of $N[H]$ respecting the fixed surroundings. There is at least one completion in this conditional fiber and at most $5^{|N[H]|}$ equally likely completions. Fixing $H$ gives a one-to-one correspondence between filled-window completions in $F$ and compatible original active configurations. Any originally unprescribed missing site of $H$ had no active neighbor requiring a constraint.

WSM on $U\cup H$ bounds TV by $\epsilon=C(|U|+m)e^{-c(b-a)}$. For measures $\mu,\nu$ at TV distance at most $\epsilon$ with $p=\mu(F)\ge q=\nu(F)>0$, the signed event difference after conditioning is at most $(\mu(A\cap F)-\nu(A\cap F))/p\le\epsilon/p$ for every $A$. Taking the supremum, and exchanging measures when needed, gives $\epsilon/\max(p,q)$. Projection to $U$ and averaging over exteriors yield
$$
 d_{\rm TV}(\mu_U^\tau,\mu_U^{\tau'})
 \le \max\{e^c,C(m+1)5^{5m}\}\,|U|\,e^{-c\ell/(m+1)} .
$$
In the radius-two diamond test, one interior hole was adjacent to the target, eleven missing shell vertices used their original pins, and the twelfth shell vertex was sampled. The changed vertex lay on the shell. For all four induced shells, direct clipped target counts matched filled counts conditioned on the hole, and summing with the true exterior weights recovered the original laws. The smallest observed fixing probability was $2729/40411$. [Exact conditioning tests](r3_holes.py) · [Four sets of counts](../check_output.txt)

**Equal adjacent pins under the crossing-edge convention.** An improper pattern on $H$ can have installing probability zero. There is a second bounded-hole proof that also covers these inputs. Put $N=(\partial H)\cap\Omega$, so $N$ is active, $|N|\le4m$, and its distance from the outer shell is at least $b-a-1$. For a proper active configuration $x$ in $\Omega\setminus H$ respecting the shell, let $z(x_N)$ count proper fillings of the *free* set $H$. It depends only on $x_N$ and $1\le z\le5^{|H|}$ by greed. Let $G(x_N)$ indicate that all original active-to-hole edges respect their common prescribed pins. The filled projection gives active words weight proportional to $z$. Consequently multiplying by
$$
 f(x_N)=G(x_N)/z(x_N)
$$
and normalizing gives exactly the original clipped law. The function $0\le f\le1$ is common to both shell measures.

Condition on the complement of $H\cup N$ in the filled model. For every admissible assignment there, greedily color $N$ while treating all its incident original hole pins as forbidden colors at their neighbors. Each site has at most four neighbors, even if some pins are equal. This provides at least one $N$-word satisfying $G$. For each such word the sum of $f$ over its $z$ free completions is 1. There are at most $5^{|H|+|N|}$ total completions in the fiber, all equally likely. Hence $\mathbb E f\ge5^{-5m}$ for every shell. Appending an acceptance bit with probability $f(x_N)$ uses the same Markov kernel in both measures and cannot increase their TV distance. Conditioning on acceptance now applies the preceding normalization inequality to WSM on $U\cup N$. We obtain
$$
 d_{\rm TV}(\mu_U^\tau,\mu_U^{\tau'})
 \le e^c\max\{1,C(4m+1)5^{5m}\}\,|U|\, e^{-c\ell/(m+1)} .
$$
Here $e^c$ absorbs the one-unit distance loss from $N$ to the shell. For a gap of length one, $\ell/(m+1)\le1$ and the displayed bound follows from TV $\le1$. This formulation assumes compatibility on every edge incident to an active site. Both laws use the same color for each missing neighbor in the inner window and impose that color at every active site adjacent to it. Under the crossing-edge convention two adjacent missing vertices may carry equal prescribed colors. Each exterior vertex on the outer shell retains its actual sampled or prescribed color, which can differ between the two laws. In an independent $4\times3$ example two adjacent holes were both prescribed 2. The simultaneous fixing event was empty. Local reweighting gave positive masses $5918/225325$ and $5264/218199$ in two shell laws and recovered every direct target count. [Examples and exact weights](../check_output.txt)

**Remaining obstruction.** In an unrestricted domain the shallow source in Section 3 can sit next to $U$ as $d_1(y,U)$ grows. The number $m$ of missing vertices can also grow without bound. Clipping a full rectangle changes both its update law and its rim. Explicit proper pins $0\to1$ at a center and three other colors around each retained neighbor force Hamming costs 1 for one arm, 3 for three arms in a two-row clip, and 4 for four arms in a general region. The single-arm cost already exceeds the full-block bulk ceiling near the middle. These forced costs concern sites at distance one. The decay question concerns how influence propagates to distant sites. A remaining sufficient target would charge all clipped updates to their actual differing boundary vertices, with total charge at each interior discrepancy strictly below its $A$ covering translates and bounded charge from the exterior defect, even when that defect is inside the nominal rectangle. Uniform control of those charges is open. [Exact forced fillings](r3_holes.py)

## 5. Two finite Hamming transport results

**Exact plaquette maximum.** Square symmetry moves any changed rim vertex to the upper-left top pin. Color symmetry makes the change $0\to1$. There are $5^7=78125$ remaining rim words, of which 24,000 give proper rims in both copies. Constraints at the changed corner remember its other pin. Each other corner remembers the unordered set of its two pins. This gives 16,875 different local restrictions. Exchange the two neighbors of the changed corner by reflection, permute the three ordinary colors, and optionally exchange colors 0 and 1 with reversal of the two laws. These transformations preserve Hamming transport. Expanding each orbit and deleting it from the raw set partitions the enumeration into 989 problems, with proper representatives in 757.

For each orbit the plaquette solver enumerates proper four-cycles in clockwise order, scales the two uniform laws by the least common multiple of their support sizes, and cancels their common diagonal mass. It computes an integer transport between positive and negative imbalances by successive shortest paths. Independent checks rebuild all row and column totals and compute the primal Hamming cost. For each original support state $z$ it constructs $g(z)=\min_{i\ {\rm supply}}\{p_i+d_H(i,z)\}$ from the resulting potentials. Each cone, and hence their minimum, is 1-Lipschitz on the full configuration space. It checks equality of the primal cost and the signed expectation difference for the **original** measures. This certifies optimality for each representative, including unequal support sizes. Identical measures have cost zero directly.

The maxima over proper rim pairs and over all crossing-edge rim pairs are both $13/16$. In the normalized enumeration, 48 raw pairs and 12 proper pairs attain the maximum. As a short lower certificate use the proper rim $02\,|\,24\,|\,20\,|\,13$ ordered top, bottom, left, right and change the first 0 to 1. There are 32 interiors each way. The clockwise one-site TVs are $1/2,1/8,1/16,1/8$. Their sum lower-bounds the Hamming cost of every coupling and equals $13/16$. [Independent optimizer and dual checks](r3_plaquette.py) · [Results](../check_output.txt)

**Unconditional $2\times6$ update.** Let $Q=[-15,15]^2\cap\mathbb Z^2$. Choose uniformly among all translates of a six-column, two-row rectangle meeting $Q$, then refresh its intersection with $Q$ under its actual boundary. The witness prescribes the following 89 patch sites. Read rows from $y=-3$ to $3$ and columns from $x=-7$ to $7$. A dot means unassigned.

```text
..34213120402..
.012341.043210.
424321324041342
2.32132032031.0
321321342032034
.304321.024032.
..13213140230..
```

The patch contains every neighbor of the origin and is proper both with origin 0 and with origin 1. Preassign this patch, then greedily complete $Q$ and its exterior vertex boundary identically in the two copies. All neighbors of the changed site are already assigned, so the two completions are proper and have one shared exterior. For a deterministic completion visit the remaining vertices in lexicographic $(x,y)$ order and take the least available color in $\{0,1,2,3,4\}$. The checker constructs both inputs. [Witness and exact calculation](r3_joint.py)

The dual observable consists of $1_{\{\sigma_0=0\}}$, 56 single-site color-mask indicators, and two integer tables on disjoint pairs $((-2,-1),(-1,-2))$ and $((2,1),(3,2))$. For the single-site terms, read the following hexadecimal masks over $x=-6,\ldots,6$, once per row $y=-2,\ldots,2$. Color $c$ scores one exactly when bit $c$ is set. A double dot omits the site.

```text
.. 10 01 1a 01 .. 01 1a 1c 02 0c 02 ..
0c 01 1a 01 .. 01 02 1d 02 1d 02 11 02
01 1e 01 1a 01 02 .. 1e 1c 02 1d 02 1c
06 09 1e 01 1a 01 02 1d .. 1d 02 14 02
.. 14 05 1a 01 16 01 0a 1c .. 15 02 ..
```

In the order of the two pairs above, the table rows are `01111 12212 12111 12111 12111` and `01100 12111 11111 11110 01100`. The first coordinate selects the row and the second the column, both indexed from 0. Each row and column of each table has range at most one. The coordinate sets of all terms are disjoint, so changing one site changes the total by at most one, even on the ambient product of colors. The observable is valid against any coupling of the two output laws.

Of 1,152 distinct anchors, 12 cover the origin and have identical output laws. Another 1,124 have identical refresh laws and retain the origin discrepancy outside. Sixteen have the origin on the active rim, lie completely inside $Q$, and also retain the origin discrepancy. Only these sixteen can change the difference of the remaining terms. On each of them the checker sums over allowed words on the six **even** sites. Given such a word the six odd sites are independent and uniform on their respective permitted lists. The product of their list sizes is the multiplicity of the word. Both coordinates of each score table are odd. If one lies outside the update, its list is the singleton containing its actual initial color. Among the 32 pair/anchor combinations, 21 update neither coordinate, 4 update one and 7 update both. Fixed terms cancel. This produces the following unnormalized sums of the non-origin terms touching each block. Here $Z_i$ is the number of legal fillings and $T_i$ is the sum of those scores when the old origin color is $i$.

| Anchor | $Z_0$ | $T_0$ | $Z_1$ | $T_1$ |
|---|---:|---:|---:|---:|
| $(-6,-1)$ | 276973 | 1975156 | 217201 | 1392748 |
| $(-6,0)$ | 400962 | 2210891 | 316507 | 1520737 |
| $(-5,-2)$ | 177756 | 941581 | 171765 | 792954 |
| $(-5,1)$ | 146174 | 822057 | 140925 | 687781 |
| $(-4,-2)$ | 214930 | 1274706 | 213352 | 1105129 |
| $(-4,1)$ | 197138 | 1160417 | 196232 | 1006724 |
| $(-3,-2)$ | 291636 | 1847095 | 268032 | 1497413 |
| $(-3,1)$ | 180795 | 1066250 | 169120 | 869801 |
| $(-2,-2)$ | 199182 | 1339955 | 181799 | 1085399 |
| $(-2,1)$ | 116945 | 745021 | 108478 | 607769 |
| $(-1,-2)$ | 322860 | 2420807 | 279317 | 1886112 |
| $(-1,1)$ | 218164 | 1436191 | 189345 | 1103914 |
| $(0,-2)$ | 253888 | 1546323 | 234881 | 1246857 |
| $(0,1)$ | 241691 | 1609488 | 224088 | 1314983 |
| $(1,-1)$ | 116821 | 788196 | 151233 | 902542 |
| $(1,0)$ | 121812 | 864577 | 156202 | 989085 |

These integers represent 6,696,204 fillings. Put $J=\sum (T_0/Z_0-T_1/Z_1)$, summing over the table. Direct rational arithmetic gives $J>12+1/625$. The difference of the two unconditional expectations is $(1152-12+J)/1152$, so
$$
 W_1(P(\sigma,\cdot),P(\sigma',\cdot))
 \ \ge\ 1+(J-12)/1152\ >\ 1+1/720000 .
$$
This uses linearity before applying the Lipschitz lower bound. It allows two different choices of anchor in a coupling. The observed dual excess over one is about $1.41501276\,10^{-6}$. The exact reduced fraction and its strictly positive excess over the requested threshold are in the receipt. Optimality of this particular dual for $2\times6$ is undetermined. [Exact rational result](../check_output.txt)
