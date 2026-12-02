# Exact Unassisted Quantum-Capacity Positivity Threshold of the Dephrasure Channel (PC-306)

## Main Theorem

Let $\mathcal{N}_{p,q}$ be the single-qubit dephrasure channel with phase-flip probability $p \in (0, 1/2)$ and erasure probability $q \in [0, 1]$:
$$\mathcal{N}_{p,q}(\rho) = (1-q)\big((1-p)\rho + p Z\rho Z\big) \oplus q\,\operatorname{Tr}(\rho)\,|e\rangle\langle e|.$$
Set $t = 1 - 2p \in (0, 1)$ and
$$g(p) = \frac{t^2}{1 + t^2} = \frac{(1-2p)^2}{1 + (1-2p)^2}.$$
Then the unassisted asymptotic quantum capacity $Q(\mathcal{N}_{p,q})$ satisfies
$$Q(\mathcal{N}_{p,q}) > 0 \iff 0 \le q < g(p).$$
In particular, for every $q \ge g(p)$ (closing the entire previously open interval $g(p) \le q < k(p) = \frac{1-2p}{2(1-p)}$), every finite-blocklength coherent information satisfies
$$\max_{\rho_{A^n}} I_c\big(\rho_{A^n},\,\mathcal{N}_{p,q}^{\otimes n}\big) = 0 \qquad (\forall\, n \ge 1),$$
and hence $Q(\mathcal{N}_{p,q}) = 0$.

---

## Proof

Write $\Delta(\omega) = (\omega + Z\omega Z)/2$ for complete computational-basis dephasing on qubit $A$, and $D_u = u\,\mathrm{id} + (1-u)\Delta$ for $u \in [0, 1]$, so that $(1-p)\rho + p Z\rho Z = D_t(\rho)$. All unlabelled registers carry identity maps. Natural logarithms are used throughout Steps 1–3 (dividing by $\ln 2$ converts to bits and preserves all inequalities).

### Step 1. Dephasing inequality with arbitrary quantum side information

**Lemma 1.** *For every finite-dimensional state $\omega_{RYA}$ (with qubit $A$) and every $t \in [0, 1]$,*
$$I(R; YA)_{D_t\omega} \le t^2\, I(R; YA)_{\omega} + (1 - t^2)\, I(R; YA)_{\Delta\omega}. \tag{1}$$

*Proof (via Hirche–Tomamichel integral representation).*
Let $M = \Delta_A \omega$, $X = \omega - M$, $\omega_u = M + uX = D_u\omega$, and $T = \operatorname{Tr}_R$. Writing $Z$ for $I_{RY} \otimes Z_A$, we have $ZMZ = M$, $ZXZ = -X$, and $M \pm X \succeq 0$. Since $T$ commutes with $Z$-conjugation, the same relations hold for $TM$ and $TX$.

For any $v \in \ker M$, both $\langle v|(M+X)|v\rangle \ge 0$ and $\langle v|(M-X)|v\rangle \ge 0$ sum to $2\langle v|M|v\rangle = 0$, so $(M \pm X)v = 0$ and hence $Xv = 0$. Therefore $\operatorname{supp}(X) \subseteq \operatorname{supp}(M)$, and for $|u| < 1$ we have $M + uX \succeq (1-|u|)M$, so $\operatorname{supp}(\omega_u) = \operatorname{supp}(M)$. On $\operatorname{supp}(M)$, $\log M$ commutes with $Z$, whence $\operatorname{Tr}(X \log M) = \operatorname{Tr}(ZXZ \cdot Z(\log M)Z) = -\operatorname{Tr}(X\log M) = 0$. Thus $D(\omega_u \| M) = S(M) - S(\omega_u)$, and identically $D(T\omega_u \| TM) = S(TM) - S(T\omega_u)$.

Define $J(u) = I(R; YA)_{\omega_u} - I(R; YA)_M$. Since the $R$-marginal of $\omega_u$ is independent of $u$,
$$J(u) = D(M + uX \| M) - D(TM + uTX \| TM).$$
By the integral representation of Umegaki relative entropy for normalized finite-dimensional states with support inclusion (Hirche and Tomamichel, arXiv:2306.12343, Cor. 2.3, Eq. (2.22)),
$$D(\rho \| \sigma) = \int_1^\infty \left(\frac{P(\rho - \gamma\sigma)}{\gamma} + \frac{P(\sigma - \gamma\rho)}{\gamma^2}\right) d\gamma, \qquad P(H) = \operatorname{Tr}(H)_+.$$
Substituting $\rho = M + uX$, $\sigma = M$ for $0 < u < 1$:
- In the first term, $s = (\gamma - 1)/u \in [0, \infty)$ gives $\gamma = 1 + us$, $d\gamma = u\,ds$, and $P(M+uX-\gamma M)\,d\gamma/\gamma = u^2 P(X - sM)\,ds/(1 + us)$.
- In the second term, $s = (1 - 1/\gamma)/u \in [0, 1/u)$ gives $1/\gamma = 1 - us$, $d\gamma/\gamma^2 = u\,ds$, and $P(M - \gamma(M+uX))\,d\gamma/\gamma^2 = \gamma u P(-X - sM) \cdot u\,ds = u^2 P(-X - sM)\,ds/(1 - us)$.

By $Z$-conjugation, $P(-X - sM) = P(X - sM)$. Moreover $\pm X \preceq M$ implies $P(X - sM) = 0$ for all $s \ge 1$. Combining the two terms and subtracting the $T$-marginal yields
$$\frac{J(u)}{u^2} = 2 \int_0^1 \frac{L(s)}{1 - u^2 s^2}\,ds, \qquad L(s) = P(X - sM) - P(TX - sTM).$$
For every Hermitian operator $H$ on $RYA$, $P(H) = \max_{0 \le E \le I_{RYA}} \operatorname{Tr}(EH)$. Every effect $0 \le F \le I_{YA}$ lifts to an admissible effect $I_R \otimes F$ on $RYA$, so $P(TH) \le P(H)$ unconditionally, giving $L(s) \ge 0$ for all $s \in [0, 1]$. Also $X - sM \preceq (1-s)M$, so $0 \le L(s) \le 1 - s$, making the integrand bounded by $2/(1+s)$ uniformly on $s \in [0, 1)$ and $u \in (0, 1]$.

Because $(1 - u^2 s^2)^{-1}$ is nondecreasing in $u \in (0, 1)$, the ratio $J(u)/u^2$ is nondecreasing on $(0, 1)$. Letting $u \uparrow 1$ and using finite-dimensional continuity of von Neumann entropy (with $0\log 0 = 0$) gives $J(t) \le t^2 J(1)$ for every $t \in [0, 1]$, which rearranges to Eq. (1).

*Remark (relation to prior work).* Lemma 1 can also be deduced from Frenkel's general monotonicity theorem for even directional derivatives of von Neumann entropy under positive trace-nonincreasing maps (arXiv:2208.12194, Theorem 7 and §6.2): applying the fourth-derivative inequality to $T = \operatorname{Tr}_R$ along $v \mapsto M + vX$ yields $J^{(4)}(v) \ge 0$ on $(-1, 1)$; by parity $J(0)=J'(0)=J'''(0)=0$, so $J''$ is nondecreasing on $[0, 1)$ and $J(u)/u^2 = \int_0^1 (1-r) J''(ru)\,dr$ is nondecreasing. Both routes yield Eq. (1). $\square$

---

### Step 2. Receiver-flagged channel comparison and multi-letter telescoping

Define the receiver-flagged qubit channel $F$ with three orthogonal output sectors of weights $a = (1-q)t^2$, $b = (1-q)(1-t^2)$, and $c = q$ ($a + b + c = 1$):
$$F(H) = a\,H \;\oplus\; b\,\Delta(H) \;\oplus\; c\,\operatorname{Tr}(H)\,|e\rangle\langle e|.$$
Because each branch map is trace-preserving on $A$, the $R$-marginal is identical across all orthogonal branches and the classical flag Shannon entropy $H(a,b,c)$ cancels in mutual information. Hence for every finite-dimensional state $\omega_{RYA}$,
$$I(R; YB)_{\mathcal{N}_{p,q}(\omega)} = (1-q)\,I(R; YA)_{D_t\omega} + q\,I(R; Y)_\omega$$
and
$$I(R; YB')_{F(\omega)} = (1-q)t^2\,I(R; YA)_\omega + (1-q)(1-t^2)\,I(R; YA)_{\Delta\omega} + q\,I(R; Y)_\omega.$$
Multiplying Eq. (1) by $1-q$ therefore gives the universal single-use dominance inequality
$$I(R; YB)_{\mathcal{N}_{p,q}(\omega)} \le I(R; YB')_{F(\omega)} \qquad (\forall\,\omega_{RYA}). \tag{2}$$

Now let $\rho_{A^n}$ be any $n$-qubit input state with purification $|\phi\rangle_{R A^n}$. For $k = 0, 1, \dots, n$, form the hybrid channel $\Phi_k = F^{\otimes k} \otimes \mathcal{N}_{p,q}^{\otimes (n-k)}$. To compare $\Phi_{k-1}$ and $\Phi_k$, apply the $n-1$ common channels to all registers except $A_k$ first, collecting all $n-1$ outputs into the single side-information register $Y$, and apply Eq. (2) on coordinate $A_k$. Telescoping $k = 1, \dots, n$ gives
$$I(R; B^n)_{\mathcal{N}_{p,q}^{\otimes n}(\phi)} \le I(R; B'^n)_{F^{\otimes n}(\phi)}.$$
Since $S(R)$ is invariant under all trace-preserving channels on $A^n$, subtracting $S(R)$ yields
$$I_c\big(\rho_{A^n},\,\mathcal{N}_{p,q}^{\otimes n}\big) \le I_c\big(\rho_{A^n},\,F^{\otimes n}\big) \qquad (\forall\,n \ge 1,\ \forall\,\rho_{A^n}). \tag{3}$$

---

### Step 3. Antidegradability of $F$ for $q \ge g(p)$ and zero capacity

Label orthonormal output bases $\{|I_0\rangle, |I_1\rangle, |D_0\rangle, |D_1\rangle, |e\rangle\}$ on Bob's space $\mathcal{H}_{B'}$ and $\{|i\rangle, |D'_0\rangle, |D'_1\rangle, |C_0\rangle, |C_1\rangle\}$ on Eve's space $\mathcal{H}_{E'}$. Define the Stinespring isometry $V : \mathbb{C}^2 \to \mathcal{H}_{B'} \otimes \mathcal{H}_{E'}$ by
$$V|j\rangle = \sqrt{a}\,|I_j, i\rangle + \sqrt{b}\,|D_j, D'_j\rangle + \sqrt{c}\,|e, C_j\rangle \qquad (j \in \{0, 1\}).$$
Orthonormality holds because $a + b + c = 1$. Tracing out $E'$ gives $F(H) = a H \oplus b \Delta(H) \oplus c \operatorname{Tr}(H)|e\rangle\langle e|$. Tracing out $B'$ gives the complementary channel
$$F^c(H) = a \operatorname{Tr}(H)|i\rangle\langle i| \;\oplus\; b\,\Delta(H) \;\oplus\; c\,H.$$

Now suppose $q \ge g(p) = t^2 / (1 + t^2)$. Since $0 < p < 1/2$, we have $t \in (0, 1)$ and $c = q \ge (1-q)t^2 = a > 0$, so $\alpha := a/c \in (0, 1]$. Define the CPTP map $\mathcal{A} : \mathcal{L}(\mathcal{H}_{E'}) \to \mathcal{L}(\mathcal{H}_{B'})$ with five Kraus operators:
$$K_1 = |e\rangle\langle i|,\quad K_2 = \sum_{j=0}^1 |D_j\rangle\langle D'_j|,\quad K_3 = \sqrt{\alpha}\sum_{j=0}^1 |I_j\rangle\langle C_j|,\quad K_4 = \sqrt{1-\alpha}\,|e\rangle\langle C_0|,\quad K_5 = \sqrt{1-\alpha}\,|e\rangle\langle C_1|.$$
Direct algebra confirms $\sum_{m=1}^5 K_m^\dagger K_m = I_{E'}$ and, for every $2 \times 2$ operator $H$,
$$(\mathcal{A} \circ F^c)(H) = (\alpha c)\,H \;\oplus\; b\,\Delta(H) \;\oplus\; \big(a + (1-\alpha)c\big)\operatorname{Tr}(H)|e\rangle\langle e| = F(H).$$
Thus $F$ is antidegradable whenever $q \ge g(p)$, and therefore $F^{\otimes n}$ is antidegradable via $\mathcal{A}^{\otimes n}$ for every $n \ge 1$.

For any $n$-qubit state $\rho_{A^n}$ with purification $|\phi\rangle_{R A^n}$, data processing for mutual information under $\mathcal{A}^{\otimes n}$ gives $I(R; B'^n) \le I(R; E'^n)$. By purity of the joint state on $R B'^n E'^n$, $I(R; B'^n) + I(R; E'^n) = 2 S(R)$, so $I_c(\rho_{A^n}, F^{\otimes n}) = I(R; B'^n) - S(R) \le 0$. Combining with Eq. (3) yields $I_c(\rho_{A^n}, \mathcal{N}_{p,q}^{\otimes n}) \le 0$ for all $n \ge 1$ and all $\rho_{A^n}$. Pure inputs achieve $0$, so $\max_{\rho} I_c(\rho, \mathcal{N}_{p,q}^{\otimes n}) = 0$ for every $n \ge 1$. By the Lloyd–Shor–Devetak quantum capacity theorem (Devetak, arXiv:quant-ph/0304127, Prop. 7, Eq. (53)),
$$Q(\mathcal{N}_{p,q}) = \lim_{n \to \infty} \frac{1}{n} \max_{\rho_{A^n}} I_c\big(\rho_{A^n},\,\mathcal{N}_{p,q}^{\otimes n}\big) = 0 \qquad (\forall\, q \ge g(p)).$$

---

### Step 4. Strict achievability for all $0 \le q < g(p)$

Take the single-use diagonal input $\rho_\epsilon = (1-\epsilon)|0\rangle\langle 0| + \epsilon|1\rangle\langle 1|$ with $\epsilon \in (0, 1/2)$. Bob's surviving branch has entropy $h_2(\epsilon)$, Eve's surviving branch is a mixture $(1-\epsilon)|\phi_0\rangle\langle\phi_0| + \epsilon|\phi_1\rangle\langle\phi_1|$ with $|\langle\phi_0|\phi_1\rangle| = t$ and smaller eigenvalue $v = \big(1 - \sqrt{1 - 4\epsilon(1-\epsilon)(1-t^2)}\big)/2$, and the erasure branch gives Eve a copy of $\rho_\epsilon$. Thus the single-use coherent information (in bits) is
$$I_c(\rho_\epsilon, \mathcal{N}_{p,q}) = (1 - 2q)\,h_2(\epsilon) - (1-q)\,h_2(v),$$
matching Leditzky–Leung–Smith (arXiv:1806.08327v3, Eq. (15) and Appendices E–F at $n=1$). Expanding as $\epsilon \downarrow 0$ with $w = 1 - t^2$ and $C = (1-q)t^2 - q$:
$$I_c(\rho_\epsilon, \mathcal{N}_{p,q}) = C\,\epsilon\log_2(1/\epsilon) + \frac{C + (1-q)w\ln w}{\ln 2}\,\epsilon + O(\epsilon^2|\ln\epsilon|).$$
Whenever $q < g(p)$, we have $C > 0$, so sufficiently small $\epsilon > 0$ gives $I_c(\rho_\epsilon, \mathcal{N}_{p,q}) > 0$ and hence $Q(\mathcal{N}_{p,q}) \ge I_c(\rho_\epsilon, \mathcal{N}_{p,q}) > 0$. Combining Steps 1–4 completes the proof. $\square$
