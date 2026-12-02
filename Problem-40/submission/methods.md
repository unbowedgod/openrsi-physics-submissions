# Flow representation and verification

Let angular coordinate $s=2\pi x/L$, $\alpha=2\pi/L$, and let brackets denote the mean over one physical period and the unit height. The saved binary64 numbers are exact dyadic input data. Each row $j$ (numbered from one) of `C` stores alternating values and physical $z$-derivatives at the interior `knots`. Append zero value and slope at each wall and interpolate each complex row with the unique piecewise cubic Hermite interpolant $c_j(z)$. Define
$$
g=2\operatorname{Re}\sum_{j=1}^{H} c_j(z)e^{ijs},\qquad
\psi=\mathrm{Pe}\,g/\sqrt{\langle(\Delta g)^2\rangle}.
$$
The stored scalars `L` and `Pe` complete the flow definition. This last normalization is part of the definition even if the raw coefficients are close to unit enstrophy. Periodicity, continuous velocity, no slip and zero horizontal flux follow from these interpolation conditions. Piecewise second derivatives are the weak second derivatives because the first derivatives are continuous.

## Primal and adjoint

Put $T=1-z+t$, $A=-\Delta$, $B=u\cdot\nabla$ and $w=-\psi_x$. Solve $(A+B)t=w$ with zero wall data. The numerical primal value is $1+\langle wt\rangle$. Testing the equation with $t$ gives the equivalent Dirichlet energy $1+\langle|\nabla t|^2\rangle$. Both identities hold in the conforming Galerkin space up to floating-point error.

The solver truncates Fourier modes at $|m|\le K$. It uses degree-$p$ continuous polynomial spectral elements with equispaced local interpolation nodes on a wall-clustered mesh. It removes the wall unknowns and integrates mode products without Fourier wraparound. Gaussian integration with $p+3$ nodes per element is exact in real arithmetic for the assembled polynomial terms. Sparse LU gives both the forward and transposed solves. A real sine streamfunction allows an exact restriction to cosine temperature modes. Other streamfunctions use both signs of the complex Fourier modes.

For adjoint $a=(A-B)^{-1}w$ (the negative of the reverse-flow temperature perturbation), the variation in a coefficient direction is
$$
\delta\mathrm{Nu}=\langle(t+a)\delta w-a\,\delta u\cdot\nabla t\rangle .
$$
For changes of period at fixed angular coordinate also include $-\langle a,\delta A\,t\rangle$. At fixed raw coefficients all advection and forcing have one inverse power of $L$, horizontal diffusion has two, and the normalization contributes $-\tfrac12\delta\log\langle(\Delta g)^2\rangle$. `solver.py` differentiates each term. The Euclidean optimizer uses L-BFGS-B in fixed, enstrophy-whitened coordinates and $\log L$, with exact smooth radial normalization at every call. It is an extrinsic parameterization of the constraint sphere. Search windows bound the numerical step in $L$. No optimality or completeness follows from convergence of the optimizer.

## Continuum lower certificate

Since $B$ is skew-adjoint and $A$ is positive, elimination between the two transport equations gives
$$
\mathrm{Nu}-1=\sup_{\xi\in H^1_0}\big(2\langle w\xi\rangle-\|\nabla\xi\|_2^2-\|\nabla\Delta_D^{-1}B\xi\|_2^2\big).
$$
Here the subscript zero prescribes the two wall traces, with horizontal periodicity throughout. The Galerkin trial field interpolates $(t+a)/2$, makes its mean real, and sets negative modes by conjugacy. Any such test is admissible regardless of the transport solve error. [Souza, Tobasco and Doering, §2.2, especially equations (2.8) and (2.15)–(2.19)](https://arxiv.org/pdf/1908.02896)

For any periodic flux $q$ with $\nabla\cdot q=B\xi$, testing against $\Delta_D^{-1}B\xi$ gives $\|\nabla\Delta_D^{-1}B\xi\|_2\le\|q\|_2$. No boundary condition on $q$ is needed since the potential vanishes at both walls. Maximizing over a scalar multiple of the test gives the implemented bound
$$
\mathrm{Nu}\ge 1+\frac{\langle w\xi\rangle^2}{\|\nabla\xi\|_2^2+\|q\|_2^2}.
$$

* For each $m>0$, fit a continuous piecewise polynomial $q_z$ of degree $p+4$ by least squares. Define $q_x=((B\xi)_m-\partial_z q_z)/(im\alpha)$ exactly. Shared endpoint degrees of freedom make $q_z$ continuous across elements. Tangential jumps are allowed. All source modes through $K+H$ enter, including modes beyond the temperature cutoff.
* At $m=0$, incompressibility gives $(B\xi)_0=\partial_z(w\xi)_0$. Set $q_x=0$ and subtract the global mean from $(w\xi)_0$ to obtain $q_z$.
* `certify.py` rebuilds the cubic streamfunction, continuum enstrophy, trial temperatures, flux divergence and all norms in 192-bit Arb ball arithmetic. Parseval sums treat both conjugate modes. Each vertical integral uses a polynomial antiderivative on the exact interval, so there is no quadrature truncation error. The floating-point least-squares solve selects coefficients only. The interval evaluation checks the resulting explicit test. The printed `cert` rounds the lower endpoint down to six decimals. The narrow Arb enclosure describes the trial-functional value. It supplies a one-sided bound on the physical Nusselt number.

The primal is an estimate. Only the lower certificate has a continuum inequality. In particular, two-grid agreement of primal estimates alone cannot verify a record or a global maximum.

An optional upper check takes $\eta=(t-a)/2$ and applies the complementary minimum principle $\mathrm{Nu}\le 1+\|\nabla\eta\|_2^2+\|\nabla\Delta_D^{-1}(B\eta-w)\|_2^2$. Replacing the inverse-Laplacian term by the equilibrated flux norm gives a computable upper bound. The option `--upper` rounds its interval upward. These upper bounds concern only the specified flow. [Souza, Tobasco and Doering, eqs. (2.9) and (2.19)](https://arxiv.org/pdf/1908.02896)

For the final tip-splitting search, an additional exact reduction is available when the binary coefficients satisfy $c_m(1-z)=(-1)^{m+1}c_m(z)$ and the mesh is reflection-symmetric. The perturbation temperature then has the same parity under vertical reflection per harmonic. On the lower half-domain the midplane has zero trace for even modes and zero normal derivative for odd modes. The implementation reconstructs the full temperature and adjoint for the objective and the certification. At high Fourier cutoffs it uses block elimination by vertical spectral element. It builds only the local blocks from their Fourier and polynomial factors and retains responses to neighboring element interfaces. Direct comparison against a translated full-domain complex solve at Pe = 10⁷ agreed in Nu to $7\times10^{-11}$. The doubled-grid results of the original banded solve and the replacement element-by-element solve for the first 27-harmonic Pe = 10⁷ candidate agreed in primal Nu to $10^{-10}$ and returned the same six-decimal certified bound.
