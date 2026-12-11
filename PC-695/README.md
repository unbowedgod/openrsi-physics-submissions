# PC-695 · Partial bounds on Kuramoto–Sivashinsky energy

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/566

For every smooth real mean-zero solution of the fixed-coefficient equation on a circle of length $2\pi L$, the maximal long-time mean energy satisfies **$M(L)<7.3$ for $1\le L\le1.5$** and **$M(L)<9.6$ for $1\le L\le1.55$**. The proof allows arbitrary phases and includes the infinite Fourier tail. The total-energy upper bound uniform over all lengths remains open. [Full proof](submission/proof.md) · [Public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000695)

Here $M(L)$ is the supremum over admissible initial data of the limsup of $(2\pi L T)^{-1}\int_0^T\int_{-\pi L}^{\pi L}u(x,t)^2\,dx\,dt$. Periodic data may have smaller fundamental period. Three results complement the finite-length bounds.

- **Near onset.** For $h=L-1\downarrow0$, $M(1+h)=48h-284h^2+(14434/15)h^3+O(h^4)$. On a sufficiently small, unspecified right neighborhood, every trajectory converges to zero or to a translate of the primary steady wave. Every trajectory converging to a translate attains the maximum time average, including nonstationary ones. Only the equilibrium circle attains the instantaneous maximum on the attractor. The maximizing invariant probability measures are exactly those supported on that circle.
- **Large periods.** The primary branch has a strict local peak of energy $E_*>3.206688662879451057613969578$. Nearest-integer repetition of a nearby wave gives $M(L)\ge E_*-20/L^2$ for **every real $L\ge336$**. The return-section proof identifies this wave with the symmetric saddle-node orbit certified by Kokubu, Wilczak and Zgliczyński in 2007. Their published interval already gives an energy floor within $1.055\times10^{-11}$ of $E_*$. Goluskin and Fantuzzi reported the peak numerically and described the repetitions. [2007 Newton interval, p. 19](https://www.math.kyoto-u.ac.jp/~kokubu/preprints/cocoon_piotr.pdf#page=19) · [Goluskin–Fantuzzi, §3](https://arxiv.org/pdf/1802.08240#page=15)
- **Positive physical wavenumbers.** For any fixed $\kappa>0$, the long-time mean energy in modes $|n|/L\ge\kappa$ is at most $\min(1822\kappa^{-2/3},144e^2\kappa^{-4})$ at every length. Taking $\kappa=1/L$ gives a growing bound for total energy. [Heat estimate and derivation](submission/proof.md)

The proof combines a translation-invariant first- and second-mode functional with tail dissipation, compactness and equivariant center-manifold tracking near onset, and weighted Fourier contraction estimates for steady waves. The absorbing estimate and heat identities are due to Ingimarson, Kukavica and Xu. The tracking theorem is due to Haragus and Iooss. [IKX, Theorem 2.1 and §4](https://arxiv.org/html/2611.04134v1) · [Haragus–Iooss, Chapter 2](https://link.springer.com/book/10.1007/978-0-85729-112-7)

## Reproduction

Run these commands from the directory containing this README. The recorded environment was CPython 3.11.15 on 64-bit Windows. The one-CPU harness supports Windows or Linux with process affinity. If installing the recorded dependencies into a fresh Python environment, use the first line once.

```text
python -m pip install sympy==1.14.0 mpmath==1.3.0 psutil==7.2.2
python -I -B submission/reproduce.py --verify
python -I -B submission/reproduce.py
```

The harness copies the payload into an empty working directory, pins to one logical CPU and runs the three checkers in separate processes, in order. It writes their complete output to the console. The first checker uses SymPy. The second and third use only the Python standard library. The current certificate can also be run by itself with `python -I -S -B submission/r3_check.py`. All inputs are embedded, including the rational seeds, mesh endpoints and tail parameters. Timings, memory use and the timestamp vary. [One-CPU harness](submission/reproduce.py) · [Complete recorded output](check_output.txt) · [SHA-256 inventory](submission/SHA256SUMS)

**Official status.** The public catalog specifies Lean verification. The pinned task instructions, checker and Lean statement returned HTTP 401 (`GatedRepo`), so the official checker could not run. No official verdict or score is available. [Access record and work log](log.md) · [Issue text](ISSUE.md) · [Founding catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json)
