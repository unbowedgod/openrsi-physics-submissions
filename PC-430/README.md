# PC-430 · Single-mode stability and coherence of topological edge lasers

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/552

**Partial result.** On one clean four-row Harper–Hofstadter cylinder, slowing the carriers can either stabilize or destabilize the same prepared edge wave. The outcome depends on which pump quantity is held fixed. Each transition at perimeter $L=4$ is a subcritical Hopf bifurcation of the wave after removing the common optical phase. The catalog now lists PC-430 as open with verification "checker". When this package was built (2026-12-03) the pinned public task tree held no checker. The current public tree lists a gated `tests/verifier/check.py` and box-style test cases (`box.json`) whose format could not be read, so the official checker was not run on this package and this certificate uses its own format. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-430) · [Catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Pinned task tree](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000430?recursive=true)

## Two thresholds on the designated wave

The pumped-row density is $N_0=196009/309058$, the bare carrier rate is $\rho=\gamma_R/J$, and $S$ is the stimulated depletion rate on the pumped row. Pump per site is $P=N_0(\rho+S)$. At each boundary the alternating disturbance $q=\pi$ has one simple conjugate pair. All transverse modes decay on the stable side.

| Control at $L=4$ | Certified carrier threshold $\rho_c$ | Stable side | First Lyapunov coefficient $l_1$ |
|---|---|---|---|
| $P/(\rho N_0)=2$, $S=\rho>0$ | $(0.394181621174,0.394181621175)$ | $\rho>\rho_c$ | $(0.06742991,0.06742992)$ |
| $P=N_0$, $S=1-\rho$, $0<\rho<1$ | $(0.618769524604,0.618769524605)$ | $\rho<\rho_c$ | $(0.10995984,0.10995985)$ |

Here perturbations grow as $e^{\lambda t}$. The right critical eigenvector has pumped carrier component $\delta N_1/N_0=1$ in the single-cell alternating amplitude, and the bilinear left row satisfies $pu=1$. The radial cubic coefficient in hopping time is $\Omega l_1$, $\Omega>0$. Each nearby periodic orbit on the phase quotient is unstable and lies on the stable-wave side.

**Turn-on and bistability.** The first vacuum instability occurs at $k=-\pi/2$ and $P/(\rho N_0)\in(0.931555278928,0.931555278929)$. The designated $k=+\pi/2$ wave has its onset at ratio 1. At the common point $L=4$, $P=N_0$, $\rho=S=1/2$ both saturated waves are locally attracting modulo phase.

**Perimeter.** At this common point the designated wave is stable at precisely $L=4,8$ among positive multiples of four. At $L=12$ exactly one pair grows at $q=\pm5\pi/6$, and the fundamental decays. At every compatible $L\ge16$ the fundamental grows. At each fixed $\rho,S>0$, a strictly positive $q^2$ coefficient proves eventual fundamental growth along the same fixed-width family.

**Phase noise.** On the prepared stable $L=4$ wave at $\rho=S=1/2$, independent additive Gaussian optical quadrature noises of variance $2D\,dt$ per real quadrature at every site and zero carrier noise give projected phase diffusion $D_\phi\simeq0.701008126688D$. The nonlinear emitted-field linewidth, coherence-time scaling, mode switching and response to static disorder remain unresolved.

## Proof and reproduction

The self-contained proof derives the exact wave from the site equations, counts growing roots in all Fourier sectors, computes $l_1$ in two phase sections, and normalizes the phase-noise projection in physical field units. It documents the printed appendix conventions of the governing study. [Proof](submission/proof.md) · [Governing time-domain model, Eqs. (3)–(4)](https://arxiv.org/pdf/2101.11737) · [Published Appendix B](https://matteosecli.com/assets/documents/papers/PhysRevA.104.053516.pdf)

From this package root on Windows or Linux, use CPython 3.11.15 in an environment with the pinned dependencies. The first command installs them if needed. The replay itself runs offline and pins its three sequential processes to one logical CPU.

~~~sh
python -m pip install -r submission/requirements.txt
python -I -B submission/replay.py
~~~

The final line is **PASS PC-430 local package replay**. The text file contains the complete stdout of the one-CPU Windows replay, including the R1, R2 and R3 outputs in order. Each scientific script can also be run individually with Python's isolated mode and assertions enabled. [Replay driver](submission/replay.py) · [Pinned dependencies](submission/requirements.txt) · [Full stdout](check_output.txt) · [Work log and hashes](log.md)

To check every delivered file against the SHA-256 manifest, run this from the same directory.

~~~sh
python -I -B -c "import hashlib,pathlib; rows=pathlib.Path('SHA256SUMS').read_text().splitlines(); pairs=[r.split('  ',1) for r in rows]; assert all(hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()==h for h,p in pairs); print(len(pairs), 'file hashes matched')"
~~~

The author-developed certificates support expert review. [Manifest](SHA256SUMS) · [Issue text](ISSUE.md) · [Submission instructions](https://openrsi.foundation/openrsi-physics/join.txt)
