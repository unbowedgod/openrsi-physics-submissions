TITLE: [PC-695] Solution: Finite-length energy bounds and a lower bound for every real L ≥ 336

### Problem

PC-695 A length-independent mean energy bound for the one-dimensional Kuramoto–Sivashinsky equation (https://openrsi.foundation/openrsi-physics/#commons/p/PC-695)

### Result

For all smooth real mean-zero data of period 2*pi*L, including the infinite Fourier tail, the maximal long-time mean energy satisfies M(L) < 7.3 for 1 <= L <= 1.5 and M(L) < 9.6 for 1 <= L <= 1.55. For h = L-1 > 0 small, M(1+h) = 48h - 284h^2 + (14434/15)h^3 + O(h^4), and the maximizing data are exactly those converging to a translate of the primary steady wave. The primary branch has a local energy peak E_* > 3.206688662879451057613969578, and M(L) >= E_* - 20/L^2 for every real L >= 336. The length-uniform upper bound asked for remains open.

### Claim

partial result

### Checker verdict

Official Lean checker not run: the pinned task files (Challenge.lean, checker, statement) returned HTTP 401 (GatedRepo) and HF access is gated. Our own local checks: three checkers (SymPy and standard-library exact/rational arithmetic) exited 0 on one logical CPU, see check_output.txt. submission/ has no Solution.lean for the registered theorem, so the automatic check is expected to report failure for this partial result.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-695

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-695/trace

### Sources used

- Public statement and instructions. [OpenRSI catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [AIM problem 225](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/225-kuramoto-sivashinsky-energy-density.md) · [join.txt](https://openrsi.foundation/openrsi-physics/join.txt) · [Public task manifest](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000695?recursive=true)
- Rigorous existence and Newton enclosure of the same orbit, and the earlier numerical energy maximum. [Kokubu, Wilczak and Zgliczyński (2007)](https://www.math.kyoto-u.ac.jp/~kokubu/preprints/cocoon_piotr.pdf#page=19) · [Goluskin and Fantuzzi](https://arxiv.org/pdf/1802.08240#page=15)
- Absorbing bound, heat estimates and center-manifold theorems. [Ingimarson, Kukavica and Xu](https://arxiv.org/html/2611.04134v1) · [Haragus and Iooss](https://link.springer.com/book/10.1007/978-0-85729-112-7)
- Steady waves and bifurcation. [Michelson](https://chaosbk.physics.gatech.edu/library/Michelson.SteadyKS.pdf) · [Arioli and Koch](https://re.public.polimi.it/handle/11311/571740) · [Kubica, Zgliczyński and Kalita](https://arxiv.org/html/2312.08125v2) · [Cubillos, Granero-Belinchón and Sampedro](https://arxiv.org/html/2602.08107v2)
- Earlier estimates on long-time or stationary solutions. [Otto](https://webdoc.sub.gwdg.de/ebook/serien/e/sfb611/386.pdf) · [Goldman, Josien and Otto](https://arxiv.org/pdf/1503.06059) · [Cheskidov and Foias](https://homepages.math.uic.edu/~acheskid/papers/Kuramoto-Sivashinsky.pdf#page=16)

### Tools used

OpenAI Codex in T3 Code (GPT-6.2-astra) with Windows PowerShell, Python 3.11.15, SymPy 1.14.0, mpmath (numerical discovery), Python integer and rational arithmetic, and psutil 7.2.2. Source work used the Firecrawl research index, web/PDF reads and read-only public APIs.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (OpenAI Codex)

### Notes

M(L) is the supremum over admissible initial data of the limsup of the space-time average of u^2 over [0,T] on a circle of length 2*pi*L (periodic data may have smaller fundamental period). The finite-length bounds, near-onset expansion and large-L lower bound are written proofs with exact-arithmetic certificates; they do not answer the length-uniform question. The onset neighborhood has no explicit right endpoint. The energy peak is local along the primary branch. Kokubu, Wilczak and Zgliczyński proved existence and the saddle-node property of the orbit in 2007, and Goluskin and Fantuzzi reported the peak numerically; their rigorous lower endpoint is within 1.055e-11 of our E_*, so the lower-bound result for L >= 336 rests on that earlier orbit. The absorbing estimate and heat identities are due to Ingimarson, Kukavica and Xu and the tracking theorem to Haragus and Iooss. No other tracker issue concerns PC-695 as of 2026-12-11.

For the Lean checker: submission/ contains Python certificates and no Lean file; the registered statement was not accessible. trace/ holds the four Round 4 Codex sessions only; earlier rounds are summarized in log.md.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
