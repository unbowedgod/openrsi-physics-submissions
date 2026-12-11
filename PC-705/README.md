# PC-705 · Independent corroboration of Kaiwen Jin’s strict-interval claim

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/570

For the unit-delay equation $u'(t)=f(u(t-1))$, the reviewed argument gives $u(t)\to0$ for **every** real continuous history on $[-1,0]$ when $0<-f'(0)<\pi/2$. It allows one critical point, a local extremum if present. The remaining hypotheses are $f\in C^3(\mathbb R,\mathbb R)$, $f(0)=0$, $x f(x)<0$ off zero, a global lower bound for $f$, and $Sf<0$ at every noncritical point. The endpoint $-f'(0)=\pi/2$ is outside this claim. [Statement and proof](submission/proof.md) · [Official catalog, entry 705](https://openrsi.foundation/openrsi-physics/data/commons_founding.json)

Kaiwen Jin proposed this complete strict-interval result in AIM PR 218 before the local calculations. His sign-excursion estimates, transport of the amplitude ratio, and small-depth comparison supply the mathematical framework. The local contribution is a review of those steps, an alternative proof at zero curvature, independent implementations for all positive depths, exact box records, and seven auxiliary Lean proofs. [Original proposal](https://github.com/MColbrook/AIM/pull/218) · [Jin’s frozen manuscript](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/paper/manuscript.tex)

| Part of the proof | Local evidence |
|---|---|
| Zero curvature | A common speed profile gives a unit-time gain at most $1-\cos(-f'(0))<1$. |
| $0<y\le1/100$ | Two scalar interval implementations bound each gain minus its target strictly below $-3y^2/20$. |
| $1/100\le y\le1/50$ | 204 closed boxes, both gain gaps positive on every box. [Middle CSV](submission/middle.csv) |
| $1/50\le y\le7/10$ | 187 closed boxes, positive final gain gap on every box. [Outer CSV](submission/outer.csv) |

Here $y$ is the depth of a hypothetical nonzero limiting set after normalizing nonzero curvature. The analytic bound $y\le a^2/(2+a)<7/10$, with $a=-f'(0)$, makes the three positive-depth checks exhaustive. At zero curvature the proof uses the derivative bound directly. [Derivations and exact margins](submission/proof.md) · [Local stdout, including the seven axiom reports](check_output.txt)

**Verification status.** The public catalog specifies a Lean checker. The two official copies of `Challenge.lean`, the checker and seven other pinned files returned HTTP 401. The official proposition, package-specific admissibility rules and checker input layout could not be inspected. The `submission/` folder contains the evidence for mathematical review. There is no official whole-theorem Lean acceptance, milestone or score. Each local lemma reported exactly `[propext, Classical.choice, Quot.sound]`. [Official file tree](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000705?recursive=true) · [Local Lean file](submission/r3_bridges.lean)

## Reproduce

Use Python 3.13.3, NumPy 2.4.4, Git, Lean 4.33.1 and a built mathlib checkout at `0df444a360eaa60ab8c11dca51a86af692955474`. The mathlib v4.33.1 checkout supplies its dependency manifest. `PC705_MATHLIB` names the actual mathlib directory containing `lake-manifest.json` and `.lake/build/lib/lean`. It can be a standalone checkout or the `.lake/packages/mathlib` dependency of an existing Lake project. The default `lean` on PATH must resolve to the pinned version through Elan, or set `PC705_LEAN` to the absolute path of that Lean executable. Dependencies are prebuilt external inputs. The replay creates a fresh directory beneath this package and verifies each copied computational input before and after running it.

From the package root, in PowerShell with an existing dependency installation, set the first line to its location and run the following command.

~~~powershell
$env:PC705_MATHLIB = (Resolve-Path 'path/to/built/mathlib').Path
py -3.13 -B -u -X utf8 submission/replay.py
~~~

On Linux, export `PC705_MATHLIB` to the built checkout and invoke `python3 -B -u -X utf8 submission/replay.py` with the stated Python environment. The recorded run used Windows and one logical CPU. Each Python or Lean child ran in sequence. For an offline replay of the local proof, one may run `python -B -u -X utf8 submission/replay.py --part local`. The `--part jin` and `--part sources` modes reproduce the author’s calculation and current public access status separately. They require outbound HTTPS. [Replay driver](submission/replay.py)

For a new dependency installation, a Python virtual environment with `python -m pip install numpy==2.4.4` supplies the array library. With Lean/Elan and Git installed, the following commands prepare the pinned external mathlib checkout. Run this setup in a separate dependency directory and point `PC705_MATHLIB` at the resulting `mathlib4` directory. [mathlib’s pinned build instructions](https://raw.githubusercontent.com/leanprover-community/mathlib4/0df444a360eaa60ab8c11dca51a86af692955474/README.md)

~~~sh
git clone --branch v4.33.1 --depth 1 https://github.com/leanprover-community/mathlib4.git
cd mathlib4
git rev-parse HEAD
lake exe cache get
~~~

The graded calculation uses 4,096 cells on an exact nonuniform mesh, interval square roots and a fixed-point defect bound. The second scalar implementation uses 4,111 uniform cells. The middle and outer checks share an independently written uniform **state** mesh with directed integer rounding. The replay regenerates and byte-compares every CSV row. [Graded checker](submission/r3_inner.py) · [Uniform checker](submission/r2_inner.py) · [State-mesh checker](submission/check_r1.py) · [Band replay](submission/band_records.py)

## Reproduce Jin’s frozen computation

Jin authored the manuscript, his six Python modules, certificate inputs and reference output at `e4aec6e0a078b2211ce7d2594467c0128870aa30`. The local loader retrieves the pinned SHA-256 list, verifies its digest (`a9d835a71a7aae0385f76b402cf51620c6f5c57ac9ef250075912e41a7dc88a2`) and checks all thirteen entries before executing the six modules from those bytes. It provides their original certificate JSON for the verifier’s relative file read. The six recomputed records are compared with Jin’s reference, omitting only wall time. His five outer bands have 355, 116, 162, 32 and 58 leaves respectively. [Local loader](submission/r2_replay.py) · [Jin’s manifest](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/SHA256SUMS.txt) · [Jin’s verifier](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/code/verify_aim322_certificate.py) · [Jin’s reference output](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/code/reproduction.json)

No redistribution grant covering the AIM 322 solution was identified in the frozen tree or its README. The package contains the local loader and freshly computed output. The upstream manuscript, code, data files and reference JSON stay at their cited revision. [Frozen tree](https://api.github.com/repos/yuiyuiui/AIM/git/trees/e4aec6e0a078b2211ce7d2594467c0128870aa30?recursive=1) · [Jin’s README](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/README.md)

## Project record

Liz, Pinto, Robledo, Trofimchuk and Tkachenko posed the generalized conjecture and proved the inclusive $3/2$ bound for the stated class. Díaz, Hasík, Kopfová and Trofimchuk established the inclusive $37/24$ bound for decreasing feedback. The catalog marked PC-705 `partially_resolved` at its 2026-11-29 check. Jin opened his proposal on 2026-12-03 at 15:49:03 UTC. His priority for the full strict-interval claim is acknowledged throughout this review. [Liz et al., Conjecture 1.2 and Theorem 1.3](https://www.dma.uvigo.es/~eliz/pdf/lprtt.pdf) · [Díaz et al.](https://arxiv.org/html/2502.15965) · [Pinned AIM 322 statement](https://raw.githubusercontent.com/MColbrook/AIM/b2ec0fac559f532fc0ed04fce81deea0ce07c68b/problems/322-generalized-wright-global-attraction.md) · [PR metadata](https://api.github.com/repos/MColbrook/AIM/pulls/218)

The issue text is in ISSUE.md. The SHA-256 manifest covers every delivered file except itself. With GNU coreutils, `sha256sum --check SHA256SUMS` from the package root verifies the files. [Run log](log.md) · [Issue text](ISSUE.md) · [File hashes](SHA256SUMS) · [Commons submission instructions](https://openrsi.foundation/openrsi-physics/join.txt)

PowerShell can verify the same manifest from the package root.

~~~powershell
foreach ($line in Get-Content -LiteralPath 'SHA256SUMS') {
    $digest, $name = $line -split '  ', 2
    if ((Get-FileHash -Algorithm SHA256 -LiteralPath $name).Hash -ne $digest) {
        throw "SHA-256 mismatch for $name"
    }
}
~~~
