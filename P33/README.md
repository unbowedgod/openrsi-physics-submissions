# Problem 33 · Computer-assisted KAM stability proof for the Moth I three-body orbit

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/523

**Result.** Three equal masses (G = m = 1) move in the plane with zero angular momentum. Take the energy level E = 3(vx² + vy²) − 5/2 ≈ −1.38228143871762494, with (vx, vy) the Moth I initial velocities of Hristov, Hristova and Tanikawa (catalogue entry #2). The reduced four-dimensional return map on the syzygy section q3 = 0, dq3/dt > 0 has a fixed point within 2⁻⁹⁶ ≈ 1.3·10⁻²⁹ of z₁ = (q1, q2, p1, p2) = (2, 1, −vx, 2vx). It is the unique solution of the 16-segment multiple-shooting system in the product of the 2⁻⁹⁶ boxes. This fixed point is a collision-free periodic orbit (certified: Re s > 0 on every a-priori box; the minimum pairwise distance is ≈ 0.07947, a numerical value, not certified) with syzygy word **2132123123123213**. The word is primitive, so its root is not a power of the figure-eight's 123. The period is T ∈ [14.894305175042123723 ± 3.4·10⁻¹⁹]. At this fixed point the return map satisfies the task's KAM criterion, all four parts proved with Arb ball arithmetic:

| Condition | Certified enclosure |
|---|---|
| Existence (64-dim parallel-shooting Krawczyk) | ‖K(X) − Z‖ ≤ 5.0·10⁻³² < ε = 1.26·10⁻²⁹ |
| Two distinct elliptic pairs, μ = λ + 1/λ | μ₁ = −1.9973984152796 ± 6·10⁻¹⁴, μ₂ = 1.0821057672426 ± 4·10⁻¹⁴, both in (−2, 2) |
| Rotation numbers | ν₁ = 0.4918813053660 ± 7·10⁻¹⁴, ν₂ = 0.15901293890376 ± 6·10⁻¹⁵ |
| Nonresonance, 0 < \|k₁\| + \|k₂\| ≤ 4 | min dist(k·ν, ℤ) = 0.014842 at k = (−1, 3) |
| Twist (order-3 Birkhoff normal form) | det Im(d) = −423 828.8 ± 0.035 ≠ 0 |

The twist matrix with each column scaled by κ_l = Im(v_lᵀ J v̄_l) does not depend on how the eigenvectors are normalised. It is [[−62.445559, −256.28219], [−256.28219, −274.13657]] (±5·10⁻⁶), and its determinant is −48 561.95 ± 0.002. Its symmetry and Re d_jl ∋ 0 are true identities for a symplectic map. They hold rigorously and serve as consistency checks. By Kapela and Simó (Nonlinearity 30 (2017), Sec. 5, following Moser and Arnold), invariant tori of positive measure accumulate at Moth I on its energy and angular-momentum level, so the orbit is KAM stable in the full reduced 4D map.

**Claim.** This is a partial result. It is a full KAM proof for an orbit whose root differs from 123, with k = 3 because Moth I is not a choreography, which mathematically meets the task's L3 criterion. It is not checker-certified: only the official checker awards L3, and that checker is gated and, per site.json, fails on Moth I. The k = 3, τ = T/2 label assumes the R₃ reversing symmetry, which this symmetry-free proof does not certify, so it is a numerical description. The L4 target, a KAM-stable choreography with another root, is not addressed. The new part is the KAM (twist) step. A forum post we could not open may claim a computer-assisted proof of Moth I's existence and linear stability, so existence and linear stability are not claimed as new. We do not know of an earlier rigorous KAM proof for a zero-angular-momentum three-body orbit outside the figure-eight topology; this is not a claim of priority beyond that. The task's prior-art statement says "No rigorous KAM proof outside the figure-eight topology was known when the task was built in November 2026", and no Problem 33 solution or status issue was found on the tracker (checked 2026-12-11).

**Verification status.** The official task package, with its task.md, native CAPD checker and submission schema, is gated on Hugging Face (HTTP 401), so no official verdict, milestone or score exists. The site's checker note says that in the published fixed-step verifier (step 1/64) "Moth I and Butterfly III failed with interval division by zero". Moth I has a pairwise distance as small as about 0.0795. Our own verifier uses adaptive steps, 4 308 Taylor steps per period in the main run. [check_output.txt](check_output.txt) holds the replay output.

**Independent referee.** An adversarial referee (separate agent) found the proof SOUND. It replayed `prove.py` and recomputed the 3-jet and twist independently (inertial coordinates, Hénon's section trick, its own normal-form formula; normalised twist agrees to 8 digits). It also re-integrated four segments at 70 digits with mpmath, landing inside the package's balls, and checked that the invoked theorem and its hypotheses match the task. Its remarks are addressed above. Not yet fixed in code: the tail bound in `kam3b.py:236-243` (and `rho` in `final_crossing`, `kam3b.py:465-476`) has no explicit `r < 1` guard. It is not triggered here, since step points have r ≤ 0.25 and crossing offsets are about 1e-28. See [referee_report.md](referee_report.md).

## Method

| Step | What is computed | Code |
|---|---|---|
| Integrator | Arb (python-flint 0.9.0) jet-Taylor integrator in relative coordinates (x, y, 2Pₓ+P_y, Pₓ+2P_y). Each step computes Taylor coefficients by Picard iteration and finds a complex a-priori box Z with Y₀ + D(0,R)·F(Z) ⊂ int Z. A Cauchy bound on the tail (and its derivatives) is added. | `kam3b.py` |
| Section, topology | Syzygy roots are certified per step: the interval cross product, its derivative and bisection. The middle-body letter is certified from x·y against 0 and \|x\|². Each crossing time is found by interval Newton and jet-Newton, starting a fresh Taylor step at the crossing. | `kam3b.py` |
| Wrapping control | 16 syzygy-to-syzygy segments (multiple shooting). Each segment yields a point image at 256 bits and a 3-jet enclosure over its box X_i = z_i + [−ε, ε]⁴. | `points_hp.py`, `jetruns.py` |
| Existence | Krawczyk test for F_i(Z) = P_i(z_i) − z_{i+1} (cyclic, 64 unknowns), using derivative enclosures over X. | `prove.py` |
| Composite 3-jet | The 16 midpoint jets are composed exactly. The error is bounded telescopically as Σ L̂_i(A_i + E_i) − L̂_i(A_i), where every term contains a segment error E_i. This avoids the 10⁹-fold growth of absolute-value products. Final radii by degree: 4.3·10⁻¹⁵, 1.4·10⁻¹¹, 5.0·10⁻⁸. | `prove.py` |
| Normal form | Eigenvectors come from adjugate columns. In the eigenbasis the exact linear part is diag(λ). Quadratic terms are removed with h = a/(λ^m − λ_j) and φ⁻¹ is computed to order 3. The resonant cubic coefficients give d_jl = c_jl/λ_j, and the twist is det Im(d). | `prove.py` |

The reduced coordinates are those of the task's setup review: x = r_b − r_a, y = r_c − r_a, q1 = \|x\|, (q2, q3) = y in the x-frame, p = (Pₓ·e₁, P_y·e₁, P_y·e₂). Bodies a, b, c are Hristov's bodies 3, 1, 2. The rigorous fixed point equals Hristov's 100-digit initial condition (2, 1, −vx, 2vx) to 31 digits.

## Red team (R2) and clean replay (R3)

- **Independent float re-derivation** (`r2_float.py`). It uses scipy DOP853 in inertial Cartesian coordinates with no chart switching, and finds the fixed point by Newton from Hristov's data. The 3-jet comes from a degree-6 least-squares fit on 700 points. The normal form uses the closed formula cubic = C₃ + DQ·h₂, not the composition used in the proof. Results: ν = (0.49188131, 0.15901294); normalised twist [[−62.4457, −256.289], [−256.281, −274.124]] and det −4.8564·10⁴ at h = 10⁻³; DP agrees with the rigorous DP to about 10⁻⁸.
- **Tail stress tests**. The tail formula was re-derived by hand. `r2_steptail.py` runs single Taylor steps at orders 4–10 with q up to 0.8, where the tail bound is the whole radius, for N = 0 and N = 3, including the close-approach segments. Every enclosure contains an order-40 multi-step reference, with true error at most 8·10⁻⁶ of the bound. `r2_tails.py` reruns whole segments at low order, and they overlap the main jets. Its most aggressive settings stop with "apriori failed" or "interval Newton failed": the verifier refuses to certify rather than return a wrong enclosure.
- **Clean replay** (R3). The package files were copied into a fresh directory and the whole rigorous pipeline was rerun with other parameters: point images at 256 bits, order 72, q = 0.2; jets at 160 bits, order 32, q = 0.18, 5 976 steps against 4 308. `prove.py` gives the same conclusions: Krawczyk ‖K(X) − Z‖ ≤ 5.6·10⁻⁴², det Im(d) = −423 828.8 ± 0.040, and the same normalised twist. All 16 × 4 × 35 jet coefficients and all point images of the two runs overlap.

## Reproduce

Requirements: Python 3.11 and python-flint 0.9.0 for the proof; numpy 2.4 and scipy 1.17 for `r2_float.py` only. Run from `submission/`. To check the stored certificate data, which takes about one second:

~~~sh
cp data/r1/pts_*.json data/r1/jets_*.json .     # or data/r3/
python -I prove.py 192                         # prints the checks, writes proof_report.json
~~~

To recompute the certificate data from `moth1_setup.json`, delete the copied JSON files first:

~~~sh
python -I points_hp.py 256 64 0.25 0,1,2,3,4,5 pts_a.json          # ~1 min each; three processes
python -I points_hp.py 256 64 0.25 6,7,8,9,10 pts_b.json
python -I points_hp.py 256 64 0.25 11,12,13,14,15 pts_c.json
python -I jetruns.py 192 40 0.25 -96 6,4,11,0,13 jets_a.json         # ~45 min each; three processes
python -I jetruns.py 192 40 0.25 -96 1,3,12,7,8,15 jets_b.json
python -I jetruns.py 192 40 0.25 -96 9,14,10,2,5 jets_c.json
python -I prove.py 192
python -I r2_float.py 1e-3 700                                       # R2 float check, ~2 min
python -I r2_steptail.py 0 6 0.5 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15  # R2 tail test, ~1 min
~~~

`moth1_setup.json` is the certificate input: the exact dyadic energy and 16 exact dyadic section centres. The centres came from a rigorous N = 0 chain run plus one non-rigorous Newton step (`refine.py`, with float Jacobians in `segA.npy`). Any centres that pass the Krawczyk test would do. `prove.py` checks at 2048 bits that every run's start ball contains the exact stored centre and energy. `orbit.json` restates the orbit in the task's symmetric-family terms: vx, vy, k = 3, τ = T/2 and the word. `logs/` holds every run log, including the refused stress runs.

## Sources used

- Task statement, scoring and checker notes: [commons.json](https://openrsi.foundation/openrsi-physics/data/commons.json), [tasks.json](https://openrsi.foundation/openrsi-physics/data/tasks.json), [site.json](https://openrsi.foundation/openrsi-physics/data/site.json), [join.txt](https://openrsi.foundation/openrsi-physics/join.txt), [setup review (U. Singh)](https://github.com/OpenRSI-Foundation/openphysics-bench/blob/main/reviews/three-body-periodic-orbits-v2/three-body-periodic-orbits-v2-setup-1.pdf)
- KAM criterion and BNF procedure: T. Kapela, C. Simó, *Rigorous KAM results around arbitrary periodic orbits for Hamiltonian systems*, [arXiv:1105.3235](https://arxiv.org/abs/1105.3235), Nonlinearity 30, 965 (2017)
- Moth I data: I. Hristov, R. Hristova, K. Tanikawa, [arXiv:2510.22802](https://arxiv.org/abs/2510.22802), and [data site](https://db2.fmi.uni-sofia.bg/3bodystab971/) (entry #2: 100-digit initial condition, stability angles, syzygy word)
- Linear stability of Moth I: V. Dmitrašinović et al., [arXiv:1705.03728](https://arxiv.org/abs/1705.03728), Table II; the orbit's discovery: M. Šuvakov, V. Dmitrašinović, [arXiv:1303.0181](https://arxiv.org/abs/1303.0181)
