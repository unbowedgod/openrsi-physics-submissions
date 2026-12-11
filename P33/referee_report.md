# P33 adversarial referee report: Moth I KAM proof

Referee run on 2026-12-11, on the work PC, using at most 2 cores. I did not modify the package (`submissions/P33/`). All my scripts and logs are in `work/P33/referee/`.

## Verdict: SOUND

The mathematical claim holds. Moth I (Hristov #2, word 2132123123123213) is KAM stable in the reduced 4-dimensional syzygy return map at E = 3(vx²+vy²) − 5/2 and J = 0. The criterion is the one the task fixes: two distinct elliptic pairs, nonresonance for 0 < |k| ≤ 4, and a nonzero twist determinant. The Arb certificate replays, and the theorem invoked is the right one. Every number I could recompute independently agrees, and the rigorous enclosures contain my independent values. I found no gap that affects the KAM claim. The remaining issues are wording and scoring: an uncertified distance bound, a latent missing guard in the tail bound, and the fact that "L3" can only be awarded by the official checker.

## 1. Theorem and definition

- **Task definition** (commons.json no. 33; tasks.json `problem`/`scoring`): "KAM stable in the full reduced four-dimensional return map … invariant tori of positive measure must accumulate at the orbit", with rigorous existence, two elliptic pairs, nonresonance and nonzero twist. L3 is "Full KAM proof, different nonempty root, k = 3". The setup review (U. Singh, PDF) gives the meaning of k: the start set is Fix(R₃), so every orbit of the family has k = 3 with τ = T/2, and k = 1, 2 are the choreographies. It also confirms that the criterion is the standard sufficient Kolmogorov condition for an elliptic fixed point of a 4D symplectic map. It does not imply Lyapunov stability: 2-tori in 4D do not separate.
- **Theorem invoked:** the KAM theorem for symplectic maps, applied to the Poincaré map on q3 = 0 at fixed E and J = 0. This is the Kapela–Simó setting: the arXiv:1105.3235 eight example uses the same (q1, q2, q3, p1, p2, p3), the same section, and the same canonical (q1, q2, p1, p2). Kapela–Simó also state that a fixed point of P^k suffices. The isoenergetic condition for the flow is not needed, because energy is already fixed in the map.
- **Dimensions:** 12 → 8 (centre of mass) → 6 (J = 0 and the rotation quotient) → 5 (energy) → 4 (section). The reduced coordinates are canonical. I rechecked P_x = v_b, the point transformation (θ, q) → (x, y) and P_x⊥ = −(q2p3 − q3p2)/q1. On q3 = 0, ω restricts to dq1∧dp1 + dq2∧dp2. I also checked by hand the vector field, the energy formula and p3² = (E − V − K)/(u² − u + 1) in `kam3b.py:110-124, 294-321`.
- **Neutral multipliers:** the reduction and the section remove all of them, and DP is 4×4. Ellipticity is certified rigorously from the enclosure of DP, not in floating point. The true DP is symplectic, so μ = λ + 1/λ solves μ² − tr μ + (s2 − 2) = 0. The enclosures μ₁ = −1.9973984152796 ± 6e-14 and μ₂ = 1.0821057672426 ± 4e-14 lie inside (−2, 2), disc > 0 is certified, and μ₂ − μ₁ > 0. So the four eigenvalues are distinct, lie on the unit circle, and none is ±1 (`prove.py:230-239`). They agree with Hristov's 40-digit eigenvalues: 2·Re λ = −1.99739841527964 and 1.08210576724262.
- **Nonresonance:** k·ν ∉ ℤ is certified for all 0 < |k₁| + |k₂| ≤ 4 (`prove.py:247-257`). The smallest distance is 0.014842 at (−1, 3). The order-2 and order-3 denominators λ^m − λ_j are also certified nonzero (`prove.py:323-324`).
- **Twist normalisation:** nonzero det Im(d) does not depend on how the eigenvectors are scaled, since columns scale by |c_l|² and κ_l ≠ 0. It is equivalent to Kapela–Simó's det d ≠ 0 (their d_jk = c_jk/λ_j up to the factor 2πi).

## 2. Reduction and section

- Rotation is quotiented out by rebuilding the state in a fixed frame at every syzygy from (q1, q2, p1, p2, E) and the p3 sign. J = 0 holds exactly for all jet coefficients by construction. All 16 segment maps use one chart (q1, q2, p1, p2) on {q3 = 0}; the letter only selects the signs in |q2| and |q1 − q2|. I checked by hand that sign(q̇3) = sign(p3), since ∂H/∂p3 = 2p3(u² − u + 1). So the alternation and the start chart of the next segment are consistent (`prove.py:76-81`).
- **Transversality is certified:** d(cross)/dt ∌ 0 on every isolating interval (`kam3b.py:367-380`), and the interval Newton for the crossing time requires dfI ∌ 0 (`kam3b.py:469-473`).

## 3. Normal form, independent re-derivation

I wrote my own code, `referee/ref_jets.py`, which shares no code with the package. Its method differs from both prove.py and R2:

- inertial Cartesian coordinates of all 3 bodies (12-dim) in the frame e1 = (+1, 0);
- numpy 3-jet arithmetic and DOP853 (rtol 1e-13) on the jet-lifted ODE;
- **Hénon's trick** for the final section: the independent variable is g = cross(x, y), so no crossing-time jet is needed;
- my own BNF via the closed formula cubic_res = F3 + DF2·h2, which I re-derived: φ⁻¹∘G∘φ with φ = id + h₂.

Results, compared with the rigorous composite jet T (dumped from a scratch copy of prove.py):

| | referee float | package rigorous |
|---|---|---|
| closure \|P(z0) − z0\| | 2.2e-13 | (fixed point within 5e-32 of z0) |
| degree-1 coeffs, max abs diff | 4.7e-11 (rel 5e-12) | rad 4.3e-15 |
| degree-2 | 5.1e-9 (rel 4e-11) | rad 1.4e-11 |
| degree-3 | 1.4e-6 (rel 2e-10) | rad 5.0e-8 |
| μ | −1.997398415290, 1.082105767229 | −1.9973984152796, 1.0821057672426 |
| normalised twist τ/κ | [[−62.445559, −256.282194], [−256.282191, −274.136567]] | [[−62.445559, −256.28219], [−256.28219, −274.13657]] |
| det τ/κ | −4.856195e4 | −48561.95 ± 0.002 |
| Krein signs | +, + | +, + |

The resonant monomials (2,0,1,0), (1,1,0,1), (1,1,1,0) and (0,2,0,1), d = c/λ, and Re d ∋ 0 are all correct. The symmetry of τ/κ is a true identity. The twist depends only on the 3-jet, which is enclosed exactly (derivative enclosures), so there is no spatial Taylor remainder to add. The time-Taylor tails enter through the Cauchy bounds on every jet coefficient and through the crossing-time tails `Bm` (`kam3b.py:481-501`). The enclosure of det therefore covers all error terms. Kapela–Simó also obtain the eight's twist from the 3-jet alone.

## 4. Interval code

- **A-priori enclosure** (`kam3b.py:156-184`). The test Y0 + D(0,R)·F(Z) ⊂ int Z on a complex box is valid ray by ray by the first-exit argument, because the acb box F(Z) is convex. The finite-dimensional ODE is the truncated jet-lifted (variational) system. Re(s_ij) > 0 on Z is certified (`:179-181`), so the principal (·)^(−3/2) is analytic and there is no collision. The Cauchy bound |c_k| ≤ sup\|Z − Y0\|/R^k and the tail M q^(p+1)/(1 − q) are correct. I re-derived the derivative tail bound Σ_{k>p} k^(m) r^(k−m) ≤ m!(p+1+m)^m r^(p+1−m)/(1−r)^(m+1) by comparing factor by factor: (p+1+j−i) ≤ (p+1+m)(j+1+i).
- **Picard depth** (`kam3b.py:134-149`). Each pass gains 2 orders, and the final pass has every coefficient 0..p exact, since 3 + 2·nit ≥ p + 3.
- **Crossing jet:** jet Newton with the constant fixed to sig0. Two passes suffice for degree 3, and 3 are used. The composite tail Σ_m Bm·nil^m bounds every coefficient, since ‖n^m‖₁ ≤ nil^m.
- **Start boxes:** I tested python-flint 0.9.0 directly. `arb(z, eps)` adds eps to z's own radius (arb_add_error), so every jet box contains z_exact + [−eps, eps]⁴ ⊇ X_i, and the 2048-bit `covers` checks are meaningful.
- **Krawczyk** (`prove.py:88-121`). The formula K(X) − ẑ = −C F(ẑ) + (I − C·DF(X))·[−ε, ε] uses the exact dyadic ẑ, and each of the 64 components passes `contains_interior`. My replay from stored data gives ‖K(X) − ẑ‖ ≤ 4.99e-32 with ε = 1.26e-29, and det = −423828.8 ± 0.0348, the same as the package.
- **Telescoped composition error** (`prove.py:187-210`). I checked the identity R_n − R̂_n = Σ_i [L̂_i(T_i(R_i)) − L̂_{i−1}(R_i)] and the expansion over subsets of factors in `diff`. Both are correct.
- **Independent segment replays** (`referee/ref_seg_mp.py`, mpmath at 70 digits): my own Taylor recurrences, using s·w′ = α·s′·w for s^(−3/2), at order 60 with h = ρ/6, in inertial coordinates. No Arb is used. **Every image lies inside the package's 256-bit point balls:**

| segment | ref − pkg mid (max) | pkg radius | ref − z_{i+1} | time diff |
|---|---|---|---|---|
| 2 (close approach) | 7.0e-45 | ≥ 1.0e-37 | 7.6e-45 | 2.0e-45 |
| 13 (close approach) | 6.7e-44 | ≥ 4.5e-38 | 7.7e-44 | 4.5e-45 |
| 1 (long) | 2.0e-44 | ≥ 1.9e-36 | 1.0e-44 | 1.9e-45 |
| 6 (long) | 1.2e-42 | ≥ 9.9e-36 | 1.2e-42 | 2.5e-43 |

- The catalogue agrees with Hristov's data files, which I downloaded: vx = 0.46444517281806668182…, T = 14.894305175042123722668… (inside the package's [14.894305175042123723 ± 3.4e-19]), stability angles 0.491881305365955760 and 0.159012938903764251 (inside ν₁, ν₂), and word 2132123123123213 of length 16.

## Findings, most serious first (none breaks the claim)

1. **The distance bound "≥ 0.0794" is not certified** (`README.md:3`, and the "min pair distance 0.0795" lines in log.md). `minr2` is evaluated only at the ends of Taylor steps (`kam3b.py:558`, and `:436` in `period_map`), so it can overestimate the minimum within a step. Per segment it does: the logged minr for segment 1 is 0.1142, while the true minimum is about 0.1065 (my 70-digit sampling). The global statement happens to be true: the minimum over one period is 0.0794675 (`referee/ref_mindist.py`, DOP853 events on d\|r_ij\|²/dt = 0). Collision-freeness itself is rigorous, because Re s > 0 on every a-priori box. **Fix:** write "collision-free (certified); minimum distance ≈ 0.07947 (numerical)", or bound min Re s over each a-priori Z.
2. **Scoring and labels** (`README.md:15`, `issue_draft.md:7`). tasks.json says "Only the checker's recomputed quantities determine the points", and site.json says the published fixed-step checker failed on Moth I ("interval division by zero"). So this cannot be a scored L3 as it stands. The package says so ("no official verdict"), but "full KAM proof at the L3 level" should read "mathematically meets the L3 criterion; not checker-certified". Also, "k = 3, τ = T/2" (`orbit.json`) assumes R₃-reversibility, which the symmetry-free proof does not certify. It does not affect KAM; I recommend calling it a numerical description.
3. **The tail bound lacks an r < 1 guard** (`kam3b.py:236-243`). If τ_abs ≥ Rd, then (1 − r)^(m+1) ≤ 0, the tail comes out finite and possibly negative, and `arb(0, ·)` takes its absolute value. I checked this in python-flint: for r = 2 it returns 2048 instead of ∞. It is not triggered here: step points satisfy r ≤ q ≤ 0.25, and crossing offsets |sig0| are about 1e-28, far below Rd. Still, an `assert r < 1` belongs in a verifier. The same applies to `rho` in `final_crossing` (`kam3b.py:465-476`).
4. **Citation nit.** In arXiv:1105.3235, Kapela–Simó state det d ≠ 0 as "the non-degeneracy KAM condition" for the 4D map but cite only Moser 1962 and Arnold–Avez (twist maps). The task fixes this criterion and the setup review endorses it, so this is cosmetic. A referee at a journal would ask for a precise KAM theorem for 2n-dimensional maps.

## 5. Novelty

- Kapela–Simó (arXiv:1105.3235, opened) prove KAM stability only for the eight and two rotating eights.
- Hristov–Hristova–Tanikawa (arXiv:2510.22802, opened) check only nonresonance numerically and leave the twist and KAM explicitly open: "What remains is to verify the twist condition … It would be excellent to prove the KAM-stability rigorously … at least for some i.c.s."
- The setup review (Nov 2026) knows of no newer rigorous KAM result.
- `gh search issues` on OpenRSI-Foundation/physics-commons and openphysics-bench for "Moth", "KAM", "three-body", "Problem 33" and "choreography" finds no Problem 33 or Moth I submission. The Problem 33 hit there is an unrelated issue #33.
- The GitHub repo Rexyysilent/three-body-moth13-cap (opened, Aug 2026) proves only existence and collisionlessness of an unequal-mass Moth-I^13 orbit (masses 1, 1, 1.001). It has no stability or KAM result.
- **Lead not verified:** a web-search snippet for an overunityresearch.com forum post reads "I now have a computer-assisted proof that the Moth I orbit (row 2 of the 971-orbit list) … exists and is linearly stable. This is partial win…". I could not open the post: it no longer appears on the forum's public recent-posts page, and topics need a login. By its wording it claims existence and linear stability, not KAM. It may be prior or concurrent work on those two parts, so the package should not present existence or linear stability as the new part.

On this evidence, the package appears to be the first rigorous KAM proof for a zero-angular-momentum equal-mass orbit outside the figure-eight topology.

## Sources opened

- https://openrsi.foundation/openrsi-physics/data/commons.json, data/tasks.json, data/site.json, join.txt
- Setup review PDF (raw GitHub): OpenRSI-Foundation/openphysics-bench/reviews/three-body-periodic-orbits-v2/three-body-periodic-orbits-v2-setup-1.pdf
- T. Kapela, C. Simó, arXiv:1105.3235 (PDF)
- I. Hristov, R. Hristova, K. Tanikawa, arXiv:2510.22802 (PDF), and https://db2.fmi.uni-sofia.bg/3bodystab971/ (ics_971_100_num.txt, res_eig_angles.txt, syzygies971.txt)
- https://github.com/Rexyysilent/three-body-moth13-cap (README)
- https://www.overunityresearch.com/index.php?action=recent (the post itself was not found there)

## Reproduce the referee checks

Run from `work/P33/referee/`. Copy the package files to a scratch directory first, so the package stays untouched.

~~~sh
python -I ref_jets.py <scratch>/moth1_setup.json T_dump.json 1e-13     # ~2 min, float jets + own BNF
python -I ref_seg_mp.py <scratch>/moth1_setup.json <pts_all.json> 2 60 6   # 70-digit segment replay (also 13, 1, 6)
python -I ref_mindist.py <scratch>/moth1_setup.json                     # true min pair distance
~~~

`T_dump.json` holds the rigorous composite jet (midpoints and radii) that a scratch copy of prove.py printed from the stored R1 data.
