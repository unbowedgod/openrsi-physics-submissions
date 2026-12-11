# PC-863 red-team referee report

Copy of the referee's report. Paths under `src/`, `review/` and `work/` refer to the referee's working folder, which is not part of this package. The package's versions of the two cross-check scripts are `code/r4_cdd_direct.py` and `code/r4_normaliz.py`.

Reviewer: review sub-agent (Claude), 2026-12-10, times in ET.
Object: `submissions/PC-863` (claim: L(2,2,4,4) has exactly 34 facet classes, 11,665,992 facets).

## Verdict: SOUND

The completeness argument is logically valid. I found no gap in the lemma, the symmetry handling or the
orbit counting. Its one real computational dependency (PANDA alone for 5 of the 7 largest classes) is now
removed: two other exact engines give the same answer for every class (table in section 3).

The most serious remaining points are presentational or latent, not gaps (section 5): the lemma is proved
by hand, not formally; `canon2244` would silently wrap slacks of 256 or more (never reached: the largest
neighbour slack anywhere is 4); `check_output.txt` prints `"same_as_r1": false` on every class, which is a
replay artefact but reads like a discrepancy.

## 1. Is the completeness argument valid?

### 1.1 What plain adjacency decomposition would need, and why positivity breaks it

Plain ADM: the facet graph of a polytope is connected. So if a G-invariant set K of facets contains
every neighbour of every facet in K, then K is all facets. Here closure was checked for 33 of the 34 classes,
not for positivity (240 of 256 vertices; its ridges were never enumerated). Closure over 33 classes alone
proves nothing: an unknown facet could be adjacent only to positivity facets. Part (b) has to cut those
routes.

### 1.2 The substitute lemma, step by step

Write c for the uniform box (in the relative interior), P for the 64 positivity facets, and V(y) for the
facets violated at a point y of aff(L).

1. **V(y) is connected in the facet graph.** Polar about c inside aff(L): L - c = {x : a_f·x <= 1}.
   - The facets of L are the vertices a_f of L*, and facets sharing a ridge are exactly the edges of L*.
   - f is in V(y) iff a_f·(y-c) > 1, which is a strict upper level set of a linear functional on the vertices of L*.
   - From any vertex there is a non-decreasing edge path to the face of maximisers (no local optima), and
     the graph of that face is connected. So the level set is connected. Correct.
   - The adjacency the code computes (rotation across each ridge) is exactly this edge relation.
2. **y in NS implies V(y) ∩ P is empty.** The positivity inequalities define NS. Correct.
3. **Every facet outside P is in V(N) for some NS vertex N.**
   - Otherwise f is valid on NS = conv(vert NS).
   - Its tight set contains 48 affinely independent deterministic points, which lie in NS.
   - So f defines a face of NS of dimension 47, a facet of NS. Facets of NS are the 64 positivity
     inequalities, so f is in P. Correct.
   - NS and L have the same affine hull (dimension 48 in CG coordinates, checked: `dimL = 48`).
4. **Contradiction.**
   - An unknown U is not in P, so U is in V(N) for some NS vertex N. N is nonlocal, since local points violate nothing.
   - Step 2 of the proof (witnesses) gives a known facet K0 in V(N).
   - V(N) is connected and avoids P, so a path inside V(N) from K0 to U has an edge K'–U' with K' known,
     U' unknown and K' outside P. This contradicts the closure of the 33 non-positivity classes. Correct.

Two conditions the README uses without saying:
- (i) The known list must be a union of full G-orbits, so that "the class rep of N's orbit sees a known
  facet" transfers to every vertex in the orbit. The NS symmetry group in `ns_canon.py` (row ops, column
  ops, transpose) must also be a subgroup of the facet group G. Both hold: the facet list is closed under G
  by construction, and the NS group is the same relabelling group.
- (ii) Step 2 must cover every nonlocal NS vertex, so the NS vertex classification must be complete. It is:
  - `ns_adm.py` closes under NS vertex adjacency. Edges come from the extreme rays of the tangent cone,
    with an exact ratio test, and the vertex graph is connected.
  - The 4 classes match Barrett et al., quant-ph/0404097, Thm 1.
  - The class sizes match the closed form (d!/(d-k)!)^4 / k for the k-boxes (k = 2, 3, 4, d = 4):
    20736/2 = 10,368, 331,776/3 = 110,592 and 331,776/4 = 82,944. I checked these by hand.
  - The k-box stabiliser is the k global outcome shifts. Setting and party swaps map a k-box to an outcome
    relabelling of itself, so each class is one orbit.

The witnesses are plausible on physical grounds too:
- The 1/2-box violates lifted CHSH by 1/2.
- The 1/4-box, coarse-grained mod 2, is a PR box, so it also violates by 1/2.
- The 1/3-box violates by 1/3.
- The values are exact rationals (`ns_witness.py` reconstructs p exactly as an affine combination of
  deterministic vertices before evaluating).

**So part (b) does replace the positivity adjacency check completely.** Positivity is special because it is
exactly the set of facets of L that NS shares. Step 3 shows that "not positivity" is the same as "violated by
some NS vertex". The sets V(N) cover all non-positivity facets, each V(N) is connected and avoids P, and
Step 2 seeds each one with a known facet. The argument never needs P's ridges.

### 1.3 Other ways the logic could fail (checked, not found)

- **Ridge enumeration modulo a subgroup.** PANDA sub-runs use random stabiliser elements. A proper subgroup
  only makes the classes finer, never incomplete. The PANDA ridge-class counts equal the exact
  full-stabiliser orbit counts in all 33 classes (cdd or Normaliz), so the random generators gave the full
  stabiliser.
- **Rotation.** `rotate` is exact gift-wrapping: G = s_r + mu·S with mu = max(-s_r/S) over S > 0. It gives
  the unique other facet through the ridge whatever multiple of S the ridge functional carries. In my reruns
  every rotated neighbour was also checked to be a facet (exact rank 47): 0 failures.
- **False merges in the canonical form.** `canon2244` returns the bytes of a real group image of the slack
  tensor (minimum over 8 × 24^3 images, with the 4th axis resolved by sorting slices, which is a p3
  permutation). So equal keys imply equivalent facets, except through overflow (section 5).
- **Missing NS classes from a bad `canon_ns`.** That would show up as fewer classes than Barrett et al.
  give. It does not.

## 2. Symmetry group and orbit counting

- **The group.** It is relabellings (S4 wr S2) wr S2, of order 2·(2·24^2)^2 = 2,654,208. `canon2244` uses
  all of it: 8 axis permutations (Alice setting swap, Bob setting swap, party swap) and S4 on each axis.
  `r2_verify_reps.py` enumerates it independently as 1152 × 1152 × 2 explicit vertex permutations on the
  16×16 strategy matrix (party swap = transpose). Both agree on every stabiliser.
- **The counts.** Orbit sizes sum to 11,665,992 (`verify_reps.json`). Positivity has stabiliser 41,472 and
  orbit 64 = 4·4·2·2, which is correct.
- **Full symmetry.** The combinatorial automorphism group of L could be larger than the relabelling group.
  That does not affect completeness, since ADM is valid for any subgroup of Aut(L). It affects only the
  class count, and 34 is counted under relabellings, the same convention as the published lists.
- **Total facet count.** The total of 11,665,992 does not depend on the group. If the list is complete and
  the published list consists of genuine distinct facets, equal totals force the two lists to be identical.
  So matching the totals is a stronger check than matching the class counts.

## 3. Computational cross-checks run in this review

All runs were exact. The cdd runs used `src/r3_cdd_direct.py`, which is the `r2_closure_cdd.py` method
plus a facet-rank check of every neighbour and a slack < 256 guard. The Normaliz runs used
`src/r3_normaliz.py`: Normaliz 3.11.1, support hyperplanes of conv(vert K), each hyperplane checked
exactly to be valid with rank 46, then the same orbit reduction, rotation and canonical form, with the
same guards. Ridge totals expected from PANDA were obtained by expanding PANDA's class reps under the
exact stabiliser.

The seven large classes, all with neighbour-class sets identical to R1 and no non-facet neighbours. The cdd
column is final.

| idx | class | tight | PANDA classes (R1 = R2) | PANDA ridges, expanded | cdd only | Normaliz 3.11.1 |
|---|---|---|---|---|---|---|
| 26 | 69984b2fab | 128 | 51 | 5579 | **5579 ridges, 51 orbits, 0 unknown, 1338 s (this review)** | 5579 ridges, 51 orbits, 0 unknown, max slack 3, 111 s |
| 27 | 970644955c | 128 | 21 | 16560 | **16560 ridges, 21 orbits, 0 unknown, 11130 s (this review)** | 16560 ridges, 21 orbits, 0 unknown, max slack 3, 282 s |
| 28 | d611b946cc | 128 | 57 | 2646 | 2646 ridges, 57 orbits, 0 unknown, 660 s (R2) | 2646 ridges, 57 orbits, 0 unknown, max slack 2, 78 s |
| 29 | ee3493b9c1 | 128 | 41 | 3406 | 3406 ridges, 41 orbits, 0 unknown, 2037 s (R2) | 3406 ridges, 41 orbits, 0 unknown, max slack 2, 75 s |
| 30 | 2e9525c653 | 144 | 93 | 27981 | not finished (stopped at 3.3 h) | 27981 ridges, 93 orbits, 0 unknown, max slack 4, 525 s |
| 31 | b4e1b64cf3 | 160 | 136 | 87359 | not finished (stopped at 3.3 h) | 87359 ridges, 136 orbits, 0 unknown, max slack 4, 1419 s |
| 32 | e5ff7ce329 | 160 | 96 | 64111 | not finished (stopped at 3.3 h) | 64111 ridges, 96 orbits, 0 unknown, max slack 4, 1066 s |

Classes idx 0–25:
- Normaliz reproduces R2's cdd ridge totals and stabiliser-orbit counts exactly, class by class.
- The neighbour-class sets equal R1's, with 0 unknown neighbours, 0 non-facet neighbours and largest
  neighbour slack 4.
- R1's ridge-class counts (cdd for tight <= 70, PANDA above) equal the exact full-stabiliser orbit counts in
  all 33 classes.

**Net:** every one of the 33 non-positivity classes now has its closure confirmed by an engine other than
PANDA: cdd for 0–29, Normaliz for all 33. Normaliz is an independent exact code (Fourier–Motzkin
with pyramid decomposition). Every hyperplane it returned was re-checked in exact arithmetic to be valid and
to be a ridge, and its full (unreduced) ridge totals equal the PANDA class lists expanded under the exact
stabiliser.

Other checks:
- **NS vertex witnesses.** I re-evaluated them with each witness facet's own affine functional, solved
  exactly from its 256 slacks and evaluated at the NS vertex with no affine-combination step. The values are
  -1/2, -1/3 and -1/2, as reported.

## 4. Matching the published list beyond counts

- **arXiv:2212.03212 (Jesus & Zambrini Cruzeiro).** No ancillary files, and the TeX source holds no
  inequality list. The list is a "supplementary file" on the APS page only (PRA 108, 052220), which is
  paywalled and was not obtained.
  - Its appendix tables (`grid_A2244_2/3/4`) do label the 33 non-trivial classes by lifting type: 10 lifted
    CHSH, 7 lifted I2233, 4 from [[3,4],[3,4]], 2 from [[3,4],[4,4]] and 10 non-lifted.
  - Our 34 reps, counted by distinct slices per tensor axis (effective outcomes per setting), split as
    positivity 1, (2,2|2,2) 10, (3,3|3,3) 7, (3,4|3,4) 4, (3,4|4,4) 2 and (4,4|4,4) 10.
  - **The breakdown by type matches exactly.**
- **Staufenbiel, arXiv:2604.22859.** Section 5.1 and Table 1 report 34/34 classes on L(2,2,4,4) and say the
  lists "might be complete". The repository the paper cites, https://github.com/christian512/panda, holds a
  machine-readable PANDA output, `results/bell_full_probability/2244` (blob bf39a363fe0c, last commit
  cd5ccf4b on 2026-09-17, 34 inequalities, sha256 83d59101…).
  - `review/match_staufenbiel.py` converts each inequality to slacks on the 256 vertices, checks that it is
    a facet (exact rank) and canonicalises it.
  - **All 34 are facets, and they map one-to-one onto our 34 classes** (`review/match_staufenbiel.out`).
  - This matches every representative against an independent published list. It is not the 2023 authors'
    own file, but Staufenbiel's list was itself checked against their counts.

## 5. Minor findings (none affects the verdict)

1. **The lemma is proved by hand.** The 4-step argument above is short and standard (Balinski-type
   level-set connectivity in the polar), but it is not machine-checked, as the author already says.
2. **`canon2244.canon` overflow.** It does `np.asarray(S, dtype=np.uint8)`. `rotate` returns an int64 array,
   and numpy casts int64 to uint8 silently mod 256. A neighbour with a slack of 256 or more would be
   canonicalised wrongly, and could in principle be mistaken for a known class. This never happens: the
   largest neighbour slack in all 33 classes is 4 (Normaliz/cdd reruns with an explicit guard), and the
   largest rep slack is 4. Recommend an `assert max(S) < 256` in `canon`.
3. **`"same_as_r1": false` in `check_output.txt`.** It prints for all 33 classes because the replay's state
   file carries no R1 neighbour lists, so the comparison is always against []. Not a discrepancy, but a
   reader will take it for one. Recommend a one-line note, or dropping the field from the replay.
4. **`parse_ineqs` regex.** It assumes PANDA's `+2p..` / `-p..` term format, which holds for all outputs
   seen. A mis-parse would trip the `min(G) >= 0` assertion or show up as an unknown neighbour, and the
   Normaliz cross-check now makes it moot.
5. **Log timestamp.** The R3 entry "2026-12-11 00:51 ET" is UTC; the file times show 19:50 ET on 12-10.
6. **Official checker.** The Hugging Face checker (`PC-000863`, `tests/verifier`) is gated and was not run,
   as the README says.
7. **README wording.** "57 and 41 neighbour orbits" meant ridge orbits under the stabiliser; it is fixed in
   the R4 README edit.
8. **Text left stale.** `issue_draft.md` line 27 ("the other 5 rely on PANDA only") and the package's
   `log.md` (a copy of the work log as of 21:24) now understate the verification. Neither is in the edits
   I was allowed to make, so both are unchanged. Recommend updating `issue_draft.md` before it is posted.
9. **README "Result" paragraph.** "We compared class and facet counts only" is now an understatement: see
   section 4 (a one-to-one match against Staufenbiel's list). I left it unchanged because it is outside the
   verification paragraph.

## 6. Package changes made (step 3) and final cdd status

The referee found no gap, so the package was updated at 23:10 ET, then again at 01:15 ET for cdd class 27:
- `check_output.txt`: a labelled R4 section was appended. The R3 verdict is repeated unchanged as the last line.
- `README.md`: the R2 cdd bullet was updated, a new "R4: independent review of the closure step" was added,
  and "What is and is not machine-checked" was updated.
- New files: `code/r4_cdd_direct.py`, `code/r4_normaliz.py` and `submission/r4_crosscheck.json`.
- `SHA256SUMS` was regenerated (82 entries; every unchanged file keeps its hash). The previous copy is in
  `work/PC-863/review/SHA256SUMS.before_r4`.

cdd-only status per class (final state below):

| class (idx) | cdd-only result |
|---|---|
| 26 | **confirmed**: 5579 ridges, 51 orbits = PANDA, 0 unknown (1321 s of cdd) |
| 27 | **confirmed**: 16,560 ridges, 21 orbits = PANDA, 0 unknown (11,123 s of cdd) |
| 30 | **not finished**: 27,981 ridges expected; stopped by PID after 3.3 h |
| 31 | **not finished**: 87,359 ridges expected; stopped by PID after 3.3 h |
| 32 | **not finished**: 64,111 ridges expected; stopped by PID after 3.3 h |

The runs for 30, 31 and 32 were stopped at about 01:00 ET (2026-12-11) rather than at the 6 h mark, for two
reasons:
- The shared machine had stalled: plain file reads and process listings were timing out, although these
  workers used only about 300 MB each.
- Normaliz had already confirmed those three classes exactly.

Class 27 (16,560 ridges) took 3.1 h, and these three need 1.7 to 5.3 times as many ridges, so I doubt cdd
would have finished by 6 h. That is an estimate, not something tested. These three classes therefore have no
cdd confirmation, only Normaliz (independent of PANDA) plus PANDA itself (two runs).
