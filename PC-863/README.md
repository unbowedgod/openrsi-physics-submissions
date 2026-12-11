# PC-863: complete facet list of the (2,2,4,4) local Bell polytope

## Result

The local polytope L(2,2,4,4) has two parties, two settings each and four outcomes per setting. It has
256 deterministic vertices and dimension 48. Its complete facet list consists of **34 classes**, counted
up to party swap, setting relabelling and outcome relabelling, for a total of **11,665,992 facets**.

The relabelling group has order 2,654,208. Every class has an explicit representative in
`submission/reps_2244.json`. Each representative is given as an integer inequality in Collins–Gisin
coordinates and as its slack on all 256 deterministic vertices, with its stabiliser and orbit size.

The class count and the facet count equal the (2,2,4,4) list of Jesus and Zambrini Cruzeiro
(arXiv:2212.03212, Phys. Rev. A 108, 052220 (2023)). That paper calls the list "possibly complete" and
gives no completeness proof. Staufenbiel (arXiv:2604.22859, 2026) recovered the same 34 classes by
adjacency sampling, again without a proof.

**What is new is the completeness proof.** The PC-863 statement names this as a target: two parties with
two four-outcome settings each, where no certified complete facet-class list was known.

The independent referee (see "Referee" below and `referee_report.md`, section 4) went beyond the counts:

- **The 2023 paper's type classification matches exactly.** Its appendix tables label the 33 non-trivial
  classes as 10 lifted CHSH, 7 lifted I2233, 4 from [[3,4],[3,4]], 2 from [[3,4],[4,4]] and 10 non-lifted.
  Our representatives split the same way. The authors' own inequality file is a supplementary file on the
  APS page only; it is paywalled and was not compared.
- **Staufenbiel's machine-readable list matches one to one.** The repository that paper cites,
  <https://github.com/christian512/panda>, holds the PANDA output `results/bell_full_probability/2244`
  (blob bf39a363fe0c, last commit cd5ccf4b on 2026-09-17, 34 inequalities, sha256 83d59101…). All 34
  inequalities are facets (exact rank), and they map one to one onto our 34 classes.

## Method

### Notation

- c is the uniform box, p(ab|xy) = 1/16, which lies in the relative interior of L.
- s_f is the slack of the facet inequality f, so s_f ≥ 0 on L.

### Step 1: closure of the 33 non-positivity classes

We used symmetric adjacency decomposition (`code/adm_run.py`). For each class representative K:

1. We computed the ridges of K up to symmetry:
   - with exact cdd double description (`pycddlib`, GMP) plus the exact stabiliser when K has few tight vertices;
   - otherwise with a PANDA sub-run on the vertices of K, using stabiliser elements as symmetry maps.
2. We rotated each ridge exactly to the adjacent facet.
3. We put that facet in canonical form under the full group (`code/canon2244.py`).

Every neighbour of every one of the 33 non-positivity classes lies in the 34 classes.

The positivity class is the hard case. Its facet has 240 of the 256 vertices, and its adjacency was
never computed. PANDA's plain Fourier–Motzkin step stalls on it, which is probably why the list was
never certified. Our proof does not need it.

### Step 2: the no-signalling (NS) vertices

We ran symmetric adjacency decomposition on the vertices of the NS polytope (`code/ns_adm.py`). The
edges come from exact cdd extreme rays of each vertex's tangent cone.

NS(2,2,4,4) has exactly 4 vertex classes:

| Vertex class | Number of vertices |
|---|---|
| deterministic | 256 |
| 1/2-boxes | 10,368 |
| 1/3-boxes | 110,592 |
| 1/4-boxes | 82,944 |

This agrees with Theorem 1 of Barrett et al. (quant-ph/0404097), which is a published classification.
Our enumeration does not rely on it.

Each nonlocal class violates a facet in a known class (`code/ns_witness.py`, exact rational values).

### Lemma: Steps 1 and 2 imply completeness

1. For any point y in aff(L), the facets visible from y (those with s_f(y) < 0) form a connected subgraph of
   the facet adjacency graph.
   - Proof: these facets are the vertices of the polar polytope (taken about c) on which the linear
     functional ⟨·, y − c⟩ exceeds 1.
   - The simplex-method argument applies: from any such vertex an increasing edge path leads to the face
     of maximisers, and the graph of that face is connected.
2. If y is an NS point, no positivity facet is visible from it.
3. Every non-positivity facet f is visible from some NS vertex.
   - Otherwise f would be valid on NS.
   - Its tight set would then contain 48 affinely independent deterministic points, so it would be a
     facet of NS.
   - That would make it a positivity inequality, and then f would be a positivity facet.
4. Suppose some facet U is missing from the list.
   - U is a non-positivity facet, so it is visible from some NS vertex N.
   - By Step 2, N also sees a known facet.
   - The visible set of N is connected and contains no positivity facet.
   - So some known non-positivity facet is adjacent to an unknown one, which contradicts Step 1.

The lemma also uses two conditions, both checked:

- **(a) The known list is closed under the full relabelling group G, and the NS symmetries lie inside G.**
  Step 2 is checked on one representative per NS vertex class, and Step 4 transfers it to every vertex
  in that class. Check: each class is a full G-orbit by construction (canonical form over all of G in
  `canon2244`; exact stabilisers, with orbit sizes summing to 11,665,992, confirmed by the independent
  group enumeration in `r2_verify_reps.py`). The NS group in `ns_canon.py` (setting swaps, outcome
  relabellings, party swap as transpose) is the same relabelling group, so it is inside G.
- **(b) The NS vertex list is complete**, so that Step 2 covers every nonlocal NS vertex. Check:
  `ns_adm.py` closes under NS vertex adjacency, and the vertex graph of a polytope is connected. The 4
  classes agree with Barrett et al., Theorem 1, and the nonlocal counts 10,368 / 110,592 / 82,944 equal
  the closed formula (d!/(d−k)!)^4 / k for the k-boxes with d = 4 and k = 2, 3, 4.

## Verification rounds

### R1: discovery and proof

- `code/adm_run.py` discovered exactly 34 classes and 11,665,992 facets, starting from a lifted CHSH facet.
- `code/ns_adm.py` and `code/ns_witness.py` carried out Step 2.

### R2: red team

1. **Representatives, independent check.** `code/r2_verify_reps.py` enumerates the group explicitly and
   uses a separate canonical form, independent of `canon2244`. It confirms that all 34 representatives
   are facets, checked by exact rank 47 of the tight set. They are pairwise inequivalent, and their orbit
   sizes sum to 11,665,992.
2. **Closure, re-check (`code/r2_closure.py`).**
   - The 26 classes with at most 112 tight vertices were recomputed with exact cdd, a different engine
     from PANDA's Fourier–Motzkin method.
   - The 7 classes with 128 to 160 tight vertices were recomputed with PANDA. The rerun used a different
     random set of stabiliser generators and `--integer-type=safe`, which checks for overflow.
   - All 33 neighbour-class sets are identical to R1, with no unknown neighbours.
   - Independent cdd-only re-checks of the 7 large classes: classes 28 and 29 passed (2646 and 3406 ridges, 57 and 41 ridge orbits under the stabiliser, identical to PANDA, 0 unknown; `submission/r2_cdd_check_class28.json`, `..._class29.json`). The R2 runs for classes 26, 27, 30, 31 and 32 were stopped by the 2-hour job limit before finishing; R4 below closes this gap.
3. **Sanity checks.**
   - On L(3,3,2,2) the verifier gives 3 classes and 684 facets.
   - L(2,2,2,2) and L(3,3,2,2) give the known class counts under PANDA.
   - The canonical forms are invariant under random group elements.

### R3: clean replay

`code/replay.py` reruns A (representatives), B (closure of all 33 classes) and C (NS vertices and
witnesses) from `submission/reps_2244.json` alone. Its verdict is in `check_output.txt`.
The clean run took 6470 s, used a fresh directory and a separate PANDA build path, and ended with:

```
{"problem": "PC-863", "scenario": "(X,Y,A,B)=(2,2,4,4)", "facet_classes": 34, "facets": 11665992, "reps_ok": true, "closure": {"classes_checked": 33, "unknown_neighbours": 0, "methods": ["cdd", "panda"]}, "ns_vertex_classes": 4, "ns_nonlocal_classes_with_known_witness": true, "complete": true, "seconds": 6470}
```

The `"same_as_r1": false` on all 33 R3 class rows (`check_output.txt` lines 28–60) is expected and not a discrepancy: `code/replay.py` rebuilds its state from `submission/reps_2244.json` alone, which carries no R1 neighbour lists, so `code/r2_closure.py` (line 46) compares each R3 neighbour set with an empty list; compared with the R1 lists instead, all 33 neighbour-class sets and ridge-class counts are identical (`check_output.txt` lines 120–161).

### R4: independent review of the closure step

The closure step (Step 1) was re-run without PANDA. The output is in a new, labelled section at the end
of `check_output.txt`; the full records are in `submission/r4_crosscheck.json`.

1. **Normaliz 3.11.1, all 33 non-positivity classes (`code/r4_normaliz.py`).** Normaliz is an independent
   exact engine (Fourier–Motzkin with pyramid decomposition). It computes all support hyperplanes of
   conv(vert K), and each one is checked exactly to be valid on K and a ridge (rank 46). Then come the same
   stabiliser-orbit reduction, exact rotation and canonical form, plus two guards: every neighbour is a facet
   (rank 47), and every neighbour slack is below 256 (`canon2244` works in bytes; the largest neighbour slack
   is 4).
   - Ridge totals and orbit counts are identical to R2's cdd in classes 0–25. In classes 26–32 they are
     identical to PANDA's class lists expanded under the exact stabiliser: 5579/51, 16,560/21, 2646/57,
     3406/41, 27,981/93, 87,359/136 and 64,111/96 ridges/orbits.
   - All 33 neighbour-class sets equal R1's. There are 0 unknown neighbours.
2. **cdd-only (`code/r4_cdd_direct.py`).** Class 26 passed: 5579 ridges, 51 orbits, identical to PANDA,
   0 unknown, 1321 s of cdd. Class 27 passed: 16,560 ridges, 21 orbits, identical to PANDA, 0 unknown, 11,123 s of cdd. The cdd-only runs for classes 30, 31 and 32 (27,981 to 87,359 ridges) had not finished after 3.3 h and were stopped.

So every class's closure now rests on at least one engine other than PANDA: cdd for classes 0–29,
and Normaliz for all 33.

### Referee

An independent red-team referee returned the verdict **SOUND** (`referee_report.md`). It found no gap
in the lemma, the symmetry handling or the orbit counting. Its main checks: the R4 reruns above (Normaliz
on all 33 classes, cdd on 0–29), exact re-evaluation of the NS witnesses, and the one-to-one match with
the published lists described under "Result".

## What is and is not machine-checked

- All arithmetic is exact (integers or rationals, cdd GMP, PANDA integer arithmetic). PANDA's
  `-i safe` mode checks for overflow.
- For the 7 largest non-positivity classes (128–160 tight vertices), the ridge enumeration no longer rests
  on PANDA alone. Normaliz reproduces PANDA's ridges exactly for all 7 (and cdd's for the other 26), and
  cdd-only runs agree for classes 26, 27, 28 and 29 (R4). cdd-only runs for 30, 31 and 32 did not finish.
- `canon2244` stores slacks as bytes, so a slack of 256 or more would wrap silently. The largest slack
  anywhere is 4 (the representatives and every neighbour of the 33 checked classes), well under 256, and the referee's guarded reruns
  (`r4_normaliz.py` and `r4_cdd_direct.py` assert every neighbour slack is below 256) confirmed it.
- The lemma is a short polyhedral argument given above. It is not formalised.
- The problem's own checker (Hugging Face task `PC-000863`, `tests/verifier`) is gated, so it could not be
  run. Only the file tree is public: we got 401 errors on the files themselves, and no HF token was
  available. `check_output.txt` holds the output of our own replay, followed by the R4 cross-check section.

## Reproduce

Requirements:

- Python 3.11 with `numpy` and `pycddlib` 3.x (it provides `cdd.gmp`).
- PANDA 2016-03-07 from <https://comopt.ifi.uni-heidelberg.de/software/PANDA/> (CC BY-NC 4.0). To build
  it with current CMake, comment out `find_package(MPI)` and pass `-DCMAKE_POLICY_VERSION_MINIMUM=3.5`.
  Set the environment variable `PANDA` to the binary. On Windows the code calls it inside WSL.

Command:

```
cd code
PANDA=/path/to/panda python replay.py        # about 1.8 h on 2 cores; last line = JSON verdict
python replay.py --skip-closure              # A and C only (about 15 min)
```

## Sources (all opened)

- J. Jesus and E. Zambrini Cruzeiro, "Tight Bell inequalities from polytope slices", arXiv:2212.03212
  (Phys. Rev. A 108, 052220 (2023)). Source: the (2,2,4,4) list of 34 classes and 11,665,992 facets,
  "possibly complete".
- C. Staufenbiel, "Bell Inequalities from Polyhedral Sampling", arXiv:2604.22859 (2026). Source: the 34
  classes recovered by sampling, not proven complete. Its machine-readable list:
  <https://github.com/christian512/panda>, `results/bell_full_probability/2244`.
- E. Zambrini Cruzeiro and N. Gisin, "How many settings can a tight Bell inequality require?",
  arXiv:2611.37893 (2026). Context only; it does not treat 2244.
- J. Barrett, N. Linden, S. Massar, S. Pironio, S. Popescu and D. Roberts, "Non-local correlations as an
  information theoretic resource", Phys. Rev. A 71, 022101 (2005), quant-ph/0404097, Theorem 1. Used as a
  cross-check of the NS vertex classes.
- S. Lörwald and G. Reinelt, PANDA, EURO J. Comput. Optim. 3, 297–308 (2015). Software page:
  <https://comopt.ifi.uni-heidelberg.de/software/PANDA/>.
- The PC-863 statement in the Physics Commons catalogue, <https://openrsi.foundation/openrsi-physics/>
  (`data/commons_founding.json`).
