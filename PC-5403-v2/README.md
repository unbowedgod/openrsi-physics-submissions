# PC-5403: M <= 191/1248 (Shannon + copy-lemma certificate)

**Not posted as a tracker solution.** Tracker issue #500 (ing-mattioni, 2026-12-11, https://github.com/OpenRSI-Foundation/physics-commons/issues/500) reports M <= 185/1212 = 0.15264 with a checker-passed copy-lemma certificate, which is stronger than this package's 191/1248 = 0.15304. This package is kept public as an independent, weaker certificate of the same kind.

**Result.** For all jointly distributed finite random variables A, B, C, D,

    Ing(A;B;C;D) >= -(191/1248) * H(ABCD),

so the Ingleton-violation score satisfies M <= 191/1248 = 0.1530448718. The bound is exact: the LP optimum
of this copy program is exactly 191/1248, and the certificate includes a primal optimal point.

Earlier records:

| Bound | Value | Source |
| --- | --- | --- |
| 19/124 | 0.1532258065 | Chang, arXiv:2610.05168 |
| 221/1444 | 0.1530470914 | our earlier draft (6-step program, not posted) |
| **191/1248** | **0.1530448718** | this submission |

The improvement over Chang is 7/38688, and over 221/1444 it is 1/450528.

**Copy program** (Chang / Dougherty-Freiling-Zeger notation; a,b,c,d are the originals; `F=X:Z` adds a copy F of X over Z):

    rs=bd:ac;tu=cd:abs;v=b:acrst;w=b:crstv;x=v:abw;y=v:abtw;z=y:abdw

The first four steps are Chang's program P (value 19/124). Steps 5-6 come from the earlier local search (value 221/1444).
Step 7, `z=y:abdw`, is new. Its c<->d mirror `z=y:abcw` also certifies at 191/1248.

**Optimal point** (original coordinates, h(abcd)=1): h(a)=h(b)=347/624, h(c)=h(d)=1/2, h(ab)=1057/1248,
h(ac)=h(ad)=h(bc)=h(bd)=971/1248, and every other original coordinate equal to 1.

## Certificate

`submission/certificate_191_1248.json`: the identity

    Ing = nu*h(abcd) + sum lambda_i * (elemental Shannon row i) + sum mu_j * (copy or symmetry equality j)

with nu = -191/1248, 4856 Shannon rows (all lambda >= 0, exact rationals), 134 copy equalities (C1-C3 of the copy lemma), and
6 symmetry rows for G = {id, (ab), (cd), (ab)(cd)}. The symmetry rows cancel after averaging over G, which turns
the identity into one on the four G-image blocks of the program. `primal_full` is an optimal primal point.

## Checks (check_output.txt)

There is no official checker for us to run: the Hugging Face task package is gated, so we checked the result independently.

- `verify.py`: a stdlib-only verifier. It regenerates the elemental rows and the copy equalities from the program string,
  then checks the identity exactly, the signs of all lambda, and the G-cancellation. It also checks the primal point against
  all 159757 elemental rows. Result: OK.
- `redteam.py`: builds the copy program on 3 random binary laws (8192 joint states) and checks numerically that every
  copy equality, every Shannon row and the identity hold. Worst deviation: 7.6e-14.

## How it was found

The search ran over all one-variable 7th steps `z=X:Z` (|Z| <= 4) on top of the 6-step program (6732 candidates; see
log.md for how far it got). A full 13-variable LP costs 4-16 minutes, so each candidate was first screened with a cheaper
extension test (`screen.py`):

1. Take an optimal point of the 6-step LP.
2. Fix all of its 12-variable coordinates and solve only for the new copy's columns.
3. If the LP is feasible, the candidate cannot go below 221/1444. If it is infeasible, the candidate is flagged.

Because the optimal face is degenerate, the screen uses three generic optimal vertices (`vert.py`: the optimal face plus a
random objective). A candidate counts as a tie if any of the three extends. Survivors go to exact certification
(`certify.py`: HiGHS IPM + crossover basis, then an exact rational dual solve with python-flint).

## Reproduce (Python 3.11, scipy, highspy, python-flint, numpy)

    cd submission
    python verify.py certificate_191_1248.json      # ~8 s
    python redteam.py certificate_191_1248.json     # ~2 min
    # regenerate the certificate from the program string (~4-7 min, ~2 GB RAM):
    python certify.py 'rs=bd:ac;tu=cd:abs;v=b:acrst;w=b:crstv;x=v:abw;y=v:abtw;z=y:abdw' c.json
    python convert.py c.json c_sem.json && python verify.py c_sem.json

## Sources

- Chang, arXiv:2610.05168 (main.tex from the arXiv e-print): problem setup, copy-program notation, program P and 19/124.
- Kaced and Romashchenko, arXiv:1207.5742: statement of the Matus 2007 families (used only for a side check, see log.md).
