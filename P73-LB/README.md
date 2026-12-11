# Problem 73: certified lower bound 18/5 = 3.6 on the bit-flipped CCZ exposure

> **Post-freeze follow-up to issue #288 and D21.** Problem 73 has a 24 November 2026 record freeze and source cutoff. This bound was found on 10 December 2026, after that date, and it uses the method of Zhao et al. (arXiv:2611.07388v2) and D. Titov's code from #288 (Apache-2.0, see `submission/search/NOTICE`). It is offered for post-freeze review only; no credit under the cutoff is claimed.

**Result.** In the Problem 73 model (unit-amplitude global drive, |u| <= 1, perfect blockade, exposure averaged
over the 8 computational inputs), every exact bit-flipped CCZ gate has time-integrated Rydberg exposure

    H >= 18/5 = 3.6

This improves the previous certified floor 31060611855295/8796093022208 = 3.531182739527 (issue #288, D. Titov).
It is a lower-bound certificate, not a pulse.

**What the certificate is.** It follows the cumulative-exposure partition of Zhao et al. (arXiv:2611.07388v2, Sec. III.3),
used there for the two-atom CZ floor, here applied to the three-sector CCZ problem. The exposure range [0, U] is cut into 12
cells at rational knots. On cell j a storage polynomial V_j(xi, x) of the state x and the cell coordinate
xi in [0, 1] satisfies, exactly over Q(sqrt2, sqrt3):

- drift: c - L_u V_j - (c/W_j) dV_j/dxi = SOS + xi(1-xi) SOS (modulo the sector spheres, |u| = 1);
- continuity: V_j(1, x) = V_{j+1}(0, x);
- terminal: V_j(xi, e) + n = SOS(xi) + xi(1-xi) SOS(xi) at the CZ point e (g = (1,-1,1), X = 0);
- reality and invariance under the qubit-phase rotation (so the terminal condition covers every end phase z).

Then H >= min(U, -n - V_1(0, x0)). The proof is in `proof.md`. The ceiling U only has to be at least the claimed bound:
any trajectory with H >= U already satisfies it. Choosing U close to the target is what makes the relaxation strong.

Certificate data: 12 cells, knots U*{0, 1/144, 1/36, 1/12, 1/6, 1/3, 1/2, 2/3, 5/6, 11/12, 35/36, 143/144, 1},
storage degree 4 in the state variables (989 terms per cell), 1548 Gram blocks, every Gram matrix given with a
rational factor L such that Q - L L^T is strictly diagonally dominant (minimum margin 2.33e-7).

## Checks (all in check_output.txt)

| check | result |
|---|---|
| exact replay, `verify/verify_xi.py` (Python standard library only, run with `-I`) | identities exact, all Grams PD, certified 18/5 = 3.6 |
| clean replay in a fresh directory (R3) | same verdict, same SHA-256 |
| 6 mutated certificates (`verify/negative_xi.py`) | all rejected |
| float trajectory test (`verify/trajcheck.py`, random admissible pulses) | V(h, x) - h never increases (max step change -8.4e-8) |
| two-atom sanity: same method, 2 sectors, U = 2.94 > floor | converges to 2.91092, below the proven two-atom floor 2.931287735220 (Zhao v2) |

The official checker (`check.py` in the HF task package) is gated: the dataset returns HTTP 401 without a token, so it was
**not run**. The certificate format here is our own; `verify_xi.py` is the stand-alone proof checker.

## Reproduce

    sha256sum -c SHA256SUMS
    gunzip -k submission/certificate.json.gz
    python3 -I submission/verify/verify_xi.py submission/certificate.json        # about 40 s, stdlib only
    python3 -I submission/verify/negative_xi.py submission/certificate.json
    python3 submission/verify/trajcheck.py submission/certificate.json            # needs numpy

Search (optional, numpy + scipy; about 1 GB RAM, 15 min on 2 cores):

    cd submission/search && c++ -O3 -std=c++17 -shared -fPIC kernel1.cpp -o kernel1.dylib
    EPS=1e-6 python3 run2.py 3 4 18/5 g:0,1/144,1/36,1/12,1/6,1/3,1/2,2/3,5/6,11/12,35/36,143/144,1 7 9 90 7 run.pkl
    python3 recover2.py run.pkl certificate.json

(blocklean.py loads `kernel1.dylib` by that name on every platform.)

## Sources used
- Problem 73 page and public dataset card: https://openrsi.foundation/openrsi-physics/ ,
  https://huggingface.co/datasets/OpenPhysics-Bench/frontier-rydberg3-exposure
- D. Titov, issue #288 (https://github.com/OpenRSI-Foundation/physics-commons/issues/288) and code at
  https://github.com/DTitovAI/physics-commons-research (commit 5bd8ae1, problem-73-rydberg; Apache-2.0).
  Model conventions, the monomial algebra and the interior-point method are adapted from there (see submission/search/NOTICE).
- Y. Zhao et al., arXiv:2611.07388v2 (cumulative-exposure partition, two-atom floor 2.931287735220).

## Limits
- Degree 4 with 12 cells. Our numerical runs suggest this setting saturates near 3.61; higher degree or more cells
  should go further but did not fit the 1 GB memory budget of this run.
- This is a lower bound only; the gap to the best upper bound (exposure of an explicit pulse) remains open.

`log.md` is the full work log.
