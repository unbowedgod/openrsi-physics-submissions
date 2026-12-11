# Problem 100: no additive cyclic qutrit code beats the Golay Strange-state threshold

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/543

**Claim: negative result, limited to the searched class.** The target (a single-syndrome code with threshold above 0.387154…, ideally 2/5) is **not** reached. Only additive cyclic [[n,1]]_3 codes of the lengths below were searched; nothing is said about non-cyclic codes, other lengths, or the full 2/5 question. These are exact certificates for n <= 11 and for n = 13 at the zero origin; the n = 13 all-origin result is a floating-point screen, and the n = 14 all-origin case was not run.

## Result
Family: every additive (F3-linear, not necessarily F9-linear or CSS) **cyclic** [[n,1]]₃ stabilizer code. This includes the ternary Golay code and the quantum QR codes over F9 where they exist at these lengths. Each code is evaluated under **every syndrome and every logical Wigner origin (decoder translation)**, i.e. all 3^(n+1) single-syndrome protocols per code.

| n | codes | orbits | result |
|---|---|---|---|
| 4, 5, 7, 8, 10 | 32, 10, 28, 384, 800 | 4, 2, 3, 24, 40 | no protocol distils (exact certificate) |
| 11 | 246 | 6 | only the Golay standard branch survives past 0.387; every other one of 46,915 (code, origin) classes is certified ≤ 0.387 |
| 13 | 900 | 22 | zero origin: exact certificate, 276 codes distil with **linear** suppression, best threshold **0.29383270506832…**; all origins: float screen, nothing reaches 0.30 |
| 14 | 6,272 | 196 | zero origin: nothing distils (expected for even n); all origins not run (too big for this machine) |

The **exact certificate** (`cert.py`) works like this. For each orbit representative and each distinct pair of integer polynomials (D, F) over all origins, it gives a rational e_w ≤ 0.387 at which F(t) ≥ (1+8t)·D(t) or D(t) ≤ 0, with t=(e_w−1)/2. This means f(e_w) ≥ e_w or there is no acceptance, so the threshold is ≤ e_w. The check is done in exact `Fraction` arithmetic. The single exemption is the Golay standard branch, which is checked to satisfy f<e at 0.3871 and f≥e at 0.3872.

The **n=13 distillers** were not found in the sources we read (which does not prove they are unreported). Zurel–Jana–de Silva report that the 13-qutrit QR code does not distil. These are non-QR additive cyclic codes. The best one, labelled `f1:L(0:1)|f3:L(1:0)|d1:0`, has f(e) = (13/49)e + O(e²), acceptance 49/746496 at e=0, and threshold equal to the root in (0,1) of
7137e¹⁰−51264e⁹+167952e⁸−325584e⁷+403406e⁶−314544e⁵+127692e⁴+9936e³−40743e²+19440e−2916.
Its stabilizers are in `submission/best_n13_protocol.json`, in the `{n, stabilizers, origin}` format used by #238. It is below Golay, so on the benchmark scale it would score at most L1.

## Method
- Output noise for code C (isotropic, dim n−1), origin a, and t=(e−1)/2: f(e) = 3/4 + F/(4D), where D = Σ_{v∈C} ω^{[a,v]} t^{wt v} and F = Σ_{v∈C⊥} ω^{[a,v]} t^{wt v}. This is the same formalism as Prakash–Singhal and as #238. It reproduces Golay 0.38715434647179553 and the X₁-origin value 0.2042143970205837 quoted from the official checker in #238.
- All origins are handled at once by an FFT over the coordinates of C⊥ (`search.py`, checked against direct sums in `test_axes.py`).
- Cyclic codes are enumerated through the CRT decomposition of F3[X]/(Xⁿ−1). For each reciprocal pair of factors, take any submodule together with its annihilator. For each self-reciprocal factor, take a Lagrangian line. Of the degree-1 factors, one has a zero component (`cyclic.py`). The counts match the closed form, e.g. 3⁵+3 = 246 for n=11 and 30² = 900 for n=13. `check_cyclic.py` independently checks that random cyclic spans which are isotropic of dimension n−1 always land in the enumeration.
- Orbit reduction uses the coordinate multipliers i→ui (u∈Z_n*) and a global SL(2,3). Both preserve the symplectic weight and act on (code, origin) pairs, so the best value over origins is an orbit invariant. The orbit sizes add up to the full code counts. The n=13 zero-origin result is identical with and without the reduction.
- Negacyclic codes add nothing. For odd n they are equivalent to cyclic codes via site signs. For even n there are no [[n,1]] negacyclic codes, because Xⁿ+1 has no degree-1 factor.

## Other things tried (all negative, details in log.md)
Annealing over random graph-form codes for n=6–13 stalled far from Golay. Golay's code neighbourhood (hyperplane of C plus a new isotropic vector) is strictly worse. A Delsarte-type LP over weight distributions is far too weak: it admits fake n=5 distributions with f(0.4)=0.34.

## Relation to prior work
- Prakash (arXiv:2003.02717) introduced the Golay protocol.
- Prakash & Singhal (arXiv:2408.00436) cover all [[n,1]] codes with n≤9 at the **trivial syndrome only**, and transversal-Clifford CSS codes for odd n≤23.
- Zurel–Jana–de Silva (arXiv:2603.18560v2) cover the QR codes over F9.
- Titov (#238, https://github.com/OpenRSI-Foundation/physics-commons/issues/238, accepted, partial result) recovers 88 single-site Golay syndromes with quadratic yield 23/1728 and proves that arbitrary two-site Clifford modifications of Golay cannot exceed the Golay threshold. It does **not** beat 0.38715, and it works inside the Golay code. Our class (all additive cyclic codes, all syndromes and origins) is different, so the two results do not conflict; our negative result does not cover the 89-outcome multi-syndrome protocol of #238, only single-syndrome protocols of cyclic codes.

This work adds the full additive-cyclic family, including non-CSS codes that are not F9-linear, with all syndromes and origins.

## Not done / limits
- All origins for n=14 and n=16, and exact all-origin certificates for n=13. See NEEDS_BIG_BOX.md.
- Lengths divisible by 3 (repeated-root cyclic codes) are not covered.
- The official checker is gated; there is no HF token, so it was not run.

## Reproduce (Python 3, numpy, scipy, sympy; run inside submission/code)
```
python qdist.py; python test_axes.py; python check_cyclic.py 5 20000
for n in 4 5 7 8 10 11; do python cert.py $n all; done; python cert.py 13 zero
python orbit_scan.py 13 lean     # all-origin float screen, n=13
python r2_n13.py                 # best n=13 distiller, direct check
```
