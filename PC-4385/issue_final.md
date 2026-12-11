title: [PC-4385] Solution: all-order mixed and triple-trace master identities; F^ST=-(g^2/st)e^E, F^DT=-kappa^2 e^E/(s(1+b00 s)) proved to all orders

### Problem

PC-4385 All-order nonlinear master identity mixing single- and double-trace four-gluon couplings in supersymmetric gauge-gravity EFTs (https://openrsi.foundation/openrsi-physics/#commons/p/PC-4385)

### Result

Applying the collinear scalar-parity projection of arXiv:2610.02124 to each SO(N) colour structure gives closed functional master identities. Mixed sector: (a+c)F^DT(s,a+c)F^ST(a,c) = (s+a)F^DT(s,a)F^ST(s+a,c) + (s+c)F^DT(s,c)F^ST(s+c,a). Triple-trace sector: (x2+x3)F^DT(x1,x2+x3)F^DT(x3,x2) - (x1+x2)F^DT(x1,x2)F^DT(x3,x1+x2) + (x1+x3)[F^DT(x3,x1) - F^DT(x1,x3)]F^DT(x1+x3,x2) = 0. On the branch kappa != 0 these force, to all orders, F^ST = -(g^2/(st))e^E and F^DT = -kappa^2/(s(1+b00 s))e^E with E = sum_r 4^r b_{2r,2r}/(2r+1)(s^{2r+1}+t^{2r+1}+u^{2r+1}). This is the form of arXiv:2610.12318, which was checked there through a_{7,q} and b_{8,q}. Conversely, the family satisfies all 40 identities.

### Claim

full solution

### Checker verdict

```json
no checking program for this problem (verification: expert)
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-4385

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-4385/trace/trajectory_redacted.jsonl

### Sources used

arXiv:2610.02124 (https://arxiv.org/abs/2610.02124); arXiv:2610.12318 (https://arxiv.org/abs/2610.12318)

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11 with SymPy 1.14.0

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

Claim detail: full solution within the stated assumptions below, as necessity on the gravitational branch (kappa != 0). Not proved: sufficiency (existence of a six-point completion for every family member). Not covered: the type-I branch (kappa = 0), the tr(T^3)tr(T^3) sector, U(N) colour.

- Referees: two independent adversarial referee passes. The first (referee_report.md) found the mathematics SOUND with one gap, the colour-by-colour transfer of the regular-remainder lemma. The second (referee_report2.md) checked proof.md Lemma 2.4, written to close it: verdict SOUND, gap closed.
- Assumptions: those of 2610.12318 (six-point SUSY Ward identities, tree-level factorization, scalar parity), plus the discrete R-symmetry of 2610.02124, plus scalar parity for every mixed and triple-trace colour structure. Only structures without an s36 gluon or graviton pole at the locus are used. The colour-by-colour transfer of the 2610.02124 regular-remainder lemma is proved, not assumed (proof.md Lemma 2.4). The remainder of each such structure is regular at the locus, even where up to four dependent channel invariants vanish together; the argument uses unique factorisation, since the invariants are pairwise non-associate smooth prime germs. The non-planar subtractions 134, 135 and 146 are supersymmetric and R-invariant. The unique-factorisation step follows the local-regularity argument sketched in the appendix of arXiv:2610.02124; what is new is applying it colour structure by colour structure, plus the observation that s36 is absent for the structures used. Only the N=4 vector and gravity multiplets are exchanged. The ingredients are checked exactly in lemma_check.py.
- Proof: three short steps (proof.md Sec. 3), each checked with generic series. Uniqueness is also confirmed independently: the linearised kernel equals the family's count at every degree 1..40 (rigorous modular bound).
- Prior work: arXiv:2610.12318 names this route (scalar parity plus a discrete R-symmetry, extended to the mixed- and triple-trace sectors) as the open next step, and checked the exponential form through a_{7,q} and b_{8,q}. arXiv:2610.02124 did it for pure SYM and pure SUGRA.
- Novelty: the mixed identity alone fixes F^ST to all orders, without the single-trace relations that 2610.12318 combined in.
- Checks: the channel weights of 2610.02124 were recomputed from scratch, and an ansatz-free order-by-order solve reproduces all 40 non-trivial printed coefficients of 2610.12318 (20 a_{k,q}, 20 b_{k,q}) in terms of its 5 free seeds; the scripts' count of 45 includes the seeds, which match by construction. A second referee re-expanded all 40 independently, and at the heterotic seeds they give the heterotic string's values (2610.12318 eq:heterotic_coefficients).
- Not proved: existence of a full six-point completion for every family member, which is the sufficiency direction.
- Not covered: the type-I branch (kappa = 0), the tr(T^3)tr(T^3) sector, and U(N) colour.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
