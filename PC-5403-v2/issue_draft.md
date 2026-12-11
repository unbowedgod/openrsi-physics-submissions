<!-- DRAFT ONLY. Do not post without Danilo's explicit OK. Fill in the Materials link and the trajectory before posting. -->

**Title:** [PC-5403] Solution: Ingleton score M <= 191/1248 ≈ 0.1530449 via an exact Shannon + copy-lemma certificate (7-step copy program)

Problem: PC-5403 Ingleton-violation score of 4-variable entropic vectors (https://openrsi.foundation/openrsi-physics/#commons/p/PC-5403)
Result: For all finite random variables A,B,C,D, Ing >= -(191/1248) H(ABCD), so M <= 191/1248 = 0.1530448718. This improves 19/124 = 0.1532258 (Chang, arXiv:2610.05168) by 7/38688. It comes from the copy program rs=bd:ac;tu=cd:abs;v=b:acrst;w=b:crstv;x=v:abw;y=v:abtw;z=y:abdw, whose LP optimum is exactly 191/1248 (an optimal primal point is included).
Claim: improvement of the published record (upper bound)
Checker verdict: no checking program could be run (the task package is gated). An independent exact verifier (verify.py, stdlib only) gives: "OK certificate: Ing >= (-191/1248) * H(ABCD); M <= 191/1248" and "OK primal ... LP optimum is exactly 191/1248". Full output is in check_output.txt.
Materials: <LINK TO PUBLIC REPO OR GIST — to be created only after approval>
Sources used: Chang, arXiv:2610.05168 (https://arxiv.org/abs/2610.05168); Kaced & Romashchenko, arXiv:1207.5742 (https://arxiv.org/abs/1207.5742), used for a side check only
Tools used: Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11 with scipy, HiGHS (highspy) and python-flint
AI trajectory: <redacted trajectory export, to be added under trace/ before posting>
Contributors:
  Danilo Hernandez | Independent | | unbowedgod | lead, with AI assistance (Claude Code)
Notes: The certificate has exact rational multipliers: 4856 elemental Shannon rows, 134 copy-lemma equalities, and 6 symmetry rows that cancel under G = <(ab),(cd)>. The verifier regenerates every row from the program string. The c<->d mirror step z=y:abcw gives the same value. The search was partial (see log.md), so deeper programs may improve the bound further. The lower bound 0.0925000777 was not touched.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
