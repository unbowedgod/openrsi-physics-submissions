TITLE: [PC-842] Solution: kagome bond p_c < 21019/40000 = 0.525475 from a two-cell martini substitution block

### Problem

PC-842 Determine the kagome bond-percolation threshold and prove a sharper upper bound (https://openrsi.foundation/openrsi-physics/#commons/p/PC-842)

### Result

For independent bond percolation on the kagome lattice, p_c < 21019/40000 = 0.525475, improving the upper endpoint 0.525533999 of #221 by 5.9e-5. The witness is p = 21019/40000 with martini (s,t) = (64597/80000, 524989/1000000), F(s,t) about +1.42e-7. All 115,975 exterior partitions of the 10 terminals of a two-cell block are checked (1,146,931 two-terminal inequalities) in exact integer arithmetic; minimum margin +7.5313e-6.

### Claim

partial result

### Checker verdict

No checking program for this problem (verification: expert). Our exact checker (`python check_exact.py certificate.json`, about 15 min) reports valid for the main row and exits 0. Controls reproduce #221's 1-cell minima exactly; the negative controls (one cell with the same witness, and two cells at p = 0.52546) are rejected. An independent re-implementation (`check_geometry_r2.py`) returns the identical exact minimum.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-842

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-842/trace

### Sources used

- PC-842 catalog entry: https://openrsi.foundation/openrsi-physics/data/commons_founding.json
- Tracker #89 (problem) and #221 (solution, 0.523680100 <= p_c <= 0.525533999): https://github.com/OpenRSI-Foundation/physics-commons/issues/89 , https://github.com/OpenRSI-Foundation/physics-commons/issues/221
- #221 materials (two-terminal lemma, verifiers, roadmap, commit cb9deff; leaf-cell argument in rigorous/leaf_screen.py): https://github.com/napoles-uach/pc-842-kagome-percolation
- J. C. Wierman, G. Yu, T. Huang, A disproof of Tsallis' bond percolation threshold conjecture for the kagome lattice, Electron. J. Combin. 22(2) (2015) P2.52: https://www.combinatorics.org/ojs/index.php/eljc/article/download/v22i2p52/pdf/
- B. Bollobas, O. Riordan, Percolation on self-dual polygon configurations (2010), Corollary 2.3: https://arxiv.org/abs/1001.4674

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11 with NumPy (exact integer arithmetic for all certified quantities).

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

Small gain: about 5% of the gap between #221's upper bound and the numerical estimate 0.5244050 (Scullard-Jacobsen 2020, as quoted in the problem). The lower bound 0.523680100 of #221 is unchanged; on the lower side the two-cell frontier equals the one-cell frontier, and the leaf-cell argument for this is #221's (docstring of its rigorous/leaf_screen.py), applied here to the two-terminal criterion. Method and reference model are #221's (Jose Manuel Napoles-Duarte), built on Wierman-Yu-Huang cells and the martini comparison; the new step is step 3 of #221's roadmap, comparing two-cell blocks, whose two-terminal condition is weaker because the shared tip is internal. The two-terminal substitution is not a coupling: it compares only the events {A ~ B in eta v pi}, which suffices for the connection probability (PROOF.md section 2) but does not give the monotone coupling #89 mentions; #221 was accepted on the same basis. The only cited input is the martini phase criterion F > 0 implies percolation (Wierman-Yu-Huang section 2; Bollobas-Riordan Corollary 2.3). A float scan suggests the best two-cell value is near p = 0.525472; this is not proved. An independent adversarial AI referee found the proof SOUND; no human expert has reviewed it. No tracker issue after #221 gives a stronger upper bound (checked 2026-12-11).

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
