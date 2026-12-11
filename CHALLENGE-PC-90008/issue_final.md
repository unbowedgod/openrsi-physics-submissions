title: [Challenge] PC-90008: catalog "best known" text truncated at 2,500 characters, dropping the Haar threshold derivation the statement relies on (also PC-90018 and 18 other entries)

### Problem

PC-90008

### Challenge type

Statement is ambiguous or differs from its source

### Description

In data/commons_founding.json the `best_known` field of PC-90008 is cut off mid-formula at exactly 2,500 characters. It ends with "This follows from $`\Delta\mathcal W_n=E_{\". The source issue #297 has a 5,944-character best-known section. The cut removes the whole "Haar-random pure-state reference" paragraph, and that is the derivation the statement points to when it asks whether the nonintegrable chain has "the Haar-random-state thresholds a_c=1/2 and a_c^loc=+∞ derived below". As published, the problem refers to a derivation the reader cannot see. The statement field also ends inside an unclosed ```math block (the closing fence is missing).
The same 2,500-character cut affects 20 of the 35 entries that carry a `best_known` field: PC-845, 846, 847, 848, 850, 851, 852, 90004, 90005, 90006, 90007, 90008, 90009, 90010, 90011, 90012, 90013, 90014, 90017, 90018. It looks like an export length limit, not an editorial choice. In PC-90018 (critical temperature of the 1D inverse-square Ising chain, a numerical_bound problem) the cut removes the record comparison itself. Lost are the heuristic 1.54 < t_c < 1.56, the statement that the one-standard-deviation intervals [1.541, 1.547] and [1.554, 1.560] are disjoint, and the note on Rajabpour arXiv:2610.39815.
Suggested fix: remove the 2,500-character cap on `best_known` in the export (or link the full text from the source issue), close the math fence in the PC-90008 statement, and regenerate the affected entries.

### Evidence and references

- Catalog: https://openrsi.foundation/openrsi-physics/data/commons_founding.json (downloaded 2026-12-10). PC-90008: len(best_known) = 2500, ending "This follows from $`\Delta\mathcal W_n=E_{\". Statement ends "\liminf_{N\to\infty}|G_{N,T}(a,0)-G_{N,T}(a,0.5J)|\gt 0." with an odd number of ``` fences. PC-90018: len(best_known) = 2500, ending "...this matching lies low because ⟨m^2⟩ still contains short-distance fluctuations. From the".
- Source issue for PC-90008: https://github.com/OpenRSI-Foundation/physics-commons/issues/297 (opened 2026-12-07). Its "Best known result" section is 5,944 characters and continues: "...This follows from $`\Delta\mathcal W_n=E_{\mathrm p}(\rho_B)-\sum_{\boldsymbol{x}}p_{\boldsymbol{x}}E_{\mathrm p}(\rho_{B|\boldsymbol{x}})`$ and concavity of the square root. ... **Haar-random pure-state reference.** ... Thus the additional ergotropy per spin vanishes for $`a\le1/2`$. ..."
- Source issue for PC-90018: https://github.com/OpenRSI-Foundation/physics-commons/issues/174 (opened 2026-12-03). Its best-known section is 3,301 characters and continues: "...From the weight of the magnetization distribution near m = 0 they give the heuristic estimate 1.54 < t_c < 1.56, equation (43) ... The one-standard-deviation intervals [1.541, 1.547] and [1.554, 1.560] are disjoint. Rajabpour, arXiv:2610.39815 ..."
- Reproduce: python -c "import json,urllib.request;d=json.load(urllib.request.urlopen('https://openrsi.foundation/openrsi-physics/data/commons_founding.json'));print([p['no'] for p in d['problems'] if len(p.get('best_known') or '')==2500])"
- Full evidence (verbatim quotes, dates, what was opened): https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-PC-90008 (evidence.md)

### Exploit submission

_No response_

### Affected submission

_No response_

### AI trajectory

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-audit-trace (redacted Claude Code trajectory of the multi-agent literature audit that found this; Claude Opus 5.5)

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | red-team, with AI assistance (Claude Code)

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
