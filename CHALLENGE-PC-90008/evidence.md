# Evidence for PC-90008 challenge (truncated best_known)

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/591

Checked 2026-12-10 against the catalog https://openrsi.foundation/openrsi-physics/data/commons_founding.json and the GitHub API copies of the source issues.

| Entry | len(best_known) in catalog | Source issue | Source best-known length | What is lost |
|---|---|---|---|---|
| PC-90008 | 2500 (ends mid-formula `E_{\`) | #297 (2026-12-07) | 5,944 chars | end of the entropy bound and the whole "Haar-random pure-state reference" derivation (a_c = 1/2, a_c^loc = +∞) that the statement calls "derived below" |
| PC-90018 | 2500 (ends "From the") | #174 (2026-12-03) | 3,301 chars | heuristic 1.54 < t_c < 1.56 (eq. 43), the disjoint 1σ intervals [1.541,1.547] vs [1.554,1.560], the Rajabpour arXiv:2610.39815 note |

All entries with len(best_known) == 2500 (20 of 35 entries that have the field): 845, 846, 847, 848, 850, 851, 852, 90004, 90005, 90006, 90007, 90008, 90009, 90010, 90011, 90012, 90013, 90014, 90017, 90018. The length distribution of best_known across the catalog has a spike at exactly 2500 (20 entries) and is otherwise spread out. That points to a hard cap in the export.

PC-90008 statement: the number of ``` fences is odd. The final ```math block (the G_{N,T} liminf condition) is never closed. Source issue #297 closes it before "### Best known result".

Verbatim catalog tail (PC-90008 best_known): `...the mean additional ergotropy per spin tends to zero. This follows from $\`\\Delta\\mathcal W_n=E_{\\`
Verbatim source continuation (issue #297): "This follows from $`\Delta\mathcal W_n=E_{\mathrm p}(\rho_B)-\sum_{\boldsymbol{x}}p_{\boldsymbol{x}}E_{\mathrm p}(\rho_{B|\boldsymbol{x}})`$ and concavity of the square root. This estimate applies to both Ising eigenbases. **Haar-random pure-state reference.** Sherry, Mandal and Roy (2026) studied the information contained in partial projected ensembles..."
