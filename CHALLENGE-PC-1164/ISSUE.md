TITLE: [Challenge] PC-1164: "posed" source is not the dynamic-range question (Beggs & Plenz 2003); earlier theory and experiment and a 2026 awake-V1 preprint are missing

### Problem

PC-1164 Does proximity to criticality increase the dynamic range of awake visual cortex?

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

PC-1164 asks whether proximity to criticality increases the stimulus dynamic range of awake visual cortex. The record gives year 2003 and lists as the only "posed" source J. Neurosci. 23, 11167-11177 (2003). That paper is Beggs and Plenz, "Neuronal avalanches in neocortical circuits". It studies spontaneous activity in organotypic cultures and acute slices of rat cortex. Its abstract and the PMC full text do not contain the phrase "dynamic range" and do not mention awake cortex; its use of "stimulus" is confined to feedforward-network simulations of information transmission, and no sensory-stimulus experiment is reported. (The same URL is one of two "posed" sources of PC-803, spontaneous criticality in awake cortex, where it fits better.) The dynamic-range-at-criticality question was raised by Kinouchi and Copelli, Nature Physics 2, 348-351 (2006), a theory paper. Its first experimental test is Shew et al., J. Neurosci. 29, 15595-15600 (2009), in cortex slice cultures. The record has neither, and lists no source that addresses the dynamic range of awake cortex.

The record also lacks a closely relevant recent preprint, published before the 2026-11-30 check date: Stefens et al., bioRxiv 2026.10.12.757995 (13 Oct 2026, not peer reviewed). In awake mouse visual cortex it reports that arousal-linked avalanches lie nearest the critical point and show "optimized dynamic range". Its design is correlational (subnetworks at different distances from the critical point), not the controlled shift with arousal held fixed that the statement asks for, so it is progress and not a resolution. We agree that the problem stays open.

Suggested fix: change the year to 2006, or state that 2003 is the date of the avalanche observation and not of this question; move Beggs and Plenz 2003 to a background role; add Kinouchi and Copelli 2006 as the source that posed the question; add Shew et al. 2009 as progress (in vitro) and Stefens et al. 2026 as progress (awake V1, correlational, preprint). Keep the status "open". Limit of this check: we did not open the jneurosci.org PDF (automated fetch is refused); we matched it to the PubMed record by volume, issue and pages and read the same paper at PMC.

### Evidence and references

- Beggs and Plenz 2003, PMID 14657176, https://pubmed.ncbi.nlm.nih.gov/14657176/ ; full text at PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC6741045/ (0 occurrences of "dynamic range"). Opened 2026-12-11.
- Kinouchi and Copelli, "Optimal Dynamical Range of Excitable Networks at Criticality", arXiv:q-bio/0601037 (https://arxiv.org/abs/q-bio/0601037), submitted 2006-01-23; journal reference Nature Physics 2, 348-351 (2006) per the arXiv record. Opened 2026-12-11.
- Shew, Yang, Petermann, Roy, Plenz 2009, PMID 20007483, https://pubmed.ncbi.nlm.nih.gov/20007483/ ("cortex slice cultures ... maximized dynamic range"). Opened 2026-12-11.
- Stefens et al. 2026, PMID 42999103, doi:10.64898/2026.10.12.757995 ("awake mouse visual cortex ... showing optimized dynamic range"). Opened 2026-12-11 via the PubMed abstract only; the preprint full text was not read.
- Reproduce: `curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=14657176,20007483,42999103&rettype=abstract&retmode=text"` and `curl -s "https://export.arxiv.org/api/query?id_list=q-bio/0601037"`.
- Notes and the exact record lines: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-PC-1164
- No existing challenge on PC-1164 was found in the tracker (searches "PC-1164", "1164", and challenge-labelled issues).

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-PC-1164/trace

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | red-team, with AI assistance (Claude Code)

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
