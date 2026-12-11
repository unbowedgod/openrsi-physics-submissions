# Evidence: PC-1164 misattributed origin (checked 2026-12-10)

Record (commons_founding.json, checked 2026-11-30): status "open", year 2003. Sources:
- posed 2003: https://www.jneurosci.org/content/jneuro/23/35/11167.full.pdf
- restated as open 2026: arXiv 2604.21071 (A Critical Assessment of the Brain Criticality Hypothesis)
- restated as open 2023: arXiv 2306.05635 (Theoretical foundations of studying criticality in the brain; journal ref Network Neuroscience 2022, 6(4):1148-1185)

1. The "posed" source is Beggs & Plenz. PubMed efetch for PMID 14657176 gives "J Neurosci. 2003 Dec 3;23(35):11167-77. Neuronal avalanches in neocortical circuits. Beggs JM, Plenz D." The abstract says: "We investigated this issue in mature organotypic cultures and acute slices of rat cortex ... spontaneous local field potentials". It contains no occurrence of "dynamic range" (grep count 0) and nothing on awake or visual cortex or stimuli. The same URL is the posed source of PC-803 (spontaneous criticality), where it fits, so it was probably copied over from there.
2. Origin of the question. The arXiv API for q-bio/0601037 gives "Optimal Dynamical Range of Excitable Networks at Criticality", published 2006-01-23, journal_ref Nature Physics 2, 348-351 (2006).
3. First experimental test, in vitro. PMID 20007483 is Shew, Yang, Petermann, Roy, Plenz, J Neurosci 2009;29(49):15595-600, "Neuronal avalanches imply maximum dynamic range in cortical networks at criticality". Its abstract says: "we use cortex slice cultures ... benefit from a maximized dynamic range".
4. Missing recent source. PMID 42999103 is Stefens C, ..., Smith SL, Schultz SR, "Arousal-informed neuronal avalanches operate near criticality", bioRxiv 2026 Oct 13, doi 10.64898/2026.10.12.757995. Its abstract says: "Using mesoscopic two-photon calcium imaging in awake mouse visual cortex ... Arousal-linked avalanches propagate widely and operate nearest the critical point, showing optimized dynamic range". The design is correlational (subnetworks at different distances from criticality), not a controlled shift with arousal held fixed as the statement asks, so this is progress, not resolution.

Reproduce:
```
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=14657176,20007483,42999103&rettype=abstract&retmode=text"
curl -s "https://export.arxiv.org/api/query?id_list=q-bio/0601037,2306.05635"
```
Not opened: the jneurosci.org PDF itself (403 to automated fetch). The identification rests on the volume, issue and pages in the URL matched against the PubMed record.
