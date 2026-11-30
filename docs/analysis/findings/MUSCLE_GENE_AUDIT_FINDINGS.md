# Audit of the nine genes behind the GO muscle annotation

28 October 2026. The nine genes were fixed from the GO `contractile muscle fiber` (GO:0043292) patient-eutopic result **before** reexamining patient-pair signs. This is a descriptive sensitivity analysis of the *same* studies that selected the genes, **not independent validation**.

## What recurs and what changes with the comparator

All nine saved gene-level calls are **higher in lesions across all four studies** under the eight-lesion/eight-patient-eutopic comparison of GSE25628. Eight also meet the four-way screen when GSE25628 uses eight lesions versus 14 mixed non-lesion samples. **DMD** is the exception: it qualifies only with the patient-eutopic comparator. Every saved representative probe was verified against its original expression matrix for the two paired studies; the recomputed between-group log2 difference matches the saved logFC to within 0.0002.

The original GSE5108 samples are 11 eutopic/lesion pairs and GSE11691 has nine patient-matched pairs. GSE5108 nonpositive readings were treated as missing exactly as in its documented local analysis; this leaves ten complete DES pairs and eleven for each other gene. The entries below count patients whose lesion measurement exceeds their own eutopic measurement at the *fixed* representative probe.

| Gene | GSE5108 patients higher in lesion | GSE11691 patients higher in lesion | Mean paired log2 difference, GSE5108 / GSE11691 | In four-way mixed-comparator list? |
| --- | ---: | ---: | --- | --- |
| ACTA2 | 10/11 | 8/9 | +2.80 / +1.53 | Yes |
| DES | 10/10 | 7/9 | +3.83 / +3.16 | Yes |
| DMD | 11/11 | 8/9 | +1.54 / +1.93 | **No** |
| LDB3 | 11/11 | 8/9 | +1.14 / +1.22 | Yes |
| MYH11 | 11/11 | 8/9 | +4.08 / +2.71 | Yes |
| MYOM1 | 11/11 | 9/9 | +1.69 / +1.22 | Yes |
| PDLIM3 | 11/11 | 8/9 | +4.87 / +3.00 | Yes |
| PPP1R12B | 11/11 | 8/9 | +1.42 / +1.41 | Yes |
| SYNM | **7/11** | 9/9 | +1.06 / +1.67 | Yes |

The per-patient variability matters: SYNM is weaker in GSE5108 despite its positive group-average effect. The 11- and nine-patient designs also have limited ability to separate patient heterogeneity from lesion-site or tissue-mixture differences. GSE12768 expression is from **pooled material** and does not provide independent patient-level confirmation. The deposited GSE25628 sample labels do not establish lesion/eutopic donor matches, so it was **not** treated as a paired experiment.

## Statistical and biological limits

- `muscle_nine_gene_probe_and_pair_evidence.json` contains each frozen probe ID, series-level effect and raw P-value, GEO2R adjusted P-value where available, complete-pair count, paired mean and median, positive/negative pair counts, two-sided paired t P, exact sign-test P, and BH-adjusted values across the nine examined genes in each paired dataset. **All nine genes and their probes were selected using these very studies**; these new paired P-values and nine-gene BH corrections are descriptive sensitivity measures and must not be reported as confirmatory discoveries.
- The available **GSE25628 full GEO2R table is the 8-versus-14 mixed-comparator analysis**. If the fixed eight-versus-eight probe also appears in that table, its `adj.P.Val` refers **only** to 8-versus-14; there is no individual eight-versus-eight adjusted-P table in this workspace. Previous R verification found **zero** adjusted-significant eight-versus-eight probes among all 22,277 tested probes. GSE5108's DES representative probe is absent from its downloaded GEO2R full table and was recovered by the local matrix reanalysis; its GEO2R adjusted P is therefore unavailable.
- In the *mixed* GSE25628 comparison, MYH11 and PDLIM3 are the two of these nine with representative-probe adjusted P < 0.05 in **all four** original tables. This is not an eight-versus-eight four-study FDR result. Other GO genes have weaker adjusted-P support across datasets even while their group-average directions agree.
- These are **bulk tissue expression** measurements. The GO result identifies gene-product annotations to muscle and actin structures; greater representation of smooth-muscle or stromal cells in a lesion sample could cause a similar bulk expression pattern without increased expression *within* any particular cell type. Neither these arrays nor a paired t-test resolves cell composition from cell-intrinsic regulation. The sampled lesion sites and menstrual phases also vary; inspect those metadata before claiming one mechanism across lesion types.
- The pathway analyses must remain in context: the patient-eutopic GO muscle annotation passes its within-category correction, but fails the prespecified across-all-GO correction (q = **0.05535**); Reactome has **zero** adjusted-significant terms. The paired observation makes this a reasonable *follow-up hypothesis*, not a validated mechanism or biomarker.

## Sensible next decision

To test whether the original biological question has a reproducible answer, use an independent cohort with verified patient-level lesion/eutopic pairs and, if possible, matched cell-type information, before interpreting these nine genes as mechanistic drivers. A separately planned ranked-data analysis of the original cohorts could also assess whether nominal screening discarded a broader signal, but would remain within-discovery evidence. Do not adjust selection rules or omit nonconcordant genes after viewing this audit.
