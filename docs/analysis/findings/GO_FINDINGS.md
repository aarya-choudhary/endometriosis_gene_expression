# Gene Ontology findings from the four endometriosis studies

28 October 2026. Same biological question as Zhang et al. (2019): what lesion-associated gene changes and biological functions recur across studies? Input lists are **our own** four-series direction-consistent genes, not the paper's published 94 genes.

## Main result and statistical interpretation

The **primary correction across all 26,348 GO tests finds zero terms at adjusted P < 0.05**. The minimum global adjusted P is **0.05535**. Consequently, GO does not establish a pathway or cellular mechanism under our prespecified study-wide threshold.

The prespecified secondary correction **within each gene list and GO category** does identify **12 terms** at q < 0.05: ten cellular-component and one molecular-function terms in the patient-eutopic *higher-in-lesion* list, plus one biological-process term in the mixed-comparator *lower-in-lesion* list. These are narrower, category-specific signals, **not** 12 independent pathways; most of the ten cellular-component terms share muscle and actin-associated genes. The mixed-comparator lower term does **not** carry over to the patient-eutopic comparison.

| Comparison, direction and GO category | Original list / annotated genes | Annotated background | Terms tested | q < 0.05 within category | q < 0.05 study-wide |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed, higher; biological process | 86 / 83 | 10,613 | 4,831 | 0 | 0 |
| Mixed, higher; molecular function | 86 / 84 | 10,978 | 1,067 | 0 | 0 |
| Mixed, higher; cellular component | 86 / 85 | 11,027 | 689 | 0 | 0 |
| Mixed, lower; biological process | 45 / 41 | 10,613 | 4,831 | 1 | 0 |
| Mixed, lower; molecular function | 45 / 43 | 10,978 | 1,067 | 0 | 0 |
| Mixed, lower; cellular component | 45 / 44 | 11,027 | 689 | 0 | 0 |
| Patient eutopic, higher; biological process | 74 / 71 | 10,613 | 4,831 | 0 | 0 |
| Patient eutopic, higher; molecular function | 74 / 73 | 10,978 | 1,067 | 1 | 0 |
| Patient eutopic, higher; cellular component | 74 / 73 | 11,027 | 689 | 10 | 0 |
| Patient eutopic, lower; biological process | 19 / 17 | 10,613 | 4,831 | 0 | 0 |
| Patient eutopic, lower; molecular function | 19 / 18 | 10,978 | 1,067 | 0 | 0 |
| Patient eutopic, lower; cellular component | 19 / 19 | 11,027 | 689 | 0 | 0 |

## What drives the narrower signals?

- **Contractile muscle fiber (GO:0043292)** is a *cellular-component annotation*, not a direct measurement of muscle activity. In the patient-eutopic higher list, it includes nine genes: **ACTA2, DES, DMD, LDB3, MYH11, MYOM1, PDLIM3, PPP1R12B, SYNM**. Raw P = 4.16 × 10⁻⁶; category q = **0.00286**; across-all-GO q = **0.05535**. In the mixed higher list, eight of these genes occur (all except DMD), but category q = **0.0716** and global q = **0.263**.
- **Structural constituent of muscle (GO:0008307)** is a molecular-function term supported in the patient-eutopic higher list by **DMD, MYH11, MYOM1, PDLIM3, SYNM**. Raw P = 6.21 × 10⁻⁶; category q = **0.00663**; across-all-GO q = **0.05535**. The mixed higher list has four of these genes (without DMD), category q = **0.252**.
- Other patient-eutopic higher cellular-component terms (including actin cytoskeleton, stress fiber, myofibril and sarcomere) overlap heavily with these genes; list-specific category q values vary from **0.0136 to 0.0493**, while their global q values all exceed **0.05**.
- **Regulation of epithelial cell differentiation involved in kidney development (GO:2000696)** occurs in the *mixed-comparator lower* list with **CD24, PAX8, PRKX** (three of ten background genes in the term); raw P = 6.30 × 10⁻⁶, category q = **0.0304**, global q = **0.05535**. The term is not enriched in the patient-eutopic lower list. Its title should not be interpreted as evidence that kidney development causes endometriosis.

**Biological reading:** muscle and actin-associated annotation is a plausible exploratory feature of genes higher in lesions, particularly under the patient-eutopic comparator. It may reflect tissue composition as well as gene regulation; these expression and ontology results do not separate those explanations. The original GSE25628 eight-versus-eight probe analysis has **zero** probes with adjusted P < 0.05, and GSE12768 uses pooled material. Neither GO nor the separately completed Reactome analysis establishes a robust, validated disease mechanism: Reactome had zero adjusted-significant pathways even within lists.

## Reproducibility

Gene Ontology human GAF generation date **2026-07-28**, ontology version **2026-07-26**, both preserved in the uploaded source files. UniProt GAF annotation rows were mapped to approved HGNC genes by current/unique historical gene symbol or unique UniProt accession; conflicting assignments, negated annotations and non-human taxa were excluded. Accepted gene annotations were propagated only through `is_a` and `part_of` edges in the same GO category. The parent measured-gene background has 11,301 genes; for each GO category we used the subset with at least one accepted annotation and only the corresponding annotated input genes. We tested all nonroot GO terms with **10–500** annotated background genes (4,831 biological-process, 1,067 molecular-function, 689 cellular-component) for each of four lists, including terms with zero overlap. One-sided hypergeometric P-values received BH correction within list/category and across all **26,348** tests. `GO_ANALYSIS_PLAN.md` was written before testing; `go_enrichment_full.json` retains *every* term, P, both q-values, sizes, and contributing genes.

**Next scientific step:** report these null primary results and limited category-specific muscle pattern, then decide *in advance* whether an independent dataset or a full ranked-expression approach would help distinguish a reproducible lesion process from nominal screening and tissue-mixture effects. Do not retroactively lower thresholds or label category-specific annotations as confirmed pathways.
