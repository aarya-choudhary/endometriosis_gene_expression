# Reactome exploratory analysis of endometriosis lesion gene lists

28 October 2026 — Completed analysis from the team's four original GEO studies. The aim is to investigate lesion-associated biology, following the scientific question of Zhang et al. (2019), **without using its 94-gene list as our input**.

## Result

**No Reactome pathway meets adjusted P < 0.05.** This holds after correcting within each list (1,612 terms) and after correcting over all four list-by-pathway searches (6,448 tests). There is therefore **no statistically supported Reactome pathway claim** from this specific intersection-based analysis. It does not rule out biological changes; it limits what these four prescreened gene lists establish with this database and test.

| Four-study gene list | Genes | Reactome pathways tested | Raw P < 0.05 | Within-list q < 0.05 | Across-all-tests q < 0.05 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed comparator, higher in lesions | 86 | 1,612 | 23 | 0 | 0 |
| Mixed comparator, lower in lesions | 45 | 1,612 | 8 | 0 | 0 |
| Patient eutopic comparator, higher in lesions | 74 | 1,612 | 20 | 0 | 0 |
| Patient eutopic comparator, lower in lesions | 19 | 1,612 | 16 | 0 | 0 |

The smallest raw P across the four lists is 0.001166 (patient-eutopic, higher; formation of the dystrophin-glycoprotein complex); its within-list and across-all-tests adjusted P-values are **both 1.000**. Several raw-P terms have just one or two contributing genes. They should not be described as discoveries.

## Descriptive themes to examine, not validated enrichments

| Pathway | Mixed comparator, higher: overlap and raw P | Patient eutopic, higher: overlap and raw P | Across-all-tests q |
| --- | --- | --- | --- |
| Extracellular matrix organization | 7 genes; 0.003759: ACTA2, CTSG, ICAM2, ITGA7, LAMA4, LTBP2, SGCA | 5 genes; 0.02842: ACTA2, CTSG, DMD, ITGA7, SGCA | 1.000 in both |
| Muscle contraction | 5 genes; 0.009273: ACTA2, ATP2A3, DES, MYH11, PLN | 5 genes; 0.004947: ACTA2, DES, DMD, MYH11, PLN | 1.000 in both |
| Phase I functionalization of compounds | 4 genes; 0.003798: ADH1B, FMO1, FMO2, PTGIS | 4 genes; 0.002201: the same four genes | 1.000 in both |
| Regulation of complement cascade | 3 genes; 0.002962: C7, CFH, CFP | 2 genes; 0.02555: C7, CFH | 1.000 in both |

These examples illustrate what lies behind low **unadjusted** pathway P-values. Some overlap with themes discussed in the paper, but the data here do not justify affirming its pathway claims. The patient-eutopic comparator changes which genes contribute, even where the pathway label is shared. Reactome pathways also reuse genes and sit in a hierarchy, so repeated names do not constitute independent evidence.

## Reproducibility and caveats

- Input: downloaded human Reactome `ReactomePathways.gmt.zip`, member modified 2026-10-19; SHA-256 `6056fcd95dc8f09740c8bb64c2765bea1386ce91b9b19cd10bcd45d30451805c`. Original official source: `https://reactome.org/download/current/ReactomePathways.gmt.zip`. The saved archive is required because `current` can change.
- The fixed, measured and HGNC-mapped background has **11,301** genes. Each Reactome pathway was intersected with this background; all 1,612 human pathways with 10–500 mapped genes were tested, including those with zero overlap. One-sided hypergeometric P-values were corrected by Benjamini–Hochberg separately within each gene list and across all four lists. See `REACTOME_ANALYSIS_PLAN.md` (written before inspecting any overlaps), `run_reactome_enrichment.py`, and `reactome_enrichment_full.json` for all 6,448 results and their constituent genes.
- The gene lists use nominal expression P < 0.05 and |logFC| > 1 in each study; the patient-eutopic GSE25628 analysis has **zero** probes significant at adjusted P < 0.05. GSE12768 uses pooled tissue, and the two GSE25628 comparator choices are related, not independent confirmation. Gene-set enrichment does not establish causal mechanisms or diagnostic biomarkers.
- GO enrichment and any protein interaction/network analysis have **not** yet been run. The next appropriate step is a separately versioned GO analysis or a preplanned complementary approach using the full ranked expression data, with honest control of multiple testing and cohort differences. Avoid changing the Reactome size window or testing only these raw-P terms to manufacture significance.
