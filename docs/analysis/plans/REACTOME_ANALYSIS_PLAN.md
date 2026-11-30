# Reactome overrepresentation analysis plan

Locked before computing any gene-to-pathway overlap on 28 October 2026.

## Fixed inputs

- Human Reactome `ReactomePathways.gmt` from the uploaded `ReactomePathways.gmt.zip`, SHA-256 `6056fcd95dc8f09740c8bb64c2765bea1386ce91b9b19cd10bcd45d30451805c`; embedded ZIP member timestamp 2026-10-19 18:46:22, available at `https://reactome.org/download/current/ReactomePathways.gmt.zip` on analysis day. Keep a copy, since `current` changes.
- Universe: the frozen `four_series_measured_gene_background.txt`, 11,301 approved human genes measured, testable and unambiguously mapped in all four studies.
- Four non-overlapping-within-contrast gene lists: mixed comparator 86 higher / 45 lower; patient eutopic comparator 74 higher / 19 lower. A gene may appear in both contrasts; those contrasts are a sensitivity comparison, not independent experiments.

## Rules decided before inspecting pathway overlaps

1. Parse GMT as name, stable pathway ID, gene symbols. Require `R-HSA-` (human), deduplicate genes within each pathway, intersect with the universe, and retain all pathways with **10–500** mapped background genes, inclusive. All 2,874 archived pathways use `R-HSA-`; 1,612 pass this size filter; the remaining 1,236 have fewer than 10 and 26 more than 500 mapped genes. All retained pathways are tested whether or not a submitted list has any overlap. Do not select pathways by their result or by agreement with the paper.
2. For each of the four lists and each retained pathway, run a one-sided overrepresentation hypergeometric test: background N = 11,301, gene-list n, pathway size K measured in the background, observed overlap k; P = Pr[X >= k] with X distributed Hypergeometric(N, K, n). Genes not in the background never enter N, K or n. Report P = 1 for k = 0.
3. Apply Benjamini–Hochberg independently across all 1,612 pathways for **each list**, and additionally across all **6,448** pathway-by-list tests to control the overall search. The across-all-tests q-value is the primary threshold (q < 0.05); within-list q-values aid comparison. Include both raw and adjusted results, not only significant terms.
4. Report contributing gene symbols, percentages, and both comparator results for each named biological theme. Reactome pathways are hierarchically overlapping; several significant rows sharing the same genes are not separate mechanisms. Do not infer causal roles, clinical biomarkers, or independent replication from enrichment alone. Stratified lists were generated with nominal DEG screens, the GSE25628 patient-eutopic analysis has zero FDR-significant probes, and GSE12768 is pooled.

## Inputs requiring audit after the run

The GMT contains a few non-HGNC labels; intersection with the approved-symbol universe excludes those automatically. We will check whether mapped Reactome genes include any pathway-specific alias ambiguity before interpretation and show the genes supporting each reported term. Reactome disease and infection pathways remain in the tested family; potentially surprising terms are interpreted from their actual overlapping genes rather than from their names alone.
