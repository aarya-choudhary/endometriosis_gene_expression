# Independent patient-cohort test of the lesion muscle gene pattern

28 October 2026. Independent holdout: GSE37837, 18 verified eutopic/ectopic pairs from 18 affected women with ovarian endometrioma, not used in the original four-study gene selection. We test **the same biological question** as the source paper using our own candidate pattern; this is not an attempt to reproduce its exact 94-gene list.

## Main finding: the nine-gene pattern does not validate as a group

The nine genes were locked **before inspecting their expression in this cohort**. Their GPL6480 annotation yielded 18 exact, uniquely assigned probes (one to five probes per gene), all with matching current HGNC/Entrez identifiers. We combined multiple probes by their within-sample median without selecting by expression direction or P-value. The deposited matrix contains negative values, so its normalized measurements were **not log transformed**. Array-wide medians varied from −3.11 to +0.56; the primary analysis subtracts each array's median over 41,000 non-control features *before* computing each patient-pair difference. The analysis plan, including an unmodified-data sensitivity check, was saved before viewing candidate gene effects.

| Preplanned analysis | Genes higher on average in lesions | Patients with positive nine-gene composite | Exact one-sided paired sign-flip P |
| --- | ---: | ---: | ---: |
| **Primary:** array median centered | 7/9 | 10/18 | **0.07370** |
| Sensitivity: deposited signals without extra centering | 6/9 | 9/18 | **0.29808** |

The test preserves correlation among the nine genes by flipping the whole gene vector within each patient pair for all **262,144** possible flip patterns. An independent enumeration reproduces both P-values. Neither analysis passes the prespecified **P < 0.05** criterion. Extra centering changes the global evidence materially, and the uncentered result is weaker. **We cannot claim independent validation of the nine-gene lesion pattern.**

## Gene-level effects in the independent cohort

The table reports lesion minus eutopic differences in **deposited normalized signal units**; these are not certified log2 fold changes. The adjusted P column corrects nine *secondary* two-sided paired t-tests within the primary, centered analysis. Secondary results do not override the failed primary group test.

| Gene (valid probes) | Centered mean difference | Pairs higher in lesion | BH-adjusted P among nine | Uncentered mean difference |
| --- | ---: | ---: | ---: | ---: |
| ACTA2 (1) | +2.51 | 15/18 | **0.0213** | +2.08 |
| DES (1) | +1.57 | 14/18 | 0.150 | +1.14 |
| DMD (5) | **−0.85** | 6/18 | 0.150 | **−1.28** |
| LDB3 (2) | +0.16 | 13/18 | 0.823 | −0.28 |
| MYH11 (2) | +1.49 | 12/18 | 0.150 | +1.06 |
| MYOM1 (2) | −0.11 | 9/18 | 0.823 | −0.54 |
| PDLIM3 (2) | +0.65 | 11/18 | 0.426 | +0.21 |
| PPP1R12B (2) | +0.57 | 9/18 | 0.426 | +0.14 |
| SYNM (1) | +0.50 | 12/18 | 0.426 | +0.07 |

**ACTA2** retains a positive effect in 15 of 18 pairs, with a secondary nine-gene BH-adjusted P = 0.0213 (0.0247 without extra centering). This is evidence for one candidate in this cohort, **not** validation of a nine-gene mechanism or biomarker. DMD's median across five approved probes moves in the **opposite** direction from discovery; four of five individual probes have negative average lesion differences. LDB3, MYOM1 and PPP1R12B also contain probes disagreeing in average direction. Probe and transcript heterogeneity need attention before claiming any gene-level mechanism.

## QC, design and interpretation

- The matrix has **41,093 features × 36 samples**, the supplied annotation has **41,108 unique platform IDs**, and 41,000 non-control platform IDs match matrix features. The 18 donor IDs and case/control labels were independently checked against the sample descriptions and titles. There are **13 proliferative** and five secretory-phase pairs, and **eight stage-3** and ten stage-4 cases. All nine candidate genes have complete data for 18 pairs. Phase/stage groups are too small for confirmatory subgroup claims; their per-patient scores and gene effects are available in `independent_nine_gene_validation_full.json`.
- The deposited data processing says median normalization, yet array-wide medians and paired offsets vary appreciably. The fixed centered primary and unchanged-data sensitivity give different P-values; reports must show **both**. These data alone cannot establish whether the difference is technical or biological. Exact gene probes, their raw average directions, all 18 patient differences, sample medians, per-gene P and q, source hashes, and pairing metadata are preserved in the JSON.
- This is bulk expression in ovarian endometrioma and eutopic endometrium. Different lesion sites, menstrual phases, cell composition or transcripts may alter cross-cohort effects. No cell-type measurements were provided that could distinguish more muscle-like cells from changes *within* existing cells.
- Our original four-study Reactome analysis found zero adjusted-significant terms; GO's muscle-related terms survived only correction within a GO category and not the prespecified study-wide adjustment (minimum q = 0.05535). Together with the independent group-test result, these findings **do not establish** the muscle/actin pathway as a robust endometriosis mechanism.

## Next decision

Report the independent failure of the **group signature**, retain ACTA2 as an individually supported **secondary candidate**, and investigate transcript/probe disagreement in DMD and other multi-probe genes before interpreting them biologically. Future pathway claims require independent tissue- or cell-type-resolved evidence or a separately specified approach to the original datasets; selecting a favorable gene or normalization after seeing this result would not rescue the original nine-gene hypothesis.
