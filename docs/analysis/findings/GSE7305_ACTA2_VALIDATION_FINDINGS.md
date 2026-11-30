# ACTA2 in an independent, matched ovarian-endometriosis cohort

28 October 2026. **Main finding:** the fixed ACTA2 signal is higher in the lesion than in the same patient's endometrium in **all ten GSE7305 pairs**. The exact one-sided paired sign-flip P is **1/1,024 = 0.0009766**. This is evidence that an **individual lesion-associated ACTA2 expression difference recurs in an unused cohort**, addressing the same biological question as Zhang et al. (2019). It does **not** validate the nine-gene muscle pattern, demonstrate muscle contraction, establish within-cell regulation, or establish causality.

## What was fixed before seeing ACTA2 values

`GSE7305_ACTA2_LOCKED_ANALYSIS_PLAN.md` was **saved before running the test**. The pre-analysis audit confirmed 10 exact source-ID patient pairs and three unambiguous human GPL570 probes with current HGNC ACTA2 / Entrez 59. The original uploaded 54,675-probe matrix contains only finite, positive values (approximately 5–22,012). The primary analysis log2-transformed the deposited intensities, took the within-array median of **all three** prespecified ACTA2 probes (`200974_at`, `215787_at`, `243140_at`), then calculated lesion minus own endometrium per patient. All 10 pairs were included; one-sided P was computed by all 2^10 independent within-pair label flips and checked through a separate subset-sum enumeration. No expression-dependent probe/patient choice or model change was made.

| Fixed analysis | Mean paired log2 difference | Geometric ratio 2^(mean difference) | Positive pairs | One-sided exact paired P |
| --- | ---: | ---: | ---: | ---: |
| **Primary:** log2 deposited intensities; all-three-probe median | **+1.8729** | **3.66** | **10/10** | **0.0009766** |
| **Prespecified sensitivity:** subtract each array's median log2 signal over all 54,675 probes | **+1.8890** | **3.70** | **10/10** | **0.0009766** |

The descriptive 95% paired t interval for the **primary mean log2 difference** is **+1.371 to +2.375**; the planned exact sign-flip P, not the t interval, determines the primary directional claim. These ratios describe normalized microarray signal, not a calibrated protein change.

## How consistent are the probes?

| Fixed ACTA2 probe | Mean paired log2 difference (primary) | Positive pairs | One-sided exact P (descriptive probe check) |
| --- | ---: | ---: | ---: |
| `200974_at` | +1.7924 | 10/10 | 0.0009766 |
| `215787_at` | +0.1678 | 7/10 | 0.1055 |
| `243140_at` | +1.8729 | 10/10 | 0.0009766 |

**A consequential detail:** `243140_at` has the middle expression value of the three probes **on every one of the 20 arrays**, so the predeclared three-probe median is numerically *identical to that one probe*. `200974_at` shows a comparable positive result independently; `215787_at` is directionally positive on average but much weaker and does not meet a nominal individual-probe P < 0.05. The gene-level result should therefore be read as **two concordant strong probes and one weaker probe**, not three independent positive gene tests. These are probes measured on the **same ten people**, not extra biological replicates. The primary composite was not altered after this check.

## Per-patient primary differences

| Source ID | Lesion − own endometrium, log2 |
| --- | ---: |
| 01-M | +2.3341 |
| 02-M | +0.7859 |
| 04-M | +2.1942 |
| 05-M | +1.5677 |
| 06-M | +1.5587 |
| 02-G | +0.7368 |
| 03-G | +2.2198 |
| 05-G | +2.3644 |
| 06-G | +2.8985 |
| 08-G | +2.0688 |

## How this changes our project's conclusion

The 2019 paper lists ACTA2 higher in lesions; our original four-study intersections also place ACTA2 higher, and the separate GSE37837 analysis found it higher in **15/18** pairs with a **secondary** nine-gene BH q = **0.0213**. The newly tested GSE7305 patients were in **none of those earlier cohorts**. Their 10/10 paired result substantially strengthens the **individual ACTA2 lesion-associated expression finding**, while the earlier nine-gene group's primary GSE37837 test still **did not validate**. GSE7305 has only ten patients and bulk tissue, so more ACTA2-positive smooth-muscle or vascular cells could produce an increased bulk signal without any within-cell increase. An independent single-cell dataset can address that *distinct* interpretation question, if exact patient, site and cell-type labels are auditable.

**Metadata limitation:** uploaded GEO sample records label **8 follicular/2 luteal** pairs, but Hever et al. (2007) report **2 follicular/8 luteal**. Our ten paired source IDs are exact; we make **no phase-stratified claim**. The GPL570 annotation is dated 2014, later than the original study; all three accepted probes have current approved symbol and Entrez mapping, and none was selected for a favorable effect.

Reproduce the result with `run_gse7305_acta2_locked_test.py` and the two uploaded GEO inputs. `GSE7305_ACTA2_locked_result.json` contains file hashes, all patient and probe effects, both processing versions, exact test counts, sample medians and descriptive statistics. The result is an **individual expression replication**, not proof that ACTA2 causes endometriosis or a biomarker ready for use.
