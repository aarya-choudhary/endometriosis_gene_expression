# GSE179640 eligibility audit for explaining the ovarian lesion ACTA2 bulk signal

**Decision, 28 October 2026: no-go as a definitive composition-versus-within-cell test.** This is an audit of the study design and measurement modality. We have not accessed its ACTA2 expression measurements or tested a cell-composition effect.

## Question and comparator

Our independent GSE7305 test found higher *bulk* ACTA2 signal in 10 of 10 ovarian lesions than in each patient's eutopic endometrium (mean paired log2 difference 1.873; predeclared one-sided exact sign-flip P = 0.000977). The next question is whether a greater share of ACTA2-producing cells contributes to that increase, compared with higher expression within comparable cells. A directly relevant follow-up requires ovarian lesions and eutopic endometrium, preferably paired by patient, with trustworthy recovery of ACTA2-producing cells. RNA/cell recovery in dissociated tissue may differ from cell fractions in intact tissue.

## What GSE179640 actually contains

The [GEO series record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179640) describes 31 single-cell biopsies including **four ovarian ectopic** and **nine eutopic** biopsies (among other locations and controls). The four ovarian scRNA-seq lesions are from patients 7, 9, 10 and 11. The named single-cell inventory identifies only **two patient-matched ovarian/eutopic pairs**:

| Patient | Ovarian single-cell sample | Matching eutopic single-cell sample | Paired? |
| --- | --- | --- | --- |
| 7 | [GSM6102552](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6102552) | [GSM6102554](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6102554) | Yes |
| 9 | [GSM6102556](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6102556) | [GSM6102560](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6102560) | Yes |
| 10 | [GSM6595261](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6595261) | No patient-10 eutopic single-cell sample listed | No |
| 11 | [GSM6102562](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6102562) | No patient-11 eutopic single-cell sample listed | No |

The named sample inventory is the basis for these matches; the series-wide total of nine eutopic biopsies must not be interpreted as nine ovarian-matched controls. Even if both paired patients changed in the same direction, a one-sided exact paired sign test with two independent patients could not yield P below 0.25. Extra cells within a patient cannot increase that independent sample count.

The [published study](https://www.nature.com/articles/s41556-022-00961-5) says that transcripts associated with **muscle cells** were found exclusively in bulk sequencing relative to their single-cell pseudobulk comparison (Extended Data Fig. 1e). This does not prove all ACTA2-positive cell populations are absent; it does establish a specific risk of under-capturing a population needed to answer our question. The authors also examined tissue with imaging mass cytometry, but an adequately matched, quantitative ovarian ACTA2 cell-fraction measurement has not been verified in this audit.

The GEO sample records describe oral-contraceptive treatment for participants. This cohort and GSE7305 may differ in treatment, lesion sampling, and platform; differences cannot be attributed to one factor without further evidence. Bulk and single-cell RNA-seq are present for only some tissues and are not interchangeable independent patient replicates. The authors' [published correction](https://www.nature.com/articles/s41556-022-01023-6) repaired swapped **bulk** tissue labels for E10 and E15 in Supplementary Table 2; use the corrected metadata if subsequently examining bulk samples.

## Decision and next bounded step

Do **not** use GSE179640's four ovarian lesions or its thousands of individual cells to make a definitive claim that composition explains the GSE7305 increase. An exploratory anatomical description would be possible if clearly labelled, but would not answer our paired mechanism question. No ACTA2 measurement was inspected during this audit.

Next, assess the independent [GSE213216](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213216), which reports eight endometriomas and ten eutopic biopsies, for patient-level ovarian/eutopic pairing, capture of smooth-muscle and mural cells, availability of raw counts and cell annotations, and any paired tissue-section measurements. These sample counts do not establish the number of independent matched pairs. **Audit first, then lock a test before reading its ACTA2 effects.** If suitable quantitative tissue composition measurements are unavailable, we should report the composition mechanism as unresolved and propose matched ACTA2/other-marker immunostaining or spatial profiling as the required experiment.

## Scope

This design audit cannot show that composition does or does not contribute to the bulk increase. The ACTA2 bulk result remains a replicated expression association, not evidence of a causal process or a validated nine-gene muscle program.
