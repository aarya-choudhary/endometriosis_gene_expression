# GSE213216 eligibility audit: explaining the ovarian lesion bulk ACTA2 increase

**Decision (28 October 2026): no-go for a patient-matched composition-versus-within-cell test.** This audit used the authors' sample manifest and published methods and did not inspect cell-level ACTA2 expression, differential expression, or direction of any ACTA2 effect.

## The intended test

The question is whether the ACTA2 increase in the independent GSE7305 ten-patient **ovarian lesion versus same-patient eutopic endometrium** bulk analysis could reflect a larger share of ACTA2-producing cells, greater ACTA2 expression within a comparable cell population, or both. The unit of replication must be a patient; cell counts are technical observations within a patient. The strongest observational test would have multiple matched ovarian lesion/eutopic samples and measure both intact-tissue cell fractions and cell-type expression, with possible sampling and dissociation bias explicitly addressed. Even that would not prove a causal mechanism.

## Sample audit

The [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213216) describes **8 endometrioma specimens** and **10 eutopic endometrium specimens**. We counted patient IDs in the authors' publicly supplied [49-row GEO/patient/class table](https://raw.githubusercontent.com/lawrenson-lab/AtlasEndometriosis/main/GEO_id_patient_class.csv), which corresponds to the 49 samples retained for the paper's single-cell analyses. The eight ovarian specimens originate from **seven distinct people**:

| Patient | Endometrioma sample ID(s) | Same-patient eutopic sample? |
| --- | --- | --- |
| 1 | GSM6574509 | No |
| 2 | GSM6634272 and GSM6634273, bilateral | No |
| 7 | GSM6574516 | No |
| 8 | GSM6574519 | No |
| 9 | GSM6574525 | No |
| 11 | [GSM6574533](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6574533) | **Yes: [GSM6574534](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6574534)** |
| 19 | GSM6574546 | No |

**There is exactly one patient-matched endometrioma/eutopic pair (patient 11)** in this analyzed manifest. Both GEO records independently confirm patient 11 and their respective tissues. Bilateral lesions from patient 2 are two specimens but only one person and do not create an independent match. An unpaired comparison of seven ovarian-lesion patients with eutopic samples from other patients could be exploratory, but cannot isolate the paired bulk question from between-person differences.

### Metadata check

The author manifest associates `GSM6634272` with `Sample2`, left ovarian cyst and `GSM6634273` with `Sample3`, right ovarian cyst. The corresponding [GEO GSM6634272](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6634272) and [GEO GSM6634273](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6634273) records **reverse these sample numbers and left/right annotations**. Their patient ID (2) and endometrioma class agree. Do not use the left/right assignment for patient 2 without reconciling source files; this disagreement does not change the count of independent patients or matched pairs.

## Can it measure relevant cells?

The [primary study](https://www.nature.com/articles/s41588-022-01254-1) reports about **18,314 smooth-muscle cells across all its filtered tissues** and distinguishes smooth-muscle cells from activated fibroblasts using ACTA2 plus other markers. This supports the *presence* of a relevant annotated population in the study, but does not establish adequate counts in the **one matched pair**. ACTA2 itself was used in cell-type assignment: a test of whether ACTA2 is elevated *within* ACTA2-defined clusters risks circular selection. Independent markers and patient-specific cell-count checks would be necessary even for an exploratory analysis. The authors provide [code and processed object links](https://lawrenson-lab.github.io/AtlasEndometriosis/) and the [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6574533) describes processed data; we have not downloaded counts or verified annotation files in this design audit. The primary paper describes limited spatial profiling of two endometriosis tissues, but we have not verified matched quantitative ACTA2 staining or comparable intact-tissue cell fractions for the ovarian/eutopic pair.

## Decision and contribution to the project

GSE213216 offers a richer atlas of candidate ACTA2-producing cell types than GSE179640. It still cannot provide a reproducible, patient-matched explanation of the **ten-patient** GSE7305 bulk ACTA2 increase: only one matched ovarian/eutopic patient is present. No statistical patient-level paired effect can be estimated from a single pair; treating thousands of cells as independent replicates would give invalid confidence. An unpaired comparison may generate biological hypotheses, but its result would be explicitly descriptive and confounded by patient and tissue differences, and cell fractions in a dissociated suspension need not match fractions in intact tissue.

The question of *why* bulk ACTA2 is elevated therefore remains unresolved. The next useful dataset search should prioritize **multiple ovarian/eutopic patient pairs with tissue-section cell counting or spatial marker measurements** alongside single-cell or bulk gene expression. A predefined quantitative design would count ACTA2-positive smooth-muscle, perivascular and myofibroblast populations using independent lineage markers, compare patient-level abundance and ACTA2 signal per population, and check whether these can account for the bulk direction. Do not claim that a cell-composition mechanism is demonstrated until suitable data are found and tested.

## Sources and audit boundary

- [GEO GSE213216 series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213216) and [authors' machine-readable 49-sample manifest](https://raw.githubusercontent.com/lawrenson-lab/AtlasEndometriosis/main/GEO_id_patient_class.csv).
- [Patient 11 ovarian](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6574533) and [eutopic](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6574534) primary sample records.
- [Fonseca and colleagues, primary publication](https://www.nature.com/articles/s41588-022-01254-1), for cell annotation and available measurements.

No GSE213216 gene effects were calculated; all conclusions here concern cohort design and suitability for answering our specified question.
