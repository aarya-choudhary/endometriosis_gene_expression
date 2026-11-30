# Search for a matched ovarian lesion dataset that can explain the bulk ACTA2 increase

**Decision (28 October 2026): a four-pair candidate exists, but no freely downloadable processed matrix or matched ovarian/eutopic spatial comparison was verified. The question remains open.** This source-screening step used cohort descriptions, patient tables and repository access notices. It did not calculate or inspect ACTA2 effects in any new dataset.

## Why we searched

In the existing GSE7305 bulk microarray cohort, ACTA2 was higher in all ten ovarian lesions than in the same patients' eutopic endometrium (mean paired log2 difference 1.873; predeclared exact one-sided P = 0.000977). Bulk RNA cannot tell whether the difference represents more ACTA2-producing cells, higher ACTA2 within particular cells, or both. The earlier GSE179640 and GSE213216 single-cell audits identified only two and one matched ovarian/eutopic patients, respectively.

## Best same-site candidate: Liu et al., *Cell Genomics* (2025)

The primary paper's [clinical Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11770218/) describes 8 ovarian endometriomas and 13 eutopic endometria from 17 patients. Intersecting patient IDs in the two tissue groups yields **exactly four distinct ovarian/eutopic pairs**, with menstrual phase matching within each pair:

| Patient | Eutopic specimen | Ovarian endometrioma | Cycle phase (both) |
| --- | --- | --- | --- |
| p3 | Sample 3 | Sample 20 | Proliferative |
| p5 | Sample 5 | Sample 14 | Proliferative |
| p6 | Sample 6 | Sample 15 | Proliferative |
| p13 | Sample 13 | Sample 19 | Secretory |

The study describes no hormonal treatment in the three months before surgery and explicitly recorded phase. The other four ovarian lesions do not gain a matched eutopic comparator by comparing to another person's endometrium. Four independent pairs are more informative than the previously audited cohorts, though even four concordant pairs cannot achieve a one-sided exact sign-test P below 0.0625. Treat any paired cell-type findings as small-cohort exploratory evidence and report each patient separately.

**Access and modality:** [HRA006275](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA006275) lists raw single-cell sequencing data as *open access*. The integrated 21-sample processed matrix [OMIX007675](https://ngdc.cncb.ac.cn/omix/release/OMIX007675) and three ovarian spatial matrices [OMIX007676](https://ngdc.cncb.ac.cn/omix/release/OMIX007676) are labelled *controlled access*; the repository currently says the files cannot be downloaded. The primary paper says the integrated data are available upon request. Consequently, a processed-data analysis cannot yet be scheduled as if download were assured. Raw reprocessing is a separate substantial undertaking; we have not inspected file sizes and per-sample raw availability or processed the sequencing data.

The paper's spatial data are from **three ovarian lesions**, without an established corresponding eutopic spatial section for each. Histology and immunofluorescence map lesion architecture, but the published methods do not supply a verified patient-level paired count of ACTA2-positive cells and ACTA2 per cell in intact tissue. Spatial spots may contain multiple cells. This cohort can potentially inform cell identity and tissue structure; it cannot by itself yield the strong paired quantitative attribution our original question would require. Dissociation can distort cell fractions, especially for fibromuscular tissue.

## Other sources checked

| Source | What is useful | Limitation for our ovarian composition question |
| --- | --- | --- |
| [Gong et al., *Journal of Translational Medicine* (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11167823/) | Reports ovarian lesion and eutopic human tissues (both n=9), tissue immunofluorescence with α-SMA, and ACTA2 assays in primary lesion/eutopic stromal cells. This offers **published evidence compatible with expression within a cell population**, not merely a bulk signal. | We did not verify availability of per-patient raw image quantification, cell counts, or tissue α-SMA intensity data that would partition composition from expression. Cultured stromal-cell measurements cannot quantify intact-tissue cell fractions or validate our GSE7305 patients. |
| [GSE263897](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263897) | Five patient-matched lesion/eutopic spatial profiles with tissue regions. | Lesions are **superficial peritoneal**, not ovarian; the stromal segmentation explicitly excludes ACTA2-positive regions. Not an ovarian ACTA2 composition test. |
| [GSE247695](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247695) | Four patient-matched lesion/eutopic single-cell profiles with available matrices. | Lesions are **peritoneal**. A difference there cannot directly explain a finding in ovarian endometriomas. |
| [Qi et al., *Nature Communications* (2025)](https://www.nature.com/articles/s41467-025-66706-8) | Single-cell and spatial profiles include ovarian endometrioma and ovarian cortex. | Comparator is **ovarian cortex**, not patient-matched uterine eutopic endometrium; only three endometriomas in its single-cell atlas. |

## What the search means for our project

We found **a better matched ovarian single-cell design (four pairs)** and **published tissue and isolated-cell observations involving α-SMA**, so the mechanism is scientifically plausible and tractable. We did **not** find a ready-to-analyze dataset that quantifies both cell abundance and ACTA2 per cell in enough intact, paired ovarian/eutopic tissues to say what fraction of our bulk increase is explained by composition. This is a meaningful boundary, not a negative biological result.

The next bounded analytical step should stay within the ten *already available* matched GSE7305 bulk arrays: predefine a small set of independent smooth-muscle, perivascular and myofibroblast marker probes (excluding ACTA2 and prior handpicked overlapping genes from its abundance proxy), audit annotation/probe specificity **before** viewing their lesion effects, and then ask whether the marker pattern generally changes across the ten pairs. Such a result would test whether the **bulk signal is compatible with more fibromuscular RNA**, but cannot separate changes in cell counts from changes in cell state. In parallel, access to Liu et al.'s processed data could be sought if a targeted within-cell follow-up is justified. The decisive experiment would quantify lineage-marked cells and ACTA2 intensity per cell on matched ovarian and eutopic tissue sections from multiple patients.

**Boundary:** No new ACTA2 expression test, cell fraction estimate or causal mechanism was established by this source screen.
