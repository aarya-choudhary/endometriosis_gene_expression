# ACTA2 cell-source step: evidence and data-access decision

**11 November 2026 · Source-constrained evidence audit, not a new cell-level expression analysis.**

## Biological question

Our GSE7305 matched bulk-array analysis found higher ACTA2 in all ten ovarian lesions than in each patient's uterine eutopic endometrium (mean lesion-minus-eutopic +1.8729 log2; one-sided exact paired P = 0.0009765625). The previously locked, secondary CNN1/TAGLN/MYLK contractile score rose in nine of ten matched lesions (mean +1.5669 log2; exploratory exact P = 0.001953125). The new question is **which cell populations can account for ACTA2 transcripts in the relevant tissues**. This is distinct from measuring how much of the bulk difference is caused by a change in population size.

## What we actually checked

1. Rechecked the two existing ovarian single-cell eligibility audits: [GSE179640](GSE179640_COMPOSITION_ELIGIBILITY_AUDIT.md) and [GSE213216](GSE213216_COMPOSITION_ELIGIBILITY_AUDIT.md), including their patient-matching limits (two and one ovarian/eutopic pair respectively).
2. Inspected the supplied project workspace and project Library for a GSE213216/GSE179640 cell-by-gene count matrix plus patient, tissue and cell-type metadata; none was among the project files. This is an inventory finding, not evidence that the data do not exist publicly.
3. Checked the [Fonseca et al. primary publication and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10950360/) and the [authors' data page](https://lawrenson-lab.github.io/AtlasEndometriosis/). The authors link processed Seurat objects through a Box share; this environment could not access that share, so no matrix was downloaded or analyzed here. Their GitHub `rds` path is a symbolic link to another location rather than a deposited RDS object.

## What the atlas establishes and what it does not

The primary publication annotated **18,314 smooth-muscle cells across all filtered tissue classes combined**, without establishing that number in matched ovarian/eutopic specimens. Its annotation method explicitly recognizes ACTA2 in smooth-muscle cells and ACTA2 coexpressed with fibroblast markers in **activated fibroblast/mesenchymal cells**. Separately it describes three EPCAM-negative, weak KRT10/ACTA2 coexpressing clusters; their contribution to our ovarian ACTA2 difference is unknown. Thus **smooth-muscle and ACTA2-positive fibroblast-like/mesenchymal populations are literature-supported candidate sources**, while other ACTA2-positive states cannot be excluded. These are observations in a *different cohort*, not measurements of the original ten GSE7305 pairs. Source: [Fonseca et al., Nat Genet 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10950360/), Results and cell-annotation Methods.

**Circularity warning:** The published atlas used ACTA2 in assigning some smooth-muscle versus mesenchymal labels. Merely reporting ACTA2 in an ACTA2-defined cluster would provide weak independent confirmation of cell identity. Any follow-up should classify populations using combinations of independently measured markers, then test ACTA2 within those populations; inspect whether the published labels change when ACTA2 is omitted from the identity check.

The atlas's 18,314/total-cell percentage is **not** the fraction of ACTA2 RNA attributable to smooth muscle, the fraction of smooth muscle in an intact ovarian lesion, or a patient-level ovarian/eutopic comparison. No single-cell ACTA2 prevalence, within-population effect, or cell-type RNA contribution was calculated in this step.

## Concrete cell-level analysis if the processed object becomes accessible

**Gate A — inputs:** Obtain a count matrix with gene symbols or IDs, each cell's sample/patient ID, tissue site and cell annotation, plus the authors' sample mapping. Check ACTA2 is detectable in the assay and inspect counts per cell class **within each relevant ovarian and eutopic sample** before examining effects. Verify sample-to-patient mapping; GSE213216 has one ovarian/eutopic matched patient only.

**Gate B — independent cell identity:** For each sample, summarize smooth-muscle candidates using jointly expressed contractile markers (for example CNN1, TAGLN, MYH11), fibroblast-like candidates using stromal markers (for example COL1A1, DCN, PDGFRA), and mural/perivascular candidates using a combination of vessel-associated markers (for example RGS5, PDGFRB). These genes are contextual markers and not perfectly specific. Keep endothelial and epithelial populations as comparators. Mark as unclassified populations that cannot be separated without ACTA2.

**Gate C — descriptive ACTA2 results:** For every independently supported cell class and each **patient/sample**, report eligible cell counts, fraction of cells with detected ACTA2, average ACTA2 counts per cell with a stated normalization, and total ACTA2 UMIs captured per cell class. Display per-patient measurements before any pooled visualization. Evaluate dropout, sample depth and whether a few patients dominate. Total UMI share estimates transcript contribution *in the dissociated library*, not physical tissue fractions or calibrated tissue RNA mass.

**Gate D — inference boundary:** GSE213216's single matched patient cannot support a population-level paired effect or decomposition of the ten-patient GSE7305 result. GSE179640's two matched ovarian/eutopic patients are also insufficient for a robust patient-level test, and its paper notes under-recovery of muscle-associated transcripts in single-cell relative to bulk. Unpaired cell-type differences would be clearly labeled exploratory and confounded by differences between people and tissue locations. If adequate counts or patient labels are unavailable, report an **unresolved cell source**, not a negative biological result.

## Decision and next measurement

**Result:** The literature supports at least two plausible sources of ACTA2 RNA, but the available project files do not permit us to quantify their relative contributions or establish which accounts for the independent bulk increase. The next decisive experiment is matched ovarian lesion and eutopic tissue sections from multiple patients, quantifying (i) cells/area identified by independent lineage markers and (ii) ACTA2 RNA signal per identified cell, with tissue region and patient maintained. Tissue-level comparisons and within-cell comparisons would then be analyzed using **patients as independent replicates**. Existing cultured-cell and dissociated single-cell findings can prioritize markers; they cannot substitute for this paired intact-tissue measurement.

**Sources:** [Fonseca et al. primary publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC10950360/); [authors' data/code page](https://lawrenson-lab.github.io/AtlasEndometriosis/); [local eligibility audit for GSE213216](GSE213216_COMPOSITION_ELIGIBILITY_AUDIT.md); [local eligibility audit for GSE179640](GSE179640_COMPOSITION_ELIGIBILITY_AUDIT.md); [GSE7305 ACTA2 result](GSE7305_ACTA2_VALIDATION_FINDINGS.md); [GSE7305 locked contractile-panel result](GSE7305_CONTRACTILE_MARKER_FINDINGS.md).
