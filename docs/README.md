# Endometriosis lesion expression: reproducible analysis

This repository follows the biological question in [Zhang et al. (2019)](https://doi.org/10.1080/09513590.2019.1576609): **which expression differences recur in endometriosis lesions, and what biology might they suggest?** We reconstructed four microarray gene lists in **Part 1 (R)**, then tested the resulting patterns against the paper and in separate patient cohorts in **Part 2 (Python/Jupyter)**. The aim is to reproduce *our documented analysis* from the included files. Our sample choices and later statistical tests are explicit and do not claim to reproduce the paper's exact 94-gene list.

## Get the files into the right shape

Download or clone the repository, or extract `Endometriosis_GitHub_Reproduction_Package.zip` into **one project folder**. Do not place the notebook inside a second nested folder or rename `upload/`, `analysis/`, `docs/`, or `figures/`.

```text
endometriosis_project/
├── README.md
├── requirements.txt
├── Endometriosis_Reproducible_Analysis.ipynb
├── analysis/
│   ├── reconstruct_four_series_gene_lists.R
│   ├── run_go_enrichment.py
│   ├── run_reactome_enrichment.py
│   └── ... additional Python analyses and frozen gene-list inputs
├── upload/                 # original supplied GEO tables, processed matrices, platforms, HGNC and saved overlaps
├── docs/                   # reference paper, plans, evidence notes and full report
└── figures/                # supplied example figures; rerunning notebook creates figures again
```

Check the project folder *before* running anything: `upload/GSE12768.top.table.tsv`, `upload/hgnc_complete_set.txt`, `analysis/reconstruct_four_series_gene_lists.R`, and `docs/paper/Zhang_2019_Table1_94_genes.csv` should exist. The repository includes the processed microarray series matrices and full differential-expression tables used in our analysis; starting from raw CEL files and reproducing the authors' original preprocessing is **outside the scope of these scripts**. GEO accessions for the four discovery studies are [GSE12768](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12768), [GSE25628](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25628), [GSE5108](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5108), and [GSE11691](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE11691).

## Part 1 — reconstruct the four-study gene lists in R

**Purpose.** Microarrays report *probes*, which may carry old, missing, or ambiguous gene labels. To ask whether the *same genes* change across studies, we first need consistent gene names and lesion-minus-comparator directions. The R script applies the reported nominal probe screen (`P.Value < 0.05` and `abs(logFC) > 1`), maps probe annotations through platform files and the included HGNC approved-symbol table, sets aside unresolved labels and genes with opposing qualifying probes, and chooses the lowest-raw-`P.Value` representative probe per remaining gene. These are screening thresholds; a shared gene is **not automatically significant after multiple-testing correction**.

The script makes two special choices explicit:

- **GSE5108:** its processed matrix contains `-9999` sentinels and other nonpositive measurements. We mark them missing before log transformation, retain adequately measured probes, fit a lesion-versus-eutopic `limma` model, and map annotations through GEO2R/platform files and HGNC. The downloaded GEO2R probe table alone does not reproduce this local gene list.
- **GSE25628:** the deposition identifies **8 lesions, 8 patient eutopic tissues, and 6 healthy endometria**. Our main comparison uses all 14 nonlesion tissues; a second analysis uses only the 8 patient eutopic tissues. The paper states **7 versus 15** but does not identify which deposited lesion it omitted or how its comparator samples were assigned. The 8-versus-8 comparison here uses sample groups, **not a claimed patient-paired model**.

### Run on a Mac in RStudio

Open RStudio and set **Session → Set Working Directory → Choose Directory** to the folder containing this README. In the R console:

```r
getwd()
stopifnot(
  file.exists("analysis/reconstruct_four_series_gene_lists.R"),
  file.exists("upload/GSE12768.top.table.tsv"),
  file.exists("upload/hgnc_complete_set.txt")
)

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!requireNamespace("limma", quietly = TRUE))
  BiocManager::install("limma", ask = FALSE, update = FALSE)

source("analysis/reconstruct_four_series_gene_lists.R")
```

`limma` already installed? BiocManager may say the installed version is current; proceed. This run writes to `reconstructed_r/` and ends with:

```text
8/14 four-way overlap / up / down: 134, 86, 45
8/8 four-way overlap / up / down: 94, 74, 19
Checked regenerated overlap against saved export: four_series_primary_overlap_134.csv
Checked regenerated overlap against saved export: four_series_sensitivity_8v8_overlap_94.csv
SUCCESS: reconstructed R analysis matches documented counts and overlaps.
```

From a terminal in the project folder, the equivalent command is:

```bash
Rscript analysis/reconstruct_four_series_gene_lists.R . reconstructed_r
```

The four main approved-gene lists in `reconstructed_r/` should contain **2,612** (GSE12768), **928** (GSE25628 main comparison), **1,469** (GSE5108), and **1,171** (GSE11691) genes. The alternative GSE25628 8-versus-8 list contains **380**. The script also saves conflict and unresolved-probe CSVs, RDS checkpoints, and the two four-study overlap CSVs. Among the **134 shared gene names** in the main analysis, **86** are higher in all four studies, **45** lower, and **3** disagree in direction; the alternative comparison gives **94 names, 93 direction-consistent**. These are candidates for downstream biological questions, not a four-study FDR-significant set.

**Provenance.** We initially performed the mappings in an interactive R session. Those original per-study CSV/RDS files were not transferred into this repository. `reconstruct_four_series_gene_lists.R` is a subsequent consolidation of the recorded code and counts, **not a verbatim recovered console history**. The project owner ran the consolidated script in RStudio and obtained every expected checkpoint and both saved-export matches. It does not resolve the original paper's unspecified 7-versus-15 grouping.

## Part 2 — test and interpret the findings in the Jupyter notebook

**Purpose.** Part 1 supplies two explicitly defined four-study overlap exports. The notebook takes the **bundled copies** in `upload/four_series_primary_overlap_134.csv` and `upload/four_series_sensitivity_8v8_overlap_94.csv`, which Part 1 checks against its regenerated files. It then audits the original processed matrices and gene identities, compares our results with the 2019 paper, reruns functional enrichment, and tests candidate signals in **new matched patient cohorts**. The notebook does **not** silently invoke R or read `reconstructed_r/`; the R export checks are the handoff between parts.

Use **Python 3**, then install the listed dependencies in the environment running Jupyter:

```bash
python3 -m pip install -r requirements.txt
python3 -m jupyter lab
```

Open `Endometriosis_Reproducible_Analysis.ipynb` from the project folder, set the working directory to that same folder, and choose **Kernel → Restart Kernel and Run All Cells**. The first code cell sets `ROOT = Path.cwd()` and stops with a list of missing files if the current directory is wrong. Later cells call the Python scripts under `analysis/`, verify input SHA-256 hashes where specified, and regenerate JSON results and figures. Reruns overwrite the corresponding generated `analysis/*.json` and figure files; retain the supplied files if you want a before/after comparison.

### Google Colab option

Mount Drive and copy the entire extracted folder to the Colab runtime, or upload and extract the archive there. Then, **before the notebook's first code cell**, change into its project root:

```python
from google.colab import drive
drive.mount('/content/drive')
%cd /content/endometriosis_project
%pip install -q -r requirements.txt
```

If the extracted folder is on Drive instead, change `%cd` to its actual path. Check `Path.cwd()` and `Path('upload/GSE12768.top.table.tsv').exists()` before selecting **Runtime → Run all**. Keep the notebook, `docs/`, `analysis/`, `upload/`, and `figures/` together. A clean Colab runtime will regenerate notebook outputs from the included inputs; figures shown during the run are newly calculated, not fetched as screenshots from the package. The Python run does not require internet access once dependencies are installed.

### What the notebook runs, in order

| Notebook stage | Calculation and biological reason | Expected checkpoint |
| --- | --- | --- |
| Samples and probe screens | Audit deposited sample labels, the four nominal screens, and an independent Python mapping cross-check for three original gene lists. This establishes which tissue contrasts and probe signals feed Part 1. | GSE25628 contains 8 lesion, 8 patient eutopic, 6 healthy arrays. The local GSE5108 reanalysis and the downloaded GEO2R table give different probe counts. |
| Signed overlaps and paper audit | Check both saved R overlap exports by gene, effect sign, and probe `P.Value`; generate the flow chart, direction heatmap, and comparator-transition plot; compare named genes with the paper. | Main: 134 names, 131 concordant. Alternative: 94 names, 93 concordant. **82/94** paper genes agree in identity and direction with the main list, **49/94** with the alternative. The equal alternative and paper counts do not imply identical membership. |
| GO and Reactome | Test the signed higher/lower lists against the **11,301 uniquely measured, mappable genes**, with correction across the prespecified test families. This checks whether a biological term is enriched beyond what many tests would produce by chance. | **No term passes study-wide adjusted q < 0.05.** A contractile muscle fiber GO annotation containing nine genes is an exploratory candidate (full GO q = **0.05535**), not a confirmed pathway. |
| First independent patient cohort | Test the nine selected genes in **18 patient-matched lesion/eutopic pairs** ([GSE37837](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37837)); then inspect individual genes. | The prespecified nine-gene score rises in **10/18** pairs, exact one-sided **P = 0.07370**. ACTA2 alone rises in **15/18** as a secondary analysis; the failed group result is retained. |
| Second independent patient cohort | Apply the separately specified ACTA2 probe summary and exact paired test to **10 new patient pairs** ([GSE7305](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE7305)). Plot within-patient changes using separate assay scales for the two cohorts. | ACTA2 rises in **10/10** lesions, exact one-sided **P = 0.0009766**, mean paired log2 microarray-signal difference **+1.873**. Two probes agree strongly; one is weaker. |
| Secondary checks and scope | Rerun AGTR1, a later CNN1/TAGLN/MYLK marker score, and targeted **MYH11** in already used patients; examine what the available cell-level datasets can address. | MYH11's seven-probe median rises in **10/10 of the same GSE7305 pairs**, but one probe falls in all ten and several positive probes have possible cross-hybridization flags. This is post-selection context, not an independent MYH11 validation. Bulk RNA cannot assign ACTA2 to a cell source. |

**Conclusion.** The strongest independently specified individual result is increased **bulk ACTA2 RNA** in paired ovarian lesions, observed across two separate patient cohorts. Our nine-gene group did not pass its planned validation, and no GO/Reactome term survived study-wide correction. ACTA2's increase does not establish which cells produce the signal, whether the mechanism is fibrosis, or that ACTA2 drives lesion growth. MYH11 remains a secondary, probe-sensitive tissue observation.

## Files to cite and practical checks

- **Paper and comparison audit:** `docs/paper/Analysis of key candidate genes and pathways of endometriosis pathophysiology by a genomics-bioinformatics approach.pdf`, `docs/paper/ENDOMETRIOSIS_PAPER_REPRODUCIBILITY_LEDGER.md`.
- **Frozen plans and detailed results:** `docs/analysis/plans/`, `docs/analysis/findings/`, and `docs/report/Endometriosis_Full_Research_Analysis_Report.docx`.
- **Source and code:** `upload/` holds processed GEO data, platform annotations, HGNC and original saved overlaps; `analysis/` holds both languages' code and the reanalysis products. The notebook has 42 cells and includes checks that stop on missing inputs or unexpected results.
- **GitHub file size:** the included GPL570 platform annotation is about **76 MB**, below GitHub's 100 MB single-file limit but above its recommended 50 MB. Consider Git LFS when publishing the repository; keep the actual file bytes available because some scripts check input hashes.

If a check fails, confirm that the archive was extracted without a second nested project folder, that the working directory contains `upload/`, and that the bundled source bytes were not changed. Review the error before modifying input files or statistical thresholds. The documented R run and notebook establish **our reanalysis**, with different explicit choices where the 2019 paper does not provide enough information for exact computational replication.
