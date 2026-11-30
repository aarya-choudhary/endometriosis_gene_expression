# Endometriosis analysis: start here

This archive contains the team's runnable reconstruction and the evidence behind
the report. **Keep the folders together.** The notebook and scripts expect to
start from this extracted root, alongside `upload/`, `analysis/`, `docs/`, and
`figures/`. You do not need to select the input files one by one.

## What to open

| Need | Open |
| --- | --- |
| Scientific conclusions and limits | `docs/report/Endometriosis_Full_Research_Analysis_Report.docx` |
| Execute and inspect the Python analysis | `Endometriosis_Reproducible_Analysis.ipynb` |
| Regenerate the four-study gene lists in R | `analysis/reconstruct_four_series_gene_lists.R` |
| See the paper and comparisons | `docs/paper/` |
| View final figures directly | `figures/` |
| Trace analysis decisions and cell-source audits | `docs/analysis/` |
| Read the detailed record of early interactive work | `docs/history/` |

## Run the analysis

1. Extract the entire archive. In Colab, set the current working directory to
   the extracted project root, then open `Endometriosis_Reproducible_Analysis.ipynb`
   and run its cells top to bottom (or Restart & Run All). Python requires numpy,
   pandas, scipy and matplotlib. The notebook invokes Python programs in
   `analysis/` and regenerates machine-readable results there and the four
   saved plots in `figures/`. It does not require internet access.
2. For the per-study reconstruction, use R with Bioconductor limma and run
   `source("analysis/reconstruct_four_series_gene_lists.R")` from the project
   root in RStudio. Alternatively, run
   `Rscript analysis/reconstruct_four_series_gene_lists.R . reconstructed_r`.
   The project owner successfully ran the script in RStudio on a Mac: all
   intermediate assertions and both overlap comparisons passed. The R code
   reconstructs the early interactive workflow; it is not a recovered copy
   of the original R console history.

## What is preserved and why

- `upload/`: original series matrices, platform and HGNC annotations, GEO2R
  probe tables, GO/Reactome resources and the two original signed-overlap CSVs.
  These inputs are used across different scripts; keep all of them for full
  end-to-end reruns. The paper PDF is in `docs/paper/` and is a reference,
  not a computational input.
- `analysis/`: executable R/Python code, small gene-set inputs, two locked
  plans checked directly by Python, and generated JSON outputs after a run.
- `docs/`: full report, paper checks, frozen analysis plans, subsequent
  findings and the historical project log. These explain what was planned,
  tested, rejected and retained; they are not additional datasets.
- `figures/`: generated images included for easy viewing and recreated by the
  notebook and figure scripts. They are outputs, not extra evidence.

The paper's GSE25628 7-versus-15 grouping is not recoverable from the deposited
sample metadata. Our primary 8-lesion/14-mixed comparison shares 134 genes
across four studies (131 agree in direction); the patient-eutopic 8-versus-8
comparison shares 94 (93 agree). The nine-gene set failed its independent
group-level test. ACTA2 alone increased in all ten patient-matched GSE7305
pairs under the locked gene test. MYH11 is a later secondary result with an
opposing probe. Bulk arrays cannot establish which cell population produces
the ACTA2 signal. Consult the full report for exact tests and references.

For space-constrained sharing, `figures/` and most of `docs/` can be omitted
from a *separate runnable-only copy*, but keep this complete archival package
intact. Never remove `upload/` selectively without checking each script.
