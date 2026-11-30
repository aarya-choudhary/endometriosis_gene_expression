# Endometriosis pathway inputs — 28 October 2026

These inputs answer the Zhang et al. biological question using **our** four-study analysis. They are exploratory inputs for new pathway enrichment, not the paper's published 94-gene input and not an independently validated signature. No pathway P-values or protein network have been generated yet.

## Frozen input sets

| Comparison | Higher in lesions | Lower in lesions | Source |
| --- | ---: | ---: | --- |
| GSE25628: eight lesions vs 14 mixed non-lesion samples | 86 | 45 | `primary_higher_genes.txt`, `primary_lower_genes.txt` |
| GSE25628: eight lesions vs eight patient eutopic samples | 74 | 19 | `patient_eutopic_higher_genes.txt`, `patient_eutopic_lower_genes.txt` |

The inputs were read from the uploaded `four_series_primary_overlap_134.csv` and `four_series_sensitivity_8v8_overlap_94.csv`. All four representative probe rows per gene were checked for finite logFC, raw P < 0.05 and |logFC| > 1, and the stated direction was recalculated from four signs. Conflicting-direction rows (three in the primary, one in the sensitivity comparison) were excluded from the direction-specific inputs. The previously frozen 88-gene list was independently verified as the common direction-consistent subset. These screens use *nominal* P-values; **no** GSE25628 eight-versus-eight probe reaches adjusted P < 0.05.

## Background and mapping audit

`four_series_measured_gene_background.txt` contains **11,301** approved HGNC symbols that have at least one unambiguously mapped, testable probe in **all four** analyses. The script `audit_pathway_inputs.py` builds it afresh from the four downloaded full GEO2R result tables, the original GSE5108 matrix, GPL7304, GPL2895, GPL11329, and the supplied HGNC complete set. For GSE5108, a probe is testable if at least eight positive readings are present in **each** 11-sample group, the rule used in our local differential-expression analysis. For GSE25628, the 8-versus-8 reanalysis tested the same 22,277 probes as its full GEO2R table; that result was verified earlier in R. Source symbols are mapped to current approved names, accepting unique HGNC previous/alias matches; GSE12768 probes with disagreeing platform and unambiguous RefSeq assignments are excluded. GSE5108 uses the original GEO2R symbol where available, then the GPL2895 RefSeq assignment, then the uniquely joined GPL11329 CodeLink annotation. Every selected gene belongs to the background, and **every selected representative probe** maps back to its expected approved gene using these rules.

The background approximates the set eligible for *measurement and unambiguous assignment*. It does not reproduce every downstream significance-dependent exclusion (for example, removal of genes whose significant probes disagree in direction). Those exclusions cannot be decided for nonsignificant genes in an independent, selection-neutral way. The platform's measurable background is substantially preferable to all human genes as an enrichment denominator. Current and historical alias mapping can change; keep this HGNC file and the diagnostic counts with results.

## Next analysis gate

Obtain release-identified human Gene Ontology and Reactome gene-to-term sets. Intersect each set with this same 11,301-gene background, choose and state a minimum/maximum mapped term size, test each of the four direction-specific lists with a one-sided hypergeometric overrepresentation test, and apply Benjamini–Hochberg correction within each prespecified term family and list. Report term genes, observed counts, universe, mapped term sizes, number of tested terms, raw and adjusted P, and source release. Compare the mixed and patient-eutopic results; do not report a theme as established if it depends on a comparator choice or does not survive appropriate correction. A successful enrichment will still be hypothesis-generating because the gene lists came from nominal-P screens and GSE12768 uses pooled tissue.

Rebuild diagnostic and lists with `python3 audit_pathway_inputs.py` from this directory; `pathway_background_diagnostic.json` records counts, mapping conflicts, and representative-probe audits. Original deposited files belong in the parent `upload/` directory and are not included in this portable inputs bundle.
