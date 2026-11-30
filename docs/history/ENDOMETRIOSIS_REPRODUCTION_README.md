# Endometriosis lesion biology: project summary and analysis log

Status (11 November 2026): **four-study and paper reproducibility analyses complete; ACTA2 is individually supported in two paired cohorts; secondary GSE7305 three-gene and post-selection MYH11 checks are positive in the same ten patients, with a consequential MYH11 probe conflict; the original nine-gene group, study-wide adjusted pathway claims and targeted AGTR1 paired check remain unsupported**. The reconstructed early R pipeline still requires end-to-end R execution. Start with `ENDOMETRIOSIS_SCIENTIFIC_INTERPRETATION.md` for the short evidence-balanced explanation; the detailed audit trail follows below.

**Latest targeted MYH11 check (11 November 2026).** Following the completed ACTA2, three-gene, and cell-source audits, the team requested MYH11 in the *same* ten GSE7305 patients. We saved `analysis/GSE7305_MYH11_TARGETED_PLAN.md` after inspecting only HGNC/GPL570 probe identities, before reading MYH11 effects. The prespecified median of **all seven** unambiguously annotated probes is higher in **10/10** ovarian lesions (mean paired **+2.0636 log2**, exact one-sided sign-flip **P = 0.0009766**); array-median-centered sensitivity is **10/10**, **+2.0797**, same P. **Six probes rise in every pair; one standard probe `228134_at` falls in every pair.** Five rising probes have `_x_at` suffixes and possible cross-hybridization. The fixed two-standard-`_at` median also rises in 10/10 because its positive probe outweighs the negative; it does not represent two agreeing probes. The former unused GSE7305 cohort was already used for ACTA2, so the MYH11 P is **post-selection exploratory**, not a second independent validation or project-wide-adjusted evidence. MYH11's separate GSE37837 result was 12/18 higher with secondary within-nine BH q = 0.150; the nine-gene group still fails. Patient and probe outputs, source hashes, runnable code and the exact contrasting probes are in `analysis/GSE7305_MYH11_TARGETED_FINDINGS.md`, `analysis/GSE7305_MYH11_TARGETED_RESULT.json`, and `analysis/run_gse7305_myh11_targeted_check.py`.

**Latest synthesis and GSE7305 secondary follow-up (28 October 2026).** After completing the independent ten-patient ACTA2 test, we saved `analysis/GSE7305_CONTRACTILE_MARKER_LOCKED_PLAN.md` before examining any selected marker expression and tested a three-gene contractile score using CNN1, TAGLN and MYLK, excluding ACTA2 and all previously selected nine-gene members. The panel was **selected after seeing ACTA2 in the same cohort**: its exact one-sided P is nominal and secondary at project level, not a new independent validation. The fixed score was higher in **9/10 lesion/eutopic pairs**, mean paired log2 difference **+1.5669**, exact P **0.001953** (2/1,024), with array-centering sensitivity **+1.5830**, **9/10**, exact P **0.001953**. TAGLN's three probes all rose across all ten pairs; MYLK's gene-level mean was positive but modest, with heterogeneous probes. Prespecified descriptive perivascular markers RGS5, PDGFRB and MCAM were directionally higher; stromal/ECM markers diverged (DCN higher, COL1A1 and FAP lower). This supports an accompanying **bulk contractile-transcript pattern**, not actual increased muscle-cell counts or a uniformly higher fibroblast/ECM program. The independent GSE37837 nine-gene pattern still failed its primary test. We separately audited cell-resolved cohorts GSE179640 (**2** patient-matched ovarian/eutopic pairs) and GSE213216 (**1** pair); a later published cohort has **4** such pairs, but integrated processed/spatial matrices are currently restricted and matched eutopic spatial sections were not verified. None resolves the bulk ACTA2 composition-versus-within-cell distinction. Findings, per-patient/probe results and executable code: `analysis/GSE7305_CONTRACTILE_MARKER_FINDINGS.md`, `analysis/GSE7305_CONTRACTILE_MARKER_RESULT.json`, `analysis/run_gse7305_contractile_marker_test.py`; the overall interpretation and limits are in `ENDOMETRIOSIS_SCIENTIFIC_INTERPRETATION.md`.

**New ACTA2 independent-patient result (28 October 2026).** The project owner supplied the GSE7305 processed Series Matrix and GPL570 annotation. Before examining ACTA2 values, we verified ten distinct lesion/own-endometrium patient pairs from the deposited `E-`/`N-` source identifiers, 54,675 exactly matching unique matrix and platform probes, all positive/finite matrix entries and three exact current-HGNC/Entrez ACTA2 probes (`200974_at`, `215787_at`, `243140_at`). `GSE7305_ACTA2_ELIGIBILITY_AUDIT.md` preserves the mapping, metadata and source hashes. The original study describes **2 follicular/8 luteal** pairs, while the uploaded metadata say **8 follicular/2 luteal**; this remains unresolved and no phase subgroup was tested. `analysis/GSE7305_ACTA2_LOCKED_ANALYSIS_PLAN.md` was saved before inspecting gene expression: log2 positive deposited RMA-like intensities; median of all three probes within each array; lesion minus own eutopic across all ten patient pairs; exact one-sided sign flip over 1,024 flips; sensitivity subtracting each array's all-probe log2 median. The primary signal is **higher in 10/10 patients**, mean log2 paired difference **+1.8729**, descriptive signal ratio **3.66**, exact one-sided P **0.0009766**; centered sensitivity **+1.8890**, 10/10, P **0.0009766**. The fixed median equals `243140_at` on **all 20 arrays**, so it is numerically one probe's signal; `200974_at` independently rises in 10/10 pairs (+1.7924 mean log2), while `215787_at` is weaker (+0.1678; 7/10). The primary rule was not changed for this discrepancy. In combination with GSE37837's **15/18** positive ACTA2 pairs (secondary nine-gene BH q **0.0213**), this supports **ACTA2 as an individual lesion-associated bulk-tissue expression finding across two separate paired cohorts**. It does **not** overturn the failed primary GSE37837 nine-gene composite (P **0.0737** centered; **0.2981** unchanged), establish muscle contraction or show that ACTA2 is increased within a cell type. Full GSE7305 evidence and executable code are in `analysis/GSE7305_ACTA2_VALIDATION_FINDINGS.md`, `analysis/GSE7305_ACTA2_locked_result.json` and `analysis/run_gse7305_acta2_locked_test.py`. The later cell-composition audits and their eligibility limits are summarized immediately above.

**Source recovery and AGTR1 follow-up (28 October 2026).** Inspected the original [GSE25628 GEO design](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25628) and searched for original paper supplements or accession lists. The deposited record explicitly describes eight ectopic, eight patient eutopic and six healthy samples; no original accession-level rule explaining the paper's 7/15 split was recovered. The publisher's article page was inaccessible to the search tool, so the existence of additional author materials is **not ruled out**. Crucially, two authors of the 2019 paper published a [2020 AGTR1/NF-κB follow-up](https://pmc.ncbi.nlm.nih.gov/articles/PMC7444343/) on 17 ovarian-endometrioma cases and 21 unrelated controls, with higher lesion AGTR1 in tissue and effects of AGTR1-related interventions in cultured stromal cells. This adds published biological evidence for a *specific* candidate, but it is neither an exact reproduction of the paper's 94 genes nor proof of an in-vivo lesion mechanism. Because AGTR1 was selected as a new target after the original nine-gene holdout result, we wrote `analysis/AGTR1_TARGETED_HOLDOUT_PLAN.md` **before inspecting its expression** and analyzed both exact, uniquely assigned GPL6480 probes in the *previously used* GSE37837 cohort. The 18 matched patients show **9/18 lesions higher**, exact one-sided P **0.49062** under the primary array-centered analysis, **0.72181** without extra centering; the two probes disagree in mean direction after centering. This is a **secondary, project-level post-selection check**, not a fresh holdout or an adjusted-confirmatory negative result. It gives no support for a consistent lesion-versus-own-eutopic AGTR1 increase in these patients. The reason for the 2020 between-person and our paired-cohort difference is unresolved; sample comparators, site and cell composition could matter. Details and all patient and probe effects: `analysis/AGTR1_TARGETED_CHECK_FINDINGS.md`, `analysis/agtr1_targeted_check_full.json`, `analysis/run_agtr1_targeted_check.py`.

**Current project direction (28 October 2026).** We are answering the paper's original question of which lesion-associated gene changes recur and what biology they plausibly suggest. The new `ENDOMETRIOSIS_PROJECT_DECISION_AND_ANALYSIS_PLAN.md` fixes the analysis route; `ENDOMETRIOSIS_PAPER_REPRODUCIBILITY_LEDGER.md` compares paper-reported counts, original sample groups and auditable local results; `ENDOMETRIOSIS_BIOLOGICAL_CLAIMS_EVIDENCE.md` compares the paper's muscle, adhesion/matrix and inflammatory/angiogenic interpretations with our four-study and independent evidence, now including the AGTR1 follow-up above. The paper's GSE25628 7-lesion/15-comparator sample assignment cannot be recovered from its stated methods: deposited titles identify 8 lesions, 8 patient eutopic and 6 healthy samples. The 8/14 complete-deposit comparison is our declared *approximation* of the paper's study; 8/8 is a patient-eutopic sensitivity analysis. **We will not choose an exclusion or new threshold to produce the paper's 94 genes.** The 8/14 four-series overlap matches 82 of its printed 94 genes in direction; the 8/8 overlap matches 49. Current adjusted pathway analyses have no study-wide discovery. ACTA2 has independent individual secondary support, but the nine-gene group failed its locked independent test and the subsequent AGTR1 paired check showed no positive signal. These results belong in the project conclusion together.

**Independent cohort result (28 October 2026).** The owner supplied the GSE37837 GPL6480 expression matrix and platform annotation. The nine GO muscle-related candidate genes were frozen, the 18 subject-linked lesion/eutopic pairs verified, and all 18 mapped candidate probes checked against current HGNC and Entrez identifiers **before examining their effects**. Because the deposited matrix includes negative values and large differences between array medians, the prespecified primary processing subtracted each array's median over 41,000 non-control probes; a separate sensitivity used the unchanged deposited values. The exact one-sided 2^18 patient-pair sign-flip test of the nine-gene composite returned **P = 0.07370** after centering and **P = 0.29808** without extra centering: **the group signature did not validate** at the predeclared P < 0.05 threshold. Seven of nine genes have positive mean centered effects; DMD and MYOM1 are negative. ACTA2 is positive in 15/18 pairs with an *individual, secondary* BH-adjusted P = 0.0213 among nine genes, and remains positive without extra centering; it does not rescue the failed group test. DMD's five platform probes largely disagree with its positive discovery direction, and other multi-probe genes disagree among probes. Cohort phase, site and tissue-composition differences remain plausible explanations, not established causes. `Endometriosis_Independent_Nine_Gene_Validation.zip` contains the locked plan, original source files, reproducible code, all patient-pair and probe data, a plain-language findings report, and the previous GO/paired-audit context. Retain both versions of the analysis and do not lower the primary threshold or cherry-pick supporting probes.

**Nine-gene patient-pair audit (28 October 2026).** The nine genes contributing to the patient-eutopic GO contractile-muscle-fiber annotation were fixed before inspecting within-patient pair differences. Eight of nine also occur in the mixed-comparator four-way list; DMD enters only with the patient-eutopic GSE25628 comparator. Recomputed original-matrix logFC for every fixed probe in the patient-paired GSE5108 (11 pairs) and GSE11691 (nine pairs) studies; all match the saved group logFC to within 0.0002. In GSE5108, **eight of nine** genes show higher lesion signal in at least 10 of 11 usable pairs (DES 10/10); **SYNM 7/11** is less consistent. In GSE11691, all nine are higher in at least seven of nine pairs. The source files, frozen audit plan, code, patient sign counts, per-probe statistics and interpretation are in `Endometriosis_Muscle_Genes_Paired_Audit.zip`. These genes were selected using the same studies, so paired tests are **descriptive and cannot validate the signature**. GSE12768 is pooled, GSE25628 deposited titles do not establish donor pairing, and available GSE25628 adjusted-P rows refer to the **8-versus-14 mixed** analysis, not the 8-versus-8 comparison. Bulk tissue cannot distinguish cell-type proportions from gene regulation within a cell. The next discriminating step is a prospective independent patient-level validation with site and tissue-composition metadata where available, or a separately planned full-ranked discovery analysis; neither changes the original biological question.

**Gene Ontology result (28 October 2026).** The owner supplied matched July 2026 human GO annotation and ontology files. A frozen plan mapped human UniProt GAF rows to current HGNC genes, excluded negative/ambiguous annotations, propagated `is_a`/`part_of` GO ancestry, restricted the same 11,301-gene measured background to genes annotated in each GO category, and tested all 10–500-gene terms separately for four lists and three categories. **No GO term passes the prespecified BH correction across all 26,348 tests** (best study-wide adjusted P = **0.05535**). Under the separately reported *within-list-and-category* correction, **12 terms** pass: ten related cellular-component muscle/actin terms and one muscle molecular-function term in the patient-eutopic higher-in-lesion list, plus one kidney-development-labeled epithelial differentiation term in the mixed-comparator lower list. Those 12 are neither independent mechanisms nor study-wide discoveries. The patient-eutopic contractile-muscle-fiber term is supported by ACTA2, DES, DMD, LDB3, MYH11, MYOM1, PDLIM3, PPP1R12B and SYNM (category q = 0.00286, global q = 0.05535); the mixed comparator contains eight of these nine, category q = 0.0716. The mixed-lower term (CD24, PAX8, PRKX) does not persist in the patient-eutopic lower list. The complete GO release files, frozen rules, code, gene evidence, and all per-term P and adjusted P values are in `Endometriosis_GO_Analysis_Results.zip`. This is compatible with a *hypothesis* involving muscle/actin-associated lesion expression, but tissue composition and other explanations remain possible; original GSE25628 8/8 probes lack FDR significance. Reactome also had no adjusted-significant terms. Report both null study-wide tests and narrower GO-category evidence without changing thresholds after observing results.

**Reactome result (28 October 2026).** The owner supplied Reactome's human GMT archive, embedded member timestamp 19 October 2026. Before inspecting pathway overlaps, the team locked a 10–500 measured-gene term size window, one-sided hypergeometric test against the 11,301-gene background, and Benjamini–Hochberg correction within each of four gene lists and across their 6,448 total pathway-by-list tests. There are 1,612 eligible human pathways. **None reaches adjusted P < 0.05**, whether corrected by list or across all four lists. Some descriptive raw-P patterns involve extracellular matrix organization, muscle contraction, phase I compound functionalization, and complement, but all across-all-tests adjusted P-values for the examples are 1.000. Thus this specific analysis **does not support a statistically established Reactome pathway conclusion**; do not interpret raw-P pathway names as discoveries or change the test family after viewing the results. `Endometriosis_Reactome_Analysis_Results.zip` includes the original GMT archive, frozen plan, complete 6,448-result JSON with overlap genes and adjusted P-values, full inputs, code, and a plain-language findings report. GO enrichment has since been completed and is summarized immediately above; network analysis remains unrun. A separately planned ranked-data analysis could address complementary evidence without reinterpreting the Reactome null result as significance.

**Pathway-input checkpoint (28 October 2026).** Audited both saved four-series overlap exports against all representative probe signs and the raw-P/fold-change rules. The direction-specific lists are 86 higher/45 lower for the mixed comparator and 74 higher/19 lower for the patient-eutopic comparator; all 88 cross-comparator candidates exactly equal their consistent shared subset. Reconstructed a common **11,301-gene measured and uniquely mapped background** using all four full test tables, the GSE5108 original matrix and its eight-valid-samples-per-group rule, three platform annotations, and the supplied HGNC reference. All 224 selected list entries (131 + 93, counting genes that occur in both analyses twice) and all saved representative probes pass the background and mapping audit. `Endometriosis_Pathway_Inputs_and_Audit.zip` contains the four text gene lists, background, original overlap CSVs, rebuild script, audit counts and method notes. This is a selection-eligible measurement background, not a claim of independent biological replication; source mapping choices and HGNC version must be retained. **At this input checkpoint, no pathway P-values had been calculated.** The Reactome analysis above was completed later from a release-dated archive.

## Project at a glance (28 October 2026)

**Research question.** Which gene-expression changes recur in endometriosis lesions across studies, and what biological functions, pathways, and candidate genes might help explain lesion development and survival? This is the question behind Zhang et al. (2019). We use its approach as a starting point but report our own results, even when they differ from its published gene list. Gene-expression associations and network connections do not establish that a gene causes endometriosis.

**Work completed.** We reviewed the paper and four original GEO datasets (GSE12768, GSE25628, GSE5108, GSE11691), checked sample identities and the lesion-minus-comparator direction, reconstructed differential-expression results, audited probe-to-gene mapping and conflicting probes, and built gene-level lists. We corrected a GSE5108 omission related to nonpositive measurements. In GSE25628, we analyzed both eight lesions versus 14 mixed non-lesion samples (eight patient eutopic plus six healthy controls) and eight lesions versus eight patient eutopic samples. We compared our gene lists with the paper's printed 94 genes and checked its GO and pathway tables for transcription and interpretation issues. The existing overlap exports and audit files preserve the evidence for individual genes. **Our Reactome and GO enrichment analyses are complete; neither has a term that meets its prespecified study-wide adjusted-P threshold. Protein interaction analysis has not been run.**

| Analysis | Our results | How to read them |
| --- | --- | --- |
| Four datasets, GSE25628 8 vs 14 mixed comparator | 131 genes changing in the same direction: 86 higher and 45 lower in lesions; three additional shared genes have conflicting directions | Exploratory overlap under raw `P.Value < 0.05` and `abs(logFC) > 1`, after conservative gene mapping |
| Four datasets, GSE25628 8 vs 8 patient eutopic comparator | 93 direction-consistent genes: 74 higher and 19 lower; one additional shared gene has conflicting directions | A biologically different comparator and an important sensitivity analysis |
| Both GSE25628 comparisons | 88 genes retain the same direction across the four datasets and both comparator definitions: 70 higher and 18 lower | A descriptive subset, **not** an independently validated or four-study FDR-significant signature |

**Key limits.** The paper reports 94 shared genes, but its GSE25628 split (seven lesions versus 15 controls) cannot be unambiguously reconstructed from the deposited sample labels. Our sensitivity analysis also happens to have 94 shared genes *before* excluding the discordant one; its gene identities are substantially different from the paper's. GSE12768 uses pooled tissue, and the GSE25628 eight-versus-eight analysis has **zero** genes with adjusted `P < 0.05` (smallest adjusted P: 0.1291507). Therefore, a raw-P intersection is useful for generating hypotheses, but it cannot by itself establish a reliable disease mechanism or diagnostic biomarkers. The paper's pathway table has entries whose gene lists or stated directions cannot be reconciled with its printed 94-gene table without additional explanation; we will not assume those entries are independently verified.

**Next work, in order.**

1. **Completed:** froze the two direction-consistent lists (131 for mixed comparator; 93 for patient eutopic comparator) and built the audited 11,301-gene common measured background, keeping higher and lower calls separate.
2. **Reactome and GO completed:** neither analysis produces a study-wide adjusted-significant pathway or GO term. GO has category-specific muscle/actin annotations in the patient-eutopic higher list, which do not survive the overall 26,348-test correction. Report all denominators and which genes support the descriptive patterns; do not force agreement with the paper or retroactively change filters.
3. **Paper-to-data ledger and claim-by-claim biological assessment completed:** retain the printed 94-gene input as the article's output and label our 8/14 and 8/8 results as declared approximations. Recover original accession-level grouping, historical settings and annotation only if genuinely available; do not tune an exclusion to the published gene count. No protein-interaction analysis has been run; a new network analysis is not evidence that previously nonsignificant pathways were confirmed.
4. **Completed for the nine-gene muscle candidate pattern:** the independent GSE37837 paired-cohort group test did not meet its prespecified P < 0.05 threshold under either signal-processing rule. The earlier 88-gene exploratory list was **not** analyzed as a separate holdout test; this cohort is no longer untouched for further hypothesis selection. Continue the same lesion-biology question without presenting the nine-gene signature as validated.

**Current closeout:** present the completed pathway, nine-gene, ACTA2, three-gene and MYH11 findings together, explicitly distinguishing the prespecified new-cohort ACTA2 test from the exploratory same-cohort MYH11 check and disclosing `228134_at`. The rebuilt Python notebook and final report trace these claims; the reconstructed early R pipeline has not yet been run end to end under R. A future independent MYH11 test or matched cell-resolved measurement would strengthen a separate biological claim, but is not part of the completed bulk-expression result. Historical checkpoints and once-proposed next steps lower in this README are preserved for provenance; this paragraph and the opening status supersede them.

## 1. Research question and source

Investigate the biological functions and candidate pathways associated with recurrent endometriosis lesion expression changes, following the research purpose of Zhang et al. (2019), *Analysis of key candidate genes and pathways of endometriosis pathophysiology by a genomics-bioinformatics approach*. The paper reports 94 genes shared across all four series (53 higher and 41 lower in endometriosis lesions). It states an unadjusted **p < 0.05** and **absolute log2 fold change > 1** cutoff. Its reported per-series DEG counts, in the order below, are 2,654; 2,281; 1,758; and 1,257. These are the paper's findings, **not our own results**. Our gene lists and biological interpretation may legitimately differ.

The paper describes GEO2R and a "classical t test." Today's GEO2R output contains limma moderated t statistics; the exact original software settings and gene annotation are not provided. We will compare transparently rather than force a match.

**Direct source audit (2026-10-28):** the complete seven-page paper PDF was inspected directly only after the long probe and overlap workflow. An identical copy had already been present in the workspace uploads; overlooking it and asking the owner to attach another copy was an assistant error. Table 1 on printed page 577 lists the full 94 genes, 53 up and 41 down; the transcription in `Zhang_2019_Table1_94_genes.csv` was checked against the PDF's text and page rendering in the exact printed order. The CSV preserves source labels and separately identifies the comparison names WISP2 → CCN5 and VE-CADHERIN → CDH5. The Table 1 list should have been read before the project was guided through the long probe and overlap workflow. Earlier reasoning relied on a prior summary of the paper and must not be represented as a direct paper audit. The four-series DE results and provenance checks remain useful but are not an exact reproduction of the article.

The source comparison immediately flags direction problems requiring a per-gene audit: Table 1 calls PLA2G5 upregulated, while our GSE11691 representative is negative; Table 1 calls CELSR1 and HPGD downregulated, while our GSE11691 representatives are positive. Table 1 calls EPB41L4B downregulated, while our GSE12768 qualifying probes have opposing signs and the gene was set aside in our primary list. The paper's discussion calls MME upregulated even though Table 1 lists it as downregulated. Do not interpret matching a 94-gene *count* as reproducing gene identities or directions; compare Table 1 against the saved overlap CSVs when their bytes become available.

**Direct membership comparison completed:** the owner attached the two four-series overlap CSVs. Validated the primary file at 134 unique genes (86 higher, 45 lower, 3 discordant), the 8/8 sensitivity file at 94 unique genes (74 higher, 19 lower, 1 discordant), and the transcribed paper Table 1 at 94 unique names (53 up, 41 down). Compared by approved gene, using explicit WISP2 → CCN5 and VE-CADHERIN → CDH5 normalization. Among the paper's 94 names, the 8/14 primary overlap has **82 matching the paper's direction**, **three present but discordant across datasets** (PLA2G5, CELSR1, HPGD), and **nine absent from its four-way overlap** (SLC15A3, NID2, SLCO2B1, MAST4, EPB41L4B, SFN, KIF18A, RANBP17, CRISP3). Its 134 rows also include **49 genes not in paper Table 1**. For the 8/8 sensitivity overlap, **49** paper genes match direction, **one** is discordant (PLA2G5), **44** are absent from its four-way overlap, and **44** sensitivity genes are not in paper Table 1. All five direction-consistent genes newly entering the 8/8 overlap (CHL1, DMD, EN2, FAM107A, ITGBL1) are absent from the paper's list. Thus the two 94-gene totals share only **50 gene identities** (49 direction matches plus discordant PLA2G5). No paper gene present in either overlap has a consistently opposite four-series direction; absence from an overlap does not prove absence from every constituent dataset. The 148-row union audit `Zhang_2019_paper_vs_two_overlap_gene_audit.csv` preserves the paper list and both analyses' status, representative probe IDs, logFC, and raw P-values for individual investigation.

**Focused inspection of the nine missing paper genes, using the downloaded full GEO2R tables:** eight (SLC15A3, NID2, SLCO2B1, MAST4, SFN, KIF18A, RANBP17, CRISP3) have source gene labels in GSE25628 but **no probe passes both the raw-p and |logFC| cutoffs** in the verified 8-lesion/14-mixed comparison. The ninth, EPB41L4B, has one qualifying GSE25628 probe in the paper's down direction; our primary GSE12768 gene list excludes it because its three qualifying mapped probes have both positive and negative logFC. The GSE11691 table has paper-direction qualifying probes for all nine; the downloaded GSE5108 GEO2R table has paper-direction qualifying probes for eight, with CRISP3 absent from GEO2R but recovered in the separately documented local GSE5108 reanalysis. These focused results use literal source gene labels, with a conservative reading of slash-separated labels; the saved per-dataset gene-level lists remain the authoritative inclusion rules. They strongly prioritize the unexplained GSE25628 7/15 sample assignment and the GSE12768 EPB41L4B probe disagreement as reproduction blockers.

**Decision after source audit (updated 28 October 2026):** the original GSE25628 study's public dataset description explicitly identifies 8 ectopic, 8 eutopic patient, and 6 healthy donor samples (also confirmed by the local series matrix), whereas Zhang et al. state 7 lesion and 15 comparator samples without accession IDs or an exclusion rule. Do not invent the seventh lesion or search arbitrary exclusions until a 94-gene match is obtained; that would bias the result. Preserve the verified 8/14 mixed comparison and the biologically distinct 8/8 comparison as a sensitivity analysis. Our immediate downstream analysis uses **our own** direction-consistent 131- and 93-gene lists to investigate endometriosis biology; the paper's Table 1 list and reported terms are comparison material, not the required input or target answer. The 8/8 result has no GSE25628 probes with adjusted P < 0.05.

**Downstream source-table audit (2026-10-28):** before launching a current pathway enrichment, extracted and visually inspected the 21 rows in the paper's Table 3 (18 Reactome IDs and three KEGG pathways), checking each listed pathway gene against Table 1's 94 names and stated directions. The 21-row file `Zhang_2019_Table3_pathway_integrity_audit.csv` preserves the printed term, direction, p-value, count, gene list, and comparison flags. **Seventeen of 21 rows** contain at least one gene absent from Table 1 or listed in the opposite direction; **six rows** include genes absent from Table 1 (four distinct names: CLDN15, PLA2G2A, PLA2G4C, PLA2R1); **12 rows** include one or more genes that Table 1 lists in the opposite direction (eight distinct names: ICAM2, ITGA7, ITGB8, LTBP2, LTC4S, MME, PLA2G5, SLC15A2). These categories overlap; all 21 reported Count values equal their printed gene-list lengths. Examples: the Up proton/oligopeptide transporter term lists SLC15A2, which Table 1 labels Down; the Down lipoxin term lists LTC4S, which Table 1 labels Up; a four-gene phospholipid-remodeling term lists three names absent from Table 1. This does not prove the enrichment calculation was wrong: Table 3 may list broader pathway membership or use a different input, but the paper does not explain how its stated 94-gene input produces these printed membership and direction claims. **Do not promise numerical reproduction of Table 3 from Table 1 alone.** A separate historical-method comparison could use the published 94-gene input; our next biological analysis uses our own gene lists. Do not claim current-database p-values are the published p-values.

The paper's Table 2 was independently transcribed into `Zhang_2019_Table2_reported_GO_terms.csv`: **27 reported GO terms**, 22 in the Up section and five in the Down section, preserving its printed IDs, custom group labels, descriptions, counts, and raw p-values. At the source-table audit checkpoint, no current DAVID, Reactome, KEGG, BioCyc, or STRING analysis had yet been run. The later Reactome and GO results and their limitations are recorded at the top of this README. The execution environment could not submit to the external enrichment services; the owner subsequently supplied an official GMT archive for the local Reactome calculation. Keep it distinct from the paper's historical P-values.

## Independent validation: earlier plan and completed nine-gene test

The primary scientific question remains which lesion-associated changes and pathways recur across the four studies. The following historical plan was drafted before the owner uploaded GSE37837; the **completed nine-gene test and its negative group-level result are documented at the top of this README**. That nine-gene plan used the GO-selected muscle candidates and was separately frozen before examining their expression in GSE37837. The historical 88-gene list below was not run as an independent test. The 8-lesion/14-mixed comparator includes six healthy controls and therefore tests a different contrast; the 8-versus-8 eutopic-only analysis has zero genes with adjusted P < 0.05 (minimum 0.1291507). The four-series overlap used unadjusted p screens, and GSE12768 uses pooled material. Neither overlap should be labeled a validated biomarker signature.

**Freeze before independent validation:** `cross_comparator_88_exploratory_candidates.csv` contains 88 approved genes with identical lesion-direction calls across all four original datasets and **both** GSE25628 definitions: 70 higher and 18 lower. Forty-nine also match the direction in Zhang et al. Table 1; 39 are additional to the paper. The file records the original probe, fold change and raw P from GSE12768, GSE5108, GSE11691, and both GSE25628 comparisons. These descriptive screens are correlated and selected on the discovery data; do not attach a new meta-analysis p-value to this intersection alone.

**Prospective holdout candidate: GSE37837** (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37837). Its GEO record describes 18 autologous ectopic/eutopic pairs from 18 women with ovarian endometrioma, 13 pairs collected in proliferative and five in secretory menstrual phase, using Agilent GPL6480. It was not among the four discovery series. The GEO record exposes a 36-sample Series Matrix and separate platform annotation, so preflight the exact accessions, pair IDs, phase, signal scale, missing values, and platform ID before fitting. Pair by verified subject ID, not merely adjacent columns. Analyze lesion-minus-eutopic as a paired contrast; do not blindly log values when the deposited measurements can be nonpositive. Map probes to current approved HGNC genes with documented rules, keep ambiguous annotations separate, and define the gene collapse **before inspecting validation significance** (e.g. a fixed probe selected using expression/annotation quality, with a multi-probe direction sensitivity analysis). Keep the 88-gene list frozen; no discovery on this cohort before testing its direction.

**Predeclared validation outcomes:** report number of 88 candidates measurable and unambiguously mapped; for each, paired effect direction and magnitude, raw P and BH-adjusted P across the prespecified mappable candidate set. Summarize the number and fraction agreeing in direction. Assess global direction concordance with patient-pair label-flip permutations that preserve gene correlations (the exact permutation count/seed documented before reading outcomes). Also report per-gene results with the BH denominator stated. Use the 13 proliferative pairs as a phase sensitivity check, and describe the five secretory pairs separately because they have limited power. If gene-level evidence or global concordance is weak, report that directly; do not proceed to hub-gene claims based solely on unvalidated intersections. If validated signals exist, run pathway enrichment on a fixed validated set with the background of genes measurable and mappable on the holdout platform, BH correction across tested terms, and database versions recorded. Current database results should be compared with, not substituted for, the paper's 2019 tables.

## 2. Dataset inventory and design checks

| Series | Original platform | Paper comparison | Observations and caution |
| --- | --- | --- | --- |
| GSE12768 | GPL7304 | 2 lesion vs 2 eutopic | Samples involve pooled tissue / technical replication. The platform uses accession-based IDs rather than directly usable gene symbols. |
| GSE25628 | GPL571 | Paper says 7 lesion vs 15 comparison | GEO descriptions show 8 ectopic, 8 eutopic, and 6 healthy samples. The paper's 7/15 split could not be reconstructed unambiguously from the deposit; confirm selection before claiming a close reproduction. |
| GSE5108 | GPL2895 | 11 lesion vs 11 eutopic | 22 columns alternate eutopic/lesion; original measurements contain nonpositive values and `-9999` sentinels. |
| GSE11691 | GPL96 | 9 lesion vs 9 eutopic | Compare with lesion as the test group. |

Files gathered by the project owner:

- The original paper PDF; four `GSE*_series_matrix.txt.gz` files, downloaded from GEO.
- Four full `GSE*.top.table.tsv` files, downloaded with **Download full table** in GEO2R after group definitions. A failed initial GSE25628 attempt returned `Wrong #of group names`; group definitions were corrected and the later analysis produced a table.
- `GPL2895.txt`, the **platform-only** GEO text file (not the roughly 1.6 GB family SOFT archive). Its numerical `ID` matches GSE5108 probe IDs; `PROBE_NAME` is the CodeLink probe name; `GB_LIST` provides sequence accessions.
- `GPL11329.txt`, another CodeLink platform-only annotation. Its numerical `ID` is **different**; join `GeneName` to GPL2895 `PROBE_NAME` only after checking that the name identifies a single probe. `Gene_Symbol` supplies some additional labels.
- `hgnc_complete_set.txt` from HGNC Downloads, containing approved symbols and RefSeq accession mappings; and GPL7304 annotation for GSE12768.

Keep both CodeLink platform files. Their roles differ, and numerical IDs from the two must never be joined directly.

## 3. GEO2R work completed

In each GEO2R series, groups were defined as **lesion first**, comparison tissue second, so positive `logFC` means higher expression in lesions. The full result tables include `P.Value`, `adj.P.Val`, `logFC`, and probe annotations when available. The paper's screening criterion uses **`P.Value`**, not `adj.P.Val`.

Preliminary probe-row counts after `P.Value < 0.05` and `abs(logFC) > 1` in the downloaded GEO2R tables were approximately: GSE12768 **4,984**, GSE25628 **1,198**, GSE5108 **2,319**, and GSE11691 **1,546**. These are *probe rows*, not unique genes; do not equate them with the paper's reported DEG counts. Annotation changes, missing results, sample choices, and preprocessing complicate direct comparison.

An initial comparison of names across the four tables did not recreate the paper's 94-gene intersection. GSE5108 proved to be a specific, testable source of disagreement.

## 4. Why GSE5108 required a local reanalysis

The original GSE5108 Series Matrix has **54,359 probes × 22 samples**, while its downloaded GEO2R table has **41,002 probes**. Its matrix contains **6,318** cells equal to `-9999` and **24,445** other nonpositive cells. Exactly **13,357** probes have at least one nonpositive measurement; these are exactly the 13,357 probes absent from the downloaded GEO2R table. This pattern is consistent with loss of rows during GEO2R's automatic log transformation; the precise implementation mechanism was not independently demonstrated.

Eight genes listed among the paper's 94 have a recognizable GPL2895 RefSeq probe that is absent from that GEO2R table. All eight rows have a negative measurement; CRISP2 also has two `-9999` entries. Their verified IDs are:

| Gene | GPL2895 probe ID | RefSeq target | Expected direction in paper |
| --- | ---: | --- | --- |
| HSD17B6 | 280052 | NM_003725.2 | Higher in lesion |
| CRISP2 | 310011 | NM_003296.1 | Lower in lesion |
| POPDC3 | 183023 | NM_022361.3 | Lower in lesion |
| GRHL2 | 266012 | NM_024915.1 | Lower in lesion |
| PLS1 | 493054 | NM_002670.1 | Lower in lesion |
| LRRC31 | 485004 | NM_024727.1 | Lower in lesion |
| CRISP3 | 2082 | NM_006061.1 | Lower in lesion |
| GABRP | 65026 | NM_014211.1 | Lower in lesion |

## 5. Local R analysis completed, in execution order

Environment: macOS Apple silicon, **R 4.6.1**, Bioconductor **3.23**, **limma 3.68.5** in RStudio. Installed with:

```r
install.packages("BiocManager")
BiocManager::install("limma", ask = FALSE, update = FALSE)
packageVersion("limma")
```

### 5a. Import and verify sample order

Select `GSE5108_series_matrix.txt.gz` when `file.choose()` opens:

```r
matrix_file <- file.choose()
lines <- readLines(gzfile(matrix_file), warn = FALSE)
start <- match("!series_matrix_table_begin", lines)
end <- match("!series_matrix_table_end", lines)
gse5108 <- read.delim(
  text = paste(lines[(start + 1):(end - 1)], collapse = "\n"),
  row.names = 1, check.names = FALSE
)
dim(gse5108) # 54359 22

samples <- data.frame(
  sample = colnames(gse5108),
  group = rep(c("Eutopic", "Lesion"), 11)
)
print(samples, row.names = FALSE)
```

GEO sample titles confirm that columns alternate endometrium and endometriosis, including the last pair GSM115018/GSM115019; GSM115017 does not occur in this series matrix. The model below uses an **unpaired** group contrast to follow GEO2R; potential biological pairing is a separate design sensitivity question.

### 5b. Inspect and handle invalid-for-log measurements

```r
expr_raw <- as.matrix(gse5108)
storage.mode(expr_raw) <- "double"
c(
  sentinel_minus_9999 = sum(expr_raw == -9999, na.rm = TRUE),
  other_nonpositive = sum(expr_raw <= 0 & expr_raw != -9999, na.rm = TRUE),
  affected_probes = sum(rowSums(expr_raw <= 0, na.rm = TRUE) > 0)
)
# 6318, 24445, 13357

expr_clean <- expr_raw
expr_clean[expr_clean <= 0] <- NA_real_
expr_log2 <- log2(expr_clean)
valid_eutopic <- rowSums(!is.na(expr_log2[, samples$group == "Eutopic"]))
valid_lesion <- rowSums(!is.na(expr_log2[, samples$group == "Lesion"]))
keep <- valid_eutopic >= 8 & valid_lesion >= 8
expr_filtered <- expr_log2[keep, , drop = FALSE]
dim(expr_filtered) # 53804 22
```

The **8 valid measurements per group** requirement was a documented project choice. It keeps all eight missing paper probes but is **not an established setting from the paper**. Nonpositive and sentinel observations are set to missing; we do not take `log2` of them, substitute an arbitrary positive value, or treat `-9999` as expression. Changing this choice may change results and should be tested later.

### 5c. Fit limma and apply the paper's unadjusted cutoff

```r
library(limma)
design <- model.matrix(~ 0 + factor(samples$group,
                                    levels = c("Eutopic", "Lesion")))
colnames(design) <- c("Eutopic", "Lesion")
fit <- lmFit(expr_filtered, design)
contrast <- makeContrasts(Lesion - Eutopic, levels = design)
fit <- eBayes(contrasts.fit(fit, contrast))
results <- topTable(fit, number = Inf, sort.by = "P")
deg_5108 <- results[
  results$P.Value < 0.05 & abs(results$logFC) > 1,
  , drop = FALSE
]
c(total_probes = nrow(deg_5108),
  higher_in_lesion = sum(deg_5108$logFC > 0),
  lower_in_lesion = sum(deg_5108$logFC < 0))
# 2936, 1570, 1366 (PROBES, not genes)
```

All eight paper probes meet the paper's **unadjusted** p and fold-change cutoffs and have the paper's expected direction. Only three of the eight have adjusted p < 0.05: HSD17B6, GRHL2, and GABRP. Sample values (lesion minus eutopic): HSD17B6 +2.013 (p 0.000124), CRISP2 −1.267 (p 0.00249), POPDC3 −1.667 (p 0.00766), GRHL2 −1.775 (p 0.000102), PLS1 −1.754 (p 0.00256), LRRC31 −1.674 (p 0.00867), CRISP3 −1.183 (p 0.0225), GABRP −3.027 (p 0.0000978). These results depend on our local preprocessing and are **not identical GEO2R output**.

An RDS checkpoint (`GSE5108_local_analysis_checkpoint.rds`) was saved alongside the GSE5108 matrix. It contains `samples`, `results`, `significant_probes`, the 8-per-group threshold, and a preprocessing description. **It predates the annotation work in section 6**; save the latest annotated table next.

## 6. Probe annotation completed

1. Load the original `GSE5108.top.table.tsv` and match its `ID` to the row names of `deg_5108`. Of 2,936 local significant probes, **2,301** occur in the GEO2R table and **1,559** have a nonblank `Gene.symbol` there. Store the symbol in `annotated_5108$gene_symbol`, with `annotated_5108$symbol_source <- "GEO2R"` where present.
2. For the eight verified probes in section 4, match GPL2895 numerical `ID`, examine its `PROBE_NAME` and `GB_LIST`, and confirm the version-stripped RefSeq accession maps to the gene's approved HGNC symbol. Add these eight labels with source `GPL2895 RefSeq/HGNC`.
3. Load `hgnc_complete_set.txt`: **45,277 approved rows**, **42,616** with a RefSeq accession. Split `refseq_accession` on `|` and strip accession version suffixes. There are **41,807** accessions mapping to exactly one HGNC symbol; exclude **120** accessions pointing to multiple symbols. For additional probes, assign a symbol only when *every listed platform accession* maps unambiguously to the **same** gene. This step added **125** symbols beyond the manually verified eight.
4. Load `GPL11329.txt`: **54,902 rows**, **27,321** nonblank CodeLink `GeneName` values, and **15,458** rows with `Gene_Symbol`. Match GPL2895 `PROBE_NAME` to GPL11329 `GeneName` only for names unique in both tables; accept only approved HGNC symbols. Fill only previously missing symbols and record `GPL11329 unique CodeLink/HGNC` as source. This added **25** symbols.

Latest `annotated_5108` status (saved by the project owner to `GSE5108_annotated_checkpoint.rds` alongside the matrix):

| Symbol source | Significant probe rows |
| --- | ---: |
| Original GEO2R annotation | 1,559 |
| GPL2895 RefSeq / HGNC, including the eight checked genes | 133 |
| GPL11329 unique CodeLink name / approved HGNC symbol | 25 |
| Still unannotated | 1,219 |
| **All significant probe rows** | **2,936** |

The **1,717** annotated probe rows contain **1,609 distinct literal labels**. **130** probe rows have `///` within the label; **1,486** rows have a label that exactly matches a current approved HGNC symbol. Inspection of the 130 compound labels found **38** repeating one symbol and **92** naming two or more distinct symbols (79 with two; 10 with three; one each with four, five, and eight). Examples of genuinely ambiguous labels include `C3///ADH1B` and `TPM2///SETDB1`. These counts are **not yet a gene list**. Do not assign a multi-gene probe to one gene without additional evidence; do not guess identities for the 1,219 probes lacking symbols.

The first clean-gene pass created a **new** `annotated_5108$approved_gene` column without changing the raw `gene_symbol` labels. It accepted single labels or repeated components of `///` labels only when the resulting name exactly matched an approved HGNC symbol: **1,524 probe rows**, representing **1,415 distinct approved genes**. The **92** multi-gene rows remain unassigned; **101** rows have a single label that is not yet a current approved name. The **final checkpoint described below** includes the completed clean-gene work; the earlier `GSE5108_annotated_checkpoint.rds` does not.

HGNC previous-symbol and alias-symbol audit of the 101 single-name nonapproved rows: **59** map to exactly one currently approved gene, **0** map to multiple genes, and **42** have no historical/alias match in this HGNC file. These 59 were added only to `approved_gene`, with `gene_name_rule = "unique HGNC previous name or alias"`; raw `gene_symbol` remains unchanged. Examples: FAM129A → NIBAN1, C10orf54 → VSIR, SEPT4 → SEPTIN4, WISP2 → CCN5. The completed table has **1,583 significant probe rows assigned to 1,471 distinct approved genes**, preserved in `GSE5108_gene_level_checkpoint.rds`.

Probe-direction audit: **107** approved genes have more than one significant probe; **two** genes, **OLFM1** and **RECQL5**, have opposite significant logFC signs between probes (four probe rows in total). The other 105 multi-probe genes have consistent directions among their significant mapped probes.

Inspection of the four conflicting rows: OLFM1 probe **436027** logFC +1.404, p 5.67e-6, adjusted p 0.000874; probe **163049** logFC −1.112, p 0.000645, adjusted p 0.02169. Both remain significant even after adjusted-p filtering. RECQL5 probe **15052** logFC −1.423, p 0.00150, adjusted p 0.03769; probe **373097** logFC +1.498, p 0.02803, adjusted p 0.21746. GPL2895 calls the OLFM1 probes `SINGLE` and `DUPLICATE`, and the RECQL5 probes `MULTIPLE` and `SINGLE`, respectively. This does not by itself resolve the opposing directions. **Applied primary analysis rule:** exclude both gene names from the direction-specific intersection, keep all four probe rows in an audit table, then choose the lowest raw p-value probe only among genes whose significant mapped probes all agree in direction. A separate smallest-p sensitivity analysis could retain OLFM1 as up and RECQL5 as down, clearly labeled as such; the paper's original probe-collapse rule is unspecified.

**Primary GSE5108 gene list built in R:** after excluding OLFM1 and RECQL5 from direction-specific calls, taking the smallest-raw-p-value significant probe per remaining approved gene (ties broken by probe ID) yielded **1,469 genes: 799 higher and 670 lower in lesions**. This remains below the paper's reported GSE5108 count of 1,758; current annotation covers only 1,583 of the 2,936 qualifying local probe rows, and our missing-data processing differs from the original workflow. Do not treat 1,469 as a reproduction of 1,758. The original labels, probe IDs, significance statistics, and annotation provenance stay attached to each representative row.

**Exports completed and verified:** in the directory containing `GSE5108_series_matrix.txt.gz`, the project owner saved `GSE5108_gene_level_primary.csv` (1,469 genes), `GSE5108_direction_conflicts.csv` (four rows), `GSE5108_unresolved_probes.csv` (**1,353** rows), and `GSE5108_gene_level_checkpoint.rds` (analysis tables and R/limma version). All four files were confirmed present in R. The unresolved audit comprises 1,219 probes lacking a source gene symbol, 92 multi-gene labels, and 42 single historical labels without an unambiguous HGNC mapping. The checkpoint preserves the fully updated annotated table and supersedes the two earlier checkpoints for resuming this GSE5108 analysis. **It does not itself contain the original expression matrix**; retain all original inputs and this README.

### R continuation: reproduce annotation and final exports

Run this **after section 5c**, with its objects still loaded. For the four file pickers, select `GSE5108.top.table.tsv`, `GPL2895.txt`, `hgnc_complete_set.txt`, and `GPL11329.txt`, in that order. The eight explicitly labeled probes below were separately checked against their GPL2895 RefSeq accessions and HGNC; they are the paper-gene audit set, not a universal shortcut for annotating other probes.

```r
geo2r_5108 <- read.delim(file.choose(), check.names = FALSE,
                         stringsAsFactors = FALSE)
stopifnot(all(c("ID", "Gene.symbol") %in% names(geo2r_5108)))
annotated_5108 <- deg_5108
geo2r_row <- match(rownames(annotated_5108), as.character(geo2r_5108$ID))
annotated_5108$gene_symbol <- geo2r_5108$Gene.symbol[geo2r_row]
has_symbol <- !is.na(annotated_5108$gene_symbol) &
  nzchar(trimws(annotated_5108$gene_symbol))
annotated_5108$symbol_source <- ifelse(has_symbol, "GEO2R", "unannotated")

read_platform <- function(path) {
  lns <- readLines(path, warn = FALSE)
  a <- match("!platform_table_begin", lns)
  b <- match("!platform_table_end", lns)
  stopifnot(!is.na(a), !is.na(b), b > a + 1)
  read.delim(text = paste(lns[(a + 1):(b - 1)], collapse = "\n"),
             check.names = FALSE, stringsAsFactors = FALSE)
}
platform_2895 <- read_platform(file.choose())
hgnc <- read.delim(file.choose(), check.names = FALSE,
                   stringsAsFactors = FALSE)
platform_11329 <- read_platform(file.choose())
stopifnot(all(c("symbol", "refseq_accession", "prev_symbol",
                "alias_symbol") %in% names(hgnc)))

probe_gene <- c("280052" = "HSD17B6", "310011" = "CRISP2",
                "183023" = "POPDC3", "266012" = "GRHL2",
                "493054" = "PLS1", "485004" = "LRRC31",
                "2082" = "CRISP3", "65026" = "GABRP")
platform_row <- match(rownames(annotated_5108),
                      as.character(platform_2895$ID))
stopifnot(!anyNA(platform_row))

parts <- strsplit(hgnc$refseq_accession, "|", fixed = TRUE)
accessions <- sub("\\.[0-9]+$", "", unlist(parts, use.names = FALSE))
genes <- rep(hgnc$symbol, lengths(parts))
refseq_groups <- split(genes[nzchar(accessions)],
                       accessions[nzchar(accessions)])
unambiguous_refseq <- vapply(refseq_groups,
  function(x) length(unique(x)) == 1, logical(1))
refseq_lookup <- vapply(refseq_groups[unambiguous_refseq],
                        function(x) x[1], character(1))
eight_platform_rows <- match(names(probe_gene), as.character(platform_2895$ID))
eight_accessions <- sub("\\.[0-9]+$", "",
                        platform_2895$GB_LIST[eight_platform_rows])
stopifnot(identical(unname(refseq_lookup[eight_accessions]),
                    unname(probe_gene)))
annotated_5108[names(probe_gene), "gene_symbol"] <- unname(probe_gene)
annotated_5108[names(probe_gene), "symbol_source"] <- "GPL2895 RefSeq/HGNC"

probe_accessions <- strsplit(platform_2895$GB_LIST[platform_row],
                             "[,;[:space:]]+")
mapped <- vapply(probe_accessions, function(a) {
  a <- sub("\\.[0-9]+$", "", a)
  a <- a[nzchar(a)]
  if (!length(a)) return(NA_character_)
  g <- unname(refseq_lookup[a])
  if (anyNA(g) || length(unique(g)) != 1) return(NA_character_)
  g[1]
}, character(1))
missing_symbol <- is.na(annotated_5108$gene_symbol) |
  !nzchar(trimws(annotated_5108$gene_symbol))
fill <- missing_symbol & !is.na(mapped)
annotated_5108$gene_symbol[fill] <- mapped[fill]
annotated_5108$symbol_source[fill] <- "GPL2895 RefSeq/HGNC"

orig_name <- trimws(platform_2895$PROBE_NAME)
alt_name <- trimws(platform_11329$GeneName)
stopifnot(anyDuplicated(alt_name[nzchar(alt_name)]) == 0)
unique_orig <- !duplicated(orig_name) &
  !duplicated(orig_name, fromLast = TRUE)
alt_row <- match(orig_name[platform_row], alt_name)
alt_symbol <- platform_11329$Gene_Symbol[alt_row]
missing_symbol <- is.na(annotated_5108$gene_symbol) |
  !nzchar(trimws(annotated_5108$gene_symbol))
fill_alt <- missing_symbol & nzchar(orig_name[platform_row]) &
  unique_orig[platform_row] & !is.na(alt_symbol) &
  alt_symbol %in% hgnc$symbol
annotated_5108$gene_symbol[fill_alt] <- alt_symbol[fill_alt]
annotated_5108$symbol_source[fill_alt] <- "GPL11329 unique CodeLink/HGNC"

# Preserve raw labels; do not assign probes naming more than one gene.
label_parts <- lapply(annotated_5108$gene_symbol, function(z) {
  if (is.na(z) || !nzchar(trimws(z))) return(character(0))
  x <- unique(trimws(strsplit(z, "///", fixed = TRUE)[[1]]))
  x[nzchar(x)]
})
single_label <- vapply(label_parts,
  function(x) if (length(x) == 1) x else NA_character_, character(1))
approved <- !is.na(single_label) & single_label %in% hgnc$symbol
annotated_5108$approved_gene <- NA_character_
annotated_5108$approved_gene[approved] <- single_label[approved]
annotated_5108$gene_name_rule <- NA_character_
annotated_5108$gene_name_rule[approved] <- "current HGNC symbol"

old_tables <- lapply(c("prev_symbol", "alias_symbol"), function(field) {
  x <- strsplit(hgnc[[field]], "|", fixed = TRUE)
  data.frame(old = trimws(unlist(x, use.names = FALSE)),
             new = rep(hgnc$symbol, lengths(x)))
})
old_names <- do.call(rbind, old_tables)
old_names <- old_names[nzchar(old_names$old), ]
by_name <- split(old_names$new, old_names$old)
unique_name <- vapply(by_name,
  function(x) length(unique(x)) == 1, logical(1))
name_lookup <- vapply(by_name[unique_name],
  function(x) unique(x)[1], character(1))
old_rows <- which(!is.na(single_label) & !approved)
matched <- unname(name_lookup[single_label[old_rows]])
convert_rows <- old_rows[!is.na(matched)]
annotated_5108$approved_gene[convert_rows] <- matched[!is.na(matched)]
annotated_5108$gene_name_rule[convert_rows] <-
  "unique HGNC previous name or alias"

gene_rows <- annotated_5108[!is.na(annotated_5108$approved_gene),
                            , drop = FALSE]
by_gene <- split(gene_rows$logFC, gene_rows$approved_gene)
opposite <- vapply(by_gene,
  function(x) any(x > 0) && any(x < 0), logical(1))
conflicting_genes <- names(opposite)[opposite]
stopifnot(setequal(conflicting_genes, c("OLFM1", "RECQL5")))
conflict_rows <- gene_rows[gene_rows$approved_gene %in% conflicting_genes,
                           , drop = FALSE]
stable <- gene_rows[!(gene_rows$approved_gene %in% conflicting_genes),
                    , drop = FALSE]
stable <- stable[order(stable$approved_gene, stable$P.Value,
                       rownames(stable)), , drop = FALSE]
gene_level_5108 <- stable[!duplicated(stable$approved_gene), , drop = FALSE]
unresolved_rows <- annotated_5108[is.na(annotated_5108$approved_gene),
                                  , drop = FALSE]
stopifnot(nrow(gene_level_5108) == 1469,
          nrow(conflict_rows) == 4,
          nrow(unresolved_rows) == 1353)

export_probes <- function(tbl, filename) {
  write.csv(data.frame(probe_id = rownames(tbl), tbl,
                       row.names = NULL, check.names = FALSE),
            file.path(dirname(matrix_file), filename),
            row.names = FALSE, na = "")
}
export_probes(gene_level_5108, "GSE5108_gene_level_primary.csv")
export_probes(conflict_rows, "GSE5108_direction_conflicts.csv")
export_probes(unresolved_rows, "GSE5108_unresolved_probes.csv")
saveRDS(list(samples = samples, all_probe_results = results,
             annotated_significant_probes = annotated_5108,
             gene_level_primary = gene_level_5108,
             direction_conflicts = conflict_rows,
             unresolved_probes = unresolved_rows,
             minimum_valid_per_group = 8,
             limma_version = as.character(packageVersion("limma")),
             R_version = R.version.string),
        file.path(dirname(matrix_file),
                  "GSE5108_gene_level_checkpoint.rds"))
```

## 7. Historical step-by-step work log (some older next-step notes are superseded)

The chronological notes below retain earlier checkpoints and instructions for provenance. **For current status and next actions, use “Project at a glance” above.**

1. **Completed: saved the annotated checkpoint**, since the previous RDS was made before annotation. From the still-open R session:

   ```r
   saveRDS(
     list(samples = samples, results = results,
          significant_probes = annotated_5108,
          minimum_valid_per_group = 8,
          missing_value_rule = "<=0 becomes NA; log2 of positive measurements only"),
     file.path(dirname(matrix_file), "GSE5108_annotated_checkpoint.rds")
   )
   ```

2. **Completed:** created a separate clean-gene column containing exact approved symbols and repeated-name labels when their one component was approved, then added 59 unambiguous historical/alias mappings. Kept all 92 distinct multi-gene probes and 42 unresolved historical names untouched in the source column and unset in the clean-gene column. Checked probe direction and inspected both OLFM1 and RECQL5 conflicts. Built the primary gene list of 1,469 (799 higher, 670 lower); saved and verified its three CSVs and final checkpoint.
3. **Completed:** processed GSE11691's full GEO2R results into a 1,171-gene primary list; saved its conflict and unresolved audits and checkpoint. Inspected GSE25628's 22 original sample titles and verified the existing GEO2R contrast against original matrix values. Applied the paper's raw-p and fold-change cutoffs to the existing 8/14 table: 1,198 of 22,277 probe rows pass. Audited gene labels, finding 73 multi-gene labels and 35 uniquely resolvable historical symbols. Assigned 1,109 probes to 928 approved genes, retaining 89 unresolved probe rows. Verified 144 genes have multiple significant probes, none with opposite signs. Selected the smallest-raw-p probe per gene to form a 928-gene primary list (494 higher, 434 lower in lesions). Saved and verified all four primary and audit outputs. Verified GSE12768's four original pooled sample titles and characteristics and checked the GEO2R contrast against original log2 intensities. Applied GSE12768 cutoffs: 4,984 of 47,633 probe rows qualify. Verified GPL7304 matches all qualifying probes. Audited historical annotations and assigned 4,175 probes to 2,615 approved genes, retaining 809 unresolved probes including three GPL7304/RefSeq conflicts; 40 were rescued by unique RefSeq mapping. The direction audit identified three genes with opposite-sign significant probes (eight probe rows); these were excluded to form a 2,612-gene primary list (1,274 higher and 1,338 lower in lesions). The project owner saved and verified its gene-level list, direction-conflict audit, annotation-conflict audit, unresolved-probe audit, and RDS checkpoint (five files). The four primary CSVs were reloaded and verified at their expected row counts. Their intersection contains 134 genes regardless of direction; 131 are direction-consistent (86 higher, 45 lower in lesions) and three have directions that disagree between datasets. The discordant genes are CELSR1, HPGD, and PLA2G5, each with GSE11691 opposite in sign to the other three series. The owner exported `four_series_primary_overlap_134.csv` with all 134 gene names, directions, probe IDs, logFC and P.Value from each series; R confirmed 134 rows, 131 consistent and the file's presence. The GSE25628 8-lesion-versus-8-eutopic-only sensitivity model tested all 22,277 probes and selected 511 at the same thresholds (396 higher, 115 lower); these remain probe counts pending annotation. **Current next step:** map the 8/8 qualifying probes to approved genes, check within-gene direction, and compare the alternative overlap; obtain the paper's full 94-gene list for a direct comparison.
4. **Initial intersection completed and exported:** four primary lists share 134 genes regardless of direction; 131 agree in direction (86 higher, 45 lower), and three disagree. CELSR1 has logFC −2.42110 (GSE12768), −1.106151 (GSE25628), −1.985494 (GSE5108), +1.601420 (GSE11691); HPGD has −3.52750, −2.308298, −1.106522, +1.616467; PLA2G5 has +5.29563, +2.465408, +3.491351, −1.466918 in the same order. These are across-series direction disagreements, separate from within-series multi-probe conflicts. The owner confirmed `four_series_primary_overlap_134.csv` exists with 134 rows and per-series representative probes, fold changes and raw p-values. Obtain the paper's complete 94-gene list with its reported direction to build a discrepancy table, including the eight recovered GSE5108 probes. Compare the GSE5108 *gene* total of 1,469 with the paper's 1,758 while explaining annotation and preprocessing limits.
5. Once the gene set is settled, reproduce the paper's DAVID GO enrichment; KEGG, Reactome, and BioCyc pathway results; STRING network; Cytoscape visualization; and degree > 10 hub-gene criterion. Record database versions, backgrounds, thresholds, and any results changed since the paper was published.

### GSE11691 in progress

The project owner loaded the full `GSE11691.top.table.tsv` in R and verified the required columns. It contains **22,283 probe rows**; the paper's unadjusted `P.Value < 0.05` and `abs(logFC) > 1` filter selects **1,546 probe rows**, of which **1,513** have a nonblank `Gene.symbol`. These are probe counts, not a final gene list. The original matrix metadata confirms **nine** `Endometrium-*` samples in columns 1–9, followed by **nine** `Endometriosis-*` samples in columns 10–18. The same number suffixes appear in both groups, suggesting matched specimens; the GEO2R analysis used a group comparison without an explicit patient blocking term, so pairing may warrant a separate sensitivity analysis. The probe `221755_at` directly validates GEO2R's contrast: mean log2(expression) for lesions minus eutopic equals **+3.568068**, identical to the GEO2R `logFC`. Thus positive `logFC` means higher expression in lesions. **Next:** audit the 1,546 significant probes' raw gene labels for blanks, compound `///` values, and exact approved HGNC matches before mapping them to gene-level results.

GSE11691 probe-label audit completed in R: among **1,546** significant probe rows, **33** symbols are blank, **101** labels contain `///`, and **1,361** labels exactly match a current approved HGNC symbol. All **101** slash labels name at least two **different** genes (none repeats just one name); the most complex names 14 distinct genes. Examples: `TPSB2///TPSAB1`, `MMP23A///MMP23B`, and `MIR6756///MCAM`. Keep these probes out of the primary unambiguous gene list. The other **51** nonblank, noncompound probe labels are not exact current HGNC symbols. Their HGNC previous/alias audit found **44** uniquely mapped rows, **2** rows with ambiguous matches across genes, and **5** absent from HGNC history. Examples of uniquely updated names: HN1L → JPT2, FAM129A → NIBAN1, PTRF → CAVIN1, ACPP → ACP3. A separate `approved_gene` column now contains **1,405 significant probe rows representing 1,173 distinct approved genes**, preserving raw source symbols and leaving **141** rows unresolved (33 blank, 101 multi-gene, 2 ambiguous historical, 5 absent historical). **Next:** inspect whether multiple mapped probes for a gene disagree on logFC direction before selecting one representative per gene.

GSE11691 direction audit: **164** mapped genes have more than one significant probe; **AP4E1** and **CYBB** are the only genes with opposite significant logFC signs, spanning four probes. AP4E1: `220229_s_at` +1.793, raw p 7.61e-5, adjusted p 0.0129; `220228_at` −1.254, raw p 0.0311, adjusted p 0.194. CYBB: `203923_s_at` +1.055, raw p 0.00366, adjusted p 0.0657; `217431_x_at` −1.102, raw p 0.00898, adjusted p 0.105. Since the paper specifies **raw p < 0.05**, all four pass the paper's screen. Apply the same primary rule used for GSE5108: exclude AP4E1 and CYBB from the direction-specific list, preserve all four conflicting probe rows, and choose the smallest-raw-p probe among direction-consistent approved genes. **Next:** construct the gene-level list; predicted size is 1,171 genes, pending user execution.

**Primary GSE11691 list now built and verified in R:** **1,171** direction-consistent approved genes, **710** higher and **461** lower in lesions. For genes with more than one concordant significant probe, the smallest-raw-p probe represents the gene; AP4E1 and CYBB are excluded from the primary list and retained in the four-row conflict audit. This differs from the paper's reported 1,257 GSE11691 DEGs. The annotation and probe-collapse choices are conservative and not specified fully by the paper. **Next:** export the gene-level list, conflicts, 141 unresolved significant probes, and RDS checkpoint; confirm all files exist before proceeding to another dataset.

**GSE11691 exports completed and verified:** in the directory containing `GSE11691_series_matrix.txt.gz`, `GSE11691_gene_level_primary.csv` (1,171 rows), `GSE11691_direction_conflicts.csv` (four rows), `GSE11691_unresolved_probes.csv` (141 rows), and `GSE11691_gene_level_checkpoint.rds` were saved. The RDS holds full GEO2R results, annotated significant probes, gene-level list, audits, cutoff, and probe selection rule. The original matrix is a separate input and must be retained.

### GSE25628 group-selection investigation

The original Series Matrix metadata, verified in the project owner's R session against all 22 accession/title pairs, contains **eight** `Ectopic endometrium_*` samples (disease lesions), **eight** `Eutopic endometrium_*` patient samples, and **six** `Normal endometrium_*` healthy controls. The paper reports **7 lesions vs 15 controls**, but no unambiguous metadata rule explains which lesion to exclude and which non-lesion sample to add. The previously downloaded GSE25628 GEO2R result uses **8 lesions vs all 14 other samples** (eight eutopic patient samples and six healthy controls): for its first probe, `GEO2R_logFC = 1.158769` and the lesion-minus-all-14 mean from the original matrix is `1.158769`, whereas lesion-minus-eight-eutopic is `1.128917`. The original GSE25628 matrix values for this check are already on a log scale; therefore sample means reproduce the GEO2R fold-change without an additional log transformation. The mixed comparator differs biologically from an 8-versus-8 lesion/eutopic-patient comparison, and neither grouping confirms the paper's 7/15 selection. Retain the 8/14 result as the closest fully specified approximation to the paper's sample-count contrast and label its groups explicitly; plan an 8/8 eutopic-only sensitivity analysis.

The 8/14 GEO2R table has **22,277 result probe rows**. Applying the paper's stated `P.Value < 0.05` and `abs(logFC) > 1` yields **1,198 qualifying probe rows**. Their source labels include **13 blanks**, **73 labels containing `///`**, and **1,074 labels that exactly match a current approved HGNC symbol**; the remaining **38** are nonblank, nonslash labels without an exact current HGNC match. This is an annotation audit, not yet a distinct-gene count.

The follow-up audit found that **all 73 slash labels name multiple distinct genes** (zero simply repeat the same gene). Among the **38** other single-name labels, **35** map uniquely through HGNC previous/alias history, **zero** map ambiguously, and **three** are absent from that history. Together with the **1,074** exact matches, these allow **1,109** significant probe rows to receive an unambiguous approved gene; **89** rows (13 blank, 73 multi-gene, three historical absences) remain unresolved. Keep all raw GEO2R `Gene.symbol` labels and `ID` probe IDs for provenance.

The project owner assigned approved gene names in R in new `approved_gene` and `gene_name_rule` columns, leaving original `ID` and `Gene.symbol` intact. R confirmed **1,109 assigned significant probe rows** representing **928 distinct approved genes**, with **89 unresolved probe rows**. The 928 distinct-gene count preceded the probe-direction audit described below.

The subsequent direction audit found **144 genes with multiple qualifying probes**, but **zero genes with opposite-sign significant probe effects** and zero probe rows in conflicts. The preliminary **928** distinct gene assignments are thus all direction-consistent within this qualifying probe set. Retain all qualifying probes and unresolved rows for the reproducibility checkpoint.

Selecting the smallest-raw-p significant probe for each approved gene, with probe ID breaking ties, yielded the **GSE25628 8-lesion versus 14-mixed-comparator primary list of 928 genes: 494 higher and 434 lower in lesions**. This is a gene count based on 1,198 significant probes, not the paper's reported 2,281 DEGs from its undocumented 7/15 split. No direction conflicts were found, so no genes were excluded at this stage for contradictory probe effects.

**GSE25628 exports completed and verified:** in the directory containing `GSE25628_series_matrix.txt.gz`, saved `GSE25628_8lesion_vs_14mixed_gene_level_primary.csv` (928 gene rows), `GSE25628_8lesion_vs_14mixed_qualifying_probes.csv` (1,198 rows), `GSE25628_8lesion_vs_14mixed_unresolved_probes.csv` (89 rows), and `GSE25628_8lesion_vs_14mixed_checkpoint.rds`. The RDS contains 22-sample categories, the explicit 8/14 contrast, the full GEO2R table, annotated qualifying probes, primary gene list, unresolved audit, no direction conflicts, selection thresholds, tie rule, and R version. The owner confirmed all four files exist. Keep these outputs distinct from a future lesion-versus-eutopic-only 8/8 sensitivity analysis.

**GSE25628 eutopic-only sensitivity completed and exported:** using the original already-log-scaled expression matrix, limma with eight lesion and eight eutopic patient arrays (excluding six healthy controls) tested **22,277 probes**. At `P.Value < 0.05` and `abs(logFC) > 1`, the owner's R model yielded **511 qualifying probes**: **396 higher** and **115 lower** in lesions. These are *probe* counts, not gene counts; they are distinct from the existing 8-versus-14 GEO2R table's 1,198 qualifying probes. The qualifying probes' GEO2R annotation labels include **two blanks**, **36 multi-gene labels**, **462 exact approved HGNC labels**, and **11 older single-name labels**. Eight of the older labels resolve uniquely through HGNC history, none are ambiguous, and three are absent. The owner preserved original probe IDs and labels while assigning **470 qualifying probe rows to 380 approved genes**, leaving **41** unresolved (2 + 36 + 3). Of those mapped genes, **69** have multiple qualifying probes, **none** with opposite logFC signs (zero conflict rows). Choosing the qualifying probe with the smallest raw P.Value per gene (ties by probe ID) produced **380 genes: 287 higher and 93 lower in lesions**. Substituting this 8/8 list for the 8/14 GSE25628 list yields **94 shared genes ignoring direction**, of which **93 are direction-consistent** (74 higher, 19 lower) and one has a sign disagreement across series. Relative to the original direction-consistent 131-gene four-series overlap, **88** remain and **five** are newly included; hence **43** original genes drop out. The five new consistent genes are **CHL1, DMD, EN2, FAM107A, and ITGBL1**; CHL1, DMD, FAM107A, and ITGBL1 are higher in lesions in all four datasets, and EN2 is lower in all four. The **one discordant gene is PLA2G5**, with representative logFC +5.29563 (GSE12768), +2.216992 (GSE25628 8/8), +3.491351 (GSE5108), and −1.466918 (GSE11691). It is also among the three discordant genes in the 8/14 overlap. The incidental numerical match between 94 shared genes regardless of direction and the paper's 94 reported genes does not establish identical membership or reproduce its unexplained 7/15 split. The owner saved and verified all six files: `GSE25628_8lesion_vs_8eutopic_gene_level.csv` (380 rows), `_qualifying_probes.csv` (511 rows), `_unresolved_probes.csv` (41 rows), `four_series_sensitivity_8v8_overlap_94.csv` (94 rows, per-series evidence), `four_series_8v14_vs_8v8_consistent_comparison.csv` (136 union rows), and `GSE25628_8lesion_vs_8eutopic_checkpoint.rds`. Retain the original 8/14 files separately.

Follow-up on overlap attrition: the owner checked all **43** genes present in the 8/14 direction-consistent intersection but absent from the 8/8 direction-consistent intersection. **All 43 are absent from the mapped 8/8 gene-level list; none persists in that list with reversed direction.** For their **original representative probes** (the smallest-raw-p qualifying 8/14 probe per gene), an 8/8 reanalysis found **20** failing both raw-p and fold-change thresholds, **12** passing only the fold-change threshold, **11** passing only the raw-p threshold, and **zero** passing both. The follow-up expanded this to **all 58 previously qualifying assigned probes** for the 43 genes; **zero probes** pass both 8/8 cutoffs and **zero genes** retain any such previously qualifying probe. The separately constructed full 8/8 gene list confirms none of these 43 genes enters through a newly qualifying probe either. The comparator change therefore removes their gene-level calls at the specified raw-p and fold-change cutoffs, without a direction reversal among surviving genes.

**Adjusted-P sensitivity, separate from the paper's raw-P selection:** for the 131 direction-consistent genes in the 8/14 primary four-series intersection, the numbers with adjusted `P < 0.05` in respectively zero, one, two, three, or all four series are **3, 22, 47, 38, 21**. For the 93 direction-consistent genes after GSE25628 8/8 substitution, the corresponding numbers are **7, 30, 33, 23, 0**. These per-gene counts use the adjusted P-value of the already selected representative probe in each series, rather than rebuilding gene lists under an adjusted-P criterion. By series, the primary 131 have adjusted-P support in GSE12768 **54**, GSE25628 **85**, GSE5108 **104**, and GSE11691 **71** genes; the sensitivity 93 have **37**, **zero**, **76**, and **52**, respectively. In the complete selected GSE25628 gene lists, **410 of 928** genes from the 8/14 GEO2R analysis have adjusted `P < 0.05`, whereas **zero of 380** genes from the 8/8 local model do. The owner verified that the **minimum adjusted P over all 22,277 8/8 probes and over the 380 selected genes is 0.1291507**. This confirms no 8/8 overlap gene passes adjusted P in all four series. Do not present either raw-P overlap as universally four-series FDR-significant.

### GSE12768 sample audit to perform in R

The project owner verified from the original Series Matrix in R that `GSM320294` and `GSM320295` are labeled eutopic endometrium biological replicates and `GSM320296` and `GSM320297` are labeled ectopic endometrium biological replicates. Both eutopic sample characteristics describe a pool from **12 patients** in luteal phase; both ectopic characteristics describe a lesion pool from **6 of those 12 patients**. The separate sample descriptions refer to 6-patient cDNA pools. This shared pooled source and differing metadata descriptions limit independent-patient interpretation: the four array columns cannot simply be read as four independent individual patients. The owner verified that the first GEO2R probe `NM_000102` has GEO2R `logFC = +8.436731`, matching lesion-minus-eutopic mean log2(expression) `+8.436731` from the four raw matrix values. Thus positive logFC represents higher expression in the lesion pools. The original matrix includes large positive unlogged values, and GEO2R log-transformed it. The GEO2R table uses accession-like probe identifiers, including `NM_`, `XM_`, and `BC` types; mapping to current gene symbols needs a separate audited platform/RefSeq step.

The owner confirmed in R that the GSE12768 GEO2R table has **47,633 probe rows**, of which **4,984** pass `P.Value < 0.05` and `abs(logFC) > 1`. Among those are **2,287 `NM_`**, **633 `XM_`**, and **1,315 `BC`** identifiers (other prefixes account for the remainder); **1,753** match the unique HGNC RefSeq lookup built for GSE5108. A local inspection of the previously downloaded `GPL7304_family.soft.gz` found a platform-only table within the archive with columns `ID`, `GB_ACC`, `GENE SYMBOL`, and `Gene Ref`; its `ID` values match the Series Matrix/GEO2R accession-style IDs. This annotation is a promising source for `BC` and `XM_` accessions too. The platform labels are historical and must be checked against current HGNC approved and unique previous/alias names before assigning primary genes.

The owner loaded the GPL7304 platform table in R and verified **47,633 rows**, **zero duplicate platform IDs**, **4,984 of 4,984 qualifying probes found**, and **4,984 nonblank platform symbol fields**. Some nonblank fields contain the placeholder `N/A`, so a nonblank field does *not* establish an assignable gene. Keep probe accession IDs and source `GENE SYMBOL` values for the unresolved audit.

The HGNC audit in the owner's R session found **157** qualifying rows with placeholder labels, **zero** `///` labels, **3,392** exact current HGNC labels, and **1,435** older, nonapproved single-name labels. Of the latter, **746** map uniquely via previous/alias symbol; **31** match multiple HGNC genes and **658** have no HGNC historical entry. Thus **4,138** probe rows have a candidate approved name from the platform label, and **846** remain unresolved by that route (157 placeholders + 31 ambiguous + 658 absent). These counts concern *probe rows*, not unique genes. The accession IDs themselves offer a second mapping route for some probes, so test whether direct HGNC RefSeq assignments agree with platform-derived names and whether they rescue unresolved labels before finalizing gene assignments. Any accession/platform disagreements need separate review rather than silently choosing one.

The owner's R output lists three cross-source disagreements: `NM_001037675` (platform `NBPF20` vs RefSeq `NBPF9`), `NM_181538` (`GJE1` vs `GJC3`), and `NM_024534` (historical platform `FLJ12684` maps to `MICU1` vs RefSeq `ERVMER34-1`). A local recomputation against the supplied HGNC and GPL7304 files counted **1,753 RefSeq assignments**, of which **1,713** overlap platform assignments; **1,710 agree** and **three disagree**. The remaining **40** RefSeq assignments can rescue platform-unassigned probes. Keep the three disagreements in an explicit conflict audit and out of the primary list until separately resolved. The conservative union yields **4,175** assigned significant probe rows (4,138 platform + 40 rescued − 3 disagreements), leaving **809** unassigned (846 original platform-unassigned − 40 rescued + 3 disagreements). Preserve both source names and the original platform label in a checkpoint.

The owner assigned names in R while preserving `platform_symbol`, `platform_gene`, `refseq_gene`, and a per-row `gene_name_rule`; the three annotation conflicts were deliberately left unassigned. R confirmed **4,175 mapped significant probe rows**, **2,615 distinct approved genes**, **809 unresolved probe rows**, **three held annotation conflicts**, and **40 RefSeq-only rescues**. The subsequent direction audit found **1,045 genes with multiple qualifying assigned probes**, of which **three** have opposing logFC signs across **eight probe rows**: `EPB41L4B` (three probes), `SPTLC3` (three), and `SVIP` (two). These three remain in a separate direction-conflict audit and are excluded from direction-specific primary calls, following the rule used for GSE5108 and GSE11691. For other genes, the qualifying probe with smallest raw `P.Value` represents the gene, with ties broken by probe ID. The project owner confirmed the resulting **2,612-gene primary list: 1,274 higher and 1,338 lower in lesions**. The three annotation conflicts are a different issue and remain in the 809 unresolved probe rows. **Exports completed and verified:** `GSE12768_2lesion_vs_2eutopic_pools_gene_level_primary.csv` (2,612 rows), `_direction_conflicts.csv` (eight rows), `_annotation_conflicts.csv` (three rows), `_unresolved_probes.csv` (809 rows), and `_checkpoint.rds` were written in the directory containing the series matrix; the project owner confirmed all five exist. The checkpoint includes the full GEO2R result, annotated qualifying probes, primary list, audits, screening rule, selection rule, sample metadata, and R version. The original matrix and platform annotation remain separate inputs.

### Interpretation and reproducibility limits

- The 8-per-group missingness rule and alternative annotation introduce traceable differences from the original GEO2R workflow; no claim of exact reproduction is warranted yet.
- GSE25628's reported group split cannot currently be verified from the deposited sample labels. GSE12768's pooling limits biological inference.
- Historical annotations and present-day enrichment/network databases can return different names, edges, and p-values; retain the original probe IDs and provenance throughout.
- Gene and probe counts must be kept separate. Unadjusted p values reproduce the paper's stated screening rule; adjusted p values should also be presented as a modern sensitivity check.
