# GSE7305: locked contractile-marker follow-up findings

**Status (28 October 2026): completed.** The [analysis plan](GSE7305_CONTRACTILE_MARKER_LOCKED_PLAN.md) was saved before marker-expression values were examined; the [script](run_gse7305_contractile_marker_test.py) and [full JSON output](GSE7305_CONTRACTILE_MARKER_RESULT.json) reproduce the calculation from the already uploaded GSE7305 files. This analysis was designed **after** ACTA2 was found higher in the same cohort, so it is a targeted secondary, exploratory follow-up, not a new independent replication.

## Main result: other contractile transcripts rise with ACTA2

The predefined three-gene score uses the median of all uniquely mapped probes **per gene per array** and the equal-weight average of **CNN1, TAGLN and MYLK** gene-level differences in each of ten patients. ACTA2 and all earlier nine-gene-program members were excluded. On deposited log2 intensities, the score was higher in **9/10 lesions** relative to each patient's eutopic tissue, mean paired score **+1.567 log2**, exact one-sided 1,024-sign-flip **P = 0.001953** (2/1024). Array-median-centered sensitivity: **9/10**, mean **+1.583**, exact **P = 0.001953**. This meets the plan's nominal one-sided threshold. Because the panel was chosen after seeing the ACTA2 result in this cohort, the P-value is **conditional and exploratory at project level**; do not present it as independent validation or a discovery-wide-adjusted P-value.

| Gene | Eligible probes | Mean paired log2 | Lesions higher / 10 | Probe-level note |
| --- | ---: | ---: | ---: | --- |
| CNN1 | 1 | +1.766 | 9 | Single eligible probe |
| TAGLN | 3 | +2.607 | 10 | All three probe means positive, 10/10 each; magnitudes differ (+1.249 to +2.818) |
| MYLK | 5 | +0.328 | 9 | Five probes positive on average but heterogeneous (+0.161 to +2.435); the median-derived gene effect is modest |

The panel score was lower only for patient **02-G** (−0.164); all other paired scores were positive. The complete per-patient values and all probes, including weak probes, are in the JSON. No patients, genes or probes were removed after inspection.

## Context panels: different stromal markers do not all move together

These were specified for description, **not formally tested**:

| Context | Panel mean paired log2 | Panel higher / 10 | Individual genes (mean log2; higher pairs) |
| --- | ---: | ---: | --- |
| Perivascular-associated: RGS5/PDGFRB/MCAM | +0.819 | 10 | RGS5 +1.169; 10. PDGFRB +0.281; 9. MCAM +1.007; 10. |
| Fibroblast/ECM-associated: COL1A1/DCN/FAP | +0.195 | 8 | COL1A1 −0.811; 1. DCN +2.031; 10. FAP −0.635; 1. |

Probe caution: **RGS5** has six eligible probes; four average upward and two slightly downward, so its exact magnitude depends on which transcripts/probes the platform recognizes. **COL1A1** has four probes with negative average differences and one positive. **MCAM** is represented by one `_x_at` probe and may have cross-hybridization; do not infer pericyte numbers from this panel. The fibroblast/ECM panel is internally inconsistent, so a uniform increase in all stromal/ECM transcripts is **not** supported by these preselected genes. None of these descriptive panels was subjected to an inferential test.

## Interpretation and scientific value

The earlier GSE7305 analysis established a higher individual ACTA2 bulk signal in 10/10 matched ovarian lesions (mean +1.873 log2; exact P = 0.000977). **This separate secondary analysis shows that the rise accompanies a coherent contractile-transcript pattern in the same bulk samples, and perivascular-associated expression is directionally higher.** That strengthens the *biological description* of these lesion samples beyond one ACTA2 probe or gene. It does **not** rescue the prespecified nine-gene signature that failed its independent GSE37837 group test: this three-gene panel is a different question, selected later, and evaluated in GSE7305 only.

**These are expression patterns, not tissue-cell counts.** Higher contractile markers can reflect increased smooth-muscle/myofibroblast content, activation of existing fibroblasts or vascular cells, different RNA per cell, differences in ovarian versus uterine tissue composition, or combinations. No proportion of ACTA2's increase can be assigned to cell composition from these microarrays. Captured RNA does not establish that lesion cells caused disease or that all patients show the same mechanism. Menstrual-phase labels conflict between the deposited series and its original paper; no phase-stratified claims are made.

The practical project claim is: **ACTA2 has a reproducible higher lesion-associated bulk expression signal in a new paired cohort, with additional contractile transcripts co-increased in that cohort.** Independent nine-gene and pathway-wide validation limitations still apply. A decisive composition-versus-within-cell test needs matched tissue sections with cell lineage and ACTA2 intensity measurements, or a sufficiently matched cell-resolved cohort with independently verified recovery.
