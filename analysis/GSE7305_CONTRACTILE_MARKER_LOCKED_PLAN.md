# Locked GSE7305 fibromuscular-marker follow-up

**Frozen before inspecting any selected marker expression in GSE7305.** This is a *secondary, post-ACTA2-selection* analysis in the same ten patients; no independent cohort validation or direct cell counts are claimed. Earlier work already identified ACTA2 and a partially unsuccessful nine-gene group; this plan does not retroactively make the marker-panel selection independent.

## Biological question and predefined selection

Is the previously confirmed ovarian-lesion ACTA2 bulk increase accompanied by a directional **contractile smooth-muscle/myofibroblast transcript pattern**, when ACTA2 and all nine earlier selected group members are excluded? This asks about expression programs in whole tissue, not a quantitative change in smooth-muscle cell number. We chose three established markers before reading their GSE7305 expression: **CNN1, TAGLN, MYLK**. To contextualize potential perivascular and broad-stromal effects, show two separate prespecified descriptive panels: **RGS5, PDGFRB, MCAM** (perivascular-associated) and **COL1A1, DCN, FAP** (fibroblast/ECM-associated). None of the nine included genes appears in the earlier ACTA2/DES/DMD/LDB3/MYH11/MYOM1/PDLIM3/PPP1R12B/SYNM group.

The local [HGNC reference](../upload/hgnc_complete_set.txt) must give exactly one *approved* record and an Entrez ID for each. The GPL570 record for a probe must have human species, no SPOT_ID, exactly one distinct Gene Symbol equal to that approved symbol (repeated identical labels allowed), and `ENTREZ_GENE_ID` exactly matching the approved record. All qualifying probes for each gene remain in the analysis irrespective of their expression. HGNC/GPL570 annotation is used for probe mapping only; no expression value influenced eligibility. Locked qualifying probes and counts:

| Panel | Gene | Entrez | Eligible GPL570 probes |
| --- | --- | --- | --- |
| Contractile (one inferential composite) | CNN1 | 1264 | `203951_at` |
| Contractile | TAGLN | 6876 | `1555724_s_at`, `205547_s_at`, `226523_at` |
| Contractile | MYLK | 4638 | `1563466_at`, `1568770_at`, `1569956_at`, `202555_s_at`, `224823_at` |
| Perivascular (descriptive) | RGS5 | 8490 | `1555725_a_at`, `1558785_a_at`, `209070_s_at`, `209071_s_at`, `218353_at`, `230678_at` |
| Perivascular | PDGFRB | 5159 | `202273_at` |
| Perivascular | MCAM | 4162 | `209087_x_at` |
| Stromal/ECM (descriptive) | COL1A1 | 1277 | `1556499_s_at`, `202310_s_at`, `202311_s_at`, `202312_s_at`, `217430_x_at` |
| Stromal/ECM | DCN | 1634 | `201893_x_at`, `209335_at`, `211813_x_at`, `211896_s_at`, `239786_at`, `240556_at`, `242605_at` |
| Stromal/ECM | FAP | 2191 | `209955_s_at` |

The platform's `_s_at` and `_x_at` suffixes may indicate sequence homology; annotation matching alone cannot prove molecular specificity. Report probe disagreement, especially if it could change a panel. No post hoc removal of a probe or gene is allowed. FAP is a stromal-state marker rather than a specific fibroblast counter, and COL1A1/DCN can change within a cell. Likewise contractile markers may be induced within cells without any cell-number change.

## Input, computation and one formal test

Use only the already uploaded `GSE7305_series_matrix.txt.gz` (SHA-256 `7dab7f8918ab0ac09f98ea2cba2f5baa378b0444537e957061a914306768cc90`), `GPL570-55999.txt` (SHA-256 `ecbfa3a4ac145d06b2b42508a05d0c7123fbb4ab681d2b94d6e6330a9b69aa7f`) and `hgnc_complete_set.txt` (compute/report SHA-256 at execution). Ten matched lesion/endometrium pairs and all array order checks follow the existing [ACTA2 locked analysis](GSE7305_ACTA2_LOCKED_ANALYSIS_PLAN.md). No person, probe or gene will be excluded due to the result.

1. Confirm input hashes, 54,675 unique probes by 20 arrays, same fixed patient identities and positive finite values. Apply `log2` to deposited values as in the ACTA2 test, with no pseudocount or extra normalization.
2. For each **gene and array**, use the median of *all* its eligible probe log2 intensities. Each gene receives equal weight regardless of probe count. Take lesion-minus-own-eutopic differences in the fixed ten-pair order.
3. For each patient, take the **arithmetic mean of the three gene differences** CNN1, TAGLN and MYLK. This is the sole *formal* primary contractile-panel score. Report every paired score, mean, median, positive/negative counts, the gene-specific mean effects and positive-pair counts. Do not treat three genes or multiple probes as independent patients.
4. **One-sided exact 1,024-sign-flip test** of the mean ten patient panel scores, enumerating every joint within-patient tissue-label flip. Tail `>=` observed, including ties. Positive mean and nominal exact P<0.05 supports *a co-varying bulk contractile-transcript pattern* only. It remains exploratory at project level because the same cohort was previously inspected for ACTA2 and the panel follows that discovery. A nonsignificant test does not disprove a contribution of cell composition.
5. Processing sensitivity: for each array subtract the all-54,675-probe **median log2 intensity**, then repeat the fixed gene/panel computation and exact P. Disclose differences, do not switch the primary scale. For perivascular and stromal panels, show the analogous patient-level three-gene means, gene directions and pair counts **descriptively without a new P-value or threshold**. Show all individual probe mean differences and signs as diagnostics without selecting favorable probes.

If a marker lacks the locked probes or has nonfinite/nonpositive data, report the planned analysis infeasible rather than alter eligibility. Preserve deposited phase labels but make no phase-specific inference because article and metadata disagree on counts. Do not use these panels to estimate cells per tissue, percentage of ACTA2 attributable to composition, or a causal process. A definitive decomposition would require quantitative intact-tissue cell fractions and expression per cell from adequately matched patients.
