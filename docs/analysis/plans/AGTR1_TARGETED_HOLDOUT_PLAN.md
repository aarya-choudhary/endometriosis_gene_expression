# Locked targeted AGTR1 check in previously used GSE37837

28 October 2026. Written **before inspecting AGTR1 expression values** in GSE37837. This is a new targeted analysis chosen *after* the nine-gene muscle group failed its own preplanned test. It is therefore a **post-selection, secondary analysis at the project level**, although its probe and test decisions are made prospectively. Do not call it a fresh holdout validation or use it to rescue the nine-gene result.

## Rationale and source separation

Zhang et al. (2019) include AGTR1 as higher in lesions. Our audited four-series representative probes for AGTR1 point higher in lesions under both 8/14 and 8/8 versions of GSE25628. A subsequent study by overlapping authors, Zhang et al. (2020), DOI 10.3892/etm.2020.9071, examined 17 ovarian-endometrioma cases versus 21 controls and studied AGTR1/NF-κB in cultured stromal cells. Those are *published separate biological observations*, not data from the GSE37837 test or independent replication of the whole 94-gene list. We now ask a specific expression question: **is paired ovarian-endometrioma AGTR1 signal higher than the same patient's eutopic endometrium in GSE37837?** The 2020 tissue controls were different participants, so comparator differences limit inference.

## Inputs and frozen processing

- Use exactly the same archived GSE37837 Series Matrix, GPL6480 annotation, HGNC file, explicit 18 patient pair IDs, noncontrol probe IDs and median-centering method as `INDEPENDENT_NINE_GENE_VALIDATION_PLAN.md`; verify source hashes match its archived script.
- Exact GPL6480 `GENE_SYMBOL == AGTR1`, `CONTROL_TYPE == FALSE`, and `GENE ==` approved HGNC Entrez **185**; both platform probes `A_23_P166616` and `A_23_P211835` are eligible **if** in the expression matrix. No effect- or P-based selection; if both valid, take the median of their deposited signal **within each array**. Do not log-transform deposited signals; report their deposited normalized units rather than logFC.
- Primary: subtract the median of all 41,000 noncontrol matched probes within each array before paired subtraction, exactly as in the earlier nine-gene test. Sensitivity: use the unchanged deposited signal. Both versions must be reported regardless of sign or statistical result.
- Primary directional statistic: the mean of 18 lesion-minus-eutopic paired differences for the per-array median AGTR1 probe signal. Exact **one-sided sign-flip P** over all 2^18 patient-pair flips; this directional test reflects the paper's stated higher-in-lesion call. Recheck with an independent sign enumeration. Report mean, median, number positive, the 18 paired differences, and the same one-sided exact test on uncentered measurements.
- Secondary: show each of the two probes' mean paired difference and number of positive pairs in both processing versions; do not change the primary gene composite if they disagree. Report a two-sided paired t P only descriptively. No phase-specific or alternative-probe result can replace the primary test.

## Interpretation gate

No multiple-testing-adjusted confirmatory claim from one newly selected target after inspecting other results in this cohort. If both primary and unchanged-signal tests are positive with small P, describe **additional targeted patient-pair support for AGTR1 expression**, with post-selection caveat. If directions or P-values differ, report dependence on signal centering/probe choice. Regardless of result, cultured-cell AngII/losartan/siRNA data in Zhang et al. (2020) can support an AGTR1-related mechanistic hypothesis *in vitro*, but cannot by themselves prove the receptor causes endometriosis lesions or that the full 2019 pathway panel is correct.
