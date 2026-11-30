# MYH11 in the ten GSE7305 patient pairs: targeted follow-up

**11 November 2026 — Completed after the analysis plan and platform-only probe audit were fixed.** This was requested after ACTA2's ten-patient result was known and was run in the **same ten patients**; the P values below are exact conditional, *exploratory* patient-pair calculations, not independent prospective validation or project-wide multiple-testing-adjusted evidence. [Fixed plan](GSE7305_MYH11_TARGETED_PLAN.md) · [executable code](run_gse7305_myh11_targeted_check.py) · [complete numerical output](GSE7305_MYH11_TARGETED_RESULT.json).

## What changed in our interpretation

MYH11 **does show a consistent gene-level direction in the ten new GSE7305 patient pairs**: the predeclared all-seven-probe median is higher in the ovarian lesion than in each patient's own eutopic endometrium in **10/10 pairs**, mean paired log2 difference **+2.0636**, descriptive microarray-signal ratio **4.18**, exact one-sided 1,024-label-flip **P = 0.0009766**. All-54,675-probe array-median centering gives mean **+2.0797**, also **10/10** and **P = 0.0009766**. ACTA2 is likewise higher in all ten of these *same* patients. The groups of ten patients are not independent cohorts for comparing ACTA2 with MYH11.

**Major probe caveat:** Six of the seven individually mapped MYH11 probes move upward in **every patient**, but one (`228134_at`) moves **downward in every patient**. Five positive probes have an `_x_at` platform suffix indicating potential cross-hybridization, and one positive probe has `_s_at`. The two standard `_at` probes disagree maximally. Their fixed median-of-two diagnostic is positive in 10/10 pairs (mean **+0.5456**, exact one-sided P **0.0009766**), because the strong positive difference in `1568760_at` outweighs the small negative difference in `228134_at`; **it does not show agreement between the two probes**. The seven-probe within-array median is numerically supplied by `228133_s_at` on 15/20 arrays, `1568760_at` on 4/20, and `201495_x_at` on 1/20. The probe-specific difference might reflect probe specificity, transcript behavior or technical effects; our annotation cannot distinguish these explanations. No probe was removed after observing its effect.

## Gene and probe numbers

| Fixed analysis | Mean lesion minus own eutopic, log2 | Lesions higher | Exact one-sided P (exploratory) |
| --- | ---: | ---: | ---: |
| Primary: all 7 approved-ID probes, within-array median | +2.0636 | **10/10** | **0.0009766** |
| Sensitivity: all 7, array median centered | +2.0797 | **10/10** | **0.0009766** |
| Diagnostic: two `_at` probes, within-array median | +0.5456 | **10/10** | **0.0009766** |
| Diagnostic: two `_at` probes, array median centered | +0.5617 | **10/10** | **0.0009766** |

| GPL570 probe | Mean lesion minus eutopic, log2 | Lesions higher | Interpretation note |
| --- | ---: | ---: | --- |
| `1568760_at` | +1.3298 | 10/10 | Standard `_at`; supports upward direction. |
| `201495_x_at` | +1.7010 | 10/10 | Cross-hybridization suffix. |
| `201496_x_at` | +3.7691 | 10/10 | Cross-hybridization suffix. |
| `201497_x_at` | +3.7207 | 10/10 | Cross-hybridization suffix. |
| `207961_x_at` | +3.0731 | 10/10 | Cross-hybridization suffix. |
| `228133_s_at` | +2.2144 | 10/10 | Shared-sequence suffix; usually supplies seven-probe median. |
| `228134_at` | **−0.2386** | **0/10** | Standard `_at`; directly contradicts the other standard probe. |

| Matched patient ID | MYH11 primary paired log2 | Earlier ACTA2 primary paired log2 |
| --- | ---: | ---: |
| 01-M | +2.6999 | +2.3341 |
| 02-M | +2.7941 | +0.7859 |
| 04-M | +2.7625 | +2.1942 |
| 05-M | +1.7458 | +1.5677 |
| 06-M | +1.9713 | +1.5587 |
| 02-G | +1.7085 | +0.7368 |
| 03-G | +1.5971 | +2.2198 |
| 05-G | +1.5474 | +2.3644 |
| 06-G | +2.7319 | +2.8985 |
| 08-G | +1.0773 | +2.0688 |

## Why this is different from the earlier result

In the **separate** GSE37837 eighteen-patient cohort, MYH11's gene-level effect was positive on average but higher in **12/18** patients, with nine-gene-family BH-adjusted secondary P **0.150**; the full nine-gene group did not pass its independent predeclared test. The present GSE7305 result adds patient-level positive *directional evidence for MYH11*, conditional on inspecting the gene after other cohort results were known, but does not retroactively validate the nine-gene group or prove MYH11 is reliable in all cohorts. ACTA2 retains a stronger individual *pre-effect-specified* ten-patient test (though ACTA2 had itself been chosen from earlier project work). Neither bulk signal identifies its cell source or establishes muscle contraction.

**Plain-language conclusion:** In this set of ten patients, most MYH11 measurements rise alongside ACTA2, so it would be wrong to say we found no MYH11 signal. One legitimate MYH11 probe consistently points the other way, and we looked at MYH11 in these patients only after the ACTA2 finding. The honest result is promising, probe-discordant, exploratory evidence that calls for a separately fixed test in new people or targeted transcript/protein confirmation.

Source metadata, full probe and patient values, original file SHA-256 hashes and exact test enumeration are in the machine-readable JSON. The expression source is the original GEO GSE7305 Series Matrix and the platform/HGNC references under `upload/`.
