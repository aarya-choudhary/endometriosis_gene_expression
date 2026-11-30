"""Audit nine fixed GO muscle genes across probes and matched patient samples."""

import gzip
import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, false_discovery_control, ttest_1samp

ROOT = Path(__file__).resolve().parent.parent
UP = ROOT / "upload"
NAMES = ["ACTA2", "DES", "DMD", "LDB3", "MYH11", "MYOM1", "PDLIM3", "PPP1R12B", "SYNM"]
primary = pd.read_csv(UP / "four_series_primary_overlap_134.csv").set_index("approved_gene")
patient = pd.read_csv(UP / "four_series_sensitivity_8v8_overlap_94.csv").set_index("approved_gene")
assert all(g in patient.index and patient.at[g, "direction"] == "higher in lesions" for g in NAMES)
assert set(NAMES) - set(primary.index) == {"DMD"}
top = {s: pd.read_csv(UP / f"{s}.top.table.tsv", sep="\t", dtype={"ID": str}, low_memory=False).set_index("ID")
       for s in ("GSE12768", "GSE25628", "GSE5108", "GSE11691")}


def matrix_and_titles(series):
    titles = []
    with gzip.open(UP / f"{series}_series_matrix.txt.gz", "rt") as handle:
        for line in handle:
            if line.startswith("!Sample_title\t"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            if line.strip() == "!series_matrix_table_begin":
                break
        table = []
        for line in handle:
            if line.strip() == "!series_matrix_table_end":
                break
            table.append(line)
    data = pd.read_csv(io.StringIO("".join(table)), sep="\t", index_col=0,
                       dtype={"ID_REF": str}, low_memory=False)
    data.index = data.index.astype(str)
    return data, titles


data_5108, t_5108 = matrix_and_titles("GSE5108")
data_11691, t_11691 = matrix_and_titles("GSE11691")
assert data_5108.shape == (54359, 22) and data_11691.shape == (22283, 18)
assert len(t_5108) == 22 and len(t_11691) == 18
for i in range(11):
    eut, lesion = t_5108[2*i:2*i+2]
    assert eut.startswith("Endometrium ") and lesion.startswith("Endometriosis ")
    assert re.search(r"\d+", eut).group() == re.search(r"\d+", lesion).group()
for i in range(9):
    eut, lesion = t_11691[i], t_11691[i + 9]
    assert eut.startswith("Endometrium-") and lesion.startswith("Endometriosis-")
    assert eut.split("-")[-1] == lesion.split("-")[-1]

report = {"predeclared_genes": NAMES, "series_pair_checks": {
    "GSE5108": {"pairs": 11, "pairing": "metadata paired numeric patient ID, alternating columns"},
    "GSE11691": {"pairs": 9, "pairing": "matching metadata patient suffixes across the two blocks"}
}, "genes": []}
for g in NAMES:
    row = {"gene": g, "mixed_overlap": g in primary.index,
           "patient_eutopic_overlap": True, "series": {}, "paired_sensitivity": {}}
    for series in top:
        p_probe = str(primary.at[g, series + "_probe"]) if g in primary.index else None
        s_probe = str(patient.at[g, series + "_probe"])
        s = patient.loc[g]
        probe = top[series].loc[s_probe] if s_probe in top[series].index else None
        row["series"][series] = {
            "mixed_probe": p_probe,
            "patient_eutopic_probe": s_probe,
            "patient_eutopic_saved_logFC": float(s[series + "_logFC"]),
            "patient_eutopic_saved_raw_P": float(s[series + "_P.Value"]),
            "full_GEO2R_adjusted_P_for_saved_probe": float(probe["adj.P.Val"]) if probe is not None else None,
            "full_GEO2R_probe_uses_mixed_comparator_if_GSE25628": series == "GSE25628",
        }
    for series, matrix in (("GSE5108", data_5108), ("GSE11691", data_11691)):
        probe = str(patient.at[g, series + "_probe"])
        raw = matrix.loc[probe].to_numpy(float)
        if series == "GSE5108":
            eut, lesion = raw[::2].copy(), raw[1::2].copy()
        else:
            eut, lesion = raw[:9].copy(), raw[9:].copy()
        eut[eut <= 0] = np.nan
        lesion[lesion <= 0] = np.nan
        good_e, good_l = np.isfinite(eut), np.isfinite(lesion)
        group_difference = float(np.nanmean(np.log2(lesion)) - np.nanmean(np.log2(eut)))
        saved = float(patient.at[g, series + "_logFC"])
        assert abs(group_difference - saved) < 0.0002, (g, series, group_difference, saved)
        complete = good_e & good_l
        n = int(complete.sum())
        assert n >= 8
        diff = np.log2(lesion[complete]) - np.log2(eut[complete])
        nonzero = diff[diff != 0]
        pos = int((diff > 0).sum())
        row["paired_sensitivity"][series] = {
            "probe": probe, "usable_pairs": n, "positive_lesion_pairs": pos,
            "negative_lesion_pairs": int((diff < 0).sum()),
            "zero_difference_pairs": int((diff == 0).sum()),
            "mean_paired_log2_difference": float(diff.mean()),
            "median_paired_log2_difference": float(np.median(diff)),
            "unpaired_group_mean_logFC_recomputed": group_difference,
            "exploratory_paired_t_two_sided_P": float(ttest_1samp(diff, 0).pvalue),
            "exploratory_exact_sign_two_sided_P": float(binomtest(pos, len(nonzero), .5).pvalue) if len(nonzero) else 1.0,
        }
    report["genes"].append(row)

for series in ("GSE5108", "GSE11691"):
    for field, qname in (("exploratory_paired_t_two_sided_P", "BH_9_paired_t"),
                         ("exploratory_exact_sign_two_sided_P", "BH_9_sign_test")):
        ps = [g["paired_sensitivity"][series][field] for g in report["genes"]]
        qs = false_discovery_control(ps, method="bh")
        for g, q in zip(report["genes"], qs):
            g["paired_sensitivity"][series][qname] = float(q)

(ROOT / "analysis" / "muscle_nine_gene_probe_and_pair_evidence.json").write_text(
    json.dumps(report, indent=2) + "\n"
)
for row in report["genes"]:
    print(row["gene"],"mixed?",row["mixed_overlap"],
          "5108 positive pairs",row["paired_sensitivity"]["GSE5108"]["positive_lesion_pairs"],
          "/",row["paired_sensitivity"]["GSE5108"]["usable_pairs"],
          "11691 positive pairs",row["paired_sensitivity"]["GSE11691"]["positive_lesion_pairs"],
          "/",row["paired_sensitivity"]["GSE11691"]["usable_pairs"])
