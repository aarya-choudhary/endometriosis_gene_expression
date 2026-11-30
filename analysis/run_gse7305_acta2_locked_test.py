"""Locked ACTA2 one-gene analysis; plan was saved before running this code."""
import gzip
import hashlib
import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import sem, t, ttest_1samp

ROOT = Path(__file__).resolve().parent.parent
INPUTS = {
    "GSE7305_series_matrix.txt.gz": "7dab7f8918ab0ac09f98ea2cba2f5baa378b0444537e957061a914306768cc90",
    "GPL570-55999.txt": "ecbfa3a4ac145d06b2b42508a05d0c7123fbb4ab681d2b94d6e6330a9b69aa7f",
}
for name, digest in INPUTS.items():
    assert hashlib.sha256((ROOT / "upload" / name).read_bytes()).hexdigest() == digest

meta = {}
with gzip.open(ROOT / "upload/GSE7305_series_matrix.txt.gz", "rt") as fh:
    for line in fh:
        if line.strip() == "!series_matrix_table_begin":
            break
        if line.startswith(("!Series_platform_id", "!Sample_geo_accession", "!Sample_title",
                            "!Sample_source_name_ch1", "!Sample_description")):
            key, *v = line.rstrip("\n").split("\t")
            meta.setdefault(key, [s.strip('"') for s in v])
    data_lines = []
    for line in fh:
        if line.strip() == "!series_matrix_table_end":
            break
        data_lines.append(line)
matrix = pd.read_csv(io.StringIO("".join(data_lines)), sep="\t", index_col=0,
                     low_memory=False)
matrix.index = matrix.index.astype(str)
assert matrix.shape == (54675, 20) and matrix.index.is_unique
assert meta["!Series_platform_id"] == ["GPL570"]
assert list(matrix.columns) == meta["!Sample_geo_accession"]
assert matrix.columns.is_unique
values = matrix.to_numpy(dtype=float)
assert np.isfinite(values).all() and np.all(values > 0)

patients = []
for i in range(10):
    les, eu = meta["!Sample_source_name_ch1"][i], meta["!Sample_source_name_ch1"][i+10]
    les_id, eu_id = les.rsplit(" - ", 1)[-1], eu.rsplit(" - ", 1)[-1]
    assert re.fullmatch(r"E-\d{2}-[MG]", les_id)
    assert eu_id == "N-" + les_id[2:]
    assert meta["!Sample_description"][i] == meta["!Sample_description"][i+10]
    assert meta["!Sample_title"][i].endswith(f"Disease {i+1}")
    assert meta["!Sample_title"][i+10].endswith(f"Normal {i+1}")
    patients.append({"id":les_id[2:], "lesion_accession":matrix.columns[i],
                     "eutopic_accession":matrix.columns[i+10],
                     "deposited_phase":meta["!Sample_description"][i]})
assert len({p["id"] for p in patients}) == 10
assert sum("Follicular" in p["deposited_phase"] for p in patients) == 8

ann = pd.read_csv(ROOT / "upload/GPL570-55999.txt", sep="\t", comment="#",
                  dtype=str, low_memory=False)
assert len(ann) == 54675 and ann.ID.is_unique and set(ann.ID) == set(matrix.index)
hgnc = pd.read_csv(ROOT / "upload/hgnc_complete_set.txt", sep="\t", dtype=str)
one = hgnc.loc[hgnc.symbol == "ACTA2"]
assert len(one) == 1 and one.iloc[0].status == "Approved" and one.iloc[0].entrez_id == "59"
def only_acta2(s):
    return isinstance(s, str) and set(part.strip() for part in s.split("///")) == {"ACTA2"}
eligible = ann.loc[ann["Gene Symbol"].apply(only_acta2)]
assert set(eligible.ID) == {"200974_at", "215787_at", "243140_at"}
assert eligible.ENTREZ_GENE_ID.eq("59").all()
assert eligible["Species Scientific Name"].eq("Homo sapiens").all()
assert eligible.SPOT_ID.isna().all()
probes = sorted(eligible.ID)

log2 = np.log2(values)
offsets = np.median(log2, axis=0)
idx = [matrix.index.get_loc(p) for p in probes]
probe_values = log2[idx, :]

def exact_one_sided(diff):
    mask = np.arange(1 << 10, dtype=np.uint16)
    sum_flips = np.zeros(mask.size)
    for i, d in enumerate(diff):
        sum_flips += (1 - 2 * ((mask >> i) & 1).astype(np.int8)) * d
    obs = float(np.sum(diff))
    tail = int(np.sum(sum_flips >= obs - 1e-11))
    # A second combinatorial computation verifies the exact tail count.
    subset_sums = np.array([0.0])
    for d in diff:
        subset_sums = np.concatenate((subset_sums, subset_sums + d))
    assert int(np.sum((obs - 2*subset_sums) >= obs - 1e-11)) == tail
    return {"exact_one_sided_P": tail/(1 << 10), "tail_flips":tail,
            "all_flips":1 << 10}

def paired(signal):
    diff = signal[:10] - signal[10:]
    assert diff.size == 10 and np.isfinite(diff).all()
    ci = t.interval(.95, 9, loc=np.mean(diff), scale=sem(diff))
    return {"mean_paired_log2_difference":float(np.mean(diff)),
            "median_paired_log2_difference":float(np.median(diff)),
            "descriptive_ratio_2_power_mean_log2":float(2**np.mean(diff)),
            "lesion_higher_pairs":int(np.sum(diff > 0)),
            "lesion_lower_pairs":int(np.sum(diff < 0)),
            "equal_pairs":int(np.sum(diff == 0)),
            "two_sided_paired_t_P_descriptive":float(ttest_1samp(diff,0).pvalue),
            "t_95_percent_CI_log2_descriptive":[float(ci[0]),float(ci[1])],
            "patient_paired_log2_differences":{p["id"]:float(d) for p,d in zip(patients,diff)},
            **exact_one_sided(diff)}

signal = np.median(probe_values, axis=0)
result = {"plan":"GSE7305_ACTA2_LOCKED_ANALYSIS_PLAN.md", "source_sha256":INPUTS,
          "patients":patients,"fixed_probes":probes,
          "processing":"log2 of deposited positive RMA-like intensities; no pseudocount",
          "all_probe_log2_array_medians":{s:float(v) for s,v in zip(matrix.columns, offsets)},
          "primary_unmodified_after_log2":paired(signal),
          "sensitivity_array_median_centered":paired(signal-offsets),
          "each_probe":{p:{"primary_unmodified_after_log2":paired(probe_values[k]),
                           "sensitivity_array_median_centered":paired(probe_values[k]-offsets)}
                        for k,p in enumerate(probes)}}
output = ROOT / "analysis/GSE7305_ACTA2_locked_result.json"
output.write_text(json.dumps(result, indent=2)+"\n")
for key in ("primary_unmodified_after_log2", "sensitivity_array_median_centered"):
    r = result[key]
    print(key, "mean log2",r["mean_paired_log2_difference"],"positive",r["lesion_higher_pairs"],
          "exact p",r["exact_one_sided_P"], "geometric ratio",r["descriptive_ratio_2_power_mean_log2"])
for p in probes:
    r=result["each_probe"][p]["primary_unmodified_after_log2"]
    print("probe",p,"mean log2",r["mean_paired_log2_difference"],"positive",r["lesion_higher_pairs"])
