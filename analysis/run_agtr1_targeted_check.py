"""Prewritten, secondary AGTR1-only patient-pair analysis. See locked plan."""
import gzip
import hashlib
import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_1samp

ROOT = Path(__file__).resolve().parents[1]
INPUTS = {
    "GSE37837_series_matrix.txt.gz": "6c57ce1338e89e40c93f4b8d2ba7044ce9408a76594563ac4dc7a1eea463e7d7",
    "GPL6480-9577.txt": "4fb04290b87f4dced96c867e62d8697bd56f718d195d6a0caea97cbc1dd960d0",
}
for filename, digest in INPUTS.items():
    assert hashlib.sha256((ROOT / "upload" / filename).read_bytes()).hexdigest() == digest

metadata = {}
with gzip.open(ROOT / "upload/GSE37837_series_matrix.txt.gz", "rt") as fh:
    for line in fh:
        if line.strip() == "!series_matrix_table_begin":
            break
        if line.startswith(("!Sample_geo_accession", "!Sample_title", "!Sample_description")):
            key, *vals = line.strip().split("\t")
            metadata.setdefault(key, [v.strip('"') for v in vals])
    lines = []
    for line in fh:
        if line.strip() == "!series_matrix_table_end":
            break
        lines.append(line)
matrix = pd.read_csv(io.StringIO("".join(lines)), sep="\t", index_col=0, low_memory=False)
matrix.index = matrix.index.astype(str)
assert matrix.shape == (41093, 36) and matrix.index.is_unique
accessions = metadata["!Sample_geo_accession"]
assert list(matrix.columns) == accessions
patients = []
for i in range(18):
    eu, ec = metadata["!Sample_description"][2*i:2*i+2]
    assert re.fullmatch(r"E\d+_EU", eu) and ec == eu.replace("_EU", "_EC")
    te, tc = metadata["!Sample_title"][2*i:2*i+2]
    assert "Eutopic" in te and "Ectopic" in tc
    patients.append({"subject": eu.split("_")[0], "eutopic_sample": accessions[2*i],
                     "lesion_sample": accessions[2*i+1]})
assert len({p["subject"] for p in patients}) == 18

platform = pd.read_csv(ROOT / "upload/GPL6480-9577.txt", sep="\t", comment="#", dtype=str)
hgnc = pd.read_csv(ROOT / "upload/hgnc_complete_set.txt", sep="\t", dtype=str)
gene_info = hgnc.loc[hgnc.symbol == "AGTR1"]
assert len(gene_info) == 1 and gene_info.iloc[0].status == "Approved"
assert gene_info.iloc[0].entrez_id == "185"
eligible = platform.loc[(platform.GENE_SYMBOL == "AGTR1") & (platform.CONTROL_TYPE == "FALSE")]
assert len(eligible) == 2 and all(eligible.GENE == "185")
probes = sorted(eligible.ID)
assert probes == ["A_23_P166616", "A_23_P211835"] and set(probes) <= set(matrix.index)
noncontrol = platform.loc[(platform.CONTROL_TYPE == "FALSE") & platform.ID.isin(matrix.index), "ID"]
assert len(noncontrol) == 41000
assert np.isfinite(matrix.loc[noncontrol].to_numpy(float)).all()
offset = matrix.loc[noncontrol].median(axis=0).to_numpy(float)

def signflip_exact(differences):
    mask = np.arange(1<<18, dtype=np.uint32)
    sums = np.zeros(len(mask))
    for i, d in enumerate(differences):
        sums += (1 - 2 * ((mask >> i) & 1).astype(np.int8)) * d
    obs = float(np.sum(differences))
    tail = int(np.sum(sums >= obs - 1e-11))
    # Independent enumeration using subset sums, not a second call to the same sum code.
    subset_sums = np.array([0.0])
    for d in differences:
        subset_sums = np.concatenate([subset_sums, subset_sums + d])
    other_tail = int(np.sum((obs - 2*subset_sums) >= obs - 1e-11))
    assert tail == other_tail
    return {"one_sided_exact_P": tail/(1<<18), "tail_flips":tail,
            "all_flips":1<<18}

def summarize(signal):
    d = signal[1::2] - signal[::2]
    assert len(d) == 18 and np.isfinite(d).all()
    return {"mean_paired_difference":float(d.mean()),
            "median_paired_difference":float(np.median(d)),
            "positive_pairs":int((d>0).sum()),"negative_pairs":int((d<0).sum()),
            "two_sided_paired_t_P_descriptive":float(ttest_1samp(d,0).pvalue),
            "patient_paired_differences":{p["subject"]:float(x) for p,x in zip(patients,d)},
            **signflip_exact(d)}

raw_signal = matrix.loc[probes].median(axis=0).to_numpy(float)
result = {"plan":"AGTR1_TARGETED_HOLDOUT_PLAN.md", "inputs_sha256":INPUTS,
          "probe_ids":probes,"pairs":patients,
          "units":"deposited normalized signal units, not verified log2 fold change",
          "primary_median_centered":summarize(raw_signal-offset),
          "sensitivity_deposited_unchanged":summarize(raw_signal),
          "probe_sensitivity":{}}
for probe in probes:
    signal = matrix.loc[probe].to_numpy(float)
    result["probe_sensitivity"][probe] = {
        "primary_median_centered": summarize(signal-offset),
        "sensitivity_deposited_unchanged": summarize(signal)}
out = ROOT / "analysis/agtr1_targeted_check_full.json"
out.write_text(json.dumps(result,indent=2)+"\n")
for k in ("primary_median_centered","sensitivity_deposited_unchanged"):
    x=result[k]
    print(k,"mean",x["mean_paired_difference"],"median",x["median_paired_difference"],
          "positive",x["positive_pairs"],"one-sided exact P",x["one_sided_exact_P"])
for p in probes:
    print(p,[(k,round(result["probe_sensitivity"][p][k]["mean_paired_difference"],3),
              result["probe_sensitivity"][p][k]["positive_pairs"])
             for k in ("primary_median_centered","sensitivity_deposited_unchanged")])
