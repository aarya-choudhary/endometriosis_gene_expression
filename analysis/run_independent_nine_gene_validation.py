"""Fixed nine-gene test in 18 paired GSE37837 patients."""

import gzip
import hashlib
import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, ttest_1samp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
UP = ROOT / "upload"
EXPECTED = {
    "GSE37837_series_matrix.txt.gz": "6c57ce1338e89e40c93f4b8d2ba7044ce9408a76594563ac4dc7a1eea463e7d7",
    "GPL6480-9577.txt": "4fb04290b87f4dced96c867e62d8697bd56f718d195d6a0caea97cbc1dd960d0",
}
for name, digest in EXPECTED.items():
    assert hashlib.sha256((UP / name).read_bytes()).hexdigest() == digest
NAMES = ["ACTA2", "DES", "DMD", "LDB3", "MYH11", "MYOM1", "PDLIM3", "PPP1R12B", "SYNM"]

# Verify the deposited accession, sample accessions, explicit subject IDs and stage/phase.
metadata = {}
with gzip.open(UP / "GSE37837_series_matrix.txt.gz", "rt") as handle:
    for line in handle:
        if line.strip() == "!series_matrix_table_begin":
            break
        if line.startswith(("!Series_platform_id", "!Sample_title", "!Sample_geo_accession", "!Sample_description")):
            key, *values = line.strip().split("\t")
            metadata.setdefault(key, []).append([v.strip('"') for v in values])
    table = []
    for line in handle:
        if line.strip() == "!series_matrix_table_end":
            break
        table.append(line)
matrix = pd.read_csv(io.StringIO("".join(table)), sep="\t", index_col=0,
                     dtype={"ID_REF": str}, low_memory=False)
matrix.index = matrix.index.astype(str)
assert matrix.shape == (41093, 36) and matrix.index.is_unique
assert metadata["!Series_platform_id"] == [["GPL6480"]]
accessions = metadata["!Sample_geo_accession"][0]
titles = metadata["!Sample_title"][0]
descriptions = metadata["!Sample_description"][0]
assert len(accessions) == len(titles) == len(matrix.columns) == 36
assert list(matrix.columns) == accessions
assert len(descriptions) == 36
assert all(v.count('_') == 1 for v in descriptions)
patient_metadata = []
for i in range(18):
    eu, ec = descriptions[2*i:2*i+2]
    assert re.fullmatch(r"E\d+_EU", eu) and ec == eu.replace("_EU", "_EC")
    title_e, title_c = titles[2*i:2*i+2]
    assert "Eutopic" in title_e and "Ectopic" in title_c
    phase_e = "Proliferative" if "Proliferative" in title_e else "Secretory"
    phase_c = "Proliferative" if "Proliferative" in title_c else "Secretory"
    stage_e = re.search(r"stage(\d+)", title_e).group(1)
    stage_c = re.search(r"stage(\d+)", title_c).group(1)
    assert phase_e == phase_c and stage_e == stage_c
    patient_metadata.append({"subject": eu.split("_")[0], "eutopic_sample": accessions[2*i],
                             "lesion_sample": accessions[2*i+1], "phase": phase_e,
                             "stage": stage_e})
assert len({x["subject"] for x in patient_metadata}) == 18
assert sum(x["phase"] == "Proliferative" for x in patient_metadata) == 13
assert sum(x["stage"] == "3" for x in patient_metadata) == 8

platform = pd.read_csv(UP / "GPL6480-9577.txt", sep="\t", comment="#", dtype=str,
                       low_memory=False)
assert platform.ID.is_unique
hgnc = pd.read_csv(UP / "hgnc_complete_set.txt", sep="\t", dtype=str,
                   low_memory=False).set_index("symbol")
assert all(hgnc.at[g, "status"] == "Approved" for g in NAMES)
probes = {}
for gene in NAMES:
    records = platform.loc[(platform.GENE_SYMBOL == gene) & (platform.CONTROL_TYPE == "FALSE")]
    records = records.loc[records.ID.isin(matrix.index)]
    good = records.loc[records.GENE == str(hgnc.at[gene, "entrez_id"])]
    assert len(good) == len(records) and len(good) >= 1
    probes[gene] = sorted(good.ID)

all_ids = platform.loc[(platform.CONTROL_TYPE == "FALSE") & platform.ID.isin(matrix.index), "ID"]
assert len(all_ids) == 41000
values = matrix.to_numpy(float)
assert np.isfinite(values).all()
offsets = matrix.loc[all_ids].median(axis=0).to_numpy(dtype=float)
assert np.isfinite(offsets).all()
genes_raw = {g: matrix.loc[probes[g]].median(axis=0).to_numpy(dtype=float) for g in NAMES}
genes_centered = {g: raw - offsets for g, raw in genes_raw.items()}


def exact_sign_flip_p(patient_scores):
    """Exact 2^18 paired flips using one joint sign per patient."""
    n = len(patient_scores)
    assert n == 18
    mask = np.arange(2**n, dtype=np.uint32)
    summed = np.zeros(len(mask), dtype=float)
    for i, value in enumerate(patient_scores):
        sign = 1 - 2 * ((mask >> i) & 1).astype(np.int8)
        summed += sign * value
    observed = float(np.sum(patient_scores))
    # Floating tolerance only to count exact equality in the observed sign pattern.
    tail = int(np.sum(summed >= observed - 1e-11))
    return tail / len(mask), tail, len(mask)


def analyze(group):
    gene_result = []
    per_patient = []
    for gene in NAMES:
        signal = group[gene]
        diff = signal[1::2] - signal[::2]
        assert len(diff) == 18 and np.isfinite(diff).all()
        scale = float(signal.std(ddof=1))
        assert scale > 0
        per_patient.append(diff / scale)
        probe_means = {p: float((matrix.loc[p].to_numpy(float)[1::2] -
                                 matrix.loc[p].to_numpy(float)[::2]).mean())
                       for p in probes[gene]}
        gene_result.append({"gene": gene, "probes": probes[gene],
                            "n_probes": len(probes[gene]), "n_pairs": 18,
                            "mean_paired_difference": float(diff.mean()),
                            "median_paired_difference": float(np.median(diff)),
                            "patients_positive": int((diff > 0).sum()),
                            "patients_negative": int((diff < 0).sum()),
                            "patients_zero": int((diff == 0).sum()),
                            "positive_13_proliferative": int(sum(diff[i] > 0 for i,p in enumerate(patient_metadata) if p["phase"] == "Proliferative")),
                            "positive_5_secretory": int(sum(diff[i] > 0 for i,p in enumerate(patient_metadata) if p["phase"] == "Secretory")),
                            "gene_scale_SD_all_36_samples": scale,
                            "two_sided_paired_t_P": float(ttest_1samp(diff, 0).pvalue),
                            "individual_probe_mean_differences_raw_units": probe_means,
                            "individual_probe_direction_disagrees": any(v <= 0 for v in probe_means.values()) and any(v > 0 for v in probe_means.values()),
                            "pair_differences": {p["subject"]: float(d) for p, d in zip(patient_metadata, diff)}})
    q = false_discovery_control([r["two_sided_paired_t_P"] for r in gene_result], method="bh")
    for row, value in zip(gene_result, q):
        row["BH_9_two_sided_paired_t"] = float(value)
    scores = np.mean(np.stack(per_patient, axis=1), axis=1)
    p, tail, total = exact_sign_flip_p(scores)
    return {"global_mean_standardized_paired_difference": float(scores.mean()),
            "global_exact_one_sided_P": p, "extreme_flips": tail,
            "all_flips": total, "patients_positive_composite": int((scores > 0).sum()),
            "genes_positive_mean": sum(r["mean_paired_difference"] > 0 for r in gene_result),
            "patient_composite_scores": {p["subject"]: float(d) for p,d in zip(patient_metadata,scores)},
            "gene_results": gene_result}


result = {"source_sha256": EXPECTED, "paired_metadata": patient_metadata,
          "platform_probe_counts": {g: len(v) for g,v in probes.items()},
          "sample_median_offsets": {a: float(v) for a,v in zip(accessions,offsets)},
          "processing": "deposited normalized signal; no log; subtract blind non-control sample median for primary",
          "primary_median_centered": analyze(genes_centered),
          "sensitivity_deposited_unchanged": analyze(genes_raw)}
(HERE / "independent_nine_gene_validation_full.json").write_text(json.dumps(result,indent=2) + "\n")
for key in ("primary_median_centered", "sensitivity_deposited_unchanged"):
    x = result[key]
    print(key,"global P",x["global_exact_one_sided_P"],"stat",x["global_mean_standardized_paired_difference"],
          "positive genes",x["genes_positive_mean"],"positive patients",x["patients_positive_composite"])
    for row in x["gene_results"]:
        print(" ",row["gene"],"probes",row["n_probes"],"mean",round(row["mean_paired_difference"],3),
              "patients",row["patients_positive"],"q",round(row["BH_9_two_sided_paired_t"],5),
              "probe_disagreement",row["individual_probe_direction_disagrees"])
