"""Execute the frozen post-selection MYH11 check in ten GSE7305 pairs."""
from collections import Counter
from pathlib import Path
import gzip
import hashlib
import io
import json
import re

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
INPUTS = {
    "GSE7305_series_matrix.txt.gz": "7dab7f8918ab0ac09f98ea2cba2f5baa378b0444537e957061a914306768cc90",
    "GPL570-55999.txt": "ecbfa3a4ac145d06b2b42508a05d0c7123fbb4ab681d2b94d6e6330a9b69aa7f",
}
PROBES = ["1568760_at", "201495_x_at", "201496_x_at", "201497_x_at",
          "207961_x_at", "228133_s_at", "228134_at"]
STANDARD_AT = ["1568760_at", "228134_at"]

hashes = {}
for name, expected in INPUTS.items():
    hashes[name] = hashlib.sha256((ROOT / "upload" / name).read_bytes()).hexdigest()
    assert hashes[name] == expected, name
hashes["hgnc_complete_set.txt"] = hashlib.sha256(
    (ROOT / "upload/hgnc_complete_set.txt").read_bytes()).hexdigest()

metadata = {}
with gzip.open(ROOT / "upload/GSE7305_series_matrix.txt.gz", "rt") as fh:
    for line in fh:
        if line.strip() == "!series_matrix_table_begin":
            break
        if line.startswith(("!Series_platform_id", "!Sample_geo_accession", "!Sample_title",
                            "!Sample_source_name_ch1", "!Sample_description")):
            key, *values = line.rstrip("\n").split("\t")
            metadata.setdefault(key, [x.strip('"') for x in values])
    data_lines = []
    for line in fh:
        if line.strip() == "!series_matrix_table_end":
            break
        data_lines.append(line)
matrix = pd.read_csv(io.StringIO("".join(data_lines)), sep="\t", index_col=0, low_memory=False)
matrix.index = matrix.index.astype(str)
assert matrix.shape == (54675, 20) and matrix.index.is_unique
assert metadata["!Series_platform_id"] == ["GPL570"]
assert list(matrix.columns) == metadata["!Sample_geo_accession"] and matrix.columns.is_unique
values = matrix.to_numpy(dtype=float)
assert np.isfinite(values).all() and np.all(values > 0)

patients = []
for i in range(10):
    lesion = metadata["!Sample_source_name_ch1"][i].rsplit(" - ", 1)[-1]
    eutopic = metadata["!Sample_source_name_ch1"][i + 10].rsplit(" - ", 1)[-1]
    assert re.fullmatch(r"E-\d{2}-[MG]", lesion) and eutopic == "N-" + lesion[2:]
    assert metadata["!Sample_description"][i] == metadata["!Sample_description"][i + 10]
    assert metadata["!Sample_title"][i].endswith(f"Disease {i+1}")
    assert metadata["!Sample_title"][i + 10].endswith(f"Normal {i+1}")
    patients.append({"id": lesion[2:], "lesion_accession": matrix.columns[i],
                     "eutopic_accession": matrix.columns[i + 10]})
assert len({p["id"] for p in patients}) == 10

ann = pd.read_csv(ROOT / "upload/GPL570-55999.txt", sep="\t", comment="#",
                  dtype=str, low_memory=False)
hgnc = pd.read_csv(ROOT / "upload/hgnc_complete_set.txt", sep="\t", dtype=str)
assert len(ann) == 54675 and ann.ID.is_unique and set(ann.ID) == set(matrix.index)
one = hgnc.loc[hgnc.symbol.eq("MYH11") & hgnc.status.eq("Approved")]
assert len(one) == 1 and one.iloc[0].hgnc_id == "HGNC:7569" and one.iloc[0].entrez_id == "4629"
def only_myh11(value):
    return isinstance(value, str) and set(x.strip() for x in value.split("///")) == {"MYH11"}
eligible = ann.loc[ann["Gene Symbol"].map(only_myh11) &
                   ann.ENTREZ_GENE_ID.eq("4629") &
                   ann["Species Scientific Name"].eq("Homo sapiens") & ann.SPOT_ID.isna()]
assert sorted(eligible.ID) == sorted(PROBES)
assert all(p.endswith("_at") for p in STANDARD_AT)

log2 = np.log2(values)
array_medians = np.median(log2, axis=0)
probe_values = log2[[matrix.index.get_loc(p) for p in PROBES]]
assert probe_values.shape == (7, 20)

def exact_one_sided(d):
    observed = float(np.sum(d))
    flips = np.arange(1024, dtype=np.uint16)
    signed = np.zeros(1024)
    for i, value in enumerate(d):
        signed += (1 - 2 * ((flips >> i) & 1).astype(np.int8)) * value
    tail = int(np.count_nonzero(signed >= observed - 1e-11))
    subset_sums = np.array([0.0])
    for value in d:
        subset_sums = np.concatenate((subset_sums, subset_sums + value))
    assert tail == int(np.count_nonzero(observed - 2 * subset_sums >= observed - 1e-11))
    return {"exact_one_sided_P_exploratory": tail / 1024,
            "tail_sign_flips": tail, "all_sign_flips": 1024}

def summarize(signal):
    d = signal[:10] - signal[10:]
    assert d.shape == (10,) and np.isfinite(d).all()
    return {"mean_paired_log2_difference": float(np.mean(d)),
            "median_paired_log2_difference": float(np.median(d)),
            "descriptive_ratio_2_power_mean_log2": float(2 ** np.mean(d)),
            "lesion_higher_pairs": int(np.count_nonzero(d > 0)),
            "lesion_lower_pairs": int(np.count_nonzero(d < 0)),
            "equal_pairs": int(np.count_nonzero(d == 0)),
            "patient_paired_log2_differences": {p["id"]: float(v) for p, v in zip(patients, d)},
            **exact_one_sided(d)}

acta2 = json.loads((ROOT / "analysis/GSE7305_ACTA2_locked_result.json").read_text())
assert [x["id"] for x in acta2["patients"]] == [x["id"] for x in patients]
assert all(x["lesion_accession"] == y["lesion_accession"] and
           x["eutopic_accession"] == y["eutopic_accession"]
           for x, y in zip(acta2["patients"], patients))
acta2_effect = acta2["primary_unmodified_after_log2"]["patient_paired_log2_differences"]

primary = summarize(np.median(probe_values, axis=0))
centered = summarize(np.median(probe_values - array_medians[None, :], axis=0))
std_rows = [PROBES.index(p) for p in STANDARD_AT]
standard_primary = summarize(np.median(probe_values[std_rows], axis=0))
standard_centered = summarize(np.median(probe_values[std_rows] - array_medians[None, :], axis=0))
median_ids = Counter(PROBES[int(i)] for i in np.argsort(probe_values, axis=0)[3])
result = {
    "plan": "analysis/GSE7305_MYH11_TARGETED_PLAN.md",
    "analysis_scope": "post-selection exploratory; same ten GSE7305 patients as ACTA2",
    "source_sha256": hashes,
    "patients": patients, "fixed_primary_probes": PROBES,
    "fixed_suffix_diagnostic_probes": STANDARD_AT,
    "within_array_primary_median_probe_identity_frequency": dict(median_ids),
    "primary_unmodified_after_log2": primary,
    "sensitivity_array_median_centered": centered,
    "two_standard_at_probes_diagnostic": {
        "unmodified_after_log2": standard_primary,
        "array_median_centered": standard_centered,
    },
    "each_probe": {probe: {"unmodified_after_log2": summarize(row),
                           "array_median_centered": summarize(row - array_medians)}
                   for probe, row in zip(PROBES, probe_values)},
    "same_patient_acta2_comparison_descriptive": {
        "prior_ACTA2_primary_paired_log2": acta2_effect,
        "both_genes_higher_pairs": int(sum(v > 0 and acta2_effect[k] > 0 for k, v in
                                     primary["patient_paired_log2_differences"].items())),
    },
}
out = ROOT / "analysis/GSE7305_MYH11_TARGETED_RESULT.json"
out.write_text(json.dumps(result, indent=2) + "\n")
for name, v in [("primary 7-probe", primary), ("centered 7-probe", centered),
                ("diagnostic 2-at", standard_primary), ("centered diagnostic 2-at", standard_centered)]:
    print(name, "mean", round(v["mean_paired_log2_difference"], 6),
          "positive", v["lesion_higher_pairs"], "P", v["exact_one_sided_P_exploratory"])
for probe, data in result["each_probe"].items():
    v = data["unmodified_after_log2"]
    print("probe", probe, "mean", round(v["mean_paired_log2_difference"], 6),
          "positive", v["lesion_higher_pairs"])
print("median source by array", dict(median_ids))
print("both genes up", result["same_patient_acta2_comparison_descriptive"]["both_genes_higher_pairs"])
