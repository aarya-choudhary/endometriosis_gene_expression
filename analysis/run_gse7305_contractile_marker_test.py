"""Execute the persisted, pre-effect GSE7305 contractile-marker plan."""
import gzip
import hashlib
import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
EXPECTED_HASHES = {
    "GSE7305_series_matrix.txt.gz": "7dab7f8918ab0ac09f98ea2cba2f5baa378b0444537e957061a914306768cc90",
    "GPL570-55999.txt": "ecbfa3a4ac145d06b2b42508a05d0c7123fbb4ab681d2b94d6e6330a9b69aa7f",
}
PANELS = {
    "contractile": {"CNN1": ["203951_at"],
                    "TAGLN": ["1555724_s_at", "205547_s_at", "226523_at"],
                    "MYLK": ["1563466_at", "1568770_at", "1569956_at", "202555_s_at", "224823_at"]},
    "perivascular": {"RGS5": ["1555725_a_at", "1558785_a_at", "209070_s_at", "209071_s_at", "218353_at", "230678_at"],
                      "PDGFRB": ["202273_at"], "MCAM": ["209087_x_at"]},
    "stromal_ecm": {"COL1A1": ["1556499_s_at", "202310_s_at", "202311_s_at", "202312_s_at", "217430_x_at"],
                    "DCN": ["201893_x_at", "209335_at", "211813_x_at", "211896_s_at", "239786_at", "240556_at", "242605_at"],
                    "FAP": ["209955_s_at"]},
}

actual_hashes = {}
for name, expected in EXPECTED_HASHES.items():
    actual_hashes[name] = hashlib.sha256((ROOT / "upload" / name).read_bytes()).hexdigest()
    assert actual_hashes[name] == expected, name
actual_hashes["hgnc_complete_set.txt"] = hashlib.sha256((ROOT / "upload/hgnc_complete_set.txt").read_bytes()).hexdigest()

meta = {}
with gzip.open(ROOT / "upload/GSE7305_series_matrix.txt.gz", "rt") as fh:
    for line in fh:
        if line.strip() == "!series_matrix_table_begin":
            break
        if line.startswith(("!Series_platform_id", "!Sample_geo_accession", "!Sample_title",
                            "!Sample_source_name_ch1", "!Sample_description")):
            key, *v = line.rstrip("\n").split("\t")
            meta.setdefault(key, [s.strip('"') for s in v])
    matrix_text = []
    for line in fh:
        if line.strip() == "!series_matrix_table_end":
            break
        matrix_text.append(line)
matrix = pd.read_csv(io.StringIO("".join(matrix_text)), sep="\t", index_col=0, low_memory=False)
matrix.index = matrix.index.astype(str)
assert matrix.shape == (54675, 20) and matrix.index.is_unique
assert meta["!Series_platform_id"] == ["GPL570"]
assert matrix.columns.to_list() == meta["!Sample_geo_accession"]
assert matrix.columns.is_unique
values = matrix.to_numpy(dtype=float)
assert np.isfinite(values).all() and np.all(values > 0)

patients = []
for i in range(10):
    lesion, eutopic = meta["!Sample_source_name_ch1"][i], meta["!Sample_source_name_ch1"][i+10]
    lesion_id = lesion.rsplit(" - ", 1)[-1]
    eutopic_id = eutopic.rsplit(" - ", 1)[-1]
    assert re.fullmatch(r"E-\d{2}-[MG]", lesion_id)
    assert eutopic_id == "N-" + lesion_id[2:]
    assert meta["!Sample_description"][i] == meta["!Sample_description"][i+10]
    assert meta["!Sample_title"][i].endswith(f"Disease {i+1}")
    assert meta["!Sample_title"][i+10].endswith(f"Normal {i+1}")
    patients.append({"id": lesion_id[2:], "lesion_gsm": matrix.columns[i],
                     "eutopic_gsm": matrix.columns[i+10]})
assert len({x["id"] for x in patients}) == 10

ann = pd.read_csv(ROOT / "upload/GPL570-55999.txt", sep="\t", comment="#",
                  dtype=str, low_memory=False)
hgnc = pd.read_csv(ROOT / "upload/hgnc_complete_set.txt", sep="\t", dtype=str)
assert ann.ID.is_unique and len(ann) == 54675 and set(ann.ID) == set(matrix.index)
assert all(len(genes) == 3 for genes in PANELS.values())
assert len(set(g for panel in PANELS.values() for g in panel)) == 9

def only_symbol(value, gene):
    return isinstance(value, str) and set(x.strip() for x in value.split("///")) == {gene}

for panel in PANELS.values():
    for gene, expected_probes in panel.items():
        hits = hgnc.loc[(hgnc.symbol == gene) & (hgnc.status == "Approved")]
        assert len(hits) == 1 and pd.notna(hits.iloc[0].entrez_id), gene
        correct = ann.loc[ann["Gene Symbol"].map(lambda v: only_symbol(v, gene)) &
                          ann.ENTREZ_GENE_ID.eq(hits.iloc[0].entrez_id) &
                          ann["Species Scientific Name"].eq("Homo sapiens") &
                          ann.SPOT_ID.isna(), "ID"].to_list()
        assert sorted(correct) == sorted(expected_probes), gene

log2 = np.log2(values)
array_median = np.median(log2, axis=0)

def summary(d):
    assert d.shape == (10,) and np.isfinite(d).all()
    return {"mean_log2": float(np.mean(d)), "median_log2": float(np.median(d)),
            "positive_pairs": int(np.count_nonzero(d > 0)),
            "negative_pairs": int(np.count_nonzero(d < 0)),
            "zero_pairs": int(np.count_nonzero(d == 0)),
            "patient_log2_differences": {x["id"]: float(y) for x, y in zip(patients, d)}}

def exact_one_sided(d):
    observed = float(np.sum(d))
    flips = np.arange(1024, dtype=np.uint16)
    signed_sums = np.zeros(1024)
    for i, value in enumerate(d):
        signed_sums += (1 - 2 * ((flips >> i) & 1).astype(np.int8)) * value
    tail = int(np.count_nonzero(signed_sums >= observed - 1e-11))
    subsets = np.array([0.])
    for value in d:
        subsets = np.concatenate((subsets, subsets + value))
    assert tail == int(np.count_nonzero(observed - 2*subsets >= observed - 1e-11))
    return {"exact_one_sided_P": tail / 1024, "tail_sign_flips": tail, "total_flips": 1024}

def analyze(centered):
    transformed = log2 - array_median[None, :] if centered else log2
    panel_results = {}
    for panel_name, genes in PANELS.items():
        gene_diff = []
        gene_results = {}
        for gene, probes in genes.items():
            probe_data = transformed[[matrix.index.get_loc(p) for p in probes], :]
            signal = np.median(probe_data, axis=0)
            d = signal[:10] - signal[10:]
            gene_diff.append(d)
            gene_results[gene] = {"paired": summary(d), "probes": probes,
                                  "each_probe": {p: summary(row[:10] - row[10:])
                                                 for p, row in zip(probes, probe_data)}}
        panel_d = np.mean(np.stack(gene_diff, axis=0), axis=0)
        panel_results[panel_name] = {"paired": summary(panel_d),
                                     "genes": gene_results}
        if panel_name == "contractile":
            panel_results[panel_name]["formal_primary_test"] = exact_one_sided(panel_d)
    return panel_results

result = {"locked_plan": "analysis/GSE7305_CONTRACTILE_MARKER_LOCKED_PLAN.md",
          "input_sha256": actual_hashes, "patients": patients,
          "analysis_scope": "secondary post-ACTA2-selection, nine marker genes; one formal contractile-panel test",
          "primary_log2": analyze(False), "sensitivity_array_median_centered": analyze(True)}
out = ROOT / "analysis/GSE7305_CONTRACTILE_MARKER_RESULT.json"
out.write_text(json.dumps(result, indent=2) + "\n")
for key in ("primary_log2", "sensitivity_array_median_centered"):
    print(key)
    for name, panel in result[key].items():
        print(name, "mean", panel["paired"]["mean_log2"],
              "positive pairs",panel["paired"]["positive_pairs"],
              "exact P",panel.get("formal_primary_test", {}).get("exact_one_sided_P", "descriptive"))
        print("genes", {gene: (g["paired"]["mean_log2"], g["paired"]["positive_pairs"])
                         for gene, g in panel["genes"].items()})
