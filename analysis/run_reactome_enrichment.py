"""Run locked Reactome one-sided hypergeometric enrichment; JSON output."""

import hashlib
import json
import zipfile
from collections import Counter
from pathlib import Path

from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ZIP = ROOT / "upload" / "ReactomePathways.gmt.zip"
EXPECTED_SHA = "6056fcd95dc8f09740c8bb64c2765bea1386ce91b9b19cd10bcd45d30451805c"
assert hashlib.sha256(ZIP.read_bytes()).hexdigest() == EXPECTED_SHA


def genes(name):
    lines = (HERE / name).read_text().splitlines()
    assert lines == sorted(set(lines)) and all(lines)
    return set(lines)


def bh(values):
    """Stable step-up BH; retain original row order."""
    m = len(values)
    ordered = sorted(range(m), key=lambda i: (values[i], i))
    result = [1.0] * m
    running = 1.0
    for rank in range(m, 0, -1):
        i = ordered[rank - 1]
        running = min(running, values[i] * m / rank)
        result[i] = running
    return result


universe = genes("four_series_measured_gene_background.txt")
assert len(universe) == 11301
lists = {
    "mixed_higher": genes("primary_higher_genes.txt"),
    "mixed_lower": genes("primary_lower_genes.txt"),
    "patient_eutopic_higher": genes("patient_eutopic_higher_genes.txt"),
    "patient_eutopic_lower": genes("patient_eutopic_lower_genes.txt"),
}
assert [len(x) for x in lists.values()] == [86, 45, 74, 19]
assert all(x <= universe for x in lists.values())
assert not (lists["mixed_higher"] & lists["mixed_lower"])
assert not (lists["patient_eutopic_higher"] & lists["patient_eutopic_lower"])

pathways = []
seen = set()
size_bins = Counter()
with zipfile.ZipFile(ZIP) as archive:
    assert archive.namelist() == ["ReactomePathways.gmt"]
    with archive.open("ReactomePathways.gmt") as handle:
        for raw in handle:
            parts = raw.decode("utf-8").rstrip("\r\n").split("\t")
            assert len(parts) >= 3
            name, pathway_id = parts[:2]
            assert pathway_id.startswith("R-HSA-") and pathway_id not in seen
            seen.add(pathway_id)
            member = set(parts[2:]) & universe
            size = len(member)
            if size < 10:
                size_bins["too_small"] += 1
            elif size > 500:
                size_bins["too_large"] += 1
            else:
                pathways.append((pathway_id, name, member))
assert len(seen) == 2874 and len(pathways) == 1612
assert size_bins == {"too_small": 1236, "too_large": 26}

rows = []
for list_name, query in lists.items():
    start = len(rows)
    for pathway_id, pathway_name, members in pathways:
        overlap = sorted(query & members)
        k, K, n, N = len(overlap), len(members), len(query), len(universe)
        p = float(hypergeom.sf(k - 1, N, K, n)) if k else 1.0
        rows.append({"list": list_name, "pathway_id": pathway_id,
                     "pathway_name": pathway_name, "list_size": n,
                     "background_size": N, "pathway_background_size": K,
                     "overlap_count": k, "overlap_genes": overlap,
                     "p_value": p})
    end = len(rows)
    for row, q in zip(rows[start:end], bh([r["p_value"] for r in rows[start:end]])):
        row["q_within_list"] = q

for row, q in zip(rows, bh([r["p_value"] for r in rows])):
    row["q_across_four_lists"] = q
assert len(rows) == 6448

by_name = {key: [r for r in rows if r["list"] == key] for key in lists}
summary = {}
for key, result in by_name.items():
    ranked = sorted(result, key=lambda r: (r["q_across_four_lists"], r["p_value"], r["pathway_id"]))
    summary[key] = {"list_size": len(lists[key]),
                    "pathways_q_across_four_below_0_05": sum(r["q_across_four_lists"] < 0.05 for r in result),
                    "pathways_q_within_list_below_0_05": sum(r["q_within_list"] < 0.05 for r in result),
                    "top_20": ranked[:20]}

output = {"source_sha256": EXPECTED_SHA, "background_size": len(universe),
          "pathways_in_source": len(seen), "pathways_tested_per_list": len(pathways),
          "size_filter": "10–500 measured background genes, inclusive",
          "total_tests": len(rows), "summary": summary,
          "results": rows}
(HERE / "reactome_enrichment_full.json").write_text(json.dumps(output, indent=2) + "\n")
print(json.dumps({key: {k:v for k,v in value.items() if k!='top_20'} |
                  {"top_5": [(r["pathway_name"],r["overlap_count"],r["p_value"],r["q_across_four_lists"],r["overlap_genes"]) for r in value["top_20"][:5]]}
                  for key,value in summary.items()},indent=2))
