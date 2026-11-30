"""Audit whole-platform probe mapping for an honest four-study ORA background.

Read-only with respect to uploaded data. Generates only a local JSON diagnostic.
"""

import collections
import gzip
import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
UP = BASE / "upload"
SERIES = ("GSE12768", "GSE25628", "GSE5108", "GSE11691")


def platform(path, zipped=False):
    opener = gzip.open if zipped else open
    with opener(path, "rt", errors="replace") as handle:
        for line in handle:
            if line.strip() == "!platform_table_begin":
                break
        else:
            raise ValueError(f"Missing platform table: {path}")
        rows = []
        for line in handle:
            if line.strip() == "!platform_table_end":
                break
            rows.append(line)
    return pd.read_csv(io.StringIO("".join(rows)), sep="\t", dtype=str, low_memory=False)


def parse_matrix_5108(path):
    with gzip.open(path, "rt", errors="replace") as handle:
        for line in handle:
            if line.strip() == "!series_matrix_table_begin":
                break
        else:
            raise ValueError("Missing GSE5108 matrix table")
        rows = []
        for line in handle:
            if line.strip() == "!series_matrix_table_end":
                break
            rows.append(line)
    return pd.read_csv(io.StringIO("".join(rows)), sep="\t", index_col=0, low_memory=False)


hgnc = pd.read_csv(UP / "hgnc_complete_set.txt", sep="\t", dtype=str, low_memory=False)
approved = set(hgnc.loc[hgnc.status == "Approved", "symbol"])
historical = collections.defaultdict(set)
refseq = collections.defaultdict(set)
for row in hgnc.itertuples(index=False):
    if row.status != "Approved":
        continue
    for col in (row.prev_symbol, row.alias_symbol):
        if isinstance(col, str):
            for item in col.split("|"):
                item = item.strip()
                if item:
                    historical[item].add(row.symbol)
    if isinstance(row.refseq_accession, str):
        for item in row.refseq_accession.split("|"):
            item = re.sub(r"\.\d+$", "", item.strip())
            if item:
                refseq[item].add(row.symbol)


def single_symbol(label):
    if not isinstance(label, str):
        return None
    pieces = {item.strip() for item in label.split("///") if item.strip()}
    if len(pieces) != 1:
        return None
    name = pieces.pop()
    if name in approved:
        return name
    matches = historical[name]
    return next(iter(matches)) if len(matches) == 1 else None


def from_refs(label):
    if not isinstance(label, str):
        return None
    names = []
    for item in re.split(r"[|,;\s]+", label):
        acc = re.sub(r"\.\d+$", "", item)
        if not acc or not re.match(r"^[A-Z]{2}_[0-9]+$", acc):
            continue
        genes = refseq[acc]
        if len(genes) != 1:
            return None
        names.append(next(iter(genes)))
    return names[0] if names and len(set(names)) == 1 else None


g7304 = platform(UP / "GPL7304_family.soft.gz", zipped=True).set_index("ID")
g2895 = platform(UP / "GPL2895.txt").set_index("ID")
g11329 = platform(UP / "GPL11329.txt")
counts = g11329.GeneName.value_counts(dropna=True)
by_name = g11329.loc[g11329.GeneName.map(counts) == 1].set_index("GeneName")
name_counts = g2895.PROBE_NAME.value_counts(dropna=True)
diagnostic = {"hgnc_approved": len(approved), "platform_rows": {
    "GPL7304": len(g7304), "GPL2895": len(g2895), "GPL11329": len(g11329)
}}
mapping = {}
for series in SERIES:
    full = pd.read_csv(UP / f"{series}.top.table.tsv", sep="\t", dtype={"ID": str}, low_memory=False).set_index("ID")
    gene = {}
    source = collections.Counter()
    conflicts = []
    if series == "GSE5108":
        matrix = parse_matrix_5108(UP / "GSE5108_series_matrix.txt.gz")
        assert matrix.shape == (54359, 22)
        expr = matrix.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        valid = np.isfinite(expr) & (expr > 0)
        keep = (valid[:, ::2].sum(axis=1) >= 8) & (valid[:, 1::2].sum(axis=1) >= 8)
        diagnostic["GSE5108_local_testable_probes"] = int(keep.sum())
        eligible_ids = set(matrix.index[keep].astype(str))
    else:
        eligible_ids = set(full.index)
    for probe in eligible_ids:
        if series == "GSE12768":
            if probe not in g7304.index:
                continue
            row = g7304.loc[probe]
            a = single_symbol(row["GENE SYMBOL"])
            b = from_refs(probe)
            if a and b and a != b:
                conflicts.append((probe, a, b))
                continue
            chosen = a or b
            method = "platform" if a else "unique HGNC RefSeq"
        elif series == "GSE5108":
            if probe not in g2895.index:
                continue
            row = g2895.loc[probe]
            a = single_symbol(full.at[probe, "Gene.symbol"]) if probe in full.index else None
            b = from_refs(row.GB_LIST)
            n = row.PROBE_NAME
            c = None
            if isinstance(n, str) and name_counts.get(n, 0) == 1 and n in by_name.index:
                c = single_symbol(by_name.at[n, "Gene_Symbol"])
            chosen = a or b or c
            method = "GEO2R" if a else ("RefSeq" if b else "GPL11329")
        else:
            if probe not in full.index:
                continue
            chosen = single_symbol(full.at[probe, "Gene.symbol"])
            method = "GEO2R symbol"
        if chosen:
            gene[probe] = chosen
            source[method] += 1
    mapping[series] = gene
    diagnostic[series] = {"testable_probes": len(eligible_ids),
                          "mapped_probes": len(gene), "mapped_genes": len(set(gene.values())),
                          "mapping_source_rows": dict(source), "mapping_conflicts": len(conflicts)}
    if conflicts:
        diagnostic[series]["conflict_examples"] = conflicts[:8]

common = set.intersection(*(set(m.values()) for m in mapping.values()))
diagnostic["common_mapped_testable_genes"] = len(common)
output_sets = {"four_series_measured_gene_background.txt": common}
for contrast, name in (("primary", "four_series_primary_overlap_134.csv"),
                       ("patient_eutopic", "four_series_sensitivity_8v8_overlap_94.csv")):
    overlap = pd.read_csv(UP / name)
    consistent = overlap.loc[overlap.direction != "discordant"]
    misses = []
    disagreements = []
    for row in consistent.itertuples(index=False):
        for series in SERIES:
            chosen = mapping[series].get(str(getattr(row, series + "_probe")))
            if not chosen:
                misses.append((row.approved_gene, series, getattr(row, series + "_probe")))
            elif chosen != row.approved_gene:
                disagreements.append((row.approved_gene, series, chosen))
    diagnostic[contrast + "_overlap_audit"] = {
        "genes": len(consistent), "genes_in_common_background": sum(g in common for g in consistent.approved_gene),
        "representative_probes_not_mapped": misses[:30], "not_mapped_count": len(misses),
        "representative_probe_disagreements": disagreements[:30], "disagreement_count": len(disagreements)
    }
    assert not misses and not disagreements
    assert set(consistent.approved_gene) <= common
    for direction, suffix in (("higher in lesions", "higher"), ("lower in lesions", "lower")):
        output_sets[f"{contrast}_{suffix}_genes.txt"] = set(
            consistent.loc[consistent.direction == direction, "approved_gene"]
        )

out = BASE / "analysis" / "pathway_background_diagnostic.json"
out.write_text(json.dumps(diagnostic, indent=2) + "\n")
for name, genes in output_sets.items():
    (BASE / "analysis" / name).write_text("\n".join(sorted(genes)) + "\n")
print(json.dumps(diagnostic, indent=2))
