"""Version-locked GO enrichment with auditable annotation propagation."""

import collections
import functools
import gzip
import hashlib
import json
import re
from pathlib import Path

import pandas as pd
from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
UP = ROOT / "upload"
HASHES = {"go-basic.obo": "b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc",
          "HUMAN-uniprot.gaf.gz": "a0afba19dfb1f8fa996bc1bdcd61fd0c9bd4cf0d2bf2509d09ac86993c0e70a2"}
for name, digest in HASHES.items():
    assert hashlib.sha256((UP / name).read_bytes()).hexdigest() == digest


def genes(filename):
    return set((HERE / filename).read_text().splitlines())


def bh(pvalues):
    m = len(pvalues)
    order = sorted(range(m), key=lambda i: (pvalues[i], i))
    out = [1.0] * m
    running = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        running = min(running, pvalues[i] * m / rank)
        out[i] = running
    return out


background = genes("four_series_measured_gene_background.txt")
assert len(background) == 11301
lists = {
    "mixed_higher": genes("primary_higher_genes.txt"),
    "mixed_lower": genes("primary_lower_genes.txt"),
    "patient_eutopic_higher": genes("patient_eutopic_higher_genes.txt"),
    "patient_eutopic_lower": genes("patient_eutopic_lower_genes.txt"),
}
assert [len(x) for x in lists.values()] == [86, 45, 74, 19]
namespaces = {"P": "biological_process", "F": "molecular_function", "C": "cellular_component"}
root_ids = {"GO:0008150", "GO:0003674", "GO:0005575"}

# Parse OBO stanzas, retaining only active, gene-relevant terms and two transitive relations.
terms = {}
alts = {}
block = None


def commit(block):
    if not block or not block.get("id") or block.get("is_obsolete"):
        return
    if block.get("namespace") not in namespaces.values():
        return
    tid = block["id"]
    if tid in terms:
        raise ValueError("Duplicate term ID " + tid)
    terms[tid] = block
    for alt in block["alt_id"]:
        if alt in alts and alts[alt] != tid:
            raise ValueError("Ambiguous GO alternate ID: " + alt)
        alts[alt] = tid


with open(UP / "go-basic.obo") as handle:
    header = []
    for raw in handle:
        line = raw.strip()
        if line == "[Term]":
            commit(block)
            block = {"alt_id": [], "parents": [], "is_obsolete": False}
            continue
        if line.startswith("["):
            commit(block)
            block = None
            continue
        if block is None:
            if not terms and line.startswith("data-version:"):
                header.append(line)
            continue
        if line.startswith("id: "):
            block["id"] = line[4:]
        elif line.startswith("name: "):
            block["name"] = line[6:]
        elif line.startswith("namespace: "):
            block["namespace"] = line[11:]
        elif line.startswith("alt_id: "):
            block["alt_id"].append(line[8:])
        elif line.startswith("is_a: "):
            block["parents"].append(line.split()[1])
        elif line.startswith("relationship: part_of "):
            block["parents"].append(line.split()[2])
        elif line == "is_obsolete: true":
            block["is_obsolete"] = True
    commit(block)
assert "data-version: releases/2026-07-26" in header


@functools.lru_cache(None)
def ancestors(tid):
    node = terms[tid]
    out = {tid}
    for parent in node["parents"]:
        parent = alts.get(parent, parent)
        if parent in terms and terms[parent]["namespace"] == node["namespace"]:
            out.update(ancestors(parent))
    return frozenset(out)


hgnc = pd.read_csv(UP / "hgnc_complete_set.txt", sep="\t", dtype=str, low_memory=False)
approved = set(hgnc.loc[hgnc.status == "Approved", "symbol"])
old = collections.defaultdict(set)
ids = collections.defaultdict(set)
for row in hgnc.itertuples(index=False):
    if row.status != "Approved":
        continue
    for val in (row.prev_symbol, row.alias_symbol):
        if isinstance(val, str):
            for label in val.split("|"):
                if label.strip():
                    old[label.strip()].add(row.symbol)
    if isinstance(row.uniprot_ids, str):
        for accession in row.uniprot_ids.split("|"):
            if accession.strip():
                ids[accession.strip()].add(row.symbol)


def symbol_map(label):
    if label in approved:
        return label
    candidates = old[label]
    return next(iter(candidates)) if len(candidates) == 1 else None


def id_map(label):
    candidates = ids[label]
    return next(iter(candidates)) if len(candidates) == 1 else None


direct = collections.defaultdict(set)
observed = collections.Counter()
with gzip.open(UP / "HUMAN-uniprot.gaf.gz", "rt") as handle:
    gaf_header = []
    for line in handle:
        if line.startswith("!"):
            gaf_header.append(line.strip())
            continue
        f = line.rstrip("\r\n").split("\t")
        observed["all_rows"] += 1
        assert len(f) == 17
        if f[12] != "taxon:9606" or "NOT" in f[3].split("|") or f[6] == "ND":
            observed["excluded_taxon_not_or_nd"] += 1
            continue
        if f[8] not in namespaces:
            observed["invalid_aspect"] += 1
            continue
        term = alts.get(f[4], f[4])
        if term not in terms or terms[term]["namespace"] != namespaces[f[8]]:
            observed["unresolved_or_mismatched_GO_term"] += 1
            continue
        a, b = symbol_map(f[2]), id_map(f[1])
        if a and b and a != b:
            observed["HGNC_symbol_UniProt_conflict"] += 1
            continue
        gene = a or b
        if gene not in background:
            observed["gene_not_in_measured_background_or_unmapped"] += 1
            continue
        direct[term].add(gene)
        observed["accepted_annotation_rows"] += 1
assert "!date-generated: 2026-07-28 19:42" in gaf_header

propagated = collections.defaultdict(set)
for term, gset in direct.items():
    for ancestor in ancestors(term):
        propagated[ancestor].update(gset)

aspect_universe = {}
for short, full in namespaces.items():
    eligible = set().union(*(g for term, g in direct.items() if terms[term]["namespace"] == full))
    aspect_universe[short] = eligible
    assert eligible <= background

eligible_terms = {}
size_bins = collections.defaultdict(collections.Counter)
for short, full in namespaces.items():
    selected = []
    for term, node in terms.items():
        if node["namespace"] != full or term in root_ids:
            continue
        members = propagated.get(term, set()) & aspect_universe[short]
        K = len(members)
        if K < 10:
            size_bins[short]["too_small"] += 1
        elif K > 500:
            size_bins[short]["too_large"] += 1
        else:
            selected.append((term, node["name"], members))
    eligible_terms[short] = sorted(selected)

rows = []
for list_name, query in lists.items():
    for short, selected in eligible_terms.items():
        begin = len(rows)
        U = aspect_universe[short]
        qset = query & U
        N, n = len(U), len(qset)
        for term, name, members in selected:
            overlap = sorted(qset & members)
            k, K = len(overlap), len(members)
            p = float(hypergeom.sf(k - 1, N, K, n)) if k else 1.0
            rows.append({"list": list_name, "aspect": namespaces[short], "GO_id": term,
                         "term_name": name, "measured_annotation_background": N,
                         "input_list_size": len(query), "testable_list_size": n,
                         "term_background_size": K, "overlap_count": k,
                         "overlap_genes": overlap, "p_value": p})
        for row, q in zip(rows[begin:], bh([r["p_value"] for r in rows[begin:]])):
            row["q_within_list_and_aspect"] = q
for row, q in zip(rows, bh([r["p_value"] for r in rows])):
    row["q_across_all_GO_tests"] = q

summary = {}
for name, geneset in lists.items():
    for short in namespaces:
        subset = [r for r in rows if r["list"] == name and r["aspect"] == namespaces[short]]
        ranked = sorted(subset, key=lambda r: (r["p_value"], r["GO_id"]))
        summary[name + "_" + short] = {
            "original_genes": len(geneset), "GO_testable_genes": len(geneset & aspect_universe[short]),
            "annotated_measured_background": len(aspect_universe[short]),
            "terms_tested": len(subset),
            "raw_p_under_0_05": sum(r["p_value"] < .05 for r in subset),
            "q_within_list_and_aspect_under_0_05": sum(r["q_within_list_and_aspect"] < .05 for r in subset),
            "q_across_all_GO_tests_under_0_05": sum(r["q_across_all_GO_tests"] < .05 for r in subset),
            "top_10_by_raw_p": ranked[:10],
        }

output = {"gaf_sha256": HASHES["HUMAN-uniprot.gaf.gz"],
          "obo_sha256": HASHES["go-basic.obo"], "obo_version": header,
          "gaf_version": [x for x in gaf_header if x.startswith(("!date-generated:", "!go-version:"))],
          "annotation_audit": dict(observed), "obo_active_terms": len(terms),
          "term_filter_counts": {k: dict(v) for k,v in size_bins.items()},
          "tests_per_aspect_per_list": {k: len(v) for k,v in eligible_terms.items()},
          "tests_overall": len(rows), "summary": summary, "results": rows}
(HERE / "go_enrichment_full.json").write_text(json.dumps(output, indent=2) + "\n")
print(json.dumps({"annotation_audit": dict(observed),
                  "obo_active_terms": len(terms),
                  "test_terms": output["tests_per_aspect_per_list"],
                  "tests_overall": len(rows),
                  "summary": {k: {j:v for j,v in s.items() if j!='top_10_by_raw_p'} |
                              {"top_3": [(r["GO_id"], r["term_name"], r["overlap_count"],
                                          r["p_value"], r["q_across_all_GO_tests"])
                                         for r in s["top_10_by_raw_p"][:3]]}
                              for k,s in summary.items()}}, indent=2))
