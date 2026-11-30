# Gene Ontology analysis plan

Fixed 28 October 2026 before computing any overlap of query genes with GO terms.

## Data and scope

- Uploaded human UniProt GAF `HUMAN-uniprot.gaf.gz`, SHA-256 `a0afba19dfb1f8fa996bc1bdcd61fd0c9bd4cf0d2bf2509d09ac86993c0e70a2`, header `!date-generated: 2026-07-28 19:42`, `!go-version: .../2026-07-26/...`.
- Uploaded `go-basic.obo`, SHA-256 `b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc`, header `data-version: releases/2026-07-26`. These releases agree.
- Same 11,301 approved-symbol common measured-gene background and same four higher/lower lists used in the Reactome study. Do not change the discovery lists after seeing GO results.

## Mapping and test design

1. Parse active OBO terms, IDs, names, namespace (biological process, molecular function, cellular component), alternate IDs, and `is_a`/`part_of` parent edges. Ignore `regulates` and other relations for annotation propagation. Exclude obsolete terms and the three ontology roots from hypothesis tests.
2. Parse only 17-field GAF rows with human `taxon:9606`, and discard qualifiers containing `NOT` or evidence code `ND`. Include both experimental and computational GO evidence (including IEA), documenting that automated annotations are not independent confirmation. Map a row's UniProt symbol by exact current HGNC symbol or globally unique previous/alias; map its UniProtKB accession by unique `uniprot_ids` in the supplied HGNC file. If both uniquely identify different genes, exclude the row; if only one identifies a gene, use that mapping. Do not assign multi-gene or ambiguous HGNC labels. Require the resulting gene to be in the measured background.
3. Propagate each accepted annotation to itself and its `is_a`/`part_of` ancestors within the same ontology aspect. Only propagate through active terms. Deduplicate at the gene/GO-term level. The test background for each aspect is the subset of the **same measured background** with at least one accepted annotation in that aspect; report its N and the number of query genes n remaining after this aspect-specific restriction. This prevents genes unavailable to the GO annotation resource from artificially inflating enrichment.
4. Preselect terms with **10–500** background genes, inclusive, within each ontology aspect. Test all retained terms, including zero-query-overlap terms, by one-sided hypergeometric overrepresentation. Apply Benjamini–Hochberg separately to each list and aspect, and also across **all four lists and three aspects combined** as the primary adjusted-P threshold (q < 0.05). Record all terms, counts, leading gene symbols and full correction denominators.
5. Compare same terms across GSE25628 comparator definitions. Treat related GO child/parent terms as one shared annotation pattern rather than independent discoveries. If no term survives the correction, report a null GO result. Do not change evidence code, term-size window, ontology relations, or the test family in response to the result; any later sensitivity analysis requires its own explicit justification and separate labels.
