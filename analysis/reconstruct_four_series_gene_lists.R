#!/usr/bin/env Rscript
# Endometriosis project: consolidated R reconstruction of the interactive work.
# Source: recorded console commands and numerical checkpoints in the project
# README. This file was created after those analyses; it is NOT a recovered
# verbatim console history and is NOT the undocumented code of Zhang et al.
#
# Usage (R 4.x, limma installed):
# Rscript analysis/reconstruct_four_series_gene_lists.R . reconstructed_r
# The output directory is separate from uploaded raw inputs. Every expected
# intermediate count and saved four-study overlap is checked; discrepancies
# cause an error. Tested against source files independently in Python for
# GSE12768, GSE11691 and GSE25628 8/14; R execution requires an R runtime.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else ".", mustWork = TRUE)
outdir <- if (length(args) >= 2) args[2] else file.path(root, "reconstructed_r")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(file.path(root, "upload")),
          requireNamespace("limma", quietly = TRUE))
source_file <- function(filename) {
  p <- file.path(root, "upload", filename)
  stopifnot(file.exists(p))
  p
}
save_csv <- function(x, file) {
  write.csv(x, file.path(outdir, file), row.names = FALSE, na = "")
}
check <- function(x, expected, description) {
  cat(description, ": ", paste(x, collapse = ", "), "\n", sep = "")
  stopifnot(identical(as.integer(x), as.integer(expected)))
}
read_geo <- function(study) {
  x <- read.delim(source_file(paste0(study, ".top.table.tsv")),
                  check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(all(c("ID", "logFC", "P.Value", "adj.P.Val") %in% names(x)),
            !anyDuplicated(as.character(x$ID)))
  x$ID <- as.character(x$ID)
  x
}
read_meta <- function(study, field) {
  stream <- gzfile(source_file(paste0(study, "_series_matrix.txt.gz")), "rt")
  on.exit(close(stream), add = TRUE)
  for (line in readLines(stream, warn = FALSE)) {
    if (startsWith(line, paste0(field, "\t"))) {
      vals <- strsplit(line, "\t", fixed = TRUE)[[1]][-1]
      return(gsub('^"|"$', "", vals))
    }
    if (line == "!series_matrix_table_begin") break
  }
  stop(paste("Cannot find metadata field", field, study))
}
qualify <- function(x) x[x$P.Value < 0.05 & abs(x$logFC) > 1, , drop = FALSE]

# Only approved HGNC entries; do not map old names with >1 possible gene.
hgnc <- read.delim(source_file("hgnc_complete_set.txt"),
                   check.names = FALSE, stringsAsFactors = FALSE)
hgnc <- hgnc[hgnc$status == "Approved", , drop = FALSE]
stopifnot(!anyDuplicated(hgnc$symbol),
          all(c("symbol", "prev_symbol", "alias_symbol",
                "refseq_accession") %in% names(hgnc)))
approved <- hgnc$symbol
split_field <- function(x, delimiter = "|") {
  if (is.na(x) || !nzchar(trimws(x))) return(character(0))
  y <- trimws(strsplit(x, delimiter, fixed = TRUE)[[1]])
  y[nzchar(y)]
}
old_tab <- do.call(rbind, lapply(c("prev_symbol", "alias_symbol"), function(field) {
  parts <- lapply(hgnc[[field]], split_field)
  data.frame(key = unlist(parts, use.names = FALSE),
             gene = rep(hgnc$symbol, lengths(parts)), stringsAsFactors = FALSE)
}))
ref_parts <- lapply(hgnc$refseq_accession, split_field)
ref_tab <- data.frame(
  key = sub("\\.[0-9]+$", "", unlist(ref_parts, use.names = FALSE)),
  gene = rep(hgnc$symbol, lengths(ref_parts)), stringsAsFactors = FALSE
)
unique_lookup <- function(d) {
  d <- d[!is.na(d$key) & nzchar(d$key), , drop = FALSE]
  groups <- split(d$gene, d$key)
  good <- vapply(groups, function(v) length(unique(v)) == 1L, logical(1))
  vapply(groups[good], function(v) v[1], character(1))
}
old_lookup <- unique_lookup(old_tab)
ref_lookup <- unique_lookup(ref_tab)
map_label <- function(label) {
  if (is.na(label) || !nzchar(trimws(label)) || trimws(label) == "N/A")
    return(c(gene = NA_character_, rule = "blank or placeholder"))
  items <- unique(trimws(strsplit(label, "///", fixed = TRUE)[[1]]))
  items <- items[nzchar(items)]
  if (length(items) != 1L)
    return(c(gene = NA_character_, rule = "multiple distinct gene labels"))
  item <- items[1]
  if (item %in% approved)
    return(c(gene = item, rule = "current HGNC symbol"))
  gene <- unname(old_lookup[item])
  if (length(gene) == 1L && !is.na(gene))
    return(c(gene = gene, rule = "unique HGNC previous name or alias"))
  c(gene = NA_character_, rule = "unresolved historical symbol")
}
map_many <- function(labels) {
  z <- lapply(labels, map_label)
  data.frame(approved_gene = vapply(z, `[[`, "", "gene"),
             gene_name_rule = vapply(z, `[[`, "", "rule"),
             stringsAsFactors = FALSE)
}

finalize_gene_list <- function(d, study, expected) {
  stopifnot(all(c("ID", "approved_gene", "logFC", "P.Value") %in% names(d)),
            !anyDuplicated(d$ID))
  assigned <- d[!is.na(d$approved_gene), , drop = FALSE]
  unresolved <- d[is.na(d$approved_gene), , drop = FALSE]
  by_gene <- split(assigned$logFC, assigned$approved_gene)
  opposite <- vapply(by_gene, function(v) any(v > 0) && any(v < 0), logical(1))
  conflicts <- names(opposite)[opposite]
  conflict_rows <- assigned[assigned$approved_gene %in% conflicts, , drop = FALSE]
  stable <- assigned[!(assigned$approved_gene %in% conflicts), , drop = FALSE]
  stable <- stable[order(stable$approved_gene, stable$P.Value, stable$ID),
                   , drop = FALSE]
  primary <- stable[!duplicated(stable$approved_gene), , drop = FALSE]
  primary$direction <- ifelse(primary$logFC > 0,
                              "higher in lesions", "lower in lesions")
  numbers <- c(nrow(d), nrow(assigned), nrow(unresolved), length(by_gene),
               length(conflicts), nrow(conflict_rows), nrow(primary),
               sum(primary$logFC > 0), sum(primary$logFC < 0))
  check(numbers, expected, paste(study,
        "qualifying / mapped / unresolved / genes / conflicting genes /",
        "conflicting probes / primary / up / down"))
  save_csv(primary, paste0(study, "_gene_level_primary.csv"))
  save_csv(conflict_rows, paste0(study, "_direction_conflicts.csv"))
  save_csv(unresolved, paste0(study, "_unresolved_probes.csv"))
  saveRDS(list(qualifying_probes = d, gene_level_primary = primary,
               direction_conflicts = conflict_rows,
               unresolved_probes = unresolved,
               threshold = "P.Value < 0.05 and abs(logFC) > 1",
               representative = "smallest raw P.Value, ties by probe ID",
               limma_version = as.character(utils::packageVersion("limma")),
               R_version = R.version.string),
          file.path(outdir, paste0(study, "_checkpoint.rds")))
  list(primary = primary, conflicts = conflict_rows, unresolved = unresolved)
}
simple_series <- function(study, expected) {
  d <- read_geo(study)
  d <- qualify(d)
  stopifnot("Gene.symbol" %in% names(d))
  names <- map_many(d$Gene.symbol)
  d$approved_gene <- names$approved_gene
  d$gene_name_rule <- names$gene_name_rule
  finalize_gene_list(d, study, expected)
}

# GSE11691 was nine lesion and nine patient eutopic arrays.
titles11691 <- read_meta("GSE11691", "!Sample_title")
stopifnot(length(titles11691)==18,
          all(startsWith(titles11691[1:9], "Endometrium-")),
          all(startsWith(titles11691[10:18], "Endometriosis-")))
r11691 <- simple_series("GSE11691",
                        c(1546, 1405, 141, 1173, 2, 4, 1171, 710, 461))
stopifnot(setequal(unique(r11691$conflicts$approved_gene), c("AP4E1", "CYBB")))

# Original supplied GSE25628 table: eight lesions versus 14 mixed comparisons.
r25628 <- simple_series("GSE25628",
                        c(1198, 1109, 89, 928, 0, 0, 928, 494, 434))
save_csv(r25628$primary, "GSE25628_8lesion_vs_14mixed_gene_level_primary.csv")

# GSE12768: source GPL7304 symbols, unique HGNC history, independent
# unique RefSeq assignment; hold any disagreement between the two sources.
titles12768 <- read_meta("GSE12768", "!Sample_title")
stopifnot(length(titles12768)==4,
          all(startsWith(titles12768[1:2], "eutopic endometrium")),
          all(startsWith(titles12768[3:4], "ectopic endometrium")))
read_platform <- function(path, compressed = FALSE) {
  stream <- if (compressed) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(stream), add = TRUE)
  lines <- readLines(stream, warn = FALSE)
  a <- match("!platform_table_begin", lines)
  b <- match("!platform_table_end", lines)
  stopifnot(!is.na(a), !is.na(b), b > a + 1)
  read.delim(text = paste(lines[(a + 1):(b - 1)], collapse = "\n"),
             check.names = FALSE, stringsAsFactors = FALSE)
}
p7304 <- read_platform(source_file("GPL7304_family.soft.gz"), compressed = TRUE)
stopifnot(nrow(p7304) == 47633, !anyDuplicated(as.character(p7304$ID)),
          all(c("ID", "GENE SYMBOL") %in% names(p7304)))
d12768 <- qualify(read_geo("GSE12768"))
idx <- match(d12768$ID, as.character(p7304$ID))
stopifnot(!anyNA(idx))
d12768$platform_symbol <- p7304$`GENE SYMBOL`[idx]
pmap <- map_many(d12768$platform_symbol)
d12768$platform_gene <- pmap$approved_gene
d12768$refseq_gene <- unname(ref_lookup[sub("\\.[0-9]+$", "", d12768$ID)])
d12768$annotation_conflict <- !is.na(d12768$platform_gene) &
  !is.na(d12768$refseq_gene) &
  d12768$platform_gene != d12768$refseq_gene
rescue <- is.na(d12768$platform_gene) & !is.na(d12768$refseq_gene)
check(c(sum(!is.na(d12768$platform_gene)),
        sum(!is.na(d12768$refseq_gene)), sum(rescue),
        sum(d12768$annotation_conflict)),
      c(4138, 1753, 40, 3),
      "GSE12768 platform mapped / RefSeq mapped / rescued / disagreement")
d12768$approved_gene <- d12768$platform_gene
d12768$approved_gene[rescue] <- d12768$refseq_gene[rescue]
d12768$approved_gene[d12768$annotation_conflict] <- NA_character_
d12768$gene_name_rule <- pmap$gene_name_rule
d12768$gene_name_rule[rescue] <- "unique HGNC RefSeq accession"
d12768$gene_name_rule[d12768$annotation_conflict] <-
  "held: platform and HGNC RefSeq disagree"
annotation_conflicts <- d12768[d12768$annotation_conflict, , drop = FALSE]
stopifnot(setequal(annotation_conflicts$ID,
                   c("NM_001037675", "NM_181538", "NM_024534")))
save_csv(annotation_conflicts, "GSE12768_annotation_conflicts.csv")
r12768 <- finalize_gene_list(d12768, "GSE12768",
 c(4984, 4175, 809, 2615, 3, 8, 2612, 1274, 1338))
stopifnot(setequal(unique(r12768$conflicts$approved_gene),
                   c("EPB41L4B", "SPTLC3", "SVIP")))

# GSE5108 follows sections 5 and 6 of docs/history/ENDOMETRIOSIS_REPRODUCTION_README.md:
# 8 positive values per comparison group; never log2 -9999 or other <=0.
read_matrix <- function(study) {
  stream <- gzfile(source_file(paste0(study, "_series_matrix.txt.gz")), "rt")
  on.exit(close(stream), add = TRUE)
  lines <- readLines(stream, warn = FALSE)
  a <- match("!series_matrix_table_begin", lines)
  b <- match("!series_matrix_table_end", lines)
  stopifnot(!is.na(a), !is.na(b), b > a + 1)
  x <- read.delim(text = paste(lines[(a + 1):(b - 1)], collapse = "\n"),
                  row.names = 1, check.names = FALSE)
  x
}
m5108 <- read_matrix("GSE5108")
stopifnot(identical(dim(m5108), c(54359L, 22L)))
titles5108 <- read_meta("GSE5108", "!Sample_title")
stopifnot(length(titles5108)==22,
          all(startsWith(titles5108[seq(1,22,2)], "Endometrium")),
          all(startsWith(titles5108[seq(2,22,2)], "Endometriosis")))
group5108 <- rep(c("Eutopic", "Lesion"), 11)
raw5108 <- as.matrix(m5108)
storage.mode(raw5108) <- "double"
check(c(sum(raw5108 == -9999, na.rm = TRUE),
        sum(raw5108 <= 0 & raw5108 != -9999, na.rm = TRUE),
        sum(rowSums(raw5108 <= 0, na.rm = TRUE) > 0)),
      c(6318, 24445, 13357), "GSE5108 sentinel / other nonpositive / affected probes")
raw5108[raw5108 <= 0] <- NA_real_
log5108 <- log2(raw5108)
keep5108 <- rowSums(!is.na(log5108[, group5108 == "Eutopic", drop = FALSE])) >= 8 &
  rowSums(!is.na(log5108[, group5108 == "Lesion", drop = FALSE])) >= 8
expr5108 <- log5108[keep5108, , drop = FALSE]
stopifnot(identical(dim(expr5108), c(53804L, 22L)))
des5108 <- model.matrix(~ 0 + factor(group5108,
                                    levels = c("Eutopic", "Lesion")))
colnames(des5108) <- c("Eutopic", "Lesion")
fit5108 <- limma::lmFit(expr5108, des5108)
con5108 <- limma::makeContrasts(Lesion - Eutopic, levels = des5108)
fit5108 <- limma::eBayes(limma::contrasts.fit(fit5108, con5108))
res5108 <- limma::topTable(fit5108, number = Inf, sort.by = "P")
d5108 <- qualify(res5108)
check(c(nrow(d5108), sum(d5108$logFC > 0), sum(d5108$logFC < 0)),
      c(2936, 1570, 1366), "GSE5108 local limma probes / higher / lower")
d5108$ID <- rownames(d5108)
geo5108 <- read_geo("GSE5108")
row5108 <- match(d5108$ID, geo5108$ID)
d5108$gene_symbol <- geo5108$Gene.symbol[row5108]
has5108 <- !is.na(d5108$gene_symbol) & nzchar(trimws(d5108$gene_symbol))
d5108$symbol_source <- ifelse(has5108, "GEO2R", "unannotated")
check(c(sum(!is.na(row5108)), sum(has5108)), c(2301, 1559),
      "GSE5108 qualifying probes in GEO2R / with labels")

# The eight specific paper probes had separately verified GPL2895 RefSeq IDs.
p2895 <- read_platform(source_file("GPL2895.txt"))
p11329 <- read_platform(source_file("GPL11329.txt"))
stopifnot(!anyDuplicated(as.character(p2895$ID)))
platform_idx <- match(d5108$ID, as.character(p2895$ID))
stopifnot(!anyNA(platform_idx))
verified <- c("280052"="HSD17B6", "310011"="CRISP2",
              "183023"="POPDC3", "266012"="GRHL2",
              "493054"="PLS1", "485004"="LRRC31",
              "2082"="CRISP3", "65026"="GABRP")
eight_idx <- match(names(verified), as.character(p2895$ID))
eight_ref <- sub("\\.[0-9]+$", "", p2895$GB_LIST[eight_idx])
stopifnot(identical(unname(ref_lookup[eight_ref]), unname(verified)))
stopifnot(all(names(verified) %in% d5108$ID))
matched_eight <- match(names(verified), d5108$ID)
d5108$gene_symbol[matched_eight] <- unname(verified)
d5108$symbol_source[matched_eight] <- "GPL2895 RefSeq/HGNC"

platform_ref <- strsplit(p2895$GB_LIST[platform_idx], "[,;[:space:]]+")
ref_mapped <- vapply(platform_ref, function(acc) {
  acc <- sub("\\.[0-9]+$", "", acc)
  acc <- acc[nzchar(acc)]
  if (!length(acc)) return(NA_character_)
  genes <- unname(ref_lookup[acc])
  if (anyNA(genes) || length(unique(genes)) != 1L) return(NA_character_)
  genes[1]
}, character(1))
missing5108 <- is.na(d5108$gene_symbol) | !nzchar(trimws(d5108$gene_symbol))
fill_ref <- missing5108 & !is.na(ref_mapped)
d5108$gene_symbol[fill_ref] <- ref_mapped[fill_ref]
d5108$symbol_source[fill_ref] <- "GPL2895 RefSeq/HGNC"

# Unique CodeLink probe name join, only when the resulting name is approved.
orig_name <- trimws(p2895$PROBE_NAME)
alt_name <- trimws(p11329$GeneName)
stopifnot(anyDuplicated(alt_name[nzchar(alt_name)]) == 0)
unique_orig <- !duplicated(orig_name) & !duplicated(orig_name, fromLast = TRUE)
alt_row <- match(orig_name[platform_idx], alt_name)
alt_symbol <- p11329$Gene_Symbol[alt_row]
missing5108 <- is.na(d5108$gene_symbol) | !nzchar(trimws(d5108$gene_symbol))
fill_alt <- missing5108 & nzchar(orig_name[platform_idx]) &
  unique_orig[platform_idx] & !is.na(alt_symbol) & alt_symbol %in% approved
d5108$gene_symbol[fill_alt] <- alt_symbol[fill_alt]
d5108$symbol_source[fill_alt] <- "GPL11329 unique CodeLink/HGNC"
check(c(sum(d5108$symbol_source == "GEO2R"),
        sum(d5108$symbol_source == "GPL2895 RefSeq/HGNC"),
        sum(d5108$symbol_source == "GPL11329 unique CodeLink/HGNC"),
        sum(d5108$symbol_source == "unannotated")),
      c(1559, 133, 25, 1219), "GSE5108 label provenance")
mapped5108 <- map_many(d5108$gene_symbol)
d5108$approved_gene <- mapped5108$approved_gene
d5108$gene_name_rule <- mapped5108$gene_name_rule
r5108 <- finalize_gene_list(d5108, "GSE5108",
 c(2936, 1583, 1353, 1471, 2, 4, 1469, 799, 670))
stopifnot(setequal(unique(r5108$conflicts$approved_gene), c("OLFM1", "RECQL5")))

# GSE25628 8/8 sensitivity from the supplied original already-log-scaled
# matrix. The paper did NOT provide an equivalent 7/15 assignment.
m25628 <- read_matrix("GSE25628")
stopifnot(identical(dim(m25628), c(22277L, 22L)))
titles <- read_meta("GSE25628", "!Sample_title")
ids <- read_meta("GSE25628", "!Sample_geo_accession")
stopifnot(identical(ids, colnames(m25628)))
group <- ifelse(startsWith(titles, "Ectopic endometrium_"), "Lesion",
         ifelse(startsWith(titles, "Eutopic endometrium_"), "Eutopic",
         ifelse(startsWith(titles, "Normal endometrium_"), "Healthy", "Unknown")))
check(c(sum(group == "Lesion"), sum(group == "Eutopic"),
        sum(group == "Healthy"), sum(group == "Unknown")),
      c(8, 8, 6, 0), "GSE25628 lesions / patient eutopic / healthy / unknown")
use <- group %in% c("Lesion", "Eutopic")
e25628 <- as.matrix(m25628[, use, drop = FALSE])
storage.mode(e25628) <- "double"
stopifnot(all(is.finite(e25628)))
des25628 <- model.matrix(~ 0 + factor(group[use], levels = c("Eutopic", "Lesion")))
colnames(des25628) <- c("Eutopic", "Lesion")
fit25628 <- limma::lmFit(e25628, des25628)
con25628 <- limma::makeContrasts(Lesion - Eutopic, levels = des25628)
fit25628 <- limma::eBayes(limma::contrasts.fit(fit25628, con25628))
res25628 <- limma::topTable(fit25628, number = Inf, sort.by = "P")
d25628_8v8 <- qualify(res25628)
d25628_8v8$ID <- rownames(d25628_8v8)
check(c(nrow(d25628_8v8), sum(d25628_8v8$logFC > 0),
        sum(d25628_8v8$logFC < 0)), c(511, 396, 115),
      "GSE25628 8/8 qualifying / higher / lower probes")
lookup25628 <- read_geo("GSE25628")
idx25628 <- match(d25628_8v8$ID, lookup25628$ID)
stopifnot(!anyNA(idx25628))
d25628_8v8$Gene.symbol <- lookup25628$Gene.symbol[idx25628]
mapped25628 <- map_many(d25628_8v8$Gene.symbol)
d25628_8v8$approved_gene <- mapped25628$approved_gene
d25628_8v8$gene_name_rule <- mapped25628$gene_name_rule
s25628 <- finalize_gene_list(d25628_8v8, "GSE25628_8lesion_vs_8eutopic",
 c(511, 470, 41, 380, 0, 0, 380, 287, 93))
save_csv(d25628_8v8, "GSE25628_8lesion_vs_8eutopic_qualifying_probes.csv")
save_csv(s25628$primary, "GSE25628_8lesion_vs_8eutopic_gene_level.csv")
min_q <- min(res25628$adj.P.Val, na.rm = TRUE)
cat("GSE25628 minimum 8/8 adjusted P:", min_q, "\n")
stopifnot(abs(min_q - 0.1291507) < 0.000001)

# Four-way intersections; primary lists are signed by lesion-minus-comparison.
primary_lists <- list(GSE12768 = r12768$primary,
                      GSE25628 = r25628$primary,
                      GSE5108 = r5108$primary,
                      GSE11691 = r11691$primary)
build_overlap <- function(lists) {
  common <- sort(Reduce(intersect, lapply(lists, `[[`, "approved_gene")))
  cols <- lapply(names(lists), function(study) {
    d <- lists[[study]]
    row <- match(common, d$approved_gene)
    data.frame(probe = d$ID[row], logFC = d$logFC[row],
               P.Value = d$P.Value[row], check.names = FALSE)
  })
  names(cols) <- names(lists)
  out <- data.frame(approved_gene = common, stringsAsFactors = FALSE)
  sign <- do.call(cbind, lapply(cols, `[[`, "logFC"))
  out$direction <- ifelse(rowSums(sign > 0) == 4, "higher in lesions",
                   ifelse(rowSums(sign < 0) == 4, "lower in lesions",
                          "direction disagrees"))
  for (study in names(cols)) {
    out[[paste0(study,"_probe")]] <- cols[[study]]$probe
    out[[paste0(study,"_logFC")]] <- cols[[study]]$logFC
    out[[paste0(study,"_P.Value")]] <- cols[[study]]$P.Value
  }
  out
}
overlap_a <- build_overlap(primary_lists)
check(c(nrow(overlap_a), sum(overlap_a$direction == "higher in lesions"),
        sum(overlap_a$direction == "lower in lesions")),
      c(134, 86, 45), "8/14 four-way overlap / up / down")
stopifnot(setequal(overlap_a$approved_gene[overlap_a$direction == "direction disagrees"],
                   c("CELSR1", "HPGD", "PLA2G5")))
primary_lists$GSE25628 <- s25628$primary
overlap_b <- build_overlap(primary_lists)
check(c(nrow(overlap_b), sum(overlap_b$direction == "higher in lesions"),
        sum(overlap_b$direction == "lower in lesions")),
      c(94, 74, 19), "8/8 four-way overlap / up / down")
stopifnot(setequal(overlap_b$approved_gene[overlap_b$direction == "direction disagrees"],
                   "PLA2G5"))
save_csv(overlap_a, "four_series_primary_overlap_134.csv")
save_csv(overlap_b, "four_series_sensitivity_8v8_overlap_94.csv")

# Check identities and representative directions against CSVs already exported
# during the original interactive session. This is an independent provenance
# anchor, not a replacement for the original per-series RDS checkpoints.
for (item in list(list("four_series_primary_overlap_134.csv", overlap_a),
                  list("four_series_sensitivity_8v8_overlap_94.csv", overlap_b))) {
  earlier <- read.csv(source_file(item[[1]]), check.names = FALSE,
                      stringsAsFactors = FALSE)
  current <- item[[2]]
  stopifnot(setequal(earlier$approved_gene, current$approved_gene))
  i <- match(earlier$approved_gene, current$approved_gene)
  for (study in names(primary_lists)) {
    field <- paste0(study, "_logFC")
    stopifnot(max(abs(earlier[[field]] - current[[field]][i])) < 0.0003)
  }
  cat("Checked regenerated overlap against saved export:", item[[1]], "\n")
}
cat("SUCCESS: reconstructed R analysis matches documented counts and overlaps.\n")
