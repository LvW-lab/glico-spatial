#!/usr/bin/env Rscript
# Differential protein abundance (limma) for the GLICO proteomics companion data set.
#
# Usage: Rscript limma_glico_vs_controls.R <protein_table.txt> <output_dir> [lines]
#
# protein_table.txt  Perseus export, log2 intensities, tab-separated, with sample
#                    columns named <GLICO|Spheres|H9>_<line>_<replicate> (e.g.
#                    GLICO_3054_1, Spheres_3235_2, H9_3) plus 'Gene names' and
#                    'Protein names'. Conditioned-medium (_CM) and Pool columns are ignored.
# output_dir         where the top tables are written
# lines              comma-separated cell lines (default: 3117,3054,3235)
#
# Per cell line:
#   top_table_<line>_h9.txt      GLICO vs. H9 organoid
#   top_table_<line>sp_h9.txt    tumour spheres vs. H9 organoid
#   top_table_<line>.txt         GLICO vs. spheres, restricted to proteins up in
#                                GLICO vs. H9 (logFC >= 1): organoid-induced tumour proteins

suppressPackageStartupMessages({
  library(limma)
})

get_script_dir <- function() {
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg)) dirname(normalizePath(sub("^--file=", "", arg))) else "."
}
source(file.path(get_script_dir(), "functions.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("usage: Rscript limma_glico_vs_controls.R <protein_table.txt> <output_dir> [lines]")
}
input_file <- args[1]
output_dir <- args[2]
lines <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else c("3117", "3054", "3235")
lfc_min <- 1
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

raw <- read.table(input_file, stringsAsFactors = FALSE, quote = "", header = TRUE,
                  sep = "\t", check.names = FALSE)
sample_cols <- grep("^(GLICO|Spheres|H9)_([0-9]+_)?[0-9]+$", colnames(raw), value = TRUE)
data <- as.matrix(raw[, sample_cols])
rownames(data) <- get_gene_names(raw)

cols_of <- function(matrix_type, line = NULL) {
  pattern <- if (is.null(line)) sprintf("^%s_[0-9]+$", matrix_type)
             else sprintf("^%s_%s_[0-9]+$", matrix_type, line)
  grep(pattern, colnames(data), value = TRUE)
}

# limma on 'case' vs. 'control' columns, optionally on a subset of proteins
compare <- function(case_cols, control_cols, proteins = rownames(data)) {
  m <- data[rownames(data) %in% proteins, c(case_cols, control_cols), drop = FALSE]
  design <- cbind(control = 1,
                  difference = c(rep(1, length(case_cols)), rep(0, length(control_cols))))
  tt <- get_top_table(m, design)
  tt$gene <- rownames(tt)
  tt
}

write_table <- function(tt, name) {
  write.table(tt, file.path(output_dir, name), sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
  message(sprintf("%s: %d proteins", name, nrow(tt)))
}

h9 <- cols_of("H9")
for (line in lines) {
  glico <- cols_of("GLICO", line)
  spheres <- cols_of("Spheres", line)
  if (length(glico) < 2 || length(spheres) < 2 || length(h9) < 2) {
    warning(sprintf("line %s: fewer than two replicates in a group, skipped", line))
    next
  }
  glico_h9 <- compare(glico, h9)
  write_table(glico_h9, sprintf("top_table_%s_h9.txt", line))
  write_table(compare(spheres, h9), sprintf("top_table_%ssp_h9.txt", line))

  glico_up <- glico_h9$gene[glico_h9$logFC >= lfc_min]
  write_table(compare(glico, spheres, glico_up), sprintf("top_table_%s.txt", line))
}
