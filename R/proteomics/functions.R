# Helper functions for limma_glico_vs_controls.R

# Pick the first gene name of each protein group; fall back to the first protein
# name. Expects Perseus output with 'Gene names' and 'Protein names' columns.
get_gene_names <- function(data, gene_colname = "Gene names",
                           protein_colname = "Protein names") {
  genes <- strsplit(as.character(data[[gene_colname]]), ";")
  proteins <- strsplit(as.character(data[[protein_colname]]), ";")
  names <- vapply(seq_along(genes), function(i) {
    g <- genes[[i]][1]
    if (is.null(g) || is.na(g) || g == "") proteins[[i]][1] else g
  }, character(1))
  make.names(names, unique = TRUE)
}

# limma moderated t-test of the 'difference' coefficient, BH-adjusted.
get_top_table <- function(data, design) {
  fit <- limma::lmFit(data, design)
  fit <- limma::eBayes(fit)
  limma::topTable(fit, coef = "difference", adjust.method = "BH", number = nrow(data))
}
