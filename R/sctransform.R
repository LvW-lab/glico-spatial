#!/usr/bin/env Rscript
# SCTransform normalisation (Seurat) of a count matrix.
#
# Usage: Rscript sctransform.R <counts.csv> <meta.csv> <scale_data.csv>
#
# counts.csv      genes x spots raw counts, gene names in the first column
# meta.csv        spots x metadata, spot barcodes in the first column
# scale_data.csv  output: genes x spots Pearson residuals (variable genes)
#
# Used by step 1 when preprocess.normalization is "sctransform".
# Requires the Seurat package (and sctransform, installed with it).

suppressPackageStartupMessages({
  library(Seurat)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("usage: Rscript sctransform.R <counts.csv> <meta.csv> <scale_data.csv>")
}

counts <- read.csv(args[1], row.names = 1, check.names = FALSE)
meta_data <- read.csv(args[2], row.names = 1, check.names = FALSE)

obj <- CreateSeuratObject(counts = as.matrix(counts), meta.data = meta_data)
obj <- SCTransform(obj, verbose = FALSE)

scale_data <- GetAssayData(obj, assay = "SCT", layer = "scale.data")
write.csv(as.matrix(scale_data), file = args[3], row.names = TRUE)
