#!/usr/bin/env Rscript
# 2-D LOESS smoothing of a per-spot score over the tissue.
#
# Usage: Rscript smooth_scores.R <input.csv> <output.csv> <span>
#
# input.csv  columns x, y (spot coordinates) and score
# output.csv the input plus smoothed_score and normalized_score (smoothed, rescaled to [0, 1])
# span       LOESS span: the fraction of spots used in each local fit (e.g. 0.02)
#
# Called by the Python pipeline (step 2); uses base R only.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("usage: Rscript smooth_scores.R <input.csv> <output.csv> <span>")
}
input_file <- args[1]
output_file <- args[2]
span <- as.numeric(args[3])
if (is.na(span) || span <= 0) stop("span must be a positive number")

data <- read.csv(input_file)
if (!all(c("x", "y", "score") %in% colnames(data))) {
  stop("the input must have columns 'x', 'y' and 'score'")
}

fit <- loess(score ~ x * y, data = data, span = span)
data$smoothed_score <- predict(fit)

rescale01 <- function(v) {
  rng <- range(v, na.rm = TRUE)
  if (diff(rng) == 0) {
    warning("all smoothed values are identical; normalized_score set to 0")
    return(rep(0, length(v)))
  }
  (v - rng[1]) / diff(rng)
}
data$normalized_score <- rescale01(data$smoothed_score)

write.csv(data[, c("x", "y", "score", "smoothed_score", "normalized_score")],
          output_file, row.names = FALSE)
