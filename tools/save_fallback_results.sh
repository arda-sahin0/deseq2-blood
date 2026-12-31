#!/bin/sh
# Saves R's DESeq2 results for the studies of make_fallback_input.py, as testdata/designs/*_r.tsv, and
# the local regression itself for `few`: few_points.tsv (what it was fitted to) and few_curve.tsv (its
# height within and beyond the points).
cd "$(dirname "$0")/../testdata/designs" || exit 1
for name in hump few short; do Rscript ../../bench/run_deseq2.R $name condition & done
wait
Rscript - <<'R'
suppressPackageStartupMessages(library(DESeq2))
s <- read.delim("few_samples.tsv", row.names = 1, stringsAsFactors = TRUE)
d <- DESeqDataSetFromMatrix(as.matrix(read.delim("few.tsv", row.names = 1)), s, ~ condition)
m <- mcols(estimateDispersionsGeneEst(estimateSizeFactors(d), quiet = TRUE))
use <- which(m$dispGeneEst > 1e-6)
points <- data.frame(mean = m$baseMean[use], dispersion = m$dispGeneEst[use])
curve <- DESeq2:::localDispersionFit(points$mean, points$dispersion, minDisp = 1e-8)
range <- range(log(points$mean))
at <- exp(seq(range[1] - 3, range[2] + 3, length.out = 60))
save <- function(x, file) write.table(lapply(x, sprintf, fmt = "%.17g"), file, sep = "\t", quote = FALSE, row.names = FALSE)
save(points, "few_points.tsv")
save(data.frame(mean = at, dispersion = curve(at)), "few_curve.tsv")
R
