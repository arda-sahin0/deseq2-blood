# Counts the genes with outliers as the warning of DESeq2 1.54.2 does, for any version of DESeq2.
# Usage: count_outliers.R COUNTS.tsv SAMPLES.tsv DESIGN; prints the study, design, both counts and the version.
# countOutlierRows is copied from DESeq2 1.54.2 (LGPL >= 3).
suppressPackageStartupMessages(library(DESeq2))
countOutlierRows <- function(object) {
  dmm <- attr(object, "dispModelMatrix")
  if (is.null(dmm)) return(0)
  m <- nrow(dmm)
  p <- ncol(dmm)
  if (m <= p) return(0)
  cooksCutoff <- qf(.99, p, m - p)
  outlierRow <- rep(FALSE, nrow(object))
  if (!is.null(mcols(object)$maxCooks)) {
    outlierRow <- outlierRow | (!is.na(mcols(object)$maxCooks) &
                                mcols(object)$maxCooks > cooksCutoff)
  }
  if (!is.null(mcols(object)$replace)) {
    outlierRow <- outlierRow | (!is.na(mcols(object)$replace) &
                                mcols(object)$replace)
  }
  sum(outlierRow)
}
args <- commandArgs(TRUE)
counts <- as.matrix(read.delim(args[1], row.names = 1, check.names = FALSE))
samples <- read.delim(args[2], row.names = 1)[colnames(counts), , drop = FALSE]
measured <- regmatches(args[3], gregexpr("(?<=number\\()[^)]+", args[3], perl = TRUE))[[1]]
for (v in setdiff(names(samples), measured)) samples[[v]] <- factor(samples[[v]], unique(samples[[v]]))
design <- as.formula(paste("~", gsub("number\\(([^)]+)\\)", "\\1", args[3])))
dds <- DESeqDataSetFromMatrix(counts, samples, design)
dds <- suppressWarnings(suppressMessages(DESeq(dds, quiet = TRUE)))
cat(sub("\\.tsv$", "", basename(args[1])), args[3], countOutlierRows(dds), sum(!mcols(dds)$allZero),
    as.character(packageVersion("DESeq2")), sep = "\t")
cat("\n")
