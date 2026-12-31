# Saves DESeq2's variance stabilized counts: vst with 1000 genes, or with "all" varianceStabilizingTransformation.
# Usage: Rscript bench/run_vst.R COUNTS.tsv SAMPLES.tsv OUTPUT.tsv 1000|all [DESIGN [LENGTHS.tsv]]
# Counts are rounded, as DESeq2 does for transcript estimates. Without a design (or with 1) the transformation is blind to the groups.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(TRUE)
table <- function(path) as.matrix(read.delim(path, row.names = 1, check.names = FALSE))
samples <- read.delim(args[2], row.names = 1)
samples[] <- lapply(samples, function(v) factor(v, levels = unique(v)))
blind <- length(args) < 5 || args[5] == "1"
design <- if (blind) ~ 1 else as.formula(paste("~", args[5]))
dds <- DESeqDataSetFromMatrix(round(table(args[1])), samples, design)
if (length(args) > 5) assays(dds)[["avgTxLength"]] <- table(args[6])
started <- proc.time()[[3]]
v <- if (args[4] == "all") varianceStabilizingTransformation(dds, blind = blind) else vst(dds, blind = blind, nsub = as.integer(args[4]))
took <- proc.time()[[3]] - started
out <- data.frame(gene = rownames(v), apply(assay(v), 2, sprintf, fmt = "%.17g"), check.names = FALSE)
write.table(out, args[3], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("%s: %.1f s\n", basename(args[3]), took))
