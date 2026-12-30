# Usage: Rscript run_deseq2.R PREFIX. Writes PREFIX_r.tsv and prints seconds for each part.
t0 <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(library(DESeq2))
t1 <- proc.time()[["elapsed"]]
prefix <- commandArgs(TRUE)[1]
counts <- as.matrix(read.delim(paste0(prefix, ".tsv"), row.names = 1))
samples <- read.delim(paste0(prefix, "_samples.tsv"), row.names = 1, stringsAsFactors = TRUE)
t2 <- proc.time()[["elapsed"]]
dds <- DESeq(DESeqDataSetFromMatrix(counts, samples, ~condition), quiet = TRUE)
res <- as.data.frame(results(dds))
t3 <- proc.time()[["elapsed"]]
res[] <- lapply(res, function(v) sprintf("%.17g", v))
write.table(res, paste0(prefix, "_r.tsv"), sep = "\t", quote = FALSE)
cat(sprintf("load %.2f read %.2f analysis %.2f\n", t1 - t0, t2 - t1, t3 - t2))
