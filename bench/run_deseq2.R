# Usage: Rscript run_deseq2.R PREFIX [DESIGN]. Writes PREFIX_r.tsv and prints seconds for each part.
# DESIGN is written as for the Blood program: "batch + number(age) + condition"; the last is compared.
t0 <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(library(DESeq2))
t1 <- proc.time()[["elapsed"]]
prefix <- commandArgs(TRUE)[1]
design <- commandArgs(TRUE)[2]
if (is.na(design)) design <- "condition"
counts <- as.matrix(read.delim(paste0(prefix, ".tsv"), row.names = 1))
samples <- read.delim(paste0(prefix, "_samples.tsv"), row.names = 1, colClasses = "character")
terms <- trimws(strsplit(design, "+", fixed = TRUE)[[1]])
numeric <- grepl("^number\\(", terms)
terms <- sub("^number\\((.*)\\)$", "\\1", terms)
# The first level seen is the reference, as in the Blood program.
for (i in seq_along(terms)) {
  v <- samples[[terms[i]]]
  samples[[terms[i]]] <- if (numeric[i]) as.numeric(v) else factor(v, levels = unique(v))
}
t2 <- proc.time()[["elapsed"]]
dds <- DESeq(DESeqDataSetFromMatrix(counts, samples, reformulate(terms)), quiet = TRUE)
res <- as.data.frame(results(dds))
t3 <- proc.time()[["elapsed"]]
res$dispersion <- dispersions(dds)
res[] <- lapply(res, function(v) sprintf("%.17g", v))
write.table(res, paste0(prefix, "_r.tsv"), sep = "\t", quote = FALSE)
cat(sprintf("load %.2f read %.2f analysis %.2f\n", t1 - t0, t2 - t1, t3 - t2))
