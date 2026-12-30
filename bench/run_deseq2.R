# Usage: Rscript run_deseq2.R PREFIX [DESIGN [GROUP REFERENCE]]. Writes PREFIX_r.tsv, or
# PREFIX_GROUP_REFERENCE_r.tsv, and prints seconds for each part.
# With --shrink, adds the columns shrunkLFC and shrunkSD from lfcShrink(type = "apeglm").
# DESIGN is written as for the Blood program: "batch + number(age) + condition"; the last is compared.
t0 <- proc.time()[["elapsed"]]
suppressPackageStartupMessages(library(DESeq2))
t1 <- proc.time()[["elapsed"]]
args <- setdiff(commandArgs(TRUE), "--shrink")
shrink <- "--shrink" %in% commandArgs(TRUE)
prefix <- args[1]
design <- args[2]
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
pair <- args[-(1:2)]
chosen <- length(pair) == 2
res <- as.data.frame(if (chosen) results(dds, contrast = c(tail(terms, 1), pair)) else results(dds))
if (shrink) {
  fitted <- dds
  last <- length(resultsNames(dds))
  if (chosen) {
    # apeglm shrinks single coefficients, so make the chosen reference the first level.
    colData(fitted)[[tail(terms, 1)]] <- relevel(colData(fitted)[[tail(terms, 1)]], pair[2])
    fitted <- nbinomWaldTest(fitted, quiet = TRUE)
    last <- match(make.names(paste0(tail(terms, 1), "_", pair[1], "_vs_", pair[2])), resultsNames(fitted))
  }
  small <- lfcShrink(fitted, coef = last, type = "apeglm", quiet = TRUE)
  res$shrunkLFC <- small$log2FoldChange
  res$shrunkSD <- small$lfcSE
  cat(sprintf("prior scale %.17g\n", priorInfo(small)$prior.control$prior.scale))
}
t3 <- proc.time()[["elapsed"]]
res$dispersion <- dispersions(dds)
res[] <- lapply(res, function(v) sprintf("%.17g", v))
write.table(res, paste0(paste(c(prefix, if (chosen) pair), collapse = "_"), "_r.tsv"), sep = "\t", quote = FALSE)
cat(sprintf("load %.2f read %.2f analysis %.2f\n", t1 - t0, t2 - t1, t3 - t2))
