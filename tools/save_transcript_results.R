# Saves what DESeq2 makes of simulated Salmon results, for the tests.
# Usage: Rscript tools/save_transcript_results.R INPUT_FOLDER OUTPUT_PREFIX
#
# The transcripts are summed to genes here, in plain R that follows tximport's method, so that tximport itself
# is not needed. Where it is installed, its counts and lengths are compared with these, and a difference is an error.
suppressPackageStartupMessages(library(DESeq2))
options(digits = 17)
args <- commandArgs(TRUE)
samples <- read.delim(file.path(args[1], "samples.tsv"), row.names = 1, stringsAsFactors = TRUE)
files <- setNames(file.path(args[1], rownames(samples), "quant.sf"), rownames(samples))
table <- read.delim(file.path(args[1], "transcripts.tsv"))
quants <- lapply(files, read.delim)
owner <- table$gene[match(sub("\\..*", "", quants[[1]]$Name), table$transcript)]
genes <- sort(unique(owner[!is.na(owner)]), method = "radix")
owner <- factor(owner, levels = genes)
column <- function(name) sapply(quants, function(q) q[[name]])
per_gene <- function(values) {
  listed <- !is.na(owner)
  out <- rowsum(values[listed, ], as.character(owner[listed]))[genes, ]
  dimnames(out) <- list(genes, rownames(samples))
  out
}
abundance <- column("TPM")
effective <- column("EffectiveLength")
counts <- per_gene(column("NumReads"))
lengths <- per_gene(abundance * effective) / per_gene(abundance)
plain <- tapply(rowMeans(effective), owner, mean)
for (i in which(rowSums(is.nan(lengths)) > 0)) {
  known <- !is.nan(lengths[i, ])
  lengths[i, !known] <- if (any(known)) exp(mean(log(lengths[i, known]))) else plain[i]
}
if (requireNamespace("tximport", quietly = TRUE)) {
  txi <- tximport::tximport(files, type = "salmon", tx2gene = table, ignoreTxVersion = TRUE)
  stopifnot(all.equal(txi$counts[genes, ], counts, tolerance = 1e-12), all.equal(txi$length[genes, ], lengths, tolerance = 1e-12))
  cat("tximport gives the same counts and lengths\n")
} else {
  cat("tximport is not installed, so the counts and lengths were not compared with it\n")
}
txi <- list(abundance = per_gene(abundance), counts = counts, length = lengths, countsFromAbundance = "no")
dds <- DESeq(DESeqDataSetFromTximport(txi, samples, ~ condition), quiet = TRUE)
res <- results(dds)
ratio <- results(DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE))
shrunk <- lfcShrink(dds, coef = 2, type = "apeglm", quiet = TRUE)
save <- function(x, name) {
  write.table(cbind(gene = rownames(x), as.data.frame(x)), paste0(args[2], "_", name, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
save(counts, "counts")
save(lengths, "lengths")
save(cbind(as.data.frame(res), dispersion = dispersions(dds), shrunkLFC = shrunk$log2FoldChange, shrunkSD = shrunk$lfcSE, lrt = ratio$pvalue), "results")
cat(sum(res$padj < 0.1, na.rm = TRUE), "genes with padj < 0.1;", sum(mcols(dds)$replace, na.rm = TRUE), "with replaced counts\n")
