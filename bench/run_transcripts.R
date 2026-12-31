# Runs R's DESeq2 on Salmon or kallisto results laid out by prepare_transcripts.R.
# Usage: Rscript bench/run_transcripts.R FOLDER OUTPUT_PREFIX DESIGN [GROUP REFERENCE | - -] [REDUCED]
# With "- -" the last coefficient is reported. Uses tximport where it is installed, and otherwise sums the
# transcripts to genes in plain R that follows tximport's method; it says which.
suppressPackageStartupMessages(library(DESeq2))
options(digits = 17)
args <- commandArgs(TRUE)
samples <- read.delim(file.path(args[1], "samples.tsv"), row.names = 1)
samples[] <- lapply(samples, function(v) factor(v, levels = unique(v)))
kallisto <- file.exists(file.path(args[1], rownames(samples)[1], "abundance.tsv"))
files <- setNames(file.path(args[1], rownames(samples), if (kallisto) "abundance.tsv" else "quant.sf"), rownames(samples))
table <- read.delim(file.path(args[1], "transcripts.tsv"))

summarise <- function() {
  wanted <- if (kallisto) c("target_id", "tpm", "eff_length", "est_counts") else c("Name", "TPM", "EffectiveLength", "NumReads")
  quants <- lapply(files, function(f) read.delim(f)[wanted])
  stopifnot(all(sapply(quants, function(q) identical(q[[1]], quants[[1]][[1]]))))
  owner <- table[[2]][match(quants[[1]][[1]], table[[1]])]
  used <- !is.na(owner)
  cat(sum(!used), "transcripts not in the table\n")
  column <- function(k) sapply(quants, function(q) q[[k]][used])
  owner <- owner[used]
  abundance <- column(2)
  effective <- column(3)
  counts <- rowsum(column(4), owner)
  lengths <- rowsum(abundance * effective, owner) / rowsum(abundance, owner)
  plain <- tapply(rowMeans(effective), owner, mean)[rownames(lengths)]
  for (i in which(rowSums(is.nan(lengths)) > 0)) {
    known <- !is.nan(lengths[i, ])
    lengths[i, !known] <- if (any(known)) exp(mean(log(lengths[i, known]))) else plain[i]
  }
  list(abundance = rowsum(abundance, owner), counts = counts, length = lengths, countsFromAbundance = "no")
}
if (requireNamespace("tximport", quietly = TRUE)) {
  txi <- suppressMessages(tximport::tximport(files, type = if (kallisto) "kallisto" else "salmon", tx2gene = table))
  own <- summarise()
  genes <- rownames(own$counts)
  cat("tximport used; largest difference from plain R: counts", max(abs(txi$counts[genes, ] - own$counts)),
    "lengths", max(abs(txi$length[genes, ] / own$length - 1)), "\n")
} else {
  cat("tximport is not installed; summed in plain R\n")
  txi <- summarise()
}
design <- as.formula(paste("~", args[3]))
started <- proc.time()[[3]]
dds <- DESeq(suppressMessages(DESeqDataSetFromTximport(txi, samples, design)), quiet = TRUE)
last <- tail(all.vars(design), 1)
if (length(args) < 4 || args[4] == "-") {
  res <- results(dds)
  coefficient <- tail(resultsNames(dds), 1)
} else {
  res <- results(dds, contrast = c(last, args[4], args[5]))
  coefficient <- paste(last, args[4], "vs", args[5], sep = "_")
}
took <- proc.time()[[3]] - started
out <- cbind(gene = rownames(res), as.data.frame(res), dispersion = dispersions(dds))
if (length(args) > 5) {
  ratio <- results(DESeq(dds, test = "LRT", reduced = as.formula(paste("~", args[6])), quiet = TRUE))
  out[c("stat", "pvalue", "padj")] <- as.data.frame(ratio)[c("stat", "pvalue", "padj")]
} else {
  shrunk <- lfcShrink(dds, coef = coefficient, type = "apeglm", quiet = TRUE)
  out$shrunkLFC <- shrunk$log2FoldChange
  out$shrunkSD <- shrunk$lfcSE
}
write.table(out, paste0(args[2], ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cbind(gene = rownames(dds), as.data.frame(counts(dds))), paste0(args[2], "_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cbind(gene = rownames(dds), as.data.frame(txi$length)), paste0(args[2], "_lengths.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("DESeq2 took %.1f s; %d genes with padj < 0.1; %d with replaced counts\n", took, sum(out$padj < 0.1, na.rm = TRUE), sum(mcols(dds)$replace, na.rm = TRUE)))
