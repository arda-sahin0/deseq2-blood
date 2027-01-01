# Times one analysis in R with this port's R package, DESeq2, or DESeq2 using glmGamPoi, and saves its table.
#
# Usage: run_r_tools.R port|deseq2|glmgampoi PREFIX CORES [DESIGN]; PREFIX comes from make_input.py or
# prepare_real.py, and CORES may be "all". The last column of DESIGN, such as "batch + condition", is compared: its
# last group with its first. Writes PREFIX_r_TOOL.tsv and prints the seconds for the analysis alone, without loading
# packages or reading the files, and the peak memory in MB of the main process.
#
# glmGamPoi has no Wald test in DESeq2, so it is run as DESeq2's help page says, with a likelihood ratio test.
args <- commandArgs(TRUE)
tool <- args[1]
prefix <- args[2]
cores <- if (args[3] == "all") parallel::detectCores() else as.integer(args[3])
design <- if (length(args) > 3) args[4] else "condition"
suppressPackageStartupMessages({
  library(DESeq2)
  if (tool == "glmgampoi") library(glmGamPoi)
  if (tool == "port") library(deseq2blood)
})
counts <- as.matrix(read.delim(paste0(prefix, ".tsv"), row.names = 1))
samples <- read.delim(paste0(prefix, "_samples.tsv"), row.names = 1, colClasses = "character")
samples[] <- lapply(samples, function(v) factor(v, levels = unique(v)))
terms <- trimws(strsplit(design, "+", fixed = TRUE)[[1]])
start <- proc.time()[["elapsed"]]
if (tool == "port") {
  result <- deseq2(counts, samples, reformulate(terms), threads = cores)
} else {
  dds <- DESeqDataSetFromMatrix(counts, samples, reformulate(terms))
  if (tool == "glmgampoi") {
    if (cores > 1) stop("glmGamPoi uses one core here")
    simpler <- if (length(terms) > 1) reformulate(head(terms, -1)) else ~ 1
    dds <- DESeq(dds, test = "LRT", reduced = simpler, fitType = "glmGamPoi", quiet = TRUE)
  } else if (cores > 1) {
    dds <- DESeq(dds, quiet = TRUE, parallel = TRUE, BPPARAM = BiocParallel::MulticoreParam(cores))
  } else {
    dds <- DESeq(dds, quiet = TRUE)
  }
  result <- as.data.frame(results(dds))
}
seconds <- proc.time()[["elapsed"]] - start
peak <- as.numeric(gsub("\\D", "", grep("VmHWM", readLines("/proc/self/status"), value = TRUE))) / 1024
write.table(signif(result, 12), paste0(prefix, "_r_", tool, ".tsv"), sep = "\t", quote = FALSE)
cat(sprintf("%s\t%s\t%s\t%s\t%.2f\t%.0f\n", tool, basename(prefix), design, args[3], seconds, peak))
