# Lays out the two real Salmon and kallisto studies in realdata/ the way the port reads them.
# Usage: Rscript bench/prepare_transcripts.R REALDATA_FOLDER OUTPUT_FOLDER
suppressPackageStartupMessages(library(S4Vectors))
args <- commandArgs(TRUE)
save <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
unpack <- function(from, to) {
  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  writeLines(readLines(from), to)
}

real <- file.path(args[1], "macrophage_salmon")
out <- file.path(args[2], "macrophage")
about <- read.csv(file.path(real, "coldata.csv"))
for (s in about$names) unpack(file.path(real, "quants", s, "quant.sf.gz"), file.path(out, s, "quant.sf"))
save(data.frame(sample = about$names, line = about$line_id, condition = about$condition_name,
  ifng = ifelse(grepl("IFNg", about$condition_name), "yes", "no"),
  salmonella = ifelse(grepl("SL1344", about$condition_name), "yes", "no")), file.path(out, "samples.tsv"))
tables <- new.env()
load(file.path(real, "macro_tx2gene.rda"), tables)
save(as.data.frame(tables$macro_tx2gene)[c("tx_name", "gene_id")], file.path(out, "transcripts.tsv"))

real <- file.path(args[1], "airway_kallisto")
out <- file.path(args[2], "airway")
about <- read.csv(file.path(args[1], "airway", "airway_metadata.csv"))
for (s in about$id) unpack(file.path(real, "kallisto", s, "abundance.tsv.gz"), file.path(out, s, "abundance.tsv"))
save(data.frame(sample = about$id, line = about$celltype, condition = about$dex), file.path(out, "samples.tsv"))
save(read.delim(file.path(real, "Homo_sapiens.GRCh38.tx2gene.tsv.gz"))[c("tx_id", "gene_id")], file.path(out, "transcripts.tsv"))
