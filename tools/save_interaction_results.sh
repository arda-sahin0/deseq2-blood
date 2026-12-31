#!/bin/sh
# Saves R's DESeq2 results, with apeglm's shrunken fold changes, for effects in the studies of
# make_interaction_input.py, as testdata/designs/{cells,ages,threeway}_*_r.tsv.
cd "$(dirname "$0")/../testdata/designs" || exit 1
cat > /tmp/save_interactions_$$.R <<'R'
suppressPackageStartupMessages(library(DESeq2))
study <- commandArgs(TRUE)[1]
counts <- as.matrix(read.delim(paste0(study, ".tsv"), row.names = 1))
samples <- read.delim(paste0(study, "_samples.tsv"), row.names = 1)
for (v in names(samples)) if (is.character(samples[[v]])) samples[[v]] <- factor(samples[[v]], unique(samples[[v]]))
fit <- function(design) suppressMessages(DESeq(DESeqDataSetFromMatrix(counts, samples, design), quiet = TRUE))
# `change` alters the samples so that the effect becomes the coefficient `coef`, as lfcShrink needs.
save <- function(name, dds, res, coef, change = identity) {
  colData(dds) <- change(colData(dds))
  dds <- suppressMessages(nbinomWaldTest(dds, quiet = TRUE))
  shrunk <- suppressMessages(lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE))
  res <- as.data.frame(res)
  res$dispersion <- dispersions(dds)
  res$shrunkLFC <- shrunk$log2FoldChange
  res$shrunkSD <- shrunk$lfcSE
  write.table(signif(res, 12), paste0(study, "_", name, "_r.tsv"), sep = "\t", quote = FALSE)
}
if (study == "cells") {
  d <- fit(~ cell * drug)
  save("default", d, results(d), "cellC.drugtrt")
  save("in_B", d, results(d, contrast = list(c("drug_trt_vs_ctl", "cellB.drugtrt"))), "drug_trt_vs_ctl",
       function(s) { s$cell <- relevel(s$cell, "B"); s })
  save("C_vs_B", d, results(d, contrast = list("cellC.drugtrt", "cellB.drugtrt")), "cellC.drugtrt",
       function(s) { s$cell <- relevel(s$cell, "B"); s })
  save("low_trt", d, results(d, contrast = c("drug", "low", "trt")), "drug_low_vs_trt",
       function(s) { s$drug <- relevel(s$drug, "trt"); s })
  d <- fit(~ cell + cell:drug)
  save("nested", d, results(d, name = "cellB.drugtrt"), "cellB.drugtrt")
} else if (study == "ages") {
  d <- fit(~ age * drug)
  save("default", d, results(d), "age.drugtrt")
  save("at_1.5", d, results(d, contrast = c(0, 0, 1, 1.5)), "drug_trt_vs_ctl", function(s) { s$age <- s$age - 1.5; s })
  d <- fit(~ age + age:drug)
  save("alone", d, results(d), "age.drugtrt")
} else {
  d <- fit(~ sex * cell * drug)
  save("default", d, results(d), "sexm.cellB.drugtrt")
  save("m_B_vs_A", d, results(d, contrast = list(c("cellB.drugtrt", "sexm.cellB.drugtrt"))), "cellB.drugtrt",
       function(s) { s$sex <- relevel(s$sex, "m"); s })
}
R
for study in cells ages threeway; do Rscript /tmp/save_interactions_$$.R $study & done
wait
rm /tmp/save_interactions_$$.R
