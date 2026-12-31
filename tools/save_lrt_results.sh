#!/bin/sh
# Saves R's DESeq2 results of likelihood ratio tests as testdata/designs/*_lrt_r.tsv and
# testdata/{deseq2,replace}_lrt_r.tsv. DESeq2 replaces outliers in the last one.
cd "$(dirname "$0")/../testdata" || exit 1
cat > /tmp/save_lrt_$$.R <<'R'
suppressPackageStartupMessages(library(DESeq2))
a <- commandArgs(TRUE)
counts <- as.matrix(read.delim(a[1], row.names = 1))
samples <- read.delim(a[2], row.names = 1)
for (v in names(samples)) if (is.character(samples[[v]])) samples[[v]] <- factor(samples[[v]], unique(samples[[v]]))
dds <- DESeqDataSetFromMatrix(counts, samples, as.formula(a[4]))
dds <- suppressMessages(DESeq(dds, test = "LRT", reduced = as.formula(a[5]), quiet = TRUE))
res <- as.data.frame(results(dds))
res$dispersion <- dispersions(dds)
write.table(signif(res, 12), a[3], sep = "\t", quote = FALSE)
R
save() { Rscript /tmp/save_lrt_$$.R "designs/$1.tsv" "designs/$1_samples.tsv" "designs/$1_lrt_r.tsv" "$2" "$3" & }
save four "~ condition" "~ 1"
save mixed "~ batch + age + condition" "~ batch + age"
save cells "~ cell * drug" "~ cell + drug"
Rscript /tmp/save_lrt_$$.R deseq2_input.tsv deseq2_samples.tsv deseq2_lrt_r.tsv "~ condition" "~ 1" &
Rscript /tmp/save_lrt_$$.R replace_input.tsv replace_samples.tsv replace_lrt_r.tsv "~ condition" "~ 1" &
wait
rm /tmp/save_lrt_$$.R
