# deseq2blood

DESeq2 differential expression analysis in R, computed by a port of DESeq2 to Blood.

```r
library(deseq2blood)

res <- deseq2(counts, samples, ~ batch + condition,
              contrast = c("condition", "treated", "control"), shrink = TRUE)
head(res[order(res$padj), ])
```

It is an unofficial, early version. Do not use it for research yet.

## Install

In R on Linux x86-64 (or in WSL), with a C compiler:

```r
install.packages("https://github.com/arda-sahin0/deseq2-blood/releases/download/v0.1.0/deseq2blood_0.1.0.tar.gz", repos = NULL)
```

## Use

It takes the same inputs as DESeq2: a count matrix with genes as rows, a data frame of samples, a design
formula and a contrast. If you already have a `DESeqDataSet`, pass it instead:

```r
res <- deseq2(dds)   # like results(DESeq(dds))
```

For Salmon or kallisto results, pass what tximport returns (this is newer than release 0.1.0, so it needs a build
from the source code for now):

```r
txi <- tximport::tximport(files, type = "salmon", tx2gene = tx2gene)
res <- deseq2(txi, samples, ~ condition)
```

As with `DESeqDataSetFromTximport`, the counts are rounded and corrected for average transcript length. A
`DESeqDataSet` made that way works too.

The result is a data frame with the columns of `results(DESeq(dds))`, plus `dispersion`. `shrink = TRUE`
adds `shrunkLFC` and `shrunkSD`, close to `lfcShrink(type = "apeglm")`. `alpha` and `lfcThreshold` work as
in DESeq2's `results()`. See `?deseq2` for the rest.

It uses all available processor threads. On a shared computer, limit them with `threads = 2`, for example;
the results are the same.

As in DESeq2, numeric columns are measurements, so make batch numbers a `factor()`; the first level of a
factor is its reference; and without a contrast, the last level of the last variable is compared with its
first. Samples are matched by name when `samples` has row names. Design matrices, weights
and normalization factors of your own are not supported and stop with an error; the project's main README lists the
other limits.

## Three or more groups

`reduced` gives a likelihood ratio test, like `DESeq(dds, test = "LRT", reduced = ~ batch)`:

```r
deseq2(counts, samples, ~ batch + condition, reduced = ~ batch)   # does condition matter at all?
```

A `DESeqDataSet` that was already tested this way still needs `reduced` again; otherwise you get the Wald test.

## PCA, heatmaps and clustering

`deseq2_vst()` gives the matrix that `assay(vst(dds))` gives in DESeq2. It is newer than release 0.1.0, and has its own
name so that it does not hide DESeq2's `vst()`:

```r
stable <- deseq2_vst(counts)                                    # does not know the groups
stable <- deseq2_vst(counts, samples, ~ batch + condition, blind = FALSE)
stable <- deseq2_vst(dds)

varied <- order(apply(stable, 1, var), decreasing = TRUE)[1:500]
pca <- prcomp(t(stable[varied, ]))
```

## Interactions

With `~ cell * drug`, the effect of a drug may differ between cell lines:

```r
drug <- c("drug", "treated", "control")
deseq2(counts, samples, ~ cell * drug, drug, within = c(cell = "B"))          # the effect in B
deseq2(counts, samples, ~ cell * drug, drug, between = c("cell", "B", "A"))   # how much larger it is in B than in A
deseq2(counts, samples, ~ cell * drug, drug)                                  # the effect in the first cell line
deseq2(counts, samples, ~ cell * drug)                                        # the last coefficient, as in DESeq2
```

`within` and `between` replace DESeq2's list contrasts and `name`, so you need no coefficient names.

## Small differences from DESeq2

DESeq2's own fold changes move slightly when the levels of another factor, such as batch, are listed in a
different order, because its search stops a little early. This port finds the exact answer. On the airway
study, 38 genes' fold changes differed by more than 0.1% (at most 3%) for this reason; with batches in
the order of the samples, none did. The significant genes were the same either way.

## Build and test

To build it from the source code you need Linux x86-64 (or WSL), R 4.1 or later with a C compiler, Blood 0.0.28 and Clang. From the project
folder:

```sh
sh tools/build_r.sh
R CMD INSTALL --preclean --clean r
Rscript -e 'testthat::test_local("r", load_package = "installed")'
```

`R CMD check` gives two warnings: the package contains a compiled library, and that library can call
`_exit` and `printf`, which come with Blood's runtime. Both would need sorting out before submitting
the package to CRAN or Bioconductor.

## License

LGPL 3 or later. This is a modified version of DESeq2 1.46.0, by Michael Love, Constantin Ahlmann-Eltze, Kwame
Forbes, Simon Anders and Wolfgang Huber, rewritten in another language; they have no part in it. The source is
at https://github.com/arda-sahin0/deseq2-blood. The compiled library also contains parts of Blood; see
`BLOOD-NOTICES.txt`.
