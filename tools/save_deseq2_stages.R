# Runs the original DESeq2 one stage at a time and saves every intermediate result.
# From the project folder: Rscript tools/save_deseq2_stages.R
suppressPackageStartupMessages(library(DESeq2))

out <- "testdata/deseq2"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# 17 significant digits, so every decimal number reads back exactly.
save_table <- function(x, name, id = "gene") {
  x <- as.data.frame(x)
  cells <- lapply(x, function(v) if (is.double(v)) sprintf("%.17g", v) else as.character(v))
  cells <- c(setNames(list(rownames(x)), id), cells)
  write.table(as.data.frame(cells, check.names = FALSE), file.path(out, name),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
save_values <- function(x, name) save_table(data.frame(value = unlist(x)), name, id = "name")
read_counts <- function(path) as.matrix(read.delim(path, row.names = 1, check.names = FALSE))

counts <- read_counts("testdata/deseq2_input.tsv")
samples <- read.delim("testdata/deseq2_samples.tsv", row.names = 1)
samples$condition <- factor(samples$condition, levels = c("A", "B"))
stopifnot(identical(colnames(counts), rownames(samples)))
dds <- DESeqDataSetFromMatrix(counts, samples, design = ~condition)

# 1. Size factors
dds <- estimateSizeFactors(dds)
save_values(sizeFactors(dds), "1_size_factors.tsv")
save_table(counts(dds, normalized = TRUE), "1_normalized_counts.tsv")

# 2. Gene-wise dispersion estimates
dds <- estimateDispersionsGeneEst(dds, quiet = TRUE)
save_table(mcols(dds), "2_dispersion_gene_wise.tsv")
save_table(assays(dds)[["mu"]], "2_mu.tsv")

# 3. Dispersion trend
dds <- estimateDispersionsFit(dds, fitType = "parametric", quiet = TRUE)
trend <- dispersionFunction(dds)
stopifnot(attr(trend, "fitType") == "parametric")
save_table(mcols(dds), "3_dispersion_trend.tsv")
save_values(attr(trend, "coefficients"), "3_trend_coefficients.tsv")

# 4. Final (shrunken) dispersions
dds <- estimateDispersionsMAP(dds, quiet = TRUE)
trend <- dispersionFunction(dds)
save_table(mcols(dds), "4_dispersion_final.tsv")
save_values(c(dispPriorVar = attr(trend, "dispPriorVar"),
              varLogDispEsts = attr(trend, "varLogDispEsts")), "4_prior.tsv")

# 5. Model fit and Wald test
dds <- nbinomWaldTest(dds, quiet = TRUE)
save_table(mcols(dds), "5_wald_test.tsv")
for (a in c("mu", "H", "cooks")) save_table(assays(dds)[[a]], paste0("5_", a, ".tsv"))

# 6. Final results: outlier removal, independent filtering, adjusted p-values
res <- results(dds)
save_table(res, "6_results.tsv")
save_values(c(alpha = metadata(res)$alpha,
              filterThreshold = unname(metadata(res)$filterThreshold)), "6_filtering.tsv")

# The stages above must equal DESeq2's normal one-call pipeline.
one_call <- as.data.frame(results(DESeq(DESeqDataSetFromMatrix(counts, samples, ~condition), quiet = TRUE)))
stopifnot(identical(one_call, as.data.frame(res)))

# 7. A dataset where DESeq() replaces outliers and refits those genes.
counts2 <- read_counts("testdata/replace_input.tsv")
samples2 <- read.delim("testdata/replace_samples.tsv", row.names = 1)
samples2$condition <- factor(samples2$condition, levels = c("A", "B"))
dds2 <- DESeq(DESeqDataSetFromMatrix(counts2, samples2, ~condition), quiet = TRUE)
res2 <- results(dds2)
save_table(cbind(as.data.frame(res2), dispersion = dispersions(dds2), replace = mcols(dds2)$replace,
                 betaIter = mcols(dds2)$betaIter), "7_replaced_results.tsv")

# 8. Helper functions.
x <- seq(0.02, 0.95, length.out = 50)
y <- c(round(60 + 40 * sin(3 * x[1:40])), round(30 - 20 * x[41:50])); y[12] <- 5
save_table(data.frame(x = x, y = y, fitted = lowess(y ~ x, f = 1 / 5)$y), "8_lowess.tsv", id = "row")
d <- expand.grid(y = c(0, 1, 7, 150, 40000), mu = c(0.001, 0.5, 9, 160, 30000), size = c(0.05, 0.9, 12, 1e4, 1e8))
save_table(cbind(d, log_density = dnbinom(d$y, mu = d$mu, size = d$size, log = TRUE)), "8_dnbinom.tsv", id = "row")
q <- data.frame(d1 = c(2, 2, 3, 3, 5, 2), d2 = c(10, 4, 12, 2, 95, 998))
save_table(cbind(q, f99 = qf(0.99, q$d1, q$d2)), "8_f_quantile.tsv", id = "row")

# Size factors for the table the existing Blood tests use.
old <- read_counts("testdata/counts.tsv")
save_values(estimateSizeFactorsForMatrix(old), "counts_size_factors.tsv")

writeLines(c(R.version.string, paste("DESeq2", packageVersion("DESeq2"))), file.path(out, "versions.txt"))
cat("Saved", length(list.files(out)), "files;", sum(res$padj < 0.1, na.rm = TRUE), "genes with padj < 0.1\n")
