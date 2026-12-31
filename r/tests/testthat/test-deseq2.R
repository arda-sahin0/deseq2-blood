# Checks the package against results saved from R's DESeq2 in the project's testdata folder, against
# DESeq2 itself where it is installed, and in its handling of bad input.
data <- file.path("..", "..", "..", "testdata", "designs")

load_study <- function(name) {
  skip_if_not(dir.exists(data), "the project's testdata folder is not here")
  read <- function(end) read.delim(file.path(data, paste0(name, end, ".tsv")), row.names = 1)
  samples <- read("_samples")
  # R sorts groups by name; the saved results use the order in which they appear.
  for (v in names(samples)) if (is.character(samples[[v]])) samples[[v]] <- factor(samples[[v]], unique(samples[[v]]))
  list(counts = as.matrix(read("")), samples = samples)
}

expect_same <- function(got, want, tolerance = 1e-4) {
  expect_identical(rownames(got), rownames(want))
  for (v in c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")) {
    expect_identical(is.na(got[[v]]), is.na(want[[v]]), info = v)
    off <- abs(got[[v]] - want[[v]]) > 1e-6 + tolerance * abs(want[[v]])
    expect_identical(which(off), integer(), info = v)
    expect_false(any(is.nan(got[[v]])), info = v)
  }
}

run_original <- function(study, design, ...) {
  skip_if_not_installed("DESeq2")
  suppressMessages({
    dds <- DESeq2::DESeqDataSetFromMatrix(study$counts, study$samples, design)
    as.data.frame(DESeq2::results(DESeq2::DESeq(dds, quiet = TRUE), ...))
  })
}

test_that("results match those saved from DESeq2", {
  saved <- function(name) read.delim(file.path(data, paste0(name, "_r.tsv")))
  for (name in c("four", "three")) {
    s <- load_study(name)
    expect_same(deseq2(s$counts, s$samples, ~ condition), saved(name))
  }
  s <- load_study("paired")
  got <- deseq2(s$counts, s$samples, ~ pair + condition, shrink = TRUE)
  expect_same(got, saved("paired"))
  expect_equal(got$shrunkLFC, saved("paired")$shrunkLFC, tolerance = 0.005)
  s <- load_study("mixed")
  # A few genes differ slightly where DESeq2's backup method stops early.
  expect_same(deseq2(s$counts, s$samples, ~ batch + age + condition, c("condition", "low", "ctl")),
              saved("mixed_low_ctl"), 0.004)
})

test_that("the fallback trend works as in DESeq2", {
  for (name in c("hump", "few")) {
    s <- load_study(name)
    expect_message(got <- deseq2(s$counts, s$samples, ~ condition), "local regression")
    expect_same(got, read.delim(file.path(data, paste0(name, "_r.tsv"))), 1e-6)
    expect_identical(attr(got, "dispersionTrend"), "local")
  }
  s <- load_study("four")
  expect_no_message(got <- deseq2(s$counts, s$samples, ~ condition))
  expect_identical(attr(got, "dispersionTrend"), "parametric")
  flat <- matrix(50L, 5, 4, dimnames = list(paste0("g", 1:5), letters[1:4]))
  expect_error(deseq2(flat, data.frame(condition = factor(c("x", "x", "y", "y")), row.names = letters[1:4]), ~ condition),
               "no more than chance")
})

test_that("factor levels and contrasts work as in DESeq2", {
  s <- load_study("four")
  # Four groups, their order set by the levels and not by the samples.
  s$samples$condition <- factor(s$samples$condition, rev(levels(s$samples$condition)))
  expect_same(deseq2(s$counts, s$samples, ~ condition), run_original(s, ~ condition))
  # A contrast on a factor that is not last in the design.
  s <- load_study("paired")
  pairs <- levels(factor(s$samples$pair))
  s$samples$pair <- factor(s$samples$pair)
  contrast <- c("pair", pairs[3], pairs[2])
  expect_same(deseq2(s$counts, s$samples, ~ pair + condition, contrast),
              run_original(s, ~ pair + condition, contrast = contrast))
})

test_that("cutoffs work as in DESeq2", {
  s <- load_study("four")
  got <- deseq2(s$counts, s$samples, ~ condition, alpha = 0.05, lfcThreshold = 0.5)
  expect_same(got, read.delim(file.path(data, "four_cutoffs_r.tsv")))
  expect_same(deseq2(s$counts, s$samples, ~ condition, alpha = 0.01, lfcThreshold = 1),
              run_original(s, ~ condition, alpha = 0.01, lfcThreshold = 1))
  expect_error(deseq2(s$counts, s$samples, ~ condition, alpha = 1), "between 0 and 1")
  expect_error(deseq2(s$counts, s$samples, ~ condition, lfcThreshold = -1), "minimum fold change")
  expect_error(deseq2(s$counts, s$samples, ~ condition, alpha = "a"), "one number")
})

test_that("a measurement can be tested", {
  s <- load_study("mixed")
  expect_same(deseq2(s$counts, s$samples, ~ batch + age), run_original(s, ~ batch + age), 0.004)
  expect_error(deseq2(s$counts, s$samples, ~ batch + age, c("age", "1", "2")), "leave out contrast")
})

test_that("a DESeqDataSet gives the same as its parts", {
  skip_if_not_installed("DESeq2")
  s <- load_study("paired")
  s$samples$pair <- factor(s$samples$pair)
  dds <- DESeq2::DESeqDataSetFromMatrix(s$counts, s$samples, ~ pair + condition)
  want <- deseq2(s$counts, s$samples, ~ pair + condition)
  expect_identical(deseq2(dds), want)
  expect_no_warning(deseq2(DESeq2::DESeq(dds, quiet = TRUE)))
  DESeq2::sizeFactors(dds) <- rep(1, ncol(dds))
  expect_warning(deseq2(dds), "size factors stored")
  DESeq2::normalizationFactors(dds) <- matrix(1, nrow(dds), ncol(dds))
  expect_error(deseq2(dds), "normalizationFactors")
  expect_error(deseq2(dds, s$samples), "already has")
})

test_that("samples are matched by name", {
  s <- load_study("paired")
  s$samples$pair <- factor(s$samples$pair)
  want <- deseq2(s$counts, s$samples, ~ pair + condition)
  got <- deseq2(s$counts, s$samples[rev(seq_len(nrow(s$samples))), ], ~ pair + condition)
  expect_identical(got, want)
  expect_identical(names(attr(got, "sizeFactors")), colnames(s$counts))
})

test_that("shrinkage only adds columns", {
  s <- load_study("three")
  plain <- deseq2(s$counts, s$samples, ~ condition)
  shrunk <- deseq2(s$counts, s$samples, ~ condition, shrink = TRUE)
  expect_identical(names(shrunk), c(names(plain), "shrunkLFC", "shrunkSD"))
  for (v in names(plain)) expect_identical(shrunk[[v]], plain[[v]])
})

test_that("bad input is explained", {
  s <- load_study("paired")
  x <- s$counts
  s$samples$pair <- factor(s$samples$pair)
  try_it <- function(counts = x, samples = s$samples, design = ~ pair + condition, ...) deseq2(counts, samples, design, ...)
  with_value <- function(v) { y <- x; storage.mode(y) <- "double"; y[4, 3] <- v; y }
  for (v in c(1.5, -1, NA, Inf)) expect_error(try_it(with_value(v)), "whole numbers")
  expect_error(try_it(data.frame(gene = rownames(x), x)), "not numeric")
  expect_error(try_it(t(x)), "t\\(counts\\)")
  expect_error(try_it(samples = s$samples[-1, ]), "same samples")
  expect_error(try_it(design = ~ cell + condition), "no column called 'cell'")
  expect_error(try_it(design = ~ pair * condition), "interactions")
  expect_error(try_it(design = ~ 0 + condition), "intercept")
  expect_error(try_it(design = ~ 1), "nothing to compare")
  expect_error(try_it(contrast = c("condition", "mid", "ctl")), "not a group")
  expect_error(try_it(contrast = "condition"), "three names")
  expect_error(try_it(contrast = c("age", "a", "b")), "not in the design")
  bad <- s$samples
  bad$condition[1] <- NA
  expect_error(try_it(samples = bad), "missing values")
  bad <- s$samples
  bad$pair <- as.integer(bad$pair)
  expect_message(try_it(samples = bad), "whole numbers and is treated as a measurement")
})
