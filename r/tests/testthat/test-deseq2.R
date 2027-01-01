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

test_that("interactions work as in DESeq2", {
  s <- load_study("cells")
  saved <- function(name) read.delim(file.path(data, paste0("cells_", name, "_r.tsv")))
  run <- function(...) deseq2(s$counts, s$samples, ~ cell * drug, ...)
  drug <- c("drug", "trt", "ctl")
  expect_message(got <- run(), "between cell C and cell A")
  expect_same(got, saved("default"))
  expect_no_message(got <- run(contrast = drug, within = c(cell = "B"), shrink = TRUE))
  expect_same(got, saved("in_B"))
  expect_equal(got$shrunkLFC, saved("in_B")$shrunkLFC, tolerance = 0.01)
  expect_same(run(contrast = drug, between = c("cell", "C", "B")), saved("C_vs_B"))
  expect_same(run(contrast = c("drug", "low", "trt")), saved("low_trt"))
  expect_same(deseq2(s$counts, s$samples, ~ cell + cell:drug, drug, within = list(cell = "B")), saved("nested"))
  expect_same(run(contrast = drug), run_original(s, ~ cell * drug, contrast = drug))
  # The factor that comes first can be compared too, and the levels set what is the reference.
  s$samples$cell <- relevel(s$samples$cell, "C")
  expect_same(run(contrast = c("cell", "A", "B")), run_original(s, ~ cell * drug, contrast = c("cell", "A", "B")))
  expect_same(suppressMessages(run()), run_original(s, ~ cell * drug))
  expect_same(deseq2(s$counts, s$samples, ~ cell * drug + drug, contrast = drug), run_original(s, ~ cell * drug, contrast = drug))
  expect_error(run(contrast = drug, within = "B"), "must be named")
  expect_error(run(contrast = drug, within = c(cell = "D")), "not a group of 'cell'")
  expect_error(run(contrast = drug, between = c("cell", "B")), "three names")
  expect_error(deseq2(s$counts, s$samples, ~ cell + drug, drug, within = c(cell = "B")), "no interaction")
})

test_that("interactions with a measurement and of three factors work as in DESeq2", {
  drug <- c("drug", "trt", "ctl")
  s <- load_study("ages")
  expect_same(deseq2(s$counts, s$samples, ~ age * drug, drug, within = c(age = 1.5)),
              read.delim(file.path(data, "ages_at_1.5_r.tsv")))
  s <- load_study("threeway")
  expect_same(deseq2(s$counts, s$samples, ~ sex * cell * drug, drug, within = c(sex = "m"), between = c("cell", "B", "A")),
              read.delim(file.path(data, "threeway_m_B_vs_A_r.tsv")))
  expect_same(suppressMessages(deseq2(s$counts, s$samples, ~ sex * cell * drug)),
              read.delim(file.path(data, "threeway_default_r.tsv")))
})

test_that("threads change nothing, also in forked processes", {
  s <- load_study("cells")
  run <- function(threads = NULL) deseq2(s$counts, s$samples, ~ cell + drug, c("drug", "trt", "ctl"), shrink = TRUE, threads = threads)
  want <- run()
  expect_identical(run(1), want)
  expect_identical(run(3), want)
  for (wrong in list(0, 1.5, NA, "2", c(1, 2))) expect_error(run(wrong), "threads must be")
  skip_on_os("windows")
  # Threads do not survive a fork, so a child process must start its own.
  jobs <- lapply(1:2, function(i) parallel::mcparallel(run()))
  got <- list()
  deadline <- Sys.time() + 30
  while (length(got) < 2 && Sys.time() < deadline) {
    got <- c(got, Filter(Negate(is.null), parallel::mccollect(jobs[!vapply(jobs, function(j) as.character(j$pid), "") %in% names(got)], wait = FALSE, timeout = 1)))
  }
  if (length(got) < 2) tools::pskill(vapply(jobs, function(j) j$pid, 1L))
  expect_length(got, 2)
  for (one in got) expect_identical(one, want)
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

test_that("likelihood ratio tests work as in DESeq2", {
  saved <- function(name) read.delim(file.path(data, paste0(name, "_lrt_r.tsv")))
  s <- load_study("four")
  got <- deseq2(s$counts, s$samples, ~ condition, reduced = ~ 1)
  expect_same(got, saved("four"))
  expect_identical(attr(got, "test"), "LRT")
  expect_error(deseq2(s$counts, s$samples, ~ condition, reduced = ~ batch), "not in the design")
  expect_error(deseq2(s$counts, s$samples, ~ condition, reduced = ~ condition), "left out")
  expect_error(deseq2(s$counts, s$samples, ~ condition, reduced = "1"), "must be a formula")
  expect_error(deseq2(s$counts, s$samples, ~ condition, reduced = ~ 1, lfcThreshold = 1), "cannot be combined")
  s <- load_study("mixed")
  expect_same(deseq2(s$counts, s$samples, ~ batch + age + condition, reduced = ~ batch + age), saved("mixed"), 0.002)
  s <- load_study("cells")
  expect_same(suppressMessages(deseq2(s$counts, s$samples, ~ cell * drug, reduced = ~ cell + drug)), saved("cells"))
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

test_that("many outliers give a warning, as in newer versions of DESeq2", {
  s <- load_study("paired")
  saved <- read.delim(file.path(dirname(data), "outliers_r.tsv"))
  for (design in c("condition", "pair + condition")) {
    formula <- as.formula(paste("~", design))
    want <- saved[saved$study == "paired" & saved$design == design, ]
    many <- design == "condition"
    given <- capture_warnings(got <- deseq2(s$counts, s$samples, formula))
    expect_length(given, as.integer(many))
    if (many) expect_match(given, "^12 of 400 genes with reads \\(3.0%\\) have an outlier count")
    expect_identical(attr(got, "genesWithOutliers"), want$outliers)
    expect_identical(attr(got, "genesWithReads"), want$expressed)
  }
})

test_that("the warning appears when DESeq2's own does", {
  skip_if_not_installed("DESeq2", "1.54.2")
  # Later versions no longer replace outliers and look for them in another way.
  skip_if(packageVersion("DESeq2") >= "1.55", "this version of DESeq2 finds outliers in another way")
  seen <- 0
  for (case in list(list("paired", ~ condition), list("paired", ~ pair + condition), list("mixed", ~ condition),
                    list("cells", ~ cell * drug), list("cells", ~ drug), list("four", ~ condition), list("hump", ~ condition))) {
    s <- load_study(case[[1]])
    dds <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(s$counts, s$samples, case[[2]]))
    theirs <- grep("many outliers", capture_warnings(suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))), value = TRUE)
    ours <- capture_warnings(got <- suppressMessages(deseq2(dds)))
    expect_length(ours, length(theirs))
    if (length(theirs)) {
      seen <- seen + 1
      expect_match(theirs, sprintf("has %d of %d non-zero rows", attr(got, "genesWithOutliers"), attr(got, "genesWithReads")))
    }
  }
  expect_gte(seen, 3)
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
  expect_error(try_it(design = ~ pair * condition), "no replicates")
  expect_error(try_it(contrast = list("a", "b")), "within and between")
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

load_quants <- function() {
  folder <- file.path(data, "..", "transcripts")
  skip_if_not(dir.exists(folder), "the project's testdata folder is not here")
  read <- function(name) read.delim(file.path(folder, name), row.names = 1)
  samples <- read("samples.tsv")
  samples$condition <- factor(samples$condition)
  # Shaped like the result of tximport, from the same method.
  list(txi = list(abundance = NULL, counts = as.matrix(read("r_counts.tsv")), length = as.matrix(read("r_lengths.tsv")),
                  countsFromAbundance = "no"),
       samples = samples, want = read("r_results.tsv"))
}

test_that("the result of tximport is corrected for transcript lengths", {
  s <- load_quants()
  got <- deseq2(s$txi, s$samples, ~ condition, shrink = TRUE)
  expect_same(got, s$want)
  expect_lte(sum(abs(got$shrunkLFC - s$want$shrunkLFC) > 0.02, na.rm = TRUE), 3)
  # Counts that were already scaled need no correction.
  scaled <- s$txi
  scaled$countsFromAbundance <- "lengthScaledTPM"
  expect_equal(deseq2(scaled, s$samples, ~ condition), deseq2(round(s$txi$counts), s$samples, ~ condition))
})

test_that("a DESeqDataSet made from tximport is corrected too", {
  skip_if_not_installed("DESeq2")
  s <- load_quants()
  dds <- suppressMessages(DESeq2::DESeqDataSetFromTximport(s$txi, s$samples, ~ condition))
  expect_same(deseq2(dds), s$want)
  expect_same(deseq2(suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))), s$want)
})

test_that("unusable tximport results are explained", {
  s <- load_quants()
  change <- function(...) utils::modifyList(s$txi, list(...))
  expect_error(deseq2(change(length = s$txi$length * 0), s$samples, ~ condition), "above zero")
  expect_error(deseq2(change(length = s$txi$length[-1, ]), s$samples, ~ condition), "one for each count")
  expect_error(deseq2(change(countsFromAbundance = "dtuScaledTPM"), s$samples, ~ condition), "not supported")
  expect_error(deseq2(list(1, 2), s$samples, ~ condition), "result of tximport")
})

test_that("transformed counts match those saved from DESeq2", {
  check <- function(got, name, folder = data) {
    want <- as.matrix(read.delim(file.path(folder, paste0(name, ".tsv")), row.names = 1))
    expect_identical(dimnames(got), dimnames(want))
    expect_lt(max(abs(got - want)), 1e-6)
  }
  s <- load_study("mixed")
  check(deseq2_vst(s$counts, s$samples, ~ batch + condition, blind = FALSE, nsub = 200), "mixed_vst_r")
  s <- load_study("few")
  expect_message(got <- deseq2_vst(s$counts), "local regression")
  check(got, "few_vst_r")
  lengths <- 1000 + 100 * (((row(s$counts) - 1) * 7 + (col(s$counts) - 1) * 3) %% 11)
  txi <- list(counts = s$counts, length = lengths, countsFromAbundance = "no")
  check(suppressMessages(deseq2_vst(txi, nsub = NULL, threads = 1)), "few_lengths_vst_r")
  s <- load_quants()
  check(deseq2_vst(s$txi, nsub = NULL), "r_vst", file.path(data, "..", "transcripts"))
})

test_that("a DESeqDataSet is transformed as by DESeq2", {
  skip_if_not_installed("DESeq2")
  s <- load_study("hump")
  dds <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(s$counts, s$samples, ~ condition))
  for (blind in c(TRUE, FALSE)) {
    want <- suppressMessages(DESeq2::vst(dds, blind = blind))
    got <- suppressMessages(deseq2_vst(dds, blind = blind))
    expect_equal(got, SummarizedExperiment::assay(want), tolerance = 1e-7)
  }
})

test_that("unusable input for the transformation is explained", {
  s <- load_study("few")
  expect_error(deseq2_vst(s$counts, blind = FALSE), "needs samples and design")
  expect_error(deseq2_vst(s$counts, nsub = 1), "nsub")
  expect_error(deseq2_vst(s$counts, blind = NA), "blind")
  expect_error(deseq2_vst(s$counts[, 1, drop = FALSE]), "at least two samples")
  expect_error(deseq2_vst(s$counts / 2), "whole numbers")
})

test_that("the faster code for newer processors gives identical answers", {
  allow_fast <- function(allow) .Call(deseq2blood:::allow_fast, allow)
  on.exit(allow_fast(TRUE))
  expect_false(allow_fast(FALSE))
  twice <- R.version$arch == "x86_64" && Sys.info()[["sysname"]] %in% c("Linux", "Windows")
  if (!twice) expect_false(allow_fast(TRUE))
  skip_if_not(twice, "there is only one build for this system")
  skip_if_not(allow_fast(TRUE), "this processor cannot run the faster code, or it did not load")
  study <- load_study("mixed")
  run <- function(fast) {
    expect_identical(allow_fast(fast), fast)
    list(
      deseq2(study$counts, study$samples, ~ batch + age + condition, shrink = TRUE),
      deseq2_vst(study$counts),
      tryCatch(deseq2(study$counts[, 1:2], study$samples[1:2, ], ~ condition), error = conditionMessage))
  }
  expect_identical(run(TRUE), run(FALSE))
})
