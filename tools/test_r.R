# Tests the R package installed in LIBRARY. Usage, from r/tests/testthat: Rscript ../../../tools/test_r.R LIBRARY
.libPaths(c(commandArgs(TRUE), .libPaths()))
library(testthat)
library(deseq2blood)
cat(R.version.string, R.version$platform, dirname(system.file(package = "deseq2blood")), "\n")
if (requireNamespace("DESeq2", quietly = TRUE)) cat("DESeq2", as.character(packageVersion("DESeq2")), "\n")
r <- as.data.frame(test_dir(".", reporter = "summary", stop_on_failure = TRUE))
cat(sum(r$nb), "checks,", sum(r$failed), "failed,", sum(r$skipped), "tests skipped\n")
stopifnot(sum(r$nb) > 400)
