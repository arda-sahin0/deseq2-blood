# Installs what the R package's tests use, from ready-made packages, on GitHub's Windows and Mac machines.
options(repos = c(CRAN = "https://cloud.r-project.org"), pkgType = "binary")
install.packages(c("testthat", "BiocManager"), quiet = TRUE)
BiocManager::install("DESeq2", ask = FALSE, update = FALSE, quiet = TRUE)
stopifnot(requireNamespace("testthat"), requireNamespace("DESeq2"))
