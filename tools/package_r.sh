#!/bin/sh
# Makes a ready-to-use R package in the folder OUT for this system (Windows or a Mac) and the version of R on
# the path, then installs that file in a new library and tests it. Run tools/build_r.sh first.
# Usage: package_r.sh OUT
set -eu
cd "$(dirname "$0")/.."
mkdir -p "$1"; out=$(cd "$1" && pwd)
version=$(Rscript -e 'cat(as.character(getRversion()[, 1:2]))')
work=$(mktemp -d ./package-r.XXXXXX); trap 'rm -rf "$work"' EXIT
mkdir "$work/built" "$work/library"; cp -r r "$work/deseq2blood"
(cd "$work" && R CMD INSTALL --build -l built deseq2blood)
for file in "$work"/deseq2blood_*.zip "$work"/deseq2blood_*.tgz; do
    test -e "$file" || continue
    # R on Windows finds the package's name by dropping an underscore and what follows, if only digits, dots and dashes.
    name=$(basename "$file"); made="$out/${name%.*}-$version.${name##*.}"
    mv "$file" "$made"
done
cp "$made" "$work/"
Rscript -e 'a <- commandArgs(TRUE); install.packages(a[1], lib = a[2], repos = NULL)' "$work/$(basename "$made")" "$work/library"
library=$PWD/$work/library; case "$(uname -s)" in MINGW* | MSYS*) library=$(cygpath -m "$library") ;; esac
cd r/tests/testthat
Rscript -e '.libPaths(c(commandArgs(TRUE), .libPaths())); library(testthat); library(deseq2blood)
    cat(R.version.string, R.version$platform, dirname(system.file(package = "deseq2blood")), "\n")
    if (requireNamespace("DESeq2", quietly = TRUE)) cat("DESeq2", as.character(packageVersion("DESeq2")), "\n")
    r <- as.data.frame(test_dir(".", reporter = "summary", stop_on_failure = TRUE))
    cat(sum(r$nb), "checks,", sum(r$failed), "failed,", sum(r$skipped), "tests skipped\n"); stopifnot(sum(r$nb) > 400)' "$library"
