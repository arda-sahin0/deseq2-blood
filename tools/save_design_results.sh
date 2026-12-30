#!/bin/sh
# Saves R's DESeq2 results for the datasets of make_design_input.py, as testdata/designs/*_r.tsv.
# Includes shrunken fold changes, so it needs the Bioconductor package apeglm (1.28.0 was used).
cd "$(dirname "$0")/../testdata/designs" || exit 1
run() { Rscript ../../bench/run_deseq2.R "$@" --shrink || exit 1; }
run mixed "batch + number(age) + condition" &
run mixed "batch + number(age) + condition" low ctl &
run mixed "batch + number(age) + condition" high low &
run mixed "batch + number(age) + condition" ctl high &
wait
run paired "pair + condition" &
run four "condition" &
run three "condition" &
run four "condition" --alpha 0.05 --lfc 0.5 &
run mixed "batch + number(age) + condition" low ctl --alpha 0.05 --lfc 0.5 &
wait
