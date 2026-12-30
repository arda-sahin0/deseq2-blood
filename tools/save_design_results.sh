#!/bin/sh
# Saves R's DESeq2 results for the datasets of make_design_input.py, as testdata/designs/*_r.tsv.
cd "$(dirname "$0")/../testdata/designs" || exit 1
run() { Rscript ../../bench/run_deseq2.R "$1" "$2" || exit 1; }
run mixed "batch + number(age) + condition" &
run paired "pair + condition" &
run four "condition" &
run three "condition" &
wait
