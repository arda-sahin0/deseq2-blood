#!/bin/sh
# Saves R's DESeq2 results for the datasets of make_design_input.py, as testdata/designs/*_r.tsv.
cd "$(dirname "$0")/../testdata/designs" || exit 1
run() { Rscript ../../bench/run_deseq2.R "$@" || exit 1; }
run mixed "batch + number(age) + condition" &
run mixed "batch + number(age) + condition" low ctl &
run mixed "batch + number(age) + condition" high low &
run mixed "batch + number(age) + condition" ctl high &
wait
run paired "pair + condition" &
run four "condition" &
run three "condition" &
wait
