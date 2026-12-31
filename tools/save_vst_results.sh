#!/bin/sh
# Saves DESeq2's variance stabilized counts for the tests: testdata/designs/{few,few_lengths,mixed}_vst_r.tsv and
# testdata/transcripts/{r_vst,r_vst_100}.tsv. In `few` the dispersion trend is a local regression; the lengths of
# `few_lengths` are made up here, and the tests make the same ones.
cd "$(dirname "$0")/.." || exit 1
d=testdata/designs
t=testdata/transcripts
lengths=$(mktemp)
awk -F '\t' -v OFS='\t' 'NR > 1 { for (i = 2; i <= NF; i++) $i = 1000 + 100 * (((NR - 2) * 7 + (i - 2) * 3) % 11) } 1' $d/few.tsv > "$lengths"
Rscript bench/run_vst.R $d/few.tsv $d/few_samples.tsv $d/few_vst_r.tsv all &
Rscript bench/run_vst.R $d/few.tsv $d/few_samples.tsv $d/few_lengths_vst_r.tsv all 1 "$lengths" &
Rscript bench/run_vst.R $d/mixed.tsv $d/mixed_samples.tsv $d/mixed_vst_r.tsv 200 batch+condition &
Rscript bench/run_vst.R $t/r_counts.tsv $t/samples.tsv $t/r_vst.tsv all 1 $t/r_lengths.tsv &
Rscript bench/run_vst.R $t/r_counts.tsv $t/samples.tsv $t/r_vst_100.tsv 100 1 $t/r_lengths.tsv &
wait
rm "$lengths"
