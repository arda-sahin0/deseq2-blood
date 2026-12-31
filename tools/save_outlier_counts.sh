#!/bin/sh
# Saves how many genes have outliers according to R's DESeq2, as testdata/outliers_r.tsv; see count_outliers.R.
cd "$(dirname "$0")/../testdata" || exit 1
out=$(mktemp -d)
at=0
count() {
    at=$((at + 1))
    Rscript ../tools/count_outliers.R "$1.tsv" "$2_samples.tsv" "$3" > "$out/$(printf %02d $at)" &
    [ $((at % 5)) -ne 0 ] || wait
}
count designs/four designs/four condition
count designs/paired designs/paired "pair + condition"
count designs/paired designs/paired condition
count designs/mixed designs/mixed condition
count designs/hump designs/hump condition
count designs/cells designs/cells "cell*drug"
count designs/cells designs/cells drug
count replace_input replace condition
count deseq2_input deseq2 condition
wait
{ printf 'study\tdesign\toutliers\texpressed\n'; cat "$out"/* | cut -f 1-4; } > outliers_r.tsv
rm -r "${out:?}"
