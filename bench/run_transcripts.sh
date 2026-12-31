#!/bin/bash
# Runs the port and R's DESeq2 on the two real Salmon and kallisto studies. In Ubuntu, from the project folder:
#   blood build deseq2.main.main --opt 3 -o deseq2; bench/run_transcripts.sh ./deseq2 WORK_FOLDER
# WORK_FOLDER then has a table from each program per analysis, for bench/compare_transcripts.py.
set -e
port=$(realpath "$1"); mkdir -p "$2/r" "$2/blood"; work=$(realpath "$2"); here=$(dirname "$(realpath "$0")")
[ -f "$work/airway/transcripts.tsv" ] || Rscript "$here/prepare_transcripts.R" "$here/../realdata" "$work"
# name, study, design, group, reference, reduced design
cases="airway_condition airway condition treated control
airway_line airway line+condition treated control
macrophage_ifng macrophage line+condition IFNg naive
macrophage_salmonella macrophage line+condition SL1344 naive
macrophage_both macrophage line+condition IFNg_SL1344 naive
macrophage_interaction macrophage line+ifng*salmonella - -
macrophage_any macrophage line+condition IFNg naive line"
while read -r name study design group reference reduced; do
  options=(--genes "$work/$study/transcripts.tsv"); groups=()
  [ "$group" = - ] || groups=("$group" "$reference")
  if [ -n "$reduced" ]; then options+=(--reduced "$reduced"); else options+=(--shrink); fi
  /usr/bin/time -f "$name: %e s, %M KB" "$port" "$work/$study" "$work/$study/samples.tsv" "$design" "${groups[@]}" "${options[@]}" > "$work/blood/$name.tsv" 2> "$work/blood/$name.log" || echo "$name FAILED"
  cat "$work/blood/$name.log"
done <<< "$cases"
echo "$cases" | xargs -P 4 -L 1 sh -c 'Rscript "$0" "$1/$3" "$1/r/$2" "$4" "$5" "$6" $7 > "$1/r/$2.log" 2>&1 || echo "$2 FAILED in R"; sed "s/^/$2 (R): /" "$1/r/$2.log"' "$here/run_transcripts.R" "$work"
