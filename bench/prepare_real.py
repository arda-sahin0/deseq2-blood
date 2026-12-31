"""Converts the downloaded studies in realdata/ to the tables both programs read.

Sources (see README): airway from bioconnector/workshops, all others from the ReCount project.
Usage: prepare_real.py OUTPUT_FOLDER
"""
import csv
import pathlib
import re
import sys

real = pathlib.Path(__file__).resolve().parent.parent / "realdata"
out = pathlib.Path(sys.argv[1])


def convert(name, count_file, count_sep, samples):
    """`samples` gives each sample's condition and, for some studies, a second factor."""
    counts = list(csv.reader(open(real / name / count_file), delimiter=count_sep))
    names = counts[0][1:]
    genes = [row for row in counts[1:] if row]
    assert set(names) == set(samples), "sample tables differ"
    assert len({row[0] for row in genes}) == len(genes), "repeated gene names"
    assert all(len(row) == len(names) + 1 and all(v.isdigit() for v in row[1:]) for row in genes)
    with open(out / f"{name}.tsv", "w", newline="\n") as f:
        f.writelines("\t".join(row) + "\n" for row in [["gene", *names], *genes])
    header = ["sample", "condition", "batch"][: 1 + len(samples[names[0]])]
    with open(out / f"{name}_samples.tsv", "w", newline="\n") as f:
        f.writelines("\t".join(row) + "\n" for row in [header, *([s, *samples[s]] for s in names)])
    groups = [samples[s][0] for s in names]
    unused = sum(all(v == "0" for v in row[1:]) for row in genes)
    print(f"{name}: {len(genes)} genes, {unused} without reads, groups { {g: groups.count(g) for g in dict.fromkeys(groups)} }")


def columns(path, sep, *wanted):
    rows = [row for row in csv.reader(open(real / path), delimiter=sep) if row]
    at = [rows[0].index(w) for w in wanted]
    return {row[0]: [row[i] for i in at] for row in rows[1:]}


def matched(name, pattern):
    """For sample tables whose values contain spaces, as well as being separated by them."""
    lines = open(real / name / f"{name}_phenodata.txt").read().splitlines()[1:]
    return {line.split(" ")[0]: [v.replace(" ", "_") for v in re.fullmatch(pattern, line).groups()] for line in lines if line}


convert("bottomly", "bottomly_count_table.txt", "\t",
        columns("bottomly/bottomly_phenodata.txt", " ", "strain", "experiment.number"))
convert("airway", "airway_rawcounts.csv", ",", columns("airway/airway_metadata.csv", ",", "dex", "celltype"))
for name, pattern in {
    "hammer": r"\S+ \d+ (.+) Sprague Dawley (.+)",
    "gilad": r"\S+ \d+ (\w+)",
    "cheung": r"\S+ \d+ (\w+)",
    "montpick": r"\S+ \d+ (\w+) \w+",
    "sultan": r"\S+ \d+ (.+)",
}.items():
    if (real / name).exists():
        convert(name, f"{name}_count_table.txt", "\t", matched(name, pattern))
