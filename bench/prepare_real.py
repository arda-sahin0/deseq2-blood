"""Converts the two downloaded studies in realdata/ to the tables both programs read.

Sources (see README): Bottomly from the ReCount project, airway from bioconnector/workshops.
Usage: prepare_real.py OUTPUT_FOLDER
"""
import csv
import pathlib
import sys

real = pathlib.Path(__file__).resolve().parent.parent / "realdata"
out = pathlib.Path(sys.argv[1])


def convert(name, count_file, count_sep, sample_file, sample_sep, group_column, batch_column):
    counts = list(csv.reader(open(real / name / count_file), delimiter=count_sep))
    samples = list(csv.reader(open(real / name / sample_file), delimiter=sample_sep))
    at, batch_at = samples[0].index(group_column), samples[0].index(batch_column)
    group = {row[0]: row[at] for row in samples[1:] if row}
    batch = {row[0]: row[batch_at] for row in samples[1:] if row}
    names = counts[0][1:]
    genes = [row for row in counts[1:] if row]
    assert set(names) == set(group), "sample tables differ"
    assert len({row[0] for row in genes}) == len(genes), "repeated gene names"
    assert all(len(row) == len(names) + 1 and all(v.isdigit() for v in row[1:]) for row in genes)
    with open(out / f"{name}.tsv", "w", newline="\n") as f:
        f.writelines("\t".join(row) + "\n" for row in [["gene", *names], *genes])
    with open(out / f"{name}_samples.tsv", "w", newline="\n") as f:
        f.write("sample\tcondition\tbatch\n")
        f.writelines(f"{s}\t{group[s]}\t{batch[s]}\n" for s in names)
    sizes = {g: [group[s] for s in names].count(g) for g in dict.fromkeys(group[s] for s in names)}
    unused = sum(all(v == "0" for v in row[1:]) for row in genes)
    print(f"{name}: {len(genes)} genes, {unused} without reads, groups {sizes}")


convert("bottomly", "bottomly_count_table.txt", "\t", "bottomly_phenodata.txt", " ", "strain", "experiment.number")
convert("airway", "airway_rawcounts.csv", ",", "airway_metadata.csv", ",", "dex", "celltype")
