"""Writes simulated studies in which the effect of a drug may depend on something else:
testdata/designs/{cells,ages,threeway}*.tsv. Run tools/save_interaction_results.sh afterwards."""
import pathlib

import numpy as np

OUT = pathlib.Path(__file__).resolve().parents[1] / "testdata/designs"


def write(name, seed, genes, columns, effects):
    """`effects(random)` gives one gene's log2 changes per sample."""
    r = np.random.default_rng(seed)
    n = len(columns["drug"])
    depth = np.exp(r.normal(0, 0.25, n))
    rows = []
    for g in range(genes):
        mean = 2 ** r.normal(6, 2)
        disp = (0.05 + 3 / mean) * np.exp(r.normal(0, 0.5))
        mu = mean * depth * 2 ** effects(r)
        k = r.poisson(mu * r.gamma(1 / disp, disp, n))
        if g < 5:
            k[:] = 0
        elif g < 15:  # no reads in one group, or in one group of one kind of sample
            some = np.array(columns["drug"]) == columns["drug"][0 if g < 10 else -1]
            if g % 2:
                other = np.array(columns[list(columns)[0]])
                some &= other == other[-1]
            k[some] = 0
        elif g < 25:
            k[r.integers(n)] = (k.max() + 5) * 40
        rows.append(k)
    names = [f"s{i + 1}" for i in range(n)]
    with open(OUT / f"{name}.tsv", "w", newline="\n") as f:
        f.write("\t".join(["gene", *names]) + "\n")
        f.writelines("\t".join([f"g{g + 1}", *map(str, k)]) + "\n" for g, k in enumerate(rows))
    with open(OUT / f"{name}_samples.tsv", "w", newline="\n") as f:
        f.write("\t".join(["sample", *columns]) + "\n")
        f.writelines("\t".join([s, *(str(v[i]) for v in columns.values())]) + "\n" for i, s in enumerate(names))


def some(r, share, size):
    return r.normal(0, size) if r.random() < share else 0.0


cell, drug = np.array(list("AAAAAAAABBBBBBBBCCCCCCCC")), np.array(["ctl", "ctl", "ctl", "low", "low", "trt", "trt", "trt"] * 3)
write("cells", 21, 500, {"cell": cell, "drug": drug}, lambda r: sum(
    some(r, 0.4, 1) * (cell == c) + (some(r, 0.2, 1.5) if c == "A" else some(r, 0.15, 2)) * (drug == "trt") * ((c == "A") | (cell == c))
    + some(r, 0.1, 1) * (drug == "low") for c in "ABC"))

age = np.array([-1.4, 0.3, 1.1, -0.2, 0.9, -0.8, 1.7, -0.5, 0.1, -1.1, 0.6, 1.3])
kind = np.array(["ctl", "trt"] * 6)
write("ages", 22, 400, {"age": age, "drug": kind}, lambda r: some(r, 0.3, 0.7) * age + (some(r, 0.3, 1.5) + some(r, 0.3, 1) * age) * (kind == "trt"))

sex, line, dose = np.array(["f", "m"] * 8), np.array(list("AABB") * 4), np.array(["ctl"] * 8 + ["trt"] * 8)
write("threeway", 23, 400, {"sex": sex, "cell": line, "drug": dose}, lambda r: some(r, 0.3, 1) * (sex == "m") + some(r, 0.3, 1) * (line == "B")
      + (some(r, 0.3, 1.5) + some(r, 0.2, 1.5) * (line == "B") * (1 + some(r, 0.3, 1.5) * (sex == "m"))) * (dose == "trt"))
