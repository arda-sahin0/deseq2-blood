"""Writes the simulated datasets with richer designs in testdata/designs/. Needs numpy.

Then, in Ubuntu, `sh tools/save_design_results.sh` saves what R's DESeq2 gives for each.
"""
import pathlib

import numpy as np

out = pathlib.Path(__file__).resolve().parent.parent / "testdata" / "designs"
out.mkdir(parents=True, exist_ok=True)


def write(name, seed, genes, columns):
    """Each column shifts some genes; the last one also switches a few genes off."""
    r = np.random.default_rng(seed)
    n = len(next(iter(columns.values())))
    depth = r.uniform(0.5, 2, n)
    rows = []
    for _ in range(genes):
        mean = np.exp(r.normal(4, 2))
        disp = (0.05 + 3 / mean) * np.exp(r.normal(0, 0.5))
        log_mean = np.full(n, np.log(mean))
        for values in columns.values():
            if r.random() < 0.35:
                if isinstance(values[0], str):
                    effect = {v: r.normal(0, 0.9) for v in dict.fromkeys(values)}
                    log_mean += [effect[v] for v in values]
                else:
                    log_mean += r.normal(0, 0.4) * np.array(values)
        k = r.poisson(np.exp(log_mean) * depth * r.gamma(1 / disp, disp, n))
        last = list(columns.values())[-1]
        if r.random() < 0.03:
            k = np.where(np.array(last) == last[-1], 0, k)
        if r.random() < 0.02:
            k[r.integers(n)] = (k.max() + 5) * 40
        rows.append(k)
    names = [f"s{i + 1}" for i in range(n)]
    with open(out / f"{name}.tsv", "w", newline="\n") as f:
        f.write("\t".join(["gene", *names]) + "\n")
        f.writelines("\t".join([f"g{g + 1}", *map(str, k)]) + "\n" for g, k in enumerate(rows))
    with open(out / f"{name}_samples.tsv", "w", newline="\n") as f:
        f.write("\t".join(["sample", *columns]) + "\n")
        f.writelines("\t".join([s, *(str(v[i]) for v in columns.values())]) + "\n" for i, s in enumerate(names))


ages = [-1.4, 0.3, 1.1, -0.2, 0.9, -0.8, 1.7, -0.5, 0.1, -1.1, 0.6, 1.3, -0.4, -1.6, 0.8, 0.2]
write("mixed", 11, 400, {"batch": list("xyzxyzzxyyxzzyxx"), "age": ages, "condition": ["ctl"] * 6 + ["low"] * 5 + ["high"] * 5})
write("paired", 12, 400, {"pair": list("ppqqrrss"), "condition": ["A", "B"] * 4})
write("four", 13, 400, {"condition": list("AABB")})
write("three", 14, 400, {"condition": list("AAB")})
