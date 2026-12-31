"""Writes simulated studies whose dispersion does not follow `asympt + extra / mean`, so that DESeq2
falls back to a local regression: testdata/designs/{hump,few,short}*.tsv. `hump` has outliers that
get replaced. Run tools/save_fallback_results.sh afterwards."""
import pathlib

import numpy as np

OUT = pathlib.Path(__file__).resolve().parents[1] / "testdata/designs"


def write(name, genes, n, dispersion, seed):
    r = np.random.default_rng(seed)
    mean = 2 ** r.normal(5, 2, genes)
    disp = dispersion(mean) * np.exp(r.normal(0, 0.35, genes))
    change = np.where(r.random(genes) < 0.1, r.normal(0, 1.5, genes), 0)
    depth = np.exp(r.normal(0, 0.25, n))
    treated = np.arange(n) >= n // 2
    mu = mean[:, None] * depth * 2 ** (change[:, None] * treated)
    k = r.negative_binomial(1 / disp[:, None], 1 / (1 + disp[:, None] * mu))
    k[: genes // 100] = 0
    if n >= 14:
        some = slice(genes // 2, genes // 2 + 8)
        k[some, 0] += (40 * mean[some]).astype(int) + 500
    names = [f"s{i + 1}" for i in range(n)]
    with open(OUT / f"{name}.tsv", "w", newline="\n") as f:
        f.write("\t".join(["gene", *names]) + "\n")
        f.writelines("\t".join([f"g{g + 1}", *map(str, v)]) + "\n" for g, v in enumerate(k))
    with open(OUT / f"{name}_samples.tsv", "w", newline="\n") as f:
        f.write("sample\tcondition\n")
        f.writelines(f"{s}\t{'trt' if t else 'ctl'}\n" for s, t in zip(names, treated))


write("hump", 3000, 16, lambda m: 0.05 + 0.6 * np.exp(-((np.log2(m) - 6) ** 2) / 3), 3)
write("few", 300, 6, lambda m: 0.03 * m**0.4, 4)
write("short", 60, 6, lambda m: 0.03 * m**0.4, 8)
