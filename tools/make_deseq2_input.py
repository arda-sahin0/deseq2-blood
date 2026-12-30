"""Writes the simulated datasets that tools/save_deseq2_stages.R runs DESeq2 on."""
import pathlib
import numpy as np

data = pathlib.Path(__file__).resolve().parent.parent / "testdata"
rng = np.random.default_rng(20261231)
genes, per_group = 1000, 6
samples = [f"A{i + 1}" for i in range(per_group)] + [f"B{i + 1}" for i in range(per_group)]
is_b = np.array([s[0] == "B" for s in samples])

depth = rng.uniform(0.5, 2.0, len(samples))
mean = np.exp(rng.normal(4.0, 2.2, genes))
disp = (0.05 + 3.0 / mean) * np.exp(rng.normal(0.0, 0.5, genes))
lfc = np.where(rng.random(genes) < 0.2, rng.normal(0.0, 1.5, genes), 0.0)
mu = mean[:, None] * depth[None, :] * 2.0 ** (lfc[:, None] * is_b[None, :])
counts = rng.negative_binomial(1 / disp[:, None], 1 / (1 + mu * disp[:, None]))

counts[:5] = 0                         # genes never seen
counts[5:10] = 0                       # genes seen once, in one sample
counts[np.arange(5, 10), np.arange(5)] = 1
for g in range(10, 15):                # single extreme values, for the Cook's distance step
    counts[g, g - 10] = 50 * (counts[g].max() + 10)

with open(data / "deseq2_input.tsv", "w", newline="\n") as f:
    f.write("gene\t" + "\t".join(samples) + "\n")
    for i, row in enumerate(counts):
        f.write(f"g{i + 1}\t" + "\t".join(map(str, row)) + "\n")
with open(data / "deseq2_samples.tsv", "w", newline="\n") as f:
    f.write("sample\tcondition\n")
    for s in samples:
        f.write(f"{s}\t{s[0]}\n")
print(counts.shape, "all-zero genes:", int((counts.sum(axis=1) == 0).sum()), "largest count:", counts.max())

# Second dataset: 8 and 5 samples with planted outliers. DESeq2 replaces outliers in the group of 8
# and only flags them in the group of 5.
rng = np.random.default_rng(12)
group = np.repeat([0, 1], [8, 5])
genes, n = 800, len(group)
depth = rng.uniform(0.5, 2.0, n)
mean = np.exp(rng.normal(3.5, 2.0, genes))
disp = (0.05 + 3.0 / mean) * np.exp(rng.normal(0.0, 0.5, genes))
lfc = np.where(rng.random(genes) < 0.2, rng.normal(0.0, 1.5, genes), 0.0)
mu = mean[:, None] * depth * 2.0 ** (lfc[:, None] * group)
counts = rng.negative_binomial(1 / disp[:, None], 1 / (1 + mu * disp[:, None]))
for g in rng.choice(genes, 60, replace=False):
    j = rng.integers(n)
    counts[g, j] = int((counts[g].max() + 5) * rng.uniform(5, 60))
counts[:4] = 0                         # a single non-zero count each
counts[np.arange(4), [0, n - 1, 1, 2]] = [1, 1, 40, 900]
names = [f"s{i + 1}" for i in range(n)]
with open(data / "replace_input.tsv", "w", newline="\n") as f:
    f.write("gene\t" + "\t".join(names) + "\n")
    for i, row in enumerate(counts):
        f.write(f"g{i + 1}\t" + "\t".join(map(str, row)) + "\n")
with open(data / "replace_samples.tsv", "w", newline="\n") as f:
    f.write("sample\tcondition\n")
    for name, k in zip(names, group):
        f.write(f"{name}\t{'AB'[k]}\n")
