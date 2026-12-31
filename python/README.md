# deseq2-blood

DESeq2 differential expression analysis for pandas tables, computed by a port of DESeq2 to Blood.

```python
import pandas as pd
from deseq2_blood import deseq2

counts = pd.read_csv("counts.tsv", sep="\t", index_col=0)    # genes as rows, samples as columns
samples = pd.read_csv("samples.tsv", sep="\t", index_col=0)  # one row per sample

results = deseq2(counts, samples, "batch + condition", compare=("treated", "control"), shrink=True)
results.sort_values("padj").head(20)
```

It is an unofficial, early version. Do not use it for research yet.

## Install

On Windows (with WSL):

```sh
pip install https://github.com/arda-sahin0/deseq2-blood/releases/download/v0.1.0/deseq2_blood-0.1.0-py3-none-win_amd64.whl
```

On Linux:

```sh
pip install https://github.com/arda-sahin0/deseq2-blood/releases/download/v0.1.0/deseq2_blood-0.1.0-py3-none-manylinux_2_34_x86_64.whl
```

## Arguments

- **counts:** raw whole-number counts, not normalised ones. If your samples are the rows, pass `counts.T`.
- **samples:** matched to the count columns by name, so the order does not matter.
- **design:** the columns to account for; the last one is compared. Columns are categories, also when
  they hold whole numbers. Write `number(age)` for a measurement, and center and scale large ones.
- **compare:** `(group, reference)`. A positive fold change means higher in the first. It is required,
  so that the direction is never a surprise.
- **within** and **between:** for interactions, see below.
- **alpha:** the adjusted p-value cutoff you will use, 0.1 by default. All genes stay in the result; the
  filtering step aims to find the most genes at this cutoff.
- **lfc_threshold:** tests for a change larger than this log2 fold change, instead of any change. For more
  than 1.5 times, up or down, use `numpy.log2(1.5)`.
- **reduced:** a likelihood ratio test of the terms left out here, for example `reduced="batch"` to find
  genes that differ between any of three or more conditions. Fold changes are still for `compare`.
- **shrink:** adds `shrunkLFC` and `shrunkSD`, for ranking and plots.
- **threads:** how many processor threads to use, all available ones if left out. The results are the same.

The result has the columns of `results(DESeq(dds))` in R, plus `dispersion`. NaN marks values DESeq2
leaves out on purpose. `results.attrs["size_factors"]` holds the size factors, and
`results.attrs["dispersion_trend"]` says `"local"` where DESeq2's usual dispersion curve did not fit and a
local regression took its place, as in DESeq2.

## Interactions

Write `"cell*drug"` when the effect of a drug may depend on the cell line. You then say which effect you want:

```python
pair = ("treated", "control")
deseq2(counts, samples, "cell*drug", compare=pair, within={"cell": "B"})           # the effect in B
deseq2(counts, samples, "cell*drug", compare=pair, between=("cell", "B", "A"))     # how much larger it is in B than in A
```

Use `between` to find genes that respond differently. Genes that are significant in one cell line but not in
the other do not show that. With three interacting columns, `within` and `between` can be combined.

## Requirements

- **Linux x86-64** with glibc 2.34 or newer (Ubuntu 22.04 or later): works directly.
- **Windows:** needs WSL with a distribution that has `python3`. The package runs the calculation there
  by itself. If that is not your default distribution, set `DESEQ2_BLOOD_WSL` to its name.
- macOS is not supported yet.

## Build and test

The compiled library is not in Git. In Linux or WSL, with Blood 0.0.28 and Clang, from the project folder:

```sh
sh tools/build_python.sh
```

Then, with the Python you want to use it from:

```sh
pip install ./python
pytest python/tests
```

The project's main README lists what the port can and cannot do.

## License

LGPL 3 or later. This is a modified version of DESeq2 1.46.0, by Michael Love, Constantin Ahlmann-Eltze, Kwame
Forbes, Simon Anders and Wolfgang Huber, rewritten in another language; they have no part in it. The source is
at https://github.com/arda-sahin0/deseq2-blood. The compiled library also contains parts of Blood; see
`BLOOD-NOTICES.txt`.
