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

Windows, on Intel or AMD processors:

```sh
pip install https://github.com/arda-sahin0/deseq2-blood/releases/download/v0.5.0/deseq2_blood-0.5.0-py3-none-win_amd64.whl
```

Mac with Apple silicon, macOS 15 or later:

```sh
pip install https://github.com/arda-sahin0/deseq2-blood/releases/download/v0.5.0/deseq2_blood-0.5.0-py3-none-macosx_15_0_arm64.whl
```

Linux on Intel or AMD processors, with glibc 2.34 or newer (such as Ubuntu 22.04 or later):

```sh
pip install https://github.com/arda-sahin0/deseq2-blood/releases/download/v0.5.0/deseq2_blood-0.5.0-py3-none-manylinux_2_34_x86_64.whl
```

Linux on ARM processors, with the same glibc:

```sh
pip install https://github.com/arda-sahin0/deseq2-blood/releases/download/v0.5.0/deseq2_blood-0.5.0-py3-none-manylinux_2_34_aarch64.whl
```

It needs Python 3.10 or later. Macs with Intel processors are not supported. Blood calls its own Windows support
experimental; this package passes the same tests there, and gives the same numbers, as on the other systems.

## The app

For people who would rather not write code, the package has a small app. It is not in version 0.5.0, and comes with the
next release. Start it in a terminal, and it opens in your web browser:

```sh
python -m deseq2_blood.app
```

1. Choose a table of raw counts and a table of samples. Tabs, commas, semicolons or spaces may separate the columns, and
   the files may be compressed with gzip. The output of featureCounts works too. There is example data to try.
2. Choose the two groups to compare, and anything to correct for, such as the batch. A list of your samples shows which
   group each one is in.
3. Look through the volcano plot, the PCA plot and the table of genes, and save them as images and a CSV file.

The files stay on your computer: the page comes from the app itself, loads nothing from the internet, and other computers
cannot open it. The numbers are those of `deseq2(..., shrink=True)`, with a cutoff of 0.05 unless you choose another
and with measurements such as age centered and scaled.
Interactions, comparisons of three or more groups at once, and Salmon and kallisto results need the functions below.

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
- **lengths:** average transcript lengths to correct for, from `read_transcripts` (see below).
- **shrink:** adds `shrunkLFC` and `shrunkSD`, for ranking and plots.
- **threads:** how many processor threads to use, all available ones if left out. The results are the same.

The result has the columns of `results(DESeq(dds))` in R, plus `dispersion`. NaN marks values DESeq2
leaves out on purpose. `results.attrs["size_factors"]` holds the size factors, and
`results.attrs["dispersion_trend"]` says `"local"` where DESeq2's usual dispersion curve did not fit and a
local regression took its place, as in DESeq2.

If more than 1% of the genes with reads have an outlier count, you get a warning, as DESeq2 gives since version
1.54.2. Often a few samples are behind it, so look at them, for example in a PCA plot (see `vst` below).
`results.attrs["genes_with_outliers"]` and `results.attrs["genes_with_reads"]` hold the numbers.

## Salmon and kallisto

```python
from deseq2_blood import deseq2, read_transcripts

files = {name: f"quants/{name}" for name in samples.index}    # folders with quant.sf or abundance.tsv
counts, lengths = read_transcripts(files, "transcripts.tsv", ignore_version=True)
results = deseq2(counts, samples, "condition", compare=("treated", "control"), lengths=lengths)
```

`transcripts.tsv` has a transcript and its gene on each line; a DataFrame works too. `read_transcripts` does what
tximport does in R: it sums the estimates per gene and works out each gene's average transcript length. Pass on
`lengths`, or a switch to longer transcripts can look like higher expression. `counts.attrs["unlisted"]` says how
many transcripts were left out because the table does not list them.

## PCA, heatmaps and clustering

`vst` puts the counts on a scale that suits plots, like `vst(dds)` in R:

```python
from deseq2_blood import vst

stable = vst(counts)
top = stable.loc[stable.var(axis=1).nlargest(500).index]     # the 500 genes that vary most, as in DESeq2's plotPCA
centered = top.sub(top.mean(axis=1), axis=0)
_, size, axes = numpy.linalg.svd(centered, full_matrices=False)
pca = pandas.DataFrame((size[:, None] * axes)[:2].T, index=counts.columns, columns=["PC1", "PC2"])
```

By default it does not know the groups, which suits quality checks. If they differ in many genes, pass `samples` and
`design` as well. For Salmon and kallisto counts, pass `lengths`. The values are for plots, not as input for `deseq2`.

## Interactions

Write `"cell*drug"` when the effect of a drug may depend on the cell line. You then say which effect you want:

```python
pair = ("treated", "control")
deseq2(counts, samples, "cell*drug", compare=pair, within={"cell": "B"})           # the effect in B
deseq2(counts, samples, "cell*drug", compare=pair, between=("cell", "B", "A"))     # how much larger it is in B than in A
```

Use `between` to find genes that respond differently. Genes that are significant in one cell line but not in
the other do not show that. With three interacting columns, `within` and `between` can be combined.

## Build and test

The compiled library is not in Git. With Blood 0.0.28 and Clang 16 or newer, from the project folder (on Windows, in
Git Bash, with `BLOOD` set to the path of `blood.exe`):

```sh
sh tools/build_python.sh
```

On Windows you can also build it in WSL, without Blood or Clang for Windows. The package then runs the calculation in
WSL, which needs `python3` there; if that is not your default distribution, set `DESEQ2_BLOOD_WSL` to its name.

Then, with the Python you want to use it from:

```sh
pip install ./python
pytest python/tests
```

The project's main README lists what the port can and cannot do.

## License

LGPL 3 or later. This is a modified version of DESeq2 1.46.0, by Michael Love, Constantin Ahlmann-Eltze, Kwame
Forbes, Simon Anders and Wolfgang Huber, rewritten in another language; they have no part in it. Reading Salmon and
kallisto results is adapted from tximport, by Michael Love, Charlotte Soneson, Mark Robinson and others. The source is
at https://github.com/arda-sahin0/deseq2-blood. The compiled library also contains parts of Blood; see
`BLOOD-NOTICES.txt`.
