"""Checks that the Python package gives the same answers on every system.

Usage: systems.py run TABLE_FOLDER OUTPUT_FOLDER     analyses each NAME.tsv with NAME_samples.tsv
       systems.py compare FOLDER REFERENCE           compares the outputs in FOLDER/*/ with FOLDER/REFERENCE/
"""
import pathlib
import sys
import time

import numpy as np
import pandas as pd

here = pathlib.Path(sys.argv[2])


def run(output):
    from deseq2_blood import _library, deseq2

    print("library:", _library.HERE / _library.NAME, "exists:", (_library.HERE / _library.NAME).exists())
    output.mkdir(parents=True, exist_ok=True)
    for path in sorted(here.glob("*_samples.tsv")):
        name = path.name.removesuffix("_samples.tsv")
        counts, samples = (pd.read_csv(p, sep="\t", index_col=0) for p in (here / f"{name}.tsv", path))
        groups = sorted(samples["condition"].unique())
        design = "batch + condition" if "batch" in samples else "condition"
        times = []
        for threads in (1, None):
            start = time.perf_counter()
            result = deseq2(counts, samples, design, compare=(groups[-1], groups[0]), shrink=True, threads=threads)
            times.append(time.perf_counter() - start)
        result.to_pickle(output / f"{name}.pkl")
        print(f"{name}: {design}, {(result.padj < 0.1).sum()} significant, {times[0]:.2f} s on 1 thread, {times[1]:.2f} s on all")


def compare(reference):
    failed = False
    for folder in sorted(p for p in here.iterdir() if p.is_dir() and p.name != reference):
        for path in sorted((here / reference).glob("*.pkl")):
            expected, found = pd.read_pickle(path), pd.read_pickle(folder / path.name)
            lists = ((expected.padj < 0.1) != (found.padj < 0.1)).sum()
            blanks = (expected.isna() != found.isna()).to_numpy().sum()
            print(f"{folder.name}, {path.stem}: {lists} genes on only one list, {blanks} blanks differ; largest differences:")
            for column in expected:
                a, b = expected[column].to_numpy(), found[column].to_numpy()
                scale = 1.0 if "LFC" in column or column in ("log2FoldChange", "stat") else np.maximum(np.abs(a), 1e-300)
                far = np.nan_to_num(np.abs(a - b) / scale)
                print(f"    {column:15} {far.max():.1e}  genes above 1e-6: {(far > 1e-6).sum()}")
            failed |= bool(lists or blanks)
    sys.exit(failed)


run(pathlib.Path(sys.argv[3])) if sys.argv[1] == "run" else compare(sys.argv[3])
