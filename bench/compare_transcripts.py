"""Compares the tables left by run_transcripts.sh. Usage: compare_transcripts.py WORK_FOLDER"""
import pathlib
import sys

import numpy as np
import pandas as pd

work = pathlib.Path(sys.argv[1])
for ours in sorted((work / "blood").glob("*.tsv")):
    b = pd.read_csv(ours, sep="\t", index_col=0)
    r = pd.read_csv(work / "r" / ours.name, sep="\t", index_col=0)
    assert set(b.index) == set(r.index), "different genes"
    r = r.loc[b.index]
    hits = [set(t.index[t.padj < 0.1]) for t in (b, r)]
    print(f"{ours.stem}: {len(b)} genes; significant: port {len(hits[0])}, R {len(hits[1])}, in only one {len(hits[0] ^ hits[1])}")
    for column in ("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj", "dispersion"):
        x, y = b[column].to_numpy(float), r[column].to_numpy(float)
        both = ~np.isnan(x) & ~np.isnan(y)
        if column == "log2FoldChange":
            off = np.abs(x - y)[both]
            limit, unit = 0.001, "log2"
        else:
            with np.errstate(all="ignore"):
                off = np.abs(x / y - 1)[both & (y != 0)] * 100
            limit, unit = 0.1, "%"
        print(f"   {column}: missing in only one {int((np.isnan(x) != np.isnan(y)).sum())}; median difference {np.median(off):.2g}, "
              f"largest {off.max():.3g} {unit}; over {limit} {unit}: {int((off > limit).sum())}")
    if "shrunkLFC" in b and "shrunkLFC" in r:
        off = (b.shrunkLFC - r.shrunkLFC).abs().dropna()
        print(f"   shrunkLFC: median difference {off.median():.2g}, 99% within {off.quantile(.99):.2g}, over 0.05: {int((off > .05).sum())} of {len(off)}")
