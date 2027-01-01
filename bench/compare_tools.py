"""Compares the significant genes (padj < 0.1) that each tool found with DESeq2's.

Usage: compare_tools.py DIRECTORY STUDY..., after run_r_tools.R and run_pydeseq2.py have written their tables there.
Prints, per tool: significant genes, how many only DESeq2 found, how many only the tool found, and the largest and
typical relative difference in p-values over the genes that both programs tested.
"""
import pathlib
import sys

import numpy as np
import pandas as pd

FILES = {"port": "_r_port", "port in Python": "_port", "glmGamPoi": "_r_glmgampoi", "PyDESeq2": "_pydeseq2"}

folder = pathlib.Path(sys.argv[1])
print("study\ttool\tgenes\tDESeq2\tonly DESeq2\tonly tool\tmedian p diff\tmax p diff\tp off by >1%")
for study in sys.argv[2:]:
    r = pd.read_csv(folder / f"{study}_r_deseq2.tsv", sep="\t", index_col=0)
    for tool, ending in FILES.items():
        path = folder / f"{study}{ending}.tsv"
        if not path.exists():
            print(f"{study}\t{tool}\tno table")
            continue
        own = pd.read_csv(path, sep="\t", index_col=0).reindex(r.index)
        a, b = r["padj"] < 0.1, own["padj"] < 0.1
        both = r["pvalue"].notna() & own["pvalue"].notna() & (r["pvalue"] > 0)
        off = np.abs(own["pvalue"][both] / r["pvalue"][both] - 1)
        print(f"{study}\t{tool}\t{b.sum()}\t{a.sum()}\t{(a & ~b).sum()}\t{(b & ~a).sum()}\t{off.median():.1e}\t{off.max():.1e}\t{(off > 0.01).sum()}")
