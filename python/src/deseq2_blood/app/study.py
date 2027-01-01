"""What the app does with a count table and a sample table, apart from the web page."""
import gzip
import io
import re
import threading
import warnings

import numpy as np
import pandas as pd

from .. import deseq2, vst

_FEATURECOUNTS = ["Chr", "Start", "End", "Strand", "Length"]
_MISSING = ["", "NA", "N/A", "NaN", "nan"]
# Python's warning settings are shared by all threads.
_one_at_a_time = threading.Lock()


def read_table(data, what):
    """Text columns, with the first one as the index, from a table separated by tabs, commas, semicolons or spaces."""
    try:
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        text = data.decode("utf-8-sig")
    except (OSError, EOFError, UnicodeDecodeError):
        raise ValueError(f"The {what} file is not a text table. Save it as CSV or tab-separated text first.") from None
    lines = text.splitlines()
    while lines and (lines[0].startswith("#") or not lines[0].strip()):
        lines.pop(0)
    if len(lines) < 2:
        raise ValueError(f"The {what} file has no rows.")
    separator = next((s for s in "\t,;" if s in lines[0]), r"\s+")
    try:
        first, second = (pd.read_csv(io.StringIO(line), sep=separator, header=None, dtype=str).iloc[0].tolist() for line in lines[:2])
        # Tables saved by R have no name above the row names.
        names = ["name"] * (len(second) - len(first) == 1) + ["" if pd.isna(name) else str(name).strip() for name in first]
        table = pd.read_csv(io.StringIO("\n".join(lines[1:])), sep=separator, header=None, names=range(len(names)),
                            index_col=False, dtype=str, keep_default_na=False)
    except (pd.errors.ParserError, pd.errors.EmptyDataError, IndexError):
        raise ValueError(f"The {what} file could not be read as a table with one header line.") from None
    if len(names) < 2:
        raise ValueError(f"The {what} file has only one column.")
    table = table.apply(lambda column: column.str.strip())
    table.columns = names
    return table


class Study:
    """A count table and a sample table that belong together."""

    def __init__(self, counts_file, samples_file):
        self.notes = []
        counts = read_table(counts_file, "counts")
        samples = read_table(samples_file, "samples")
        counts = counts.set_index(counts.columns[0])
        if list(counts.columns[:5]) == _FEATURECOUNTS:
            counts = counts.iloc[:, 5:]
        if not counts.columns.is_unique:
            raise ValueError("The counts file has several columns with the same name.")

        # The sample names are in the column that has most of the count table's column names.
        found = [samples.iloc[:, k].isin(counts.columns).sum() for k in range(samples.shape[1])]
        at = int(np.argmax(found))
        if not found[at]:
            if samples.iloc[:, 0].isin(counts.index).any():
                raise ValueError("The counts file has samples as rows. It needs one row per gene and one column per sample.")
            raise ValueError("The two files have no sample names in common. The counts file has "
                             f"{_some(counts.columns)}; the samples file has {_some(samples.iloc[:, 0])}.")
        samples = samples.set_index(samples.iloc[:, at].rename("sample")).drop(columns=samples.columns[at])
        if samples.index.duplicated().any():
            raise ValueError(f"The samples file lists {samples.index[samples.index.duplicated()][0]} more than once.")
        for where, left in (("counts", counts.columns.difference(samples.index, sort=False)),
                            ("samples", samples.index.difference(counts.columns, sort=False))):
            if len(left):
                self.notes.append(f"Left out {_some(left)}: only in the {where} file.")
        counts = counts.loc[:, counts.columns.isin(samples.index)]
        self.samples = samples.loc[counts.columns]

        summary = counts.index.str.startswith("__")
        if summary.any():
            self.notes.append(f"Left out {summary.sum()} rows that are not genes, such as {counts.index[summary][0]}.")
            counts = counts[~summary]
        numbers = counts.apply(pd.to_numeric, errors="coerce")
        bad = ~(np.isfinite(numbers) & (numbers >= 0)).to_numpy()
        if bad.any():
            row, column = np.argwhere(bad)[0]
            raise ValueError(f"The count of {counts.index[row]} in {counts.columns[column]} is “{counts.iat[row, column]}”. "
                             "Counts must be whole numbers of zero or more.")
        if (numbers != np.floor(numbers)).to_numpy().any():
            raise ValueError("The counts file has decimal numbers. DESeq2 needs raw counts, not normalised ones such as TPM or FPKM.")
        self.counts = numbers.astype("int64")
        self.results = None
        self._pca = None

    def describe(self):
        columns = []
        for k, name in enumerate(self.samples.columns):
            cells = self.samples.iloc[:, k]
            groups = {str(group): int(size) for group, size in cells.value_counts(sort=False).items()}
            number = bool(np.isfinite(pd.to_numeric(cells, errors="coerce")).all())
            columns.append({
                "id": k, "name": name or f"column {k + 2}", "groups": groups, "number": number,
                "looks_measured": number and (len(groups) > len(cells) / 2 or cells.str.contains(".", regex=False).any().item()),
                "cells": cells.tolist(),
                "complete": not cells.isin(_MISSING).any().item(),
            })
        return {"genes": len(self.counts), "samples": list(self.counts.columns), "reads": self.counts.sum().tolist(),
                "columns": columns, "notes": self.notes}

    def run(self, column, group, reference, adjust=(), alpha=0.05, fold=1.0):
        """Compares two groups of a column. `adjust` has pairs of a column and whether it is a measurement."""
        if not 0 < alpha < 1:
            raise ValueError("The significance cutoff must be between 0 and 1.")
        if not fold >= 1:
            raise ValueError("The smallest change must be 1 or more.")
        if group == reference:
            raise ValueError("Choose two different groups.")
        # Plain names, because a column's own name may hold characters that mean something in a design.
        table, terms = {}, []
        for k, measured in [*adjust, (column, False)]:
            name = f"column{int(k)}"
            cells = self.samples.iloc[:, int(k)]
            if name in table:
                raise ValueError(f"{self.samples.columns[k]} cannot be both compared and corrected for.")
            if measured:
                # Centred and scaled, which helps the fit. It leaves the comparison as it is, and barely moves the shrunken changes.
                values = pd.to_numeric(cells).astype(float)
                if values.nunique() < 2:
                    raise ValueError(f"{self.samples.columns[k]} is the same in all samples, so there is nothing to correct for.")
                table[name], name = (values - values.mean()) / values.std(), f"number({name})"
            else:
                table[name] = cells
            terms.append(name)
        with _one_at_a_time, warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                result = deseq2(self.counts, pd.DataFrame(table), " + ".join(terms), compare=(group, reference), shrink=True,
                                alpha=alpha, lfc_threshold=float(np.log2(fold)))
            except ValueError as problem:
                raise ValueError(self._with_names(str(problem))) from None
            if self._pca is None:
                self._pca = self._find_pca()
        result.index.name = "gene"
        self.results = result
        outliers, expressed = result.attrs["genes_with_outliers"], result.attrs["genes_with_reads"]
        show = {"baseMean": "mean", "log2FoldChange": "change", "shrunkLFC": "shrunk", "pvalue": "p", "padj": "padj"}
        return {
            "genes": [str(gene) for gene in result.index],
            **{new: [None if v != v else v for v in result[old].tolist()] for old, new in show.items()},
            "expressed": expressed,
            "outliers": outliers if expressed and outliers / expressed > 0.01 else 0,
            "pca": self._pca,
        }

    def _with_names(self, text):
        text = re.sub(r"column(\d+)", lambda m: self.samples.columns[int(m[1])], text)
        return text[:1].upper() + text[1:]

    def _find_pca(self):
        """Like DESeq2's plotPCA: the 500 genes that vary most, after a transformation that does not know the groups."""
        try:
            values = vst(self.counts).to_numpy()
        except (ValueError, RuntimeError) as problem:
            return {"problem": f"No PCA plot: {problem}"}
        top = values[np.argsort(-values.var(axis=1), kind="stable")[:500]]
        _, size, axes = np.linalg.svd(top - top.mean(axis=1, keepdims=True), full_matrices=False)
        if len(size) < 2 or not size[1] > 0:
            return {"problem": "No PCA plot: the samples do not differ in two directions."}
        return {"points": (size[:2, None] * axes[:2]).T.tolist(), "share": (size[:2] ** 2 / (size**2).sum()).tolist()}


def _some(names):
    names = list(map(str, names))
    return ", ".join(names[:3]) + (f" and {len(names) - 3} more" if len(names) > 3 else "")
