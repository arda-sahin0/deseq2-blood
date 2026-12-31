"""DESeq2 differential expression analysis for pandas tables, computed by the Blood port."""
import re

import numpy as np
import pandas as pd

from . import _library

__all__ = ["deseq2"]
__version__ = "0.1.0"

_COLUMNS = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "dispersion", "shrunkLFC", "shrunkSD"]


def deseq2(counts, samples, design, compare=None, shrink=False, alpha=0.1, lfc_threshold=0.0):
    """Find genes whose expression differs between two groups of samples.

    Parameters
    ----------
    counts : DataFrame
        Raw read counts (whole numbers, not normalised), one row per gene and one column per sample.
    samples : DataFrame
        One row per sample, with the sample names as index. Rows are matched to the columns of
        `counts` by name, so their order does not matter.
    design : str
        Columns of `samples` to account for, such as "batch + condition". The last one is compared.
        Columns are categories unless written as "number(age)", which is a measurement.
    compare : (group, reference)
        The two groups of the last column to compare, such as ("treated", "control"). A positive
        fold change means higher in `group`. Leave it out only if the last column is a number(...).
    shrink : bool
        Also give fold changes pulled toward zero where the data are weak, for ranking and plots.
    alpha : float
        The adjusted p-value cutoff you will use. It does not remove genes from the result; the
        filtering step aims to find the most genes at this cutoff.
    lfc_threshold : float
        Test for a change larger than this log2 fold change, instead of any change. For example,
        numpy.log2(1.5) asks for more than 1.5 times, up or down.

    Returns
    -------
    DataFrame
        One row per gene, in the order of `counts`, with the columns of DESeq2's results() plus
        `dispersion`, and with `shrink` also `shrunkLFC` and `shrunkSD`. Values that DESeq2 leaves
        out are NaN. `.attrs` holds the size factors and other details of the run.
    """
    values = _check_counts(counts)
    table, formula, groups = _describe(counts, samples, design, compare)
    status, message, info, numbers, factors = _library.run(
        bytearray(values.tobytes()), *values.shape, [table, formula, *groups], bool(shrink),
        float(alpha), float(lfc_threshold),
    )
    if status == _library.REFUSED:
        raise ValueError(message)
    if status != 1:
        raise RuntimeError(f"the DESeq2 library failed: {message}")
    result = pd.DataFrame(np.frombuffer(numbers).reshape(len(counts), -1).copy(), index=counts.index, columns=_COLUMNS)
    if not shrink:
        result = result.drop(columns=["shrunkLFC", "shrunkSD"])
    result.attrs = {
        "compared": message,
        "size_factors": dict(zip(counts.columns, np.frombuffer(factors).tolist())),
        "genes_refitted": int(info[0]),
        "mean_count_filter": info[1],
        "dispersion_trend": "local" if info[3] else "parametric",
        "alpha": float(alpha),
        "lfc_threshold": float(lfc_threshold),
    }
    if shrink:
        result.attrs["prior_scale"] = info[2]
    return result


def _check_counts(counts):
    if not isinstance(counts, pd.DataFrame):
        raise TypeError("counts must be a pandas DataFrame with one row per gene and one column per sample")
    if counts.empty:
        raise ValueError("counts is empty")
    if not counts.columns.is_unique:
        raise ValueError("counts has several columns with the same sample name")
    for name, dtype in counts.dtypes.items():
        if not pd.api.types.is_numeric_dtype(dtype) or pd.api.types.is_bool_dtype(dtype):
            raise ValueError(f"column {name!r} of counts is not numeric; gene names belong in the index")
    values = counts.to_numpy(dtype=float, na_value=np.nan)
    if not (np.isfinite(values).all() and (values >= 0).all() and (values == np.floor(values)).all()):
        raise ValueError("counts must be whole numbers, zero or more, without missing values: use raw, not normalised, counts")
    if values.max() >= 2**53:
        raise ValueError("counts are too large")
    return values.astype("<u8", order="C")


def _describe(counts, samples, design, compare):
    """The sample table as text in the order of the count columns, the design, and the two groups."""
    if not isinstance(samples, pd.DataFrame):
        raise TypeError("samples must be a pandas DataFrame with the sample names as index")
    if not samples.index.is_unique:
        raise ValueError("samples has several rows with the same name")
    missing = counts.columns.difference(samples.index, sort=False)
    extra = samples.index.difference(counts.columns, sort=False)
    if len(missing) or len(extra):
        if samples.index.isin(counts.index).all():
            raise ValueError("counts has samples as rows; it needs genes as rows, so pass counts.T")
        parts = [f"{what}: {', '.join(map(str, names[:5]))}{' ...' if len(names) > 5 else ''}"
                 for what, names in (("only in counts", missing), ("only in samples", extra)) if len(names)]
        raise ValueError("counts and samples must have the same samples; " + "; ".join(parts))
    samples = samples.loc[counts.columns]

    names = {str(name): name for name in samples.columns}
    header, columns, terms = ["sample"], [[str(i) for i in range(len(samples))]], []
    for term in design.replace("~", "").split("+"):
        term = term.strip()
        number = re.fullmatch(r"number\(\s*(.*?)\s*\)", term)
        name = number.group(1) if number else term
        if name not in names:
            raise ValueError(f"samples has no column called {name!r}; it has: {', '.join(names)}")
        column = samples[names[name]]
        if column.isna().any():
            raise ValueError(f"column {name!r} of samples has missing values")
        if number:
            try:
                cells = [repr(float(v)) for v in column]
            except (TypeError, ValueError):
                raise ValueError(f"column {name!r} of samples holds values that are not numbers") from None
        elif pd.api.types.is_float_dtype(column.dtype):
            raise ValueError(f"column {name!r} holds decimal numbers: write number({name}) in the design to treat it "
                             "as a measurement, or convert it to text to treat each value as a category")
        else:
            cells = [str(v) for v in column]
        header.append(name)
        columns.append(cells)
        terms.append(f"number({name})" if number else name)

    if number:
        if compare is not None:
            raise ValueError(f"leave out compare: {name!r} is a measurement, and its fold change is per unit")
        groups = ("", "")
    else:
        if compare is None or isinstance(compare, str) or len(compare) != 2:
            raise ValueError(f"compare must name two groups of {name!r}, as (group, reference); it has: "
                             + ", ".join(dict.fromkeys(cells)))
        groups = tuple(str(g) for g in compare)
    for text in [*header, *(cell for column in columns for cell in column), *groups]:
        if re.search(r"[\t\r\n]", text):
            raise ValueError(f"names and groups cannot contain tabs or line breaks: {text!r}")
    lines = ["\t".join(header)] + ["\t".join(row) for row in zip(*columns)]
    return "\n".join(lines) + "\n", " + ".join(terms), groups
