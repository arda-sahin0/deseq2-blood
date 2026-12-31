"""DESeq2 differential expression analysis for pandas tables, computed by the Blood port."""
import os
import pathlib
import re
import warnings

import numpy as np
import pandas as pd

from . import _library

__all__ = ["deseq2", "read_transcripts", "vst"]
__version__ = "0.4.0"

_COLUMNS = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "dispersion", "shrunkLFC", "shrunkSD"]


def deseq2(counts, samples, design, compare=None, shrink=False, alpha=0.1, lfc_threshold=0.0, within=None, between=None,
           threads=None, reduced=None, lengths=None):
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
        Columns are categories unless written as "number(age)", which is a measurement. Write
        "cell*drug" if the effect of drug may depend on cell: short for "cell + drug + cell:drug".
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
    within : dict
        With an interaction, where to measure the effect: within={"cell": "B"} compares the groups in
        cell B.
    between : (column, group, reference)
        With an interaction, how much the effect differs: between=("cell", "B", "A") gives the effect in
        cell B minus the effect in cell A. A list of these goes with interactions of three columns or more.
    threads : int
        How many processor threads to use: all available ones if left out. The results are the same.

    reduced : str
        Makes the p-values those of a likelihood ratio test: whether the terms of `design` that are left
        out here matter at all. For any difference between three or more groups, use "batch" with the
        design "batch + condition", or "1" to leave out everything. Fold changes are still for `compare`.
    lengths : DataFrame
        Average transcript lengths, with the same rows and columns as `counts`, to correct for. For counts
        made from Salmon or kallisto results: `read_transcripts` gives both.

    Returns
    -------
    DataFrame
        One row per gene, in the order of `counts`, with the columns of DESeq2's results() plus
        `dispersion`, and with `shrink` also `shrunkLFC` and `shrunkSD`. Values that DESeq2 leaves
        out are NaN. `.attrs` holds the size factors and other details of the run.

    Warns
    -----
    UserWarning
        If more than 1% of the genes with reads have an outlier count, as DESeq2 does since version 1.54.2.
    """
    _check_threads(threads)
    values = _check_counts(counts)
    known = b"" if lengths is None else _check_lengths(lengths, counts)
    texts = _describe(counts, samples, design, compare, within, between, reduced)
    status, message, info, numbers, factors = _library.run(
        bytearray(values.tobytes()), *values.shape, texts, bool(shrink),
        float(alpha), float(lfc_threshold), int(threads or 0), known,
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
        "genes_with_outliers": int(info[4]),
        "genes_with_reads": int(info[5]),
        "mean_count_filter": info[1],
        "dispersion_trend": "local" if info[3] else "parametric",
        "test": "Wald" if reduced is None else "LRT",
        "alpha": float(alpha),
        "lfc_threshold": float(lfc_threshold),
    }
    if shrink:
        result.attrs["prior_scale"] = info[2]
    _warn_about_outliers(int(info[4]), int(info[5]))
    return result


def _warn_about_outliers(outliers, expressed):
    if expressed and outliers / expressed > 0.01:
        warnings.warn(
            f"{outliers} of {expressed} genes with reads ({outliers / expressed:.1%}) have an outlier count; DESeq2 warns "
            "above 1%. Look for samples that do not fit, for example in a PCA plot (see vst), before relying on these results",
            stacklevel=3,
        )


def vst(counts, samples=None, design=None, nsub=1000, lengths=None, threads=None):
    """Put counts on a log2-like scale for PCA, heatmaps and clustering, like DESeq2's vst().

    The samples are normalised, and genes with few reads no longer vary more than others only by chance. Use
    the result for plots, not as input for `deseq2`.

    Parameters
    ----------
    counts : DataFrame
        Raw read counts, as for `deseq2`.
    samples, design : DataFrame and str
        Leave these out for a transformation that does not know the groups, which suits quality checks
        (`blind=True` in DESeq2). Give both, as for `deseq2`, if the groups differ in many genes: their differences
        are then not mistaken for noise (`blind=False`).
    nsub : int
        How many genes to take the dispersion trend from. If fewer have a mean count above 5, or with None, all
        genes are used, like DESeq2's varianceStabilizingTransformation().
    lengths : DataFrame
        Average transcript lengths from `read_transcripts`, to correct for.
    threads : int
        How many processor threads to use: all available ones if left out. The results are the same.

    Returns
    -------
    DataFrame
        One value per gene and sample, laid out like `counts`. `.attrs` holds the size factors, how many genes
        the dispersion trend came from, and its kind.
    """
    _check_threads(threads)
    if nsub is not None and (isinstance(nsub, bool) or int(nsub) != nsub or nsub < 2):
        raise ValueError("nsub must be a whole number of 2 or more, or None for all genes")
    if (samples is None) != (design is None):
        raise ValueError("give both samples and design, or neither")
    values = _check_counts(counts)
    known = b"" if lengths is None else _check_lengths(lengths, counts)
    if design is None:
        texts = ["sample\n" + "".join(f"{i}\n" for i in range(counts.shape[1])), "", ""]
    else:
        texts = _describe(counts, samples, design, comparing=False)
    status, message, info, numbers, factors = _library.vst(
        bytearray(values.tobytes()), *values.shape, texts, int(nsub or 0), int(threads or 0), known)
    if status == _library.REFUSED:
        raise ValueError(message)
    if status != 1:
        raise RuntimeError(f"the DESeq2 library failed: {message}")
    result = pd.DataFrame(np.frombuffer(numbers).reshape(values.shape).copy(), index=counts.index, columns=counts.columns)
    result.attrs = {
        "size_factors": dict(zip(counts.columns, np.frombuffer(factors).tolist())),
        "genes_used": int(info[0]),
        "dispersion_trend": "local" if info[1] else "parametric",
    }
    return result


def read_transcripts(files, genes, ignore_version=False, ignore_after_bar=False):
    """Read Salmon or kallisto results and sum them per gene, as tximport does for DESeq2.

    Parameters
    ----------
    files : dict
        For each sample name, its quant.sf (Salmon) or abundance.tsv (kallisto), or the folder that holds
        it. Files compressed with gzip work too.
    genes : DataFrame or path
        The transcripts in the first column and their genes in the second; other columns are ignored. As a
        path, a tab-separated file, with or without a header line.
    ignore_version : bool
        Drop everything from the first "." in the files' transcript names, so that ENST01.2 matches ENST01.
    ignore_after_bar : bool
        Drop everything from the first "|" in the files' transcript names.

    Returns
    -------
    (counts, lengths)
        Two DataFrames with one row per gene and one column per sample, for
        `deseq2(counts, samples, design, lengths=lengths)`. `counts.attrs["unlisted"]` is how many
        transcripts were left out because `genes` does not have them.
    """
    if ignore_version and ignore_after_bar:
        raise ValueError("use ignore_version or ignore_after_bar, not both")
    files = dict(files)
    if not files:
        raise ValueError("files is empty")
    names, tables = None, []
    for sample, path in files.items():
        table = _read_estimates(path)
        if names is None:
            names, first = table.iloc[:, 0], sample
        elif not names.equals(table.iloc[:, 0]):
            raise ValueError(f"sample {sample!r} has other transcripts than {first!r}: use the same index for all samples")
        tables.append(table.iloc[:, 1:].to_numpy(dtype=float))
    abundance, reads, length = np.stack(tables, axis=2).transpose(1, 0, 2)
    if not (np.isfinite(tables).all() and min(abundance.min(), reads.min(), length.min()) >= 0):
        raise ValueError("abundances, read counts and lengths must be numbers of zero or more")

    if not isinstance(genes, pd.DataFrame):
        genes = pd.read_csv(genes, sep="\t", header=None, dtype=str, keep_default_na=False)
    if genes.shape[1] < 2:
        raise ValueError("genes needs two columns: transcripts and their genes")
    # Like tximport, keep the first gene of a transcript that is listed twice.
    table = pd.Series(genes.iloc[:, 1].astype(str).to_numpy(), index=genes.iloc[:, 0].astype(str))
    table = table[~table.index.duplicated()]
    short = names.str.split("." if ignore_version else "|", n=1, regex=False).str[0] if ignore_version or ignore_after_bar else names
    owner = short.map(table)
    listed = owner.notna().to_numpy()
    if not listed.any():
        raise ValueError(f"genes lists none of the transcripts, such as {names.iloc[0]!r}; it lists {table.index[-1]!r}. "
                         "If only the ending differs, use ignore_version or ignore_after_bar")
    order, at = np.unique(owner[listed].to_numpy(dtype=str), return_inverse=True)

    # Added one by one in the files' order, like the `rowsum` in tximport. Sums that should end on a half can
    # slip just off it and then round the other way; adding more precisely would give other counts than R.
    def total(values):
        out = np.zeros((len(order), len(files)))
        np.add.at(out, at, values[listed])
        return out

    weight = total(abundance)
    with np.errstate(divide="ignore", invalid="ignore"):
        lengths = np.where(weight > 0, total(abundance * length) / weight, np.nan)
        # A sample without any abundance gets the geometric mean of the others, or the plain average length.
        known = np.isfinite(lengths)
        usual = np.exp(np.where(known, np.log(lengths), 0).sum(axis=1) / known.sum(axis=1))
    plain = total(np.broadcast_to(length.mean(axis=1, keepdims=True), length.shape))[:, 0] / np.bincount(at)
    lengths = np.where(known, lengths, np.where(known.any(axis=1), usual, plain)[:, None])
    index = pd.Index(order.astype(object), name="gene")
    counts = pd.DataFrame(np.rint(total(reads)).astype("int64"), index=index, columns=list(files))
    counts.attrs["unlisted"] = int((~listed).sum())
    return counts, pd.DataFrame(lengths, index=index, columns=list(files))


def _read_estimates(path):
    path = pathlib.Path(path)
    if path.is_dir():
        found = [path / name for name in ("quant.sf", "quant.sf.gz", "abundance.tsv", "abundance.tsv.gz") if (path / name).exists()]
        if not found:
            raise FileNotFoundError(f"{os.fspath(path)} has no quant.sf or abundance.tsv")
        path = found[0]
    table = pd.read_csv(path, sep="\t", dtype={"Name": str, "target_id": str}, keep_default_na=False)
    for wanted in (["Name", "TPM", "NumReads", "EffectiveLength"], ["target_id", "tpm", "est_counts", "eff_length"]):
        if set(wanted) <= set(table.columns):
            return table[wanted]
    raise ValueError(f"{os.fspath(path)} does not look like Salmon's quant.sf or kallisto's abundance.tsv")


def _check_threads(threads):
    if threads is not None and (isinstance(threads, bool) or int(threads) != threads or threads < 1):
        raise ValueError("threads must be a whole number of 1 or more")


def _check_lengths(lengths, counts):
    if not isinstance(lengths, pd.DataFrame):
        raise TypeError("lengths must be a pandas DataFrame with the same rows and columns as counts")
    if not (lengths.index.equals(counts.index) and lengths.columns.equals(counts.columns)):
        raise ValueError("lengths must have the same genes and samples as counts, in the same order")
    values = lengths.to_numpy(dtype=float, na_value=np.nan)
    if not (np.isfinite(values).all() and (values > 0).all()):
        raise ValueError("lengths must be numbers above zero, without missing values")
    return values.astype("<f8", order="C").tobytes()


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


def _describe(counts, samples, design, compare=None, within=None, between=None, reduced=None, comparing=True):
    """The sample table as text in the order of the count columns, the design, and the comparison (see
    library.blood), which is empty unless `comparing`."""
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
    columns, numbers, terms = {}, {}, []
    for term in design.replace("~", "").split("+"):
        term = term.strip()
        parts = [term] if term in names else re.split(r"([*:])", term)
        for i in range(0, len(parts), 2):
            number = re.fullmatch(r"number\(\s*(.*?)\s*\)", parts[i].strip())
            name = number.group(1) if number else parts[i].strip()
            columns[name] = _cells(samples, names, name, number)
            if numbers.setdefault(name, bool(number)) != bool(number):
                raise ValueError(f"{name!r} is in the design both as a number and as categories")
            parts[i] = f"number({name})" if number else name
        terms.append(parts)

    last = name
    partners = dict.fromkeys(n for n in columns if n != last and any(
        {_bare(p) for p in parts[::2]} >= {n, last} for parts in terms))
    lines = []
    if not comparing:
        partners = {}
    elif numbers[last]:
        if compare is not None:
            raise ValueError(f"leave out compare: {last!r} is a measurement, and its fold change is per unit")
    else:
        if compare is None or isinstance(compare, str) or len(compare) != 2:
            raise ValueError(f"compare must name two groups of {last!r}, as (group, reference); it has: "
                             + ", ".join(dict.fromkeys(columns[last])))
        lines.append(["groups", *map(str, compare)])
    if within is not None and not isinstance(within, dict):
        raise ValueError('within must be a dict, such as {"cell": "B"}')
    settled = []
    for name, value in (within or {}).items():
        lines.append(["within", str(name), str(value)])
        settled.append(str(name))
    if between is not None:
        for item in [between] if isinstance(between, tuple) or (between and isinstance(between[0], str)) else between:
            if isinstance(item, str) or len(item) != 3:
                raise ValueError('between must name a column and two of its groups, such as ("cell", "B", "A")')
            lines.append(["between", *map(str, item)])
            settled.append(str(item[0]))
    for name in partners:
        if name not in settled:
            example = "1.5" if numbers[name] else repr(columns[name][0])
            raise ValueError(f"the effect of {last!r} depends on {name!r}: say where to measure it, as in "
                             f"within={{{name!r}: {example}}}, or use between to compare its effects")

    if reduced is not None:
        kept = []
        for term in reduced.replace("~", "").split("+"):
            term = term.strip()
            if term == "1":
                continue
            parts = [term] if term in columns else re.split(r"([*:])", term)
            for i in range(0, len(parts), 2):
                number = re.fullmatch(r"number\(\s*(.*?)\s*\)", parts[i].strip())
                name = number.group(1) if number else parts[i].strip()
                if name not in columns:
                    raise ValueError(f"reduced has {name!r}, which is not in the design")
                parts[i] = f"number({name})" if numbers[name] else name
            kept.append("".join(parts))
        lines.append(["reduced", " + ".join(kept) or "1"])

    header, rows = ["sample", *columns], zip(map(str, range(len(samples))), *columns.values())
    table = [header, *map(list, rows)]
    for text in (cell for line in table + lines for cell in line):
        if re.search(r"[\t\r\n]", text):
            raise ValueError(f"names and groups cannot contain tabs or line breaks: {text!r}")
    join = lambda some: "".join("\t".join(line) + "\n" for line in some)
    return [join(table), " + ".join("".join(parts) for parts in terms), join(lines)]


def _bare(part):
    return part[7:-1] if part.startswith("number(") else part


def _cells(samples, names, name, number):
    if name not in names:
        raise ValueError(f"samples has no column called {name!r}; it has: {', '.join(names)}")
    column = samples[names[name]]
    if column.isna().any():
        raise ValueError(f"column {name!r} of samples has missing values")
    if number:
        try:
            return [repr(float(v)) for v in column]
        except (TypeError, ValueError):
            raise ValueError(f"column {name!r} of samples holds values that are not numbers") from None
    if pd.api.types.is_float_dtype(column.dtype):
        raise ValueError(f"column {name!r} holds decimal numbers: write number({name}) in the design to treat it "
                         "as a measurement, or convert it to text to treat each value as a category")
    return [str(v) for v in column]
