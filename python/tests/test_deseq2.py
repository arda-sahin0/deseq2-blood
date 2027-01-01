"""Checks the Python package against R's saved results, and its handling of bad input."""
import pathlib
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pytest

from deseq2_blood import _library, deseq2, read_transcripts, vst

DATA = pathlib.Path(__file__).resolve().parents[2] / "testdata/designs"
MIXED = "batch + number(age) + condition"


def load(name):
    return tuple(pd.read_csv(DATA / f"{name}{end}.tsv", sep="\t", index_col=0) for end in ("", "_samples"))


@pytest.fixture
def paired():
    return load("paired")


@pytest.mark.parametrize("name, design, compare, saved", [
    ("four", "condition", None, "four"),
    ("three", "condition", None, "three"),
    ("paired", "pair + condition", None, "paired"),
    ("mixed", MIXED, ("low", "ctl"), "mixed_low_ctl"),
    ("mixed", MIXED, ("ctl", "high"), "mixed_ctl_high"),
    ("hump", "condition", None, "hump"),
    ("few", "condition", None, "few"),
])
def test_matches_r(name, design, compare, saved):
    counts, samples = load(name)
    if compare is None:
        groups = list(dict.fromkeys(samples["condition"]))
        compare = (groups[-1], groups[0])
    got = deseq2(counts, samples, design, compare)
    want = pd.read_csv(DATA / f"{saved}_r.tsv", sep="\t")
    assert list(got.index) == list(want.index)
    assert got.attrs["dispersion_trend"] == ("local" if name in ("hump", "few") else "parametric")
    for column in ("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj", "dispersion"):
        # As in the port's own tests, a few genes of "mixed" differ slightly where R stops early.
        np.testing.assert_allclose(got[column], want[column], rtol=0.004 if name == "mixed" else 1e-4, atol=1e-6)


@pytest.mark.parametrize("name, design, compare, where, saved", [
    ("cells", "cell*drug", ("trt", "ctl"), dict(between=("cell", "C", "A")), "default"),
    ("cells", "cell + drug + cell:drug", ("trt", "ctl"), dict(within={"cell": "B"}), "in_B"),
    ("cells", "cell*drug", ("trt", "ctl"), dict(between=[("cell", "C", "B")]), "C_vs_B"),
    ("cells", "cell*drug", ("low", "trt"), dict(within={"cell": "A"}), "low_trt"),
    ("cells", "cell + cell:drug", ("trt", "ctl"), dict(within={"cell": "B"}), "nested"),
    ("ages", "number(age) * drug", ("trt", "ctl"), dict(within={"age": 1.5}), "at_1.5"),
    ("threeway", "sex*cell*drug", ("trt", "ctl"), dict(within={"sex": "m"}, between=("cell", "B", "A")), "m_B_vs_A"),
])
def test_interactions_match_r(name, design, compare, where, saved):
    counts, samples = load(name)
    got = deseq2(counts, samples, design, compare, **where)
    want = pd.read_csv(DATA / f"{name}_{saved}_r.tsv", sep="\t")
    for column in ("log2FoldChange", "lfcSE", "stat", "pvalue", "padj"):
        np.testing.assert_allclose(got[column], want[column], rtol=1e-4, atol=1e-6)


@pytest.mark.parametrize("design, compare, where, reason", [
    ("cell*drug", ("trt", "ctl"), {}, "depends on 'cell'"),
    ("cell*drug", None, dict(within={"cell": "B"}), "compare must name"),
    ("cell*drug", ("trt", "ctl"), dict(within="B"), "within must be a dict"),
    ("cell*drug", ("trt", "ctl"), dict(within={"cell": "D"}), "not a group of 'cell'"),
    ("cell*drug", ("trt", "ctl"), dict(between=("cell", "B")), "between must name"),
    ("cell*drug", ("trt", "ctl"), dict(between=("cell", "B", "B")), "with itself"),
    ("cell + drug", ("trt", "ctl"), dict(within={"cell": "B"}), "no interaction"),
    ("cell:drug", ("trt", "ctl"), dict(within={"cell": "B"}), "on their own"),
    ("cell*sex", ("m", "f"), {}, "no column called 'sex'"),
])
def test_unclear_interactions_are_explained(design, compare, where, reason):
    with pytest.raises(ValueError, match=reason):
        deseq2(*load("cells"), design, compare, **where)


def test_threads_do_not_change_results():
    counts, samples = load("four")
    want = deseq2(counts, samples, "condition", ("B", "A"), shrink=True)
    for threads in (1, 3):
        pd.testing.assert_frame_equal(deseq2(counts, samples, "condition", ("B", "A"), shrink=True, threads=threads), want, check_exact=True)
    for wrong in (0, -1, 1.5, True):
        with pytest.raises(ValueError, match="threads must be"):
            deseq2(counts, samples, "condition", ("B", "A"), threads=wrong)


def test_column_names_may_contain_operators():
    counts, samples = load("four")
    want = deseq2(counts, samples, "condition", ("B", "A"))
    got = deseq2(counts, samples.rename(columns={"condition": "a:b*c"}), "a:b*c", ("B", "A"))
    pd.testing.assert_frame_equal(got, want, check_exact=True)


def test_shrinkage_adds_columns_only(paired):
    plain = deseq2(*paired, "pair + condition", groups(paired))
    shrunk = deseq2(*paired, "pair + condition", groups(paired), shrink=True)
    assert list(shrunk.columns) == [*plain.columns, "shrunkLFC", "shrunkSD"]
    pd.testing.assert_frame_equal(plain, shrunk[plain.columns], check_exact=True)
    want = pd.read_csv(DATA / "paired_r.tsv", sep="\t")
    np.testing.assert_allclose(shrunk["shrunkLFC"], want["shrunkLFC"], atol=0.02)
    assert shrunk.attrs["prior_scale"] == pytest.approx(0.942775, abs=2e-4)


def groups(study):
    names = list(dict.fromkeys(study[1]["condition"]))
    return names[-1], names[0]


def test_cutoffs_match_r():
    counts, samples = load("four")
    names = list(dict.fromkeys(samples["condition"]))
    got = deseq2(counts, samples, "condition", (names[-1], names[0]), alpha=0.05, lfc_threshold=0.5)
    want = pd.read_csv(DATA / "four_cutoffs_r.tsv", sep="\t")
    for column in ("log2FoldChange", "stat", "pvalue", "padj"):
        np.testing.assert_allclose(got[column], want[column], rtol=1e-4, atol=1e-6)
    assert got.attrs["alpha"] == 0.05 and got.attrs["lfc_threshold"] == 0.5


@pytest.mark.parametrize("design, share", [("condition", "12 of 400 genes with reads (3.0%)"), ("pair + condition", None)])
def test_many_outliers_give_a_warning(paired, design, share):
    with warnings.catch_warnings(record=True) as given:
        warnings.simplefilter("always")
        got = deseq2(*paired, design, ("B", "A"))
    saved = pd.read_csv(DATA.parent / "outliers_r.tsv", sep="\t").set_index(["study", "design"]).loc[("paired", design)]
    assert got.attrs["genes_with_outliers"] == saved["outliers"]
    assert got.attrs["genes_with_reads"] == saved["expressed"]
    if share is None:
        assert not given
    else:
        assert [w.category for w in given] == [UserWarning]
        assert share in str(given[0].message)
        assert given[0].filename == __file__


def test_samples_are_matched_by_name(paired):
    counts, samples = paired
    want = deseq2(counts, samples, "pair + condition", groups(paired))
    got = deseq2(counts, samples.iloc[::-1], "~ pair + condition", groups(paired))
    pd.testing.assert_frame_equal(got, want, check_exact=True)
    assert list(got.attrs["size_factors"]) == list(counts.columns)


def test_swapping_the_groups_flips_the_sign(paired):
    group, reference = groups(paired)
    a = deseq2(*paired, "condition", (group, reference))
    b = deseq2(*paired, "condition", (reference, group))
    np.testing.assert_allclose(a["log2FoldChange"], -b["log2FoldChange"], rtol=1e-12)


def test_accepts_other_column_types(paired):
    counts, samples = paired
    want = deseq2(counts, samples, "pair + condition", groups(paired))
    samples = samples.assign(condition=samples["condition"].astype("category"),
                             pair=samples["pair"].astype("category").cat.codes)
    got = deseq2(counts.astype(float), samples, "pair + condition", groups(paired))
    pd.testing.assert_frame_equal(got, want, check_exact=True)


def test_measurement_needs_no_groups():
    counts, samples = load("mixed")
    got = deseq2(counts, samples, "batch + number(age)")
    assert "age" in got.attrs["compared"] and got["pvalue"].notna().any()
    with pytest.raises(ValueError, match="leave out compare"):
        deseq2(counts, samples, "batch + number(age)", ("low", "ctl"))


def test_runs_side_by_side(paired):
    want = deseq2(*paired, "pair + condition", groups(paired))
    with ThreadPoolExecutor(4) as pool:
        for got in pool.map(lambda _: deseq2(*paired, "pair + condition", groups(paired)), range(8)):
            pd.testing.assert_frame_equal(got, want, check_exact=True)


def broken(counts, value):
    counts = counts.astype(float)
    counts.iloc[3, 2] = value
    return counts


@pytest.mark.parametrize("change, reason", [
    (lambda c, s: dict(counts=broken(c, 1.5)), "whole numbers"),
    (lambda c, s: dict(counts=broken(c, -1)), "whole numbers"),
    (lambda c, s: dict(counts=broken(c, np.nan)), "whole numbers"),
    (lambda c, s: dict(counts=c.reset_index()), "not numeric"),
    (lambda c, s: dict(counts=c.T), "counts.T"),
    (lambda c, s: dict(counts=c * 0), "normalised"),
    (lambda c, s: dict(samples=s.iloc[1:]), "same samples; only in counts"),
    (lambda c, s: dict(samples=pd.concat([s, s.iloc[:1]])), "same name"),
    (lambda c, s: dict(alpha=0), "between 0 and 1"),
    (lambda c, s: dict(lfc_threshold=-1), "minimum fold change"),
    (lambda c, s: dict(design="cell + condition"), "no column called 'cell'"),
    (lambda c, s: dict(compare=None), "compare must name two groups"),
    (lambda c, s: dict(compare="treated"), "compare must name two groups"),
    (lambda c, s: dict(compare=("mid", "ctl")), "not a group"),
    (lambda c, s: dict(samples=s.assign(condition=[None, *s["condition"][1:]])), "missing values"),
    (lambda c, s: dict(samples=s.assign(condition=["a\tb", *s["condition"][1:]])), "tabs"),
    (lambda c, s: dict(samples=s.assign(pair=np.arange(len(s)) / 2)), r"number\(pair\)"),
])
def test_bad_input_is_explained(paired, change, reason):
    counts, samples = paired
    given = dict(counts=counts, samples=samples, design="pair + condition", compare=groups(paired))
    with pytest.raises(ValueError, match=reason):
        deseq2(**{**given, **change(counts, samples)})


@pytest.mark.parametrize("name, design, reduced, compare, where", [
    ("four", "condition", "1", None, {}),
    ("mixed", MIXED, "batch + age", None, {}),
    ("cells", "cell*drug", "drug + cell", ("trt", "ctl"), dict(between=("cell", "C", "A"))),
])
def test_likelihood_ratio_matches_r(name, design, reduced, compare, where):
    counts, samples = load(name)
    if compare is None:
        groups = list(dict.fromkeys(samples["condition"]))
        compare = (groups[-1], groups[0])
    got = deseq2(counts, samples, design, compare, reduced=reduced, **where)
    want = pd.read_csv(DATA / f"{name}_lrt_r.tsv", sep="\t")
    assert got.attrs["test"] == "LRT"
    # Named groups without reads give a fold change of 0, which these saved results, made without `contrast`, lack.
    kept = got["log2FoldChange"] != 0
    assert kept.sum() >= len(got) - 1
    np.testing.assert_allclose(got["log2FoldChange"][kept], want["log2FoldChange"][kept], rtol=0.002, atol=1e-6)
    for column in ("stat", "pvalue", "padj"):
        np.testing.assert_allclose(got[column], want[column], rtol=0.002 if name == "mixed" else 1e-4, atol=1e-6)


@pytest.mark.parametrize("reduced, options, problem", [
    ("batch", {}, "not in the design"),
    ("condition", {}, "left out"),
    ("1", dict(lfc_threshold=1), "cannot be combined"),
])
def test_bad_reduced_designs_are_explained(reduced, options, problem):
    counts, samples = load("four")
    groups = list(dict.fromkeys(samples["condition"]))
    with pytest.raises(ValueError, match=problem):
        deseq2(counts, samples, "condition", (groups[-1], groups[0]), reduced=reduced, **options)


QUANTS = DATA.parent / "transcripts"


@pytest.fixture
def quants():
    samples = pd.read_csv(QUANTS / "samples.tsv", sep="\t", index_col=0)
    return {name: QUANTS / name for name in samples.index}, samples


def saved_quants(name):
    return pd.read_csv(QUANTS / f"r_{name}.tsv", sep="\t", index_col="gene")


def test_salmon_results_match_r(quants):
    files, samples = quants
    counts, lengths = read_transcripts(files, QUANTS / "transcripts.tsv", ignore_version=True)
    assert counts.attrs["unlisted"] == 8
    pd.testing.assert_frame_equal(counts, np.rint(saved_quants("counts")).astype("int64"), check_names=False)
    pd.testing.assert_frame_equal(lengths, saved_quants("lengths"), rtol=1e-12, check_names=False)
    got = deseq2(counts, samples, "condition", ("trt", "ctl"), lengths=lengths, shrink=True)
    want = saved_quants("results")
    for column in ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "dispersion"):
        np.testing.assert_allclose(got[column], want[column], rtol=1e-5, atol=1e-6)
    assert ((got["shrunkLFC"] - want["shrunkLFC"]).abs() > 0.02).sum() <= 3
    plain = deseq2(counts, samples, "condition", ("trt", "ctl"))
    assert not np.allclose(plain["log2FoldChange"], got["log2FoldChange"], atol=0.1, equal_nan=True)


def test_kallisto_and_compressed_files_and_tables(quants, tmp_path):
    files, _ = quants
    names = dict(Name="target_id", Length="length", EffectiveLength="eff_length", NumReads="est_counts", TPM="tpm")
    for k, (sample, folder) in enumerate(files.items()):
        (tmp_path / sample).mkdir()
        table = pd.read_csv(folder / "quant.sf", sep="\t", dtype=str).rename(columns=names)
        table["target_id"] = table["target_id"].str.replace(".", "|", regex=False)
        table.to_csv(tmp_path / sample / ("abundance.tsv.gz" if k % 2 else "abundance.tsv"), sep="\t", index=False)
    genes = pd.read_csv(QUANTS / "transcripts.tsv", sep="\t")
    want = read_transcripts(files, genes, ignore_version=True)
    got = read_transcripts({s: tmp_path / s for s in files}, genes.assign(more=1), ignore_after_bar=True)
    for a, b in zip(got, want):
        pd.testing.assert_frame_equal(a, b)


def test_sums_round_as_in_tximport(tmp_path):
    for sample, reads in dict(x=[14.2, 20.4, 28.9], y=[13.1, 32.2, 5.2], z=[0.5, 0, 0]).items():
        pd.DataFrame(dict(Name=list("abc"), EffectiveLength=10, TPM=1, NumReads=reads)).to_csv(tmp_path / sample, sep="\t", index=False)
    counts, _ = read_transcripts({s: tmp_path / s for s in "xyz"}, pd.DataFrame(dict(t=list("abc"), g="G")))
    # Added one by one these give 63.49999999999999 and 50.50000000000001, and a clean half goes to the even count.
    assert counts.loc["G"].tolist() == [63, 51, 0]


def test_bad_transcript_input_is_explained(quants, tmp_path):
    files, samples = quants
    genes = QUANTS / "transcripts.tsv"
    with pytest.raises(ValueError, match="ignore_version"):
        read_transcripts(files, genes)
    with pytest.raises(ValueError, match="not both"):
        read_transcripts(files, genes, ignore_version=True, ignore_after_bar=True)
    with pytest.raises(FileNotFoundError, match="no quant.sf"):
        read_transcripts({"a": tmp_path}, genes)
    with pytest.raises(ValueError, match="does not look like"):
        read_transcripts({"a": genes}, genes)
    table = pd.read_csv(files["ctl1"] / "quant.sf", sep="\t")
    table.iloc[1:].to_csv(tmp_path / "quant.sf", sep="\t", index=False)
    with pytest.raises(ValueError, match="other transcripts"):
        read_transcripts({**files, "odd": tmp_path}, genes, ignore_version=True)
    table.assign(TPM=-1.0).to_csv(tmp_path / "quant.sf", sep="\t", index=False)
    with pytest.raises(ValueError, match="zero or more"):
        read_transcripts({"odd": tmp_path}, genes, ignore_version=True)
    counts, lengths = read_transcripts(files, genes, ignore_version=True)
    for wrong, problem in ((lengths.iloc[::-1], "same order"), (lengths * 0, "above zero"), (lengths * np.nan, "above zero")):
        with pytest.raises(ValueError, match=problem):
            deseq2(counts, samples, "condition", ("trt", "ctl"), lengths=wrong)


def test_vst_matches_r(quants):
    def check(got, path):
        want = pd.read_csv(path, sep="\t", index_col=0)
        assert list(got.index) == list(want.index) and list(got.columns) == list(want.columns)
        np.testing.assert_allclose(got, want, rtol=0, atol=1e-6)

    counts, samples = load("mixed")
    got = vst(counts, samples.iloc[::-1], "batch + condition", nsub=200)
    check(got, DATA / "mixed_vst_r.tsv")
    assert (got.attrs["genes_used"], got.attrs["dispersion_trend"]) == (200, "parametric")
    counts, _ = load("few")
    got = vst(counts)
    check(got, DATA / "few_vst_r.tsv")
    assert (got.attrs["genes_used"], got.attrs["dispersion_trend"]) == (len(counts), "local")
    gene, sample = np.indices(counts.shape)
    lengths = pd.DataFrame(1000 + 100 * ((gene * 7 + sample * 3) % 11), counts.index, counts.columns)
    check(vst(counts, lengths=lengths, nsub=None, threads=1), DATA / "few_lengths_vst_r.tsv")
    files, _ = quants
    counts, lengths = read_transcripts(files, QUANTS / "transcripts.tsv", ignore_version=True)
    check(vst(counts, lengths=lengths, nsub=None), QUANTS / "r_vst.tsv")


def test_vst_does_not_need_a_comparison(paired):
    # Designs whose effects `deseq2` would ask about are fine here.
    counts, samples = load("cells")
    a = vst(counts, samples, "cell*drug", nsub=None)
    b = vst(counts, samples, "drug + cell + cell:drug", nsub=None)
    np.testing.assert_allclose(a, b, atol=1e-6)
    assert not np.allclose(a, vst(counts, nsub=None), atol=1e-6)


def test_bad_vst_input_is_explained(paired):
    counts, samples = paired
    for arguments, reason in [
        (dict(samples=samples), "both samples and design"),
        (dict(nsub=1), "nsub"),
        (dict(threads=0), "threads"),
        (dict(samples=samples, design="nothing"), "no column called 'nothing'"),
    ]:
        with pytest.raises(ValueError, match=reason):
            vst(counts, **arguments)
    with pytest.raises(ValueError, match="at least two samples"):
        vst(counts.iloc[:, :1])
    with pytest.raises(ValueError, match="whole numbers"):
        vst(counts / 2)


def test_both_processor_builds_agree(monkeypatch):
    if not (_library.HERE / _library.FAST_NAME).exists() or not (_library.HERE / _library.NAME).exists() or not _library._has_avx2():
        pytest.skip("needs both libraries for this system, and a processor with AVX2")
    counts, samples = load("mixed")
    tables = []
    for fast in (True, False):
        monkeypatch.setattr(_library, "_has_avx2", lambda: fast)
        assert _library._best_name() == (_library.FAST_NAME if fast else _library.NAME)
        tables.append((deseq2(counts, samples, MIXED, compare=("low", "ctl"), shrink=True), vst(counts)))
    pd.testing.assert_frame_equal(tables[0][0], tables[1][0], check_exact=True)
    pd.testing.assert_frame_equal(tables[0][1], tables[1][1], check_exact=True)
