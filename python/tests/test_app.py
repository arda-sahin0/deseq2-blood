"""Checks the app's server and what it does with files. Its page has no automatic tests."""
import gzip
import http.client
import io
import json
import pathlib
import threading

import numpy as np
import pandas as pd
import pytest

from deseq2_blood import deseq2
from deseq2_blood.app import PAGES, Server
from deseq2_blood.app.study import Study

DATA = pathlib.Path(__file__).resolve().parents[2] / "testdata/designs"
COUNTS, SAMPLES = ((DATA / f"mixed{end}.tsv").read_bytes() for end in ("", "_samples"))
BATCH, AGE, CONDITION = range(3)


@pytest.fixture(scope="module")
def mixed():
    return Study(COUNTS, SAMPLES)


@pytest.fixture(scope="module")
def server():
    server = Server()
    threading.Thread(target=server.serve_forever, daemon=True).start()
    yield server
    server.shutdown()
    server.server_close()


def send(server, method, path, body=None, **headers):
    connection = http.client.HTTPConnection("127.0.0.1", server.server_port, timeout=60)
    connection.request(method, path, body, {name.replace("_", "-"): value for name, value in headers.items()})
    response = connection.getresponse()
    answer = response.status, response.read(), response.headers
    connection.close()
    return answer


def small(counts="gene,a,b,c,d\ng1,1,2,3,4\n", samples="sample,group\na,x\nb,x\nc,y\nd,y\n"):
    return Study(counts.encode(), samples.encode())


def test_matches_r_and_the_package(mixed):
    answer = mixed.run(CONDITION, "low", "ctl", [(BATCH, False), (AGE, True)], alpha=0.1)
    want = pd.read_csv(DATA / "mixed_low_ctl_r.tsv", sep="\t")
    assert answer["genes"] == list(want.index)
    for name, theirs in (("change", "log2FoldChange"), ("p", "pvalue"), ("padj", "padj")):
        np.testing.assert_allclose(np.array(answer[name], float), want[theirs], rtol=0.004, atol=1e-6)  # as in test_deseq2.py

    counts, samples = (pd.read_csv(io.BytesIO(file), sep="\t", index_col=0) for file in (COUNTS, SAMPLES))
    samples["age"] = (samples["age"] - samples["age"].mean()) / samples["age"].std()
    with pytest.warns(UserWarning) if answer["outliers"] else np.errstate():
        same = deseq2(counts, samples, "batch + number(age) + condition", ("low", "ctl"), shrink=True)
    np.testing.assert_allclose(np.array(answer["shrunk"], float), same["shrunkLFC"], rtol=1e-9)


def test_cutoffs_reach_the_analysis(mixed):
    def significant(**cutoffs):
        return sum(p is not None and p < 0.05 for p in mixed.run(CONDITION, "high", "ctl", **cutoffs)["padj"])
    assert 0 < significant(fold=2) < significant()


def test_pca_separates_the_samples(mixed):
    pca = mixed.run(CONDITION, "high", "ctl")["pca"]
    first = pd.Series([x for x, _ in pca["points"]], index=mixed.samples["condition"])
    assert len(first) == 16 and 0 < pca["share"][1] <= pca["share"][0] < 1
    assert first["high"].min() > first[["ctl", "low"]].max() or first["high"].max() < first[["ctl", "low"]].min()


def test_describes_the_columns(mixed):
    told = mixed.describe()
    assert told["genes"] == 400 and len(told["samples"]) == 16 and told["notes"] == []
    assert told["reads"] == pd.read_csv(io.BytesIO(COUNTS), sep="\t", index_col=0).sum().tolist()
    assert [(c["name"], c["number"], c["looks_measured"]) for c in told["columns"]] == [
        ("batch", False, False), ("age", True, True), ("condition", False, False)]
    assert told["columns"][CONDITION]["groups"] == {"ctl": 6, "low": 5, "high": 5}


@pytest.mark.parametrize("change", [
    lambda text: text.replace("\t", ","), lambda text: text.replace("\t", ";"), lambda text: text.replace("\t", " "),
    lambda text: text.replace("\n", "\r\n"), lambda text: "\ufeff# made by hand\n" + text,
    lambda text: text.split("\t", 1)[1],  # as R writes it, without a name above the row names
])
def test_reads_other_formats(mixed, change):
    study = Study(*(change(file.decode()).encode() for file in (COUNTS, SAMPLES)))
    pd.testing.assert_frame_equal(study.counts, mixed.counts, check_names=False)
    assert study.samples.to_numpy().tolist() == mixed.samples.to_numpy().tolist()


def test_reads_gzip_and_any_sample_order(mixed):
    lines = SAMPLES.decode().splitlines()
    study = Study(gzip.compress(COUNTS), "\n".join([lines[0], *reversed(lines[1:])]).encode())
    assert study.samples.to_numpy().tolist() == mixed.samples.to_numpy().tolist()


def test_reads_featurecounts_and_finds_the_sample_names():
    study = small("# Program:featureCounts\nGeneid\tChr\tStart\tEnd\tStrand\tLength\ta\tb\tc\td\ng1\t1\t5\t9\t+\t4\t1\t2\t3\t4\n",
                  "group,file\nx,a\nx,b\ny,c\ny,d\n")
    assert study.counts.to_numpy().tolist() == [[1, 2, 3, 4]] and list(study.samples.columns) == ["group"]


def test_says_what_it_left_out():
    study = small("gene,symbol,a,b,c,d\ng1,ABC,1,2,3,4\n__no_feature,,9,9,9,9\n", "sample,group\na,x\nb,x\nc,y\nd,y\ne,y\n")
    assert study.counts.to_numpy().tolist() == [[1, 2, 3, 4]]
    notes = " ".join(study.notes)
    assert all(word in notes for word in ("symbol", "Left out e:", "__no_feature"))


@pytest.mark.parametrize("files, message", [
    ({"counts": "gene,a,b,c,d\ng1,1,2.5,3,4\n"}, "raw counts"),
    ({"counts": "gene,a,b,c,d\ng1,1,-2,3,4\n"}, "g1 in b is “-2”"),
    ({"counts": "gene,a,b,c,d\ng1,1,,3,4\n"}, "g1 in b"),
    ({"counts": "gene,a,b,c,d\ng1,1,inf,3,4\n"}, "g1 in b"),
    ({"counts": "name,g1,g2\na,1,2\nb,1,2\n"}, "samples as rows"),
    ({"counts": "gene,q,r\ng1,1,2\n"}, "no sample names in common"),
    ({"counts": "gene,a,a\ng1,1,2\n"}, "same name"),
    ({"counts": "gene,a\n"}, "no rows"),
    ({"samples": "sample\na\nb\n"}, "only one column"),
    ({"samples": "sample,group\na,x\na,y\n"}, "lists a more than once"),
])
def test_explains_bad_files(files, message):
    with pytest.raises(ValueError, match=message):
        small(**files)


def test_rejects_files_that_are_not_text():
    with pytest.raises(ValueError, match="not a text table"):
        Study(b"PK\x03\x04\xff\xfe\x00", SAMPLES)


def test_explains_bad_settings(mixed):
    for settings, message in (
        ({"group": "ctl", "reference": "ctl"}, "two different groups"),
        ({"group": "low", "reference": "ctl", "adjust": [(CONDITION, False)]}, "both compared and corrected"),
        ({"group": "low", "reference": "ctl", "alpha": 1}, "between 0 and 1"),
        ({"group": "low", "reference": "ctl", "fold": 0.5}, "1 or more"),
        ({"group": "other", "reference": "ctl"}, "condition"),
    ):
        with pytest.raises(ValueError, match=message) as problem:
            mixed.run(CONDITION, **settings)
        assert "column2" not in str(problem.value)


def test_column_names_may_hold_anything():
    counts = pd.read_csv(io.BytesIO(COUNTS), sep="\t", index_col=0)
    samples = pd.read_csv(io.BytesIO(SAMPLES), sep="\t", index_col=0).rename(columns={"condition": "drug (mg) + x:y", "batch": ""})
    study = Study(counts.to_csv().encode(), samples.to_csv().encode())
    assert study.run(CONDITION, "low", "ctl", [(BATCH, False)])["genes"] == list(counts.index)


def test_the_page_and_an_analysis_over_http(server):
    for path in PAGES:
        status, body, headers = send(server, "GET", path)
        assert status == 200 and body and "default-src 'none'" in headers["Content-Security-Policy"]
    page = send(server, "GET", "/")[1].decode()
    assert "http://" not in page and "https://" not in page

    status, body, _ = send(server, "POST", "/api/files", COUNTS + SAMPLES, X_Key=server.key, X_Counts_Size=str(len(COUNTS)))
    study = json.loads(body)["study"]
    wanted = {"study": study, "column": CONDITION, "group": "high", "reference": "ctl", "adjust": [[BATCH, False]], "alpha": 0.05, "fold": 1}
    status, body, _ = send(server, "POST", "/api/run", json.dumps(wanted), X_Key=server.key)
    answer = json.loads(body)
    assert status == 200 and len(answer["genes"]) == 400
    status, body, _ = send(server, "POST", "/api/table", json.dumps({"study": study}), X_Key=server.key)
    table = pd.read_csv(io.BytesIO(body), index_col="gene")
    np.testing.assert_allclose(table["padj"], np.array(answer["padj"], float))

    assert json.loads(send(server, "POST", "/api/example", X_Key=server.key)[1])["genes"] == 400


def test_refuses_strangers(server):
    assert send(server, "POST", "/api/example")[0] == 403
    assert send(server, "POST", "/api/example", X_Key="wrong")[0] == 403
    assert send(server, "GET", "/", Host="example.com")[0] == 403
    assert send(server, "POST", "/api/example", X_Key=server.key, Host="example.com")[0] == 403
    assert send(server, "GET", "/study.py")[0] == 404 and send(server, "GET", "/../study.py")[0] == 404
    assert server.server_address[0] == "127.0.0.1"


def test_explains_problems_over_http(server):
    status, body, _ = send(server, "POST", "/api/run", '{"study": "gone"}', X_Key=server.key)
    assert status == 400 and "Choose them again" in json.loads(body)["problem"]
    status, body, _ = send(server, "POST", "/api/files", b"ab", X_Key=server.key, X_Counts_Size="1")
    assert status == 400 and "no rows" in json.loads(body)["problem"]


def test_forgets_old_files(server):
    first = json.loads(send(server, "POST", "/api/example", X_Key=server.key)[1])["study"]
    for _ in range(4):
        send(server, "POST", "/api/example", X_Key=server.key)
    assert first not in server.studies and len(server.studies) == 4


def test_starts_without_looking_up_its_own_name(monkeypatch):
    def look_up(*_):
        raise AssertionError("this can take half a minute on a Mac")
    monkeypatch.setattr("socket.getfqdn", look_up)
    Server().server_close()
