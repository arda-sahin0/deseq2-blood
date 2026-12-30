"""Times the Blood port against R's DESeq2 and compares their results.

Usage: run.py DESEQ2_BINARY PREFIX:REPEATS[:DESIGN[:GROUP:REFERENCE]] ...
PREFIX comes from make_input.py or prepare_real.py. DESIGN is such as "batch + condition". Runs are strictly one after another. Both programs use one core.
"""
import os
import pathlib
import sys
import time

here = pathlib.Path(__file__).resolve().parent


def timed(command, stdout_path):
    """Wall seconds and peak memory in MB of one process."""
    start = time.perf_counter()
    pid = os.fork()
    if pid == 0:
        out = os.open(stdout_path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
        os.dup2(out, 1)
        os.dup2(os.open(os.devnull, os.O_WRONLY), 2)
        os.execvp(command[0], command)
    _, status, usage = os.wait4(pid, 0)
    if status != 0:
        sys.exit(f"failed: {command}")
    return time.perf_counter() - start, usage.ru_maxrss / 1024


def table(path):
    """R omits the header of the gene column, so match the columns from the right."""
    lines = open(path).read().splitlines()
    header = lines[0].split("\t")
    rows = {}
    for line in lines[1:]:
        cells = line.split("\t")
        rows[cells[0]] = dict(zip(reversed(header), reversed(cells)))
    return rows


def compare(prefix):
    r, b = table(prefix + "_r.tsv"), table(prefix + "_b.tsv")
    assert list(r) == list(b), "different genes"
    missing, worst, over = 0, {}, 0
    for gene in r:
        for c in ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "dispersion"):
            x, y = r[gene][c], b[gene][c]
            if (x in ("NA", "NaN")) != (y in ("NA", "NaN")):
                missing += 1
            elif x not in ("NA", "NaN"):
                x, y = float(x), float(y)
                d = abs(x - y) / abs(x) if x else abs(y)
                worst[c] = max(worst.get(c, 0.0), d)
                over += c == "pvalue" and d > 1e-3
    hits = [{g for g, v in t.items() if v["padj"] not in ("NA", "NaN") and float(v["padj"]) < 0.1} for t in (r, b)]
    print(f"  answers: significant R {len(hits[0])}, Blood {len(hits[1])}, in only one list {len(hits[0] ^ hits[1])}; "
          f"NA mismatches {missing}; p-values off by >0.1%: {over}; largest relative difference "
          + ", ".join(f"{c} {v:.0e}" for c, v in worst.items()), flush=True)


for item in sys.argv[2:]:
    prefix, repeats, *design = item.split(":")
    name = "_".join([prefix, *design[1:]])
    for i in range(int(repeats)):
        s, m = timed([sys.argv[1], prefix + ".tsv", prefix + "_samples.tsv", *design], name + "_b.tsv")
        print(f"{name} run {i + 1}: Blood total {s:.2f} s, {m:.0f} MB", flush=True)
        s, m = timed(["Rscript", str(here / "run_deseq2.R"), prefix, *design], name + "_rlog")
        print(f"{name} run {i + 1}: R     total {s:.2f} s, {m:.0f} MB; {open(name + '_rlog').read().strip()}", flush=True)
    compare(name)
