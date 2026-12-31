"""Times the Blood port against R's DESeq2 and compares their results.

Usage: run.py [--shrink] [--alpha X] [--lfc T] [--cores N] DESEQ2_BINARY PREFIX:REPEATS[:DESIGN[:GROUP:REFERENCE]] ...
PREFIX comes from make_input.py or prepare_real.py. DESIGN is such as "batch + condition". Runs are strictly one after another, on one core each. With --cores N,
each run is repeated with N threads (Blood) and N processes (R).
"""
import os
import pathlib
import sys
import time

here = pathlib.Path(__file__).resolve().parent
shrink = [a for a in sys.argv if a == "--shrink"]
sys.argv = [a for a in sys.argv if a != "--shrink"]
cutoffs, alpha = [], 0.1
for option in ("--alpha", "--lfc"):
    if option in sys.argv:
        at = sys.argv.index(option)
        cutoffs += sys.argv[at:at + 2]
        alpha = float(sys.argv[at + 1]) if option == "--alpha" else alpha
        del sys.argv[at:at + 2]

cores = [1]
if "--cores" in sys.argv:
    at = sys.argv.index("--cores")
    cores.append(int(sys.argv[at + 1]))
    del sys.argv[at:at + 2]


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
    hits = [{g for g, v in t.items() if v["padj"] not in ("NA", "NaN") and float(v["padj"]) < alpha} for t in (r, b)]
    print(f"  answers: significant R {len(hits[0])}, Blood {len(hits[1])}, in only one list {len(hits[0] ^ hits[1])}; "
          f"NA mismatches {missing}; p-values off by >0.1%: {over}; largest relative difference "
          + ", ".join(f"{c} {v:.0e}" for c, v in worst.items()), flush=True)


def compare_shrunk(prefix):
    """Absolute differences on the log2 scale: shrunken values are often close to 0."""
    r, b = table(prefix + "_r.tsv"), table(prefix + "_b.tsv")
    off, missing, sd = [], 0, []
    for gene in r:
        x, y = r[gene]["shrunkLFC"], b[gene]["shrunkLFC"]
        if (x in ("NA", "NaN")) != (y in ("NA", "NaN")):
            missing += 1
        elif x not in ("NA", "NaN"):
            off.append((abs(float(x) - float(y)), gene, float(x), float(y)))
            sd.append(abs(float(r[gene]["shrunkSD"]) / float(b[gene]["shrunkSD"]) - 1))
    off.sort(reverse=True)
    sd.sort()
    n = len(off)
    print(f"  shrunk: {n} genes, NA mismatches {missing}; difference median {off[n // 2][0]:.1e}, 99% {off[n // 100][0]:.1e}; "
          f"over 0.05: {sum(o[0] > 0.05 for o in off)}; SD relative difference median {sd[n // 2]:.1e}, 99% {sd[-n // 100]:.1e}; "
          "largest " + ", ".join(f"{g} R {x:.3f} Blood {y:.3f}" for _, g, x, y in off[:3]), flush=True)


for item in sys.argv[2:]:
    prefix, repeats, *design = item.split(":")
    name = "_".join([prefix, *design[1:], *(["cutoffs"] if cutoffs else [])])
    for i in range(int(repeats)):
        for n in cores:
            use = ["--threads", str(n)]
            s, m = timed([sys.argv[1], prefix + ".tsv", prefix + "_samples.tsv", *design, *shrink, *cutoffs, *use], name + "_b.tsv")
            print(f"{name} run {i + 1}, cores {n}: Blood total {s:.2f} s, {m:.0f} MB", flush=True)
            use = ["--cores", str(n)] if n > 1 else []
            s, m = timed(["Rscript", str(here / "run_deseq2.R"), prefix, *(design or ["condition"]), *shrink, *cutoffs, *use], name + "_rlog")
            print(f"{name} run {i + 1}, cores {n}: R     total {s:.2f} s, {m:.0f} MB; {open(name + '_rlog').read().strip()}", flush=True)
    compare(name)
    if shrink:
        compare_shrunk(name)
