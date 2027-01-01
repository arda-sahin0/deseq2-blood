"""Times one analysis with this port's Python package or with PyDESeq2, and saves its table.

Usage: run_pydeseq2.py port|pydeseq2 PREFIX CORES [DESIGN]; PREFIX comes from make_input.py or prepare_real.py,
and CORES may be "all". The last column of DESIGN, such as "batch + condition", is compared: its last group with
its first. Writes PREFIX_port.tsv or PREFIX_pydeseq2.tsv and prints the seconds for the analysis alone, without
starting Python or reading the files, and the peak memory in MB of the main process and any helpers.
"""
import os
import sys
import threading
import time

tool, prefix, cores = sys.argv[1:4]
design = sys.argv[4] if len(sys.argv) > 4 else "condition"
cores = None if cores == "all" else int(cores)
if cores:
    for name in ("OMP", "OPENBLAS", "MKL", "NUMBA"):
        os.environ[name + "_NUM_THREADS"] = str(cores)

if __name__ == "__main__":
    import pandas as pd
    import psutil

    counts = pd.read_csv(prefix + ".tsv", sep="\t", index_col=0)
    samples = pd.read_csv(prefix + "_samples.tsv", sep="\t", index_col=0, dtype=str)
    last = design.split("+")[-1].strip()
    groups = list(dict.fromkeys(samples[last]))
    peak, done = [0], threading.Event()

    def watch():
        me = psutil.Process()
        ended = False
        while not ended:
            ended = done.wait(0.1)  # Looks once more at the end, as a short run may fit between two looks.
            used = 0
            for p in [me, *me.children(recursive=True)]:
                try:
                    used += p.memory_info().rss
                except psutil.Error:
                    pass
            peak[0] = max(peak[0], used)

    if tool == "port":
        from deseq2_blood import deseq2
    else:
        from pydeseq2.dds import DeseqDataSet
        from pydeseq2.ds import DeseqStats
    watcher = threading.Thread(target=watch)
    watcher.start()
    start = time.perf_counter()
    if tool == "port":
        table = deseq2(counts, samples, design, (groups[-1], groups[0]), threads=cores)
    else:
        n = cores or os.cpu_count()
        dds = DeseqDataSet(counts=counts.T, metadata=samples, design="~" + design, n_cpus=n, quiet=True)
        dds.deseq2()
        stats = DeseqStats(dds, contrast=[last, groups[-1], groups[0]], alpha=0.1, n_cpus=n, quiet=True)
        stats.summary()
        table = stats.results_df
    seconds = time.perf_counter() - start
    done.set()
    watcher.join()
    table.to_csv(f"{prefix}_{tool}.tsv", sep="\t", na_rep="NA")
    print(f"{tool}\t{os.path.basename(prefix)}\t{design}\t{sys.argv[3]}\t{seconds:.2f}\t{peak[0] / 2**20:.0f}", flush=True)
