"""Writes simulated Salmon results, a gene table and a sample table.

Usage: make_transcript_input.py OUTPUT_FOLDER GENES CONTROLS TREATED

Genes have 1 to 4 transcripts. In some, treatment changes the reads; in others it only shifts expression to
transcripts of another length, which changes the reads without the gene itself changing.
"""
import math
import pathlib
import random
import sys

out, genes, sizes = pathlib.Path(sys.argv[1]), int(sys.argv[2]), [int(v) for v in sys.argv[3:5]]
r = random.Random(genes * 100 + sizes[0])
samples = [f"{group}{i + 1}" for group, size in zip(("ctl", "trt"), sizes) for i in range(size)]
depth = [r.uniform(0.6, 1.7) for _ in samples]
fragment = [r.uniform(160, 260) for _ in samples]

transcripts, listing = [], []
for g in range(genes):
    kind = r.random()
    mean = 0.0 if kind < 0.02 else math.exp(r.gauss(4.3, 1.9))
    dispersion = (0.04 + 2.5 / max(mean, 0.1)) * math.exp(r.gauss(0, 0.4))
    change = 2 ** r.gauss(0, 1.3) if 0.02 <= kind < 0.2 else 1.0
    lengths = [int(math.exp(r.gauss(7.3, 0.7))) + 280 for _ in range(r.randint(1, 4))]
    shares = {group: [r.gammavariate(1, 1) for _ in lengths] for group in ("ctl", "trt")}
    if not 0.2 <= kind < 0.35:
        shares["trt"] = shares["ctl"]
    usual = sum(lengths) / len(lengths)
    rows = [[] for _ in lengths]
    outlier = r.randrange(len(samples)) if r.random() < 0.03 else None
    for s, sample in enumerate(samples):
        share = shares[sample[:3]]
        level = mean * depth[s] * (change if sample[:3] == "trt" else 1.0) * r.gammavariate(1 / dispersion, dispersion)
        if s == outlier:
            level = (level + 5) * 60
        for t, length in enumerate(lengths):
            effective = max(length - fragment[s], 20.0)
            expected = level * share[t] / sum(share) * effective / usual
            reads = max(0.0, r.gauss(expected, math.sqrt(expected))) if expected > 0.3 else 0.0
            rows[t].append((round(effective, 3), round(reads, 3)))
    for t, length in enumerate(lengths):
        name = f"ENST{g:05d}{t}.{r.randint(1, 9)}"
        transcripts.append((name, length, rows[t]))
        if r.random() < 0.99:
            listing.append((name.split(".")[0], f"gene{r.randrange(10**6):06d}_{g}" if t == 0 or not listing else None, g))

names = {}
for _, gene, g in listing:
    if gene:
        names.setdefault(g, gene)
order = list(range(len(transcripts)))
r.shuffle(order)
for s, sample in enumerate(samples):
    folder = out / sample
    folder.mkdir(parents=True, exist_ok=True)
    per_base = sum(row[s][1] / row[s][0] for _, _, row in transcripts)
    with open(folder / "quant.sf", "w", newline="\n") as f:
        f.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
        for k in order:
            name, length, row = transcripts[k]
            effective, reads = row[s]
            f.write(f"{name}\t{length}\t{effective:.3f}\t{reads / effective / per_base * 1e6:.6f}\t{reads:.3f}\n")
with open(out / "transcripts.tsv", "w", newline="\n") as f:
    f.write("transcript\tgene\n")
    f.writelines(f"{t}\t{names.get(g, f'lone_{g}')}\n" for t, _, g in listing)
with open(out / "samples.tsv", "w", newline="\n") as f:
    f.write("sample\tcondition\n")
    f.writelines(f"{s}\t{s[:3]}\n" for s in samples)
print(f"{len(transcripts)} transcripts, {len(listing)} of them listed, {genes} genes, samples {sizes}")
