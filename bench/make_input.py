"""Writes a simulated two-group dataset. Usage: make_input.py OUTPUT_PREFIX GENES SAMPLES"""
import sys
import random
import math

# Standard library only, so it runs in a plain Ubuntu.
prefix, genes, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
r = random.Random(genes * 1000 + n)


def poisson(mean):
    if mean > 500:
        return max(0, round(r.gauss(mean, math.sqrt(mean))))
    limit, k, product = math.exp(-mean), 0, r.random()
    while product > limit:
        k += 1
        product *= r.random()
    return k


depth = [r.uniform(0.5, 2.0) for _ in range(n)]
names = [f"s{i + 1}" for i in range(n)]
with open(prefix + ".tsv", "w") as f:
    f.write("gene\t" + "\t".join(names) + "\n")
    for g in range(genes):
        mean = math.exp(r.gauss(4.0, 2.2))
        disp = (0.05 + 3.0 / mean) * math.exp(r.gauss(0.0, 0.5))
        change = 2.0 ** r.gauss(0.0, 1.0) if r.random() < 0.15 else 1.0
        row = [poisson(mean * depth[i] * (change if i >= n // 2 else 1.0) * r.gammavariate(1 / disp, disp)) for i in range(n)]
        if r.random() < 0.01:
            row[r.randrange(n)] = (max(row) + 5) * 40
        f.write(f"g{g + 1}\t" + "\t".join(map(str, row)) + "\n")
with open(prefix + "_samples.tsv", "w") as f:
    f.write("sample\tcondition\n")
    for i, name in enumerate(names):
        f.write(f"{name}\t{'AB'[i >= n // 2]}\n")
