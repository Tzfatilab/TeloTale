"""Write synthetic FASTQ reads that exercise NanoTel's edge cases.

Each read is random sequence with a (CCCTAA)n telomere near its start, mutated
to a chosen error rate, sometimes with gaps, interior telomeric islands, a
telomere running to the read's end, or no telomere at all. The R script and
the Python port are both run on the result and their outputs compared.

Usage: python port_check/make_synthetic_reads.py OUT_DIR [N_READS] [SEED]
Writes OUT_DIR/synthetic_barcode99/reads.fastq.gz (fixed seed: reproducible).
"""
import gzip
import random
import sys
from pathlib import Path


def mutate(seq, rate, rng):
    out = []
    for base in seq:
        roll = rng.random()
        if roll < rate * 0.6:
            out.append(rng.choice("ACGT"))          # substitution
        elif roll < rate * 0.8:
            continue                                # deletion
        elif roll < rate:
            out.append(base + rng.choice("ACGT"))   # insertion
        else:
            out.append(base)
    return "".join(out)


def make_read(rng):
    def random_dna(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    kind = rng.random()
    head = random_dna(rng.choice([0, 0, 1, 3, 10, 40, 90, 140, 260]))
    repeats = rng.choice([3, 8, 15, 20, 30, 60, 120, 300, 700, 1200])
    telo = mutate("CCCTAA" * repeats, rng.choice([0, 0.01, 0.03, 0.08, 0.15, 0.3]), rng)
    if rng.random() < 0.15:                         # a gap inside the telomere
        cut = rng.randrange(len(telo) + 1)
        telo = telo[:cut] + random_dna(rng.choice([20, 60, 150, 400])) + telo[cut:]
    tail = random_dna(rng.choice([0, 5, 50, 130, 135, 300, 1500, 6000]))
    if rng.random() < 0.1:                          # interior telomeric island
        tail += mutate("CCCTAA" * rng.choice([10, 40]), 0.05, rng) + random_dna(400)
    if kind < 0.07:
        return random_dna(rng.choice([10, 49, 50, 51, 99, 150, 2000]))   # no telomere
    if kind < 0.10:
        return telo[: rng.choice([20, 45, 60, 100, 151, 249, 250])]       # tiny reads
    if kind < 0.14:
        return random_dna(rng.choice([100, 800])) + telo                 # telomere at the end
    if kind < 0.17:
        return "GGTTAG" * repeats + tail                                 # other strand only
    return head + telo + tail


def main():
    out = Path(sys.argv[1]) / "synthetic_barcode99"
    n_reads = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
    rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 20261222)
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(out / "reads.fastq.gz", "wt") as fq:
        for i in range(n_reads):
            seq = make_read(rng)
            fq.write(f"@synthetic_{i:05d} kind=test\n{seq}\n+\n{'5' * len(seq)}\n")
    print(f"wrote {n_reads} reads to {out}")


if __name__ == "__main__":
    main()
