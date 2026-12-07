"""Gene-level stress test: 20 chromosomes (2.4 Gb), ~1.5M banded repeats, 20,000 genes (seed 7)."""
import gzip
import sys
from pathlib import Path
import numpy as np

rng = np.random.default_rng(7)
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else "big")
OUT.mkdir(exist_ok=True)
BIN = 100_000
SIZES = np.linspace(220e6, 20e6, 20).astype(int)
GENOME = {f"chr{i + 1}": int(L) for i, L in enumerate(SIZES)}
TOTAL = sum(GENOME.values())


def density(L):
    x = (np.arange(L // BIN) + 0.5) * BIN
    d = np.full(x.size, 0.08)
    for _ in range(rng.integers(4, 9)):
        mu, sd, amp = rng.uniform(0, L), rng.uniform(0.02, 0.06) * L, rng.uniform(0.6, 1.0)
        d += amp * np.exp(-0.5 * ((x - mu) / sd) ** 2)
    return d / d.sum()


with gzip.open(OUT / "repeats.bed.gz", "wt", compresslevel=3) as fr, open(OUT / "genes.bed", "w") as fg:
    for chrom, L in GENOME.items():
        p = density(L)
        n = int(1_500_000 * L / TOTAL)
        s = np.sort(rng.choice(p.size, n, p=p) * BIN + rng.integers(0, BIN, n))
        e = np.minimum(s + np.clip(rng.lognormal(np.log(400), 0.7, n), 300, 6000).astype(int), L)
        fr.writelines(f"{chrom}\t{a}\t{b}\n" for a, b in zip(s, e))
        k = int(20_000 * L / TOTAL)
        gs = np.sort(rng.integers(0, L - 100_000, k))
        ge = gs + np.exp(rng.uniform(np.log(2_000), np.log(80_000), k)).astype(int)
        fg.writelines(f"{chrom}\t{a}\t{b}\n" for a, b in zip(gs, ge))
(OUT / "genome.tsv").write_text("".join(f"{c}\t{L}\n" for c, L in GENOME.items()))
print("wrote", OUT)
