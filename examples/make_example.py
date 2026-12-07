"""Generate a synthetic 'stripey LTR repeats + gene clusters' dataset (seed 2026)."""
import gzip
from pathlib import Path
import numpy as np

rng = np.random.default_rng(2026)
OUT = Path(__file__).resolve().parent
GENOME = {"chr1": 150_000_000, "chr2": 120_000_000, "chrZ": 80_000_000}
ENRICHED = {"chr1": True, "chr2": False, "chrZ": True}
N_CLUSTERS = {"chr1": 14, "chr2": 11, "chrZ": 10}
BIN = 100_000
REPEATS_PER_100MB = 57_000


def density(L: int) -> np.ndarray:
    """Smooth banded profile per 100 kb bin: low baseline + a few broad Gaussian bumps."""
    x = (np.arange(L // BIN) + 0.5) * BIN
    d = np.full(x.size, 0.08)
    for _ in range(rng.integers(4, 7)):
        mu, sd, amp = rng.uniform(0, L), rng.uniform(0.02, 0.06) * L, rng.uniform(0.6, 1.0)
        d += amp * np.exp(-0.5 * ((x - mu) / sd) ** 2)
    return d / d.sum()


def main() -> None:
    reps, clus = [], []
    for chrom, L in GENOME.items():
        p = density(L)
        n = int(REPEATS_PER_100MB * L / 1e8)
        b = rng.choice(p.size, size=n, p=p)
        w = np.clip(rng.lognormal(np.log(400), 0.7, n), 300, 6000).astype(int)
        s = b * BIN + rng.integers(0, BIN, n)
        e = np.minimum(s + w, L)
        reps += [(chrom, a, c) for a, c in zip(s, e)]
        k = N_CLUSTERS[chrom]
        cw = np.exp(rng.uniform(np.log(20_000), np.log(300_000), k)).astype(int)
        if ENRICHED[chrom]:
            cb = rng.choice(p.size, size=k, p=p ** 2 / (p ** 2).sum())
            cs = cb * BIN + rng.integers(0, BIN, k) - cw // 2
        else:
            rng.integers(0, L, k)  # discarded: keeps the main RNG stream (and so chrZ) unchanged
            # stratified-uniform control: one cluster per equal stratum, jittered within it,
            # drawn from a separate generator so chr1/chrZ are bit-for-bit unaffected
            srng = np.random.default_rng([2026, 2])
            edges = np.linspace(0, L, k + 1)
            cs = (edges[:-1] + srng.uniform(0, 1, k) * (edges[1:] - edges[:-1])).astype(int)
        cs = np.clip(cs, 0, L - cw)
        clus += [(chrom, a, a + c, f"{chrom}_gc{i + 1}") for i, (a, c) in enumerate(zip(cs, cw))]
    order = {c: i for i, c in enumerate(GENOME)}
    reps.sort(key=lambda r: (order[r[0]], r[1], r[2]))
    clus.sort(key=lambda r: (order[r[0]], r[1], r[2]))
    with gzip.open(OUT / "repeats.bed.gz", "wt", compresslevel=9) as f:
        f.writelines(f"{c}\t{s}\t{e}\n" for c, s, e in reps)
    (OUT / "clusters.bed").write_text("".join(f"{c}\t{s}\t{e}\t{n}\n" for c, s, e, n in clus))
    (OUT / "genome.tsv").write_text("".join(f"{c}\t{L}\n" for c, L in GENOME.items()))
    print(len(reps), "repeats;", len(clus), "clusters")


if __name__ == "__main__":
    main()
