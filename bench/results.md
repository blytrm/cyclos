# Benchmarks

Machine: HPC login node, Intel Xeon Platinum 8360Y @ 2.40 GHz, 72 cores. Wall time and peak memory from `/usr/bin/time`. Every run includes reading the gzipped BEDs. All implementations give the same observed coverage fraction on every chromosome (checked to 9 decimal places, and against `bedtools` for the small example).

## 1. Small example (`examples/`, the demo in the README)

3 chromosomes (350 Mb), 199,500 repeat intervals, 35 gene clusters, 5,000 rotations.

| implementation | wall time | peak memory |
|---|---|---|
| cyclos (all cores, plots included) | 0.39 s | 22 MB |
| Python / numpy (`alternatives/cyclic.py`) | 0.77 s | 49 MB |
| base R + IRanges (`alternatives/cyclic_base.R`) | 108 s | 301 MB |
| regioneR `permTest` + `circularRandomizeRegions` | ~46 min (extrapolated from 200 rotations: 117 s) | 863 MB |

At this size everything except regioneR is quick. The vectorised numpy version is genuinely fast (prefix sums + `searchsorted`), so for one small test, use whatever you like.

## 2. Gene-level stress test (`bench/make_big.py`)

20 chromosomes (2.4 Gb), 1.5 million repeat intervals, 19,990 genes, 10,000 rotations per chromosome.

| implementation | wall time | CPU time | peak memory |
|---|---|---|---|
| cyclos, 1 thread | 15.9 s | 15.8 s | 33 MB |
| cyclos, 8 threads | 2.3 s | 15.8 s | 33 MB |
| cyclos, 32 threads | 0.87 s | 16.1 s | 32 MB |
| Python / numpy | 66.7 s | 41.3 s | 1.42 GB |
| base R + IRanges | ~28 min (extrapolated: 100 rotations = 20.7 s, startup + parsing = 5.7 s) | | 472 MB |

cyclos is ~4.2x faster than numpy on one core and scales close to linearly with threads (18x at 32 threads), because every rotation is independent. numpy has to hold an (rotations x genes) matrix per chromosome, so memory grows with both, while cyclos streams through rotations in constant memory.

Reproduce:

```bash
python3 bench/make_big.py /tmp/cyc_big
cyclos -q /tmp/cyc_big/genes.bed -t /tmp/cyc_big/repeats.bed.gz -g /tmp/cyc_big/genome.tsv -n 10000 --threads 32 --no-plot
python3 alternatives/cyclic.py /tmp/cyc_big/genes.bed /tmp/cyc_big/repeats.bed.gz /tmp/cyc_big/genome.tsv --perms 10000
```

See `results_alt.md` for the raw small-example runs of the R and Python versions.
