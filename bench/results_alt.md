# Alternative-implementation benchmarks

Machine: login node, `nproc` = 72, CPU = Intel(R) Xeon(R) Platinum 8360Y CPU @ 2.40GHz
Data: examples/ (199,500 target intervals, 35 query clusters (chr2 stratified-uniform control), 3 chromosomes, 350 Mb). Timing via `/usr/bin/time -v` (wall clock, includes interpreter startup + BED parsing). Script: `bench/run_bench.sh`.

| implementation | command | perms | wall time | peak RSS | 5000-perm estimate |
|---|---|---|---|---|---|
| Python/numpy | `python3 alternatives/cyclic.py clusters.bed repeats.bed.gz genome.tsv --perms 5000` | 5000 | 0.77 s | 49 MB | 0.77 s (measured) |
| base R + IRanges | `Rscript alternatives/cyclic_base.R ... --perms 5000` | 5000 | 107.9 s (1:48) | 301 MB | 107.9 s (measured) |
| regioneR permTest | `Rscript alternatives/cyclic_regioneR.R ... --perms 200` | 200 | 117.4 s (1:57) | 863 MB | ~2,755 s (~46 min), extrapolated |

regioneR extrapolation: R + regioneR startup alone is 7.5 s (measured, `R_startup`), so 7.5 + (117.4 - 7.5) x 25 = ~2,755 s. Linear in perms assumed; the script runs 4 permTests (3 chromosomes + genome row), each with N perms, so one run does 4N rotations (genome row rotates all chromosomes). `force.parallel=FALSE` is used for all permTest calls (by default regioneR auto-uses mclapply with 2 cores).
Base R runs ran 5000 perms directly (under the 10-minute threshold), no extrapolation.
