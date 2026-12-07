# cyclos

Cyclic-permutation enrichment test for genomic intervals. Give it a small set of query intervals (genes, gene clusters, peaks) and a dense target track (repeats, LTRs, any feature) and it tells you, per chromosome and genome-wide, whether the query sits on more target than chance, with ridgeline plots of the null.

The null spins the query around each circular chromosome by a random offset and keeps the target fixed. The query keeps its own spacing, and because the target is never shuffled, its banding and autocorrelation (repeats come in clumps, not uniformly) are preserved, which is what a naive shuffle gets wrong. If your query is made of tandem copies, set `--merge-gap` so a run of neighbouring genes counts as one cluster instead of many pseudoreplicates.

![Ridgeline of the cyclic null for the example data](examples/out/ridgeline.png)

*Diamond = observed coverage, ridge = cyclic null, stars = one-sided empirical p. Made from the synthetic data in `examples/`.*

Real example from a Hydrophiinae V2R / TE analysis (LTR + LINE across seven snake genomes; one ridge per species):

![Cyclic-null TE enrichment at V2R clusters — all snakes](docs/cyclic_ridgeline_LTR_LINE_allsnakes.png)

## Install

```bash
cargo install --git https://github.com/blytrm/cyclos
```

or clone and build:

```bash
git clone https://github.com/blytrm/cyclos
cd cyclos
cargo build --release     # binary at target/release/cyclos
```

## Quick start

```bash
cyclos -q examples/clusters.bed -t examples/repeats.bed.gz -g examples/genome.tsv \
       -o examples/out --query-label "gene clusters" --target-label LTR
```

Prints this table (progress and warnings go to stderr):

```
chrom   n_query  observed  null_mean  fold      z  p_greater
chr1         14    0.3997     0.2566  1.56   3.36     0.0044  **
chr2         11    0.2170     0.2371  0.92  -0.41     0.5821  n.s.
chrZ         10    0.4544     0.2522  1.80   1.76     0.0080  **
genome       35    0.3696     0.2499  1.48   2.66     0.0038  **
```

`examples/` is synthetic (a striped LTR track, with clusters placed in the stripes on chr1 and chrZ and at random on chr2). `examples/make_example.py` regenerates it.

## Inputs

- **Query** and **target**: BED, 0-based half-open, plain or `.gz`. Only the first three columns are used. Blank lines and `#`, `track` and `browser` lines are skipped. Intervals past the chromosome end are clamped with a warning.
- **Genome**: a samtools `.fai`, or any file whose first two columns are chromosome name and length. Duplicate names and lengths over 2^40 are errors.
- Query chromosomes missing from the genome file are skipped with a warning.

## Options

| flag | default | meaning |
|---|---|---|
| `-q, --query <BED>` | required | query track (genes, clusters) |
| `-t, --target <BED>` | required | target track whose coverage is measured |
| `-g, --genome <FAI>` | required | chromosome lengths |
| `-o, --out <DIR>` | `cyclos_out` | output directory |
| `-n, --perms <INT>` | 5000 | number of permutations (at least 2) |
| `-s, --seed <INT>` | 13 | base RNG seed |
| `--merge-gap <BP>` | 0 | merge query intervals separated by less than this many bases (0 = plain merge) |
| `--chroms <LIST>` | all with query intervals | comma-separated chromosomes to test, in the order given |
| `--threads <INT>` | 0 | worker threads (0 = all cores) |
| `--no-plot` | off | skip the plots |
| `--query-label <TEXT>` | `genes` | query name used in plot titles |
| `--target-label <TEXT>` | `repeats` | target name used in plot titles |

## Outputs

In the output directory:

- `stats.tsv`: one row per chromosome plus a pooled `genome` row.

  | column | meaning |
  |---|---|
  | `chrom`, `chrom_len` | name and length |
  | `n_query`, `query_bp` | query intervals and bases after merging |
  | `target_bp` | target bases after merging |
  | `observed` | observed coverage fraction F |
  | `null_mean`, `null_sd` | mean and sample SD (n - 1) of the null |
  | `fold` | observed / null mean (`NA` if the null mean is 0) |
  | `z` | (observed - null mean) / null SD (`NA` if the SD is 0) |
  | `p_greater`, `p_less` | one-sided empirical p for enrichment and depletion |
  | `stars` | `***` p < 0.001, `**` < 0.01, `*` < 0.05, else `n.s.` |

- `null.tsv`: every null draw, as `chrom perm value`, including the `genome` rows.
- `ridgeline.png` and `.svg`: one ridge per chromosome plus `genome`, on shared axes.
- `chroms/<chrom>.png` and `.svg`: one plot per chromosome with its own x-range.

PNGs are 300 dpi, rendered from the SVG.

## Method

For a chromosome of length L, with merged query Q and merged target T:

```
F = sum |Q ∩ T| / sum |Q|                 (one ratio of sums, length weighted)
F_t = F(shift(Q, -o_t), T),  o_t ~ Uniform{1..L},  t = 1..N
p = (#{F_t >= F_obs} + 1) / (N + 1)       (p_less is the mirror image)
```

- Rotating the target by `o` gives the same coverage as rotating the query by `-o`, so only the small query set is moved and the large target is never touched. An interval that runs past the chromosome end is split in two, so every base is still counted once.
- The `genome` row pools chromosomes with the same draw index: `F_t = sum_c covered(c,t) / sum_c |Q_c|`.
- The seed for each chromosome is `seed XOR FNV-1a(name)`. Offsets are drawn serially from ChaCha8, then evaluated in parallel with rayon, so results are identical for any `--threads` and any chromosome order.

## Alternatives and benchmarks

`alternatives/` has the same test written three other ways, each giving the same observed values as cyclos: `cyclic.py` (numpy), `cyclic_base.R` (base R with IRanges) and `cyclic_regioneR.R` (regioneR `permTest` with `circularRandomizeRegions`).

`bench/` has the timings ([`bench/results.md`](bench/results.md)). On a 2.4 Gb genome with 1.5 million repeats, 19,990 genes and 10,000 rotations per chromosome, cyclos takes 15.9 s on one thread and 0.87 s on 32, against 66.7 s for numpy and about 28 minutes (extrapolated) for base R.

## Caveats

- The test assumes the target track is roughly stationary around the circle. A single large feature (a centromere, a satellite array) makes the null lumpy, and the p-values only mean something relative to that.
- The chromosome end is treated as a seam, not a real join. Intervals that wrap are split, but real chromosomes are not circular.
- Assembly gaps and centromeres are not masked. Rotated query intervals can land on them, which distorts the null. Mask or split the genome file if that matters.
- With only a handful of clusters the null is wide and power is low. The smallest possible p is 1 / (N + 1).
- Enrichment is an association. It does not say why the query and the target co-occur.

## Citing and related work

- Cabrera CP, et al. (2012) Uncovering networks from genome-wide association studies via circular genomic permutation. *G3* 2:1067-1075. [doi:10.1534/g3.112.002618](https://doi.org/10.1534/g3.112.002618)
- Gel B, et al. (2016) regioneR: an R/Bioconductor package for the association analysis of genomic regions based on permutation tests. *Bioinformatics* 32:289-291. [doi:10.1093/bioinformatics/btv562](https://doi.org/10.1093/bioinformatics/btv562)
- Rapoport R, Greenberg A, Yakhini Z, Simon I (2024) A cyclic permutation approach to removing spatial dependency between clustered gene ontology terms. *Biology* 13:175. [doi:10.3390/biology13030175](https://doi.org/10.3390/biology13030175)
- [regioners](https://github.com/ACEnglish/regioners) is an earlier Rust implementation of region-overlap permutation testing.

## Licence

MIT, see [LICENSE](LICENSE). Author: Billy Trim.
