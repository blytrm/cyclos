#!/usr/bin/env Rscript
# regioneR version. Per-chromosome permTest + one genome-wide permTest (pooled statistic).
# regioneR's circularRandomizeRegions rotates every chromosome independently with its own spin.
# Usage: Rscript cyclic_regioneR.R query.bed target.bed genome.tsv [--perms 5000] [--seed 13] [--merge-gap 0]
suppressPackageStartupMessages({ library(regioneR); library(GenomicRanges) })

args <- commandArgs(TRUE)
flags <- c("--perms", "--seed", "--merge-gap")
opt <- function(name, default) { i <- match(name, args); if (is.na(i)) default else as.numeric(args[i + 1]) }
perms <- opt("--perms", 5000); seed <- opt("--seed", 13); gap <- opt("--merge-gap", 0)
pos <- args[!(args %in% flags) & !(seq_along(args) %in% (match(flags, args) + 1))]

read_bed <- function(f) {
  d <- read.table(f, sep = "\t", comment.char = "#", quote = "", header = FALSE, fill = TRUE,
                  colClasses = c("character", "numeric", "numeric", rep("NULL", 20)),
                  col.names = c("chr", "s", "e", paste0("x", 1:20)))
  GRanges(d$chr, IRanges(d$s + 1, d$e))
}
gen <- read.table(pos[3], sep = "\t", header = FALSE, stringsAsFactors = FALSE, quote = "")[, 1:2]
genome <- GRanges(gen[, 1], IRanges(1, gen[, 2]))
Q <- reduce(read_bed(pos[1]), min.gapwidth = max(gap, 1), ignore.strand = TRUE)
T <- reduce(read_bed(pos[2]), ignore.strand = TRUE)

frac <- function(A, B, ...) sum(width(GenomicRanges::intersect(A, B, ignore.strand = TRUE))) / sum(width(A))
set.seed(seed)
run <- function(name, A, g) {
  pt <- permTest(A = A, B = T, genome = g, ntimes = perms,
                 randomize.function = circularRandomizeRegions, evaluate.function = frac,
                 force.parallel = FALSE, verbose = FALSE, evaluate.function.name = "frac")
  r <- pt$frac; null <- r$permuted; obs <- r$observed
  m <- mean(null); s <- sd(null)
  cat(name, length(A), sprintf("%.9f", obs), sprintf("%.9f", m), sprintf("%.9f", s), sprintf("%.4f", obs / m),
      sprintf("%.3f", (obs - m) / s), sprintf("%.6f", (sum(null >= obs) + 1) / (perms + 1)),
      sprintf("%.6f", (sum(null <= obs) + 1) / (perms + 1)), sep = "\t"); cat("\n")
}
cat("chrom\tn_query\tobserved\tnull_mean\tnull_sd\tfold\tz\tp_greater\tp_less\n")
for (i in seq_len(nrow(gen))) {
  chr <- gen[i, 1]; A <- Q[seqnames(Q) == chr]
  if (length(A) > 0) run(chr, A, genome[seqnames(genome) == chr])
}
run("genome", Q, genome)
