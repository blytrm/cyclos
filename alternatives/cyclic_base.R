#!/usr/bin/env Rscript
# Hand-rolled cyclic-permutation test (no regioneR). Exactly the documented method.
# Usage: Rscript cyclic_base.R query.bed target.bed genome.tsv [--perms 5000] [--seed 13] [--merge-gap 0]
suppressPackageStartupMessages(library(GenomicRanges))

args <- commandArgs(TRUE)
opt <- function(name, default) { i <- match(name, args); if (is.na(i)) default else as.numeric(args[i + 1]) }
perms <- opt("--perms", 5000); seed <- opt("--seed", 13); gap <- opt("--merge-gap", 0)
pos <- args[!(args %in% c("--perms", "--seed", "--merge-gap")) & !(seq_along(args) %in% (match(c("--perms", "--seed", "--merge-gap"), args) + 1))]

read_bed <- function(f) {
  d <- read.table(f, sep = "\t", comment.char = "#", quote = "", header = FALSE,
                  colClasses = c("character", "numeric", "numeric", rep("NULL", 20)),
                  fill = TRUE, col.names = c("chr", "s", "e", paste0("x", 1:20)))
  GRanges(d$chr, IRanges(d$s + 1, d$e))                  # BED 0-based half-open -> 1-based inclusive
}
gen <- read.table(pos[3], sep = "\t", header = FALSE, stringsAsFactors = FALSE, quote = "")[, 1:2]
Q <- read_bed(pos[1]); T <- read_bed(pos[2])
set.seed(seed)

rows <- list(); pool_cov <- numeric(perms); pool_bp <- 0; pool_obs <- 0; pool_n <- 0
fmt <- function(name, n, obs, null) {
  m <- mean(null); sdv <- sd(null)
  data.frame(chrom = name, n_query = n, observed = obs, null_mean = m, null_sd = sdv,
             fold = obs / m, z = (obs - m) / sdv, p_greater = (sum(null >= obs) + 1) / (length(null) + 1),
             p_less = (sum(null <= obs) + 1) / (length(null) + 1))
}
for (i in seq_len(nrow(gen))) {
  chr <- gen[i, 1]; L <- gen[i, 2]
  q <- ranges(reduce(Q[seqnames(Q) == chr], min.gapwidth = max(gap, 1), ignore.strand = TRUE))
  if (length(q) == 0) next
  t <- ranges(reduce(T[seqnames(T) == chr], ignore.strand = TRUE))
  cov_of <- function(r) sum(width(intersect(r, t)))
  bp <- sum(width(q)); obs <- cov_of(q)
  s <- start(q); w <- width(q)
  offs <- sample.int(L, perms, replace = TRUE)           # uniform on 1..L
  cov <- numeric(perms)
  for (k in seq_len(perms)) {
    ns <- (s + ((-offs[k]) %% L) - 1) %% L + 1
    ne <- ns + w - 1
    over <- ne > L
    r <- IRanges(c(ns, rep(1, sum(over))), c(pmin(ne, L), ne[over] - L))
    cov[k] <- cov_of(reduce(r))
  }
  pool_cov <- pool_cov + cov; pool_bp <- pool_bp + bp; pool_obs <- pool_obs + obs; pool_n <- pool_n + length(q)
  rows[[chr]] <- fmt(chr, length(q), obs / bp, cov / bp)
}
rows[["genome"]] <- fmt("genome", pool_n, pool_obs / pool_bp, pool_cov / pool_bp)
out <- do.call(rbind, rows)
cat(paste(names(out), collapse = "\t"), "\n", sep = "")
for (i in seq_len(nrow(out))) { cat(out$chrom[i], out$n_query[i], sprintf("%.9f", out$observed[i]),
  sprintf("%.9f", out$null_mean[i]), sprintf("%.9f", out$null_sd[i]), sprintf("%.4f", out$fold[i]),
  sprintf("%.3f", out$z[i]), sprintf("%.6f", out$p_greater[i]), sprintf("%.6f", out$p_less[i]), sep = "\t"); cat("\n") }
