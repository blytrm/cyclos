#!/usr/bin/env python3
"""Cyclic-permutation enrichment of query intervals in a target track (reference version).

Usage: python cyclic.py query.bed target.bed genome.tsv [--perms 5000] [--seed 13] [--merge-gap 0]
"""
import argparse, gzip
import numpy as np


def read_bed(path, chroms):
    """-> {chrom: (starts, ends)} as 1-based inclusive arrays."""
    opener = gzip.open if str(path).endswith(".gz") else open
    rows = {c: ([], []) for c in chroms}
    with opener(path, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) >= 3 and f[0] in rows and not line.startswith(("#", "track", "browser")):
                rows[f[0]][0].append(int(f[1]) + 1)
                rows[f[0]][1].append(int(f[2]))
    return {c: (np.array(s, np.int64), np.array(e, np.int64)) for c, (s, e) in rows.items()}


def reduce_iv(s, e, gap=1):
    """Merge intervals where next.start <= running_end + gap (gap=1: overlapping or abutting)."""
    if s.size == 0:
        return s, e
    o = np.argsort(s, kind="stable"); s, e = s[o], e[o]
    run_end = np.maximum.accumulate(e)
    new = np.r_[True, s[1:] > run_end[:-1] + gap]      # starts of merged blocks
    idx = np.flatnonzero(new)
    return s[idx], np.r_[run_end[idx[1:] - 1], run_end[-1]]


def make_cover(ts, te):
    """Return C(x) = number of target bp in [1, x], vectorised via searchsorted + prefix sums."""
    cum = np.r_[0, np.cumsum(te - ts + 1)]               # bp in the first k target intervals
    def C(x):
        k = np.searchsorted(ts, x, side="right")         # intervals starting at or before x
        inside = np.where(k > 0, np.minimum(x, te[np.maximum(k - 1, 0)]) - ts[np.maximum(k - 1, 0)] + 1, 0)
        return cum[np.maximum(k - 1, 0)] + inside
    return C


def covered(C, s, e):
    """bp of target inside [s, e] (any shape) = C(e) - C(s-1)."""
    return C(e) - C(s - 1)


def null_covered(C, qs, qe, L, offsets):
    """Covered bp for each offset after shifting the query by (-o) mod L with wrap-around."""
    w = qe - qs + 1
    shift = (-offsets) % L
    ns = (qs[None, :] + shift[:, None] - 1) % L + 1      # new starts, shape (N, n_query)
    ne = ns + w[None, :] - 1
    wrap = ne > L
    first = covered(C, ns, np.minimum(ne, L))
    second = np.where(wrap, covered(C, np.ones_like(ns), np.where(wrap, ne - L, 0)), 0)
    return (first + second).sum(axis=1)                  # rotation keeps pieces disjoint: no re-reduce needed


def main():
    a = argparse.ArgumentParser()
    a.add_argument("query"); a.add_argument("target"); a.add_argument("genome")
    a.add_argument("--perms", type=int, default=5000)
    a.add_argument("--seed", type=int, default=13)
    a.add_argument("--merge-gap", type=int, default=0)
    args = a.parse_args()
    rng = np.random.default_rng(args.seed)
    genome = {}
    for line in open(args.genome):
        f = line.split()
        if len(f) >= 2: genome[f[0]] = int(f[1])
    Q, T = read_bed(args.query, genome), read_bed(args.target, genome)
    print("chrom\tn_query\tobserved\tnull_mean\tnull_sd\tfold\tz\tp_greater\tp_less")
    pool_obs, pool_bp, pool_n, pool_null = 0, 0, 0, np.zeros(args.perms)
    for chrom, L in genome.items():
        qs, qe = reduce_iv(*Q[chrom], gap=max(args.merge_gap, 1))
        if qs.size == 0: continue
        C = make_cover(*reduce_iv(*T[chrom]))
        bp = int((qe - qs + 1).sum())
        cov = int(covered(C, qs, qe).sum())
        null_cov = null_covered(C, qs, qe, L, rng.integers(1, L + 1, args.perms))
        pool_obs += cov; pool_bp += bp; pool_n += qs.size; pool_null += null_cov
        report(chrom, qs.size, cov / bp, null_cov / bp, args.perms)
    report("genome", pool_n, pool_obs / pool_bp, pool_null / pool_bp, args.perms)


def report(name, n, obs, null, N):
    m, sd = null.mean(), null.std(ddof=1)
    p = ((null >= obs).sum() + 1) / (N + 1)
    pl = ((null <= obs).sum() + 1) / (N + 1)
    print(f"{name}\t{n}\t{obs:.9f}\t{m:.9f}\t{sd:.9f}\t{obs / m:.4f}\t{(obs - m) / sd:.3f}\t{p:.6f}\t{pl:.6f}")


if __name__ == "__main__":
    main()
