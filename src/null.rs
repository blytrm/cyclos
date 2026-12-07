//! The cyclic-permutation null for one chromosome, and the pooled genome null.

use crate::intervals::{covered_bp, covered_bp_shifted, total_width, Interval};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

/// Observed coverage and cyclic-null draws for one chromosome (or the pooled genome).
#[derive(Clone, Debug)]
pub struct ChromResult {
    /// Chromosome name (`genome` for the pooled row).
    pub chrom: String,
    /// Chromosome length in bases.
    pub chrom_len: i64,
    /// Number of query intervals after merging.
    pub n_query: usize,
    /// Query bases after merging.
    pub query_bp: i64,
    /// Target bases after merging.
    pub target_bp: i64,
    /// Observed query bases covered by the target.
    pub observed_bp: i64,
    /// Observed coverage fraction, `observed_bp / query_bp`.
    pub observed: f64,
    /// Covered query bases for every permutation.
    pub covered: Vec<i64>,
    /// Null coverage fractions, `covered / query_bp`.
    pub draws: Vec<f64>,
}

impl ChromResult {
    /// Run the cyclic null for one chromosome.
    ///
    /// `query` must be merged, `target` sorted and non-overlapping, and both
    /// inside `1..=chrom_len`. Offsets are drawn serially from a seeded ChaCha8
    /// stream and evaluated in parallel on the current rayon pool, so the result
    /// depends only on `seed`, never on the number of threads.
    pub fn compute(
        chrom: &str,
        chrom_len: i64,
        query: &[Interval],
        target: &[Interval],
        perms: usize,
        seed: u64,
    ) -> Self {
        let query_bp = total_width(query);
        let observed_bp = covered_bp(query, target);

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let offsets: Vec<i64> = (0..perms).map(|_| rng.gen_range(1..=chrom_len)).collect();

        let covered: Vec<i64> = offsets
            .par_iter()
            // cov(Q, shift(T, off)) == cov(shift(Q, -off), T)
            .map(|&off| covered_bp_shifted(query, target, chrom_len, (-off).rem_euclid(chrom_len)))
            .collect();

        Self::from_counts(
            chrom.to_string(),
            chrom_len,
            query.len(),
            query_bp,
            total_width(target),
            observed_bp,
            covered,
        )
    }

    /// Pool chromosomes: `F_t = Σ_c covered_{c,t} / Σ_c query_bp_c`, using draw `t`
    /// of every chromosome. All results must have the same number of draws.
    pub fn pooled(results: &[ChromResult]) -> Self {
        let perms = results.first().map_or(0, |r| r.covered.len());
        let covered = (0..perms)
            .map(|t| results.iter().map(|r| r.covered[t]).sum())
            .collect();
        Self::from_counts(
            "genome".to_string(),
            results.iter().map(|r| r.chrom_len).sum(),
            results.iter().map(|r| r.n_query).sum(),
            results.iter().map(|r| r.query_bp).sum(),
            results.iter().map(|r| r.target_bp).sum(),
            results.iter().map(|r| r.observed_bp).sum(),
            covered,
        )
    }

    fn from_counts(
        chrom: String,
        chrom_len: i64,
        n_query: usize,
        query_bp: i64,
        target_bp: i64,
        observed_bp: i64,
        covered: Vec<i64>,
    ) -> Self {
        let fraction = |bp: i64| {
            if query_bp > 0 {
                bp as f64 / query_bp as f64
            } else {
                0.0
            }
        };
        Self {
            chrom,
            chrom_len,
            n_query,
            query_bp,
            target_bp,
            observed_bp,
            observed: fraction(observed_bp),
            draws: covered.iter().map(|&c| fraction(c)).collect(),
            covered,
        }
    }
}

/// Per-chromosome seed: `seed XOR fnv1a64(chrom)`, independent of chromosome order.
pub fn chrom_seed(seed: u64, chrom: &str) -> u64 {
    let hash = chrom.bytes().fold(0xcbf2_9ce4_8422_2325u64, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3)
    });
    seed ^ hash
}

#[cfg(test)]
mod tests {
    use super::*;

    fn iv(start: i64, end: i64) -> Interval {
        Interval { start, end }
    }

    fn pool(threads: usize) -> rayon::ThreadPool {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
    }

    #[test]
    fn null_is_deterministic_and_sized() {
        let q = [iv(10, 19)];
        let t = [iv(1, 50)];
        let a = ChromResult::compute("c", 100, &q, &t, 20, 7);
        let b = ChromResult::compute("c", 100, &q, &t, 20, 7);
        assert_eq!(a.observed, 1.0);
        assert_eq!(a.draws.len(), 20);
        assert_eq!((a.observed, &a.draws), (b.observed, &b.draws));
        let c = ChromResult::compute("c", 100, &q, &t, 20, 8);
        assert_ne!(a.draws, c.draws);
    }

    #[test]
    fn null_does_not_depend_on_thread_count() {
        let q = [iv(10, 19), iv(70, 95)];
        let t = [iv(1, 20), iv(40, 60), iv(90, 100)];
        let one = pool(1).install(|| ChromResult::compute("c", 100, &q, &t, 500, 13));
        let many = pool(4).install(|| ChromResult::compute("c", 100, &q, &t, 500, 13));
        assert_eq!(one.covered, many.covered);
    }

    #[test]
    fn zero_target_gives_zero_observed_and_null() {
        let r = ChromResult::compute("c", 100, &[iv(10, 19)], &[], 50, 1);
        assert_eq!(r.observed, 0.0);
        assert!(r.draws.iter().all(|&d| d == 0.0));
    }

    #[test]
    fn full_target_gives_full_coverage_for_wrapping_query() {
        let r = ChromResult::compute("c", 100, &[iv(95, 100), iv(1, 3)], &[iv(1, 100)], 200, 3);
        assert_eq!(r.observed, 1.0);
        assert!(r.draws.iter().all(|&d| d == 1.0));
    }

    #[test]
    fn pooled_is_ratio_of_sums() {
        let a = ChromResult::from_counts("a".into(), 100, 1, 10, 50, 5, vec![0, 10]);
        let b = ChromResult::from_counts("b".into(), 200, 2, 30, 80, 3, vec![30, 0]);
        let g = ChromResult::pooled(&[a, b]);
        assert_eq!(g.chrom, "genome");
        assert_eq!((g.chrom_len, g.n_query, g.query_bp), (300, 3, 40));
        assert_eq!(g.observed, 8.0 / 40.0);
        assert_eq!(g.draws, vec![30.0 / 40.0, 10.0 / 40.0]);
    }

    #[test]
    fn seed_is_stable_and_name_dependent() {
        // FNV-1a 64 of "a" is af63dc4c8601ec8c
        assert_eq!(chrom_seed(0, "a"), 0xaf63_dc4c_8601_ec8c);
        assert_eq!(chrom_seed(13, "chr1"), chrom_seed(13, "chr1"));
        assert_ne!(chrom_seed(13, "chr1"), chrom_seed(13, "chr2"));
    }
}
