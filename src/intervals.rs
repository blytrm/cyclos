//! Interval arithmetic: merging, circular shifting and coverage.
//!
//! The numeric logic is a port of the validated `nullcore.rs` from the
//! `cyclic_null` tool (itself checked against the R implementation).

/// One genomic interval, 1-based inclusive (GenomicRanges style).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Interval {
    /// First base (1-based, inclusive).
    pub start: i64,
    /// Last base (1-based, inclusive).
    pub end: i64,
}

impl Interval {
    /// Number of bases covered.
    #[inline]
    pub fn width(self) -> i64 {
        self.end - self.start + 1
    }
}

/// Merge overlapping or abutting intervals (`GenomicRanges::reduce`).
pub fn reduce(ivs: Vec<Interval>) -> Vec<Interval> {
    reduce_with_gap(ivs, 1)
}

/// Merge intervals separated by a gap smaller than `min_gap` bases
/// (`GenomicRanges::reduce(min.gapwidth = G)`). `min_gap = 1` is a plain reduce.
pub fn reduce_with_gap(mut ivs: Vec<Interval>, min_gap: i64) -> Vec<Interval> {
    if ivs.is_empty() {
        return ivs;
    }
    ivs.sort_unstable_by_key(|x| x.start);
    let mut out = Vec::with_capacity(ivs.len());
    let mut cur = ivs[0];
    for nxt in ivs.into_iter().skip(1) {
        if nxt.start <= cur.end + min_gap {
            cur.end = cur.end.max(nxt.end);
        } else {
            out.push(cur);
            cur = nxt;
        }
    }
    out.push(cur);
    out
}

/// Restrict an interval to `1..=chrom_len`; `None` if nothing is left.
pub fn clamp(iv: Interval, chrom_len: i64) -> Option<Interval> {
    let clamped = Interval {
        start: iv.start.max(1),
        end: iv.end.min(chrom_len),
    };
    (clamped.start <= clamped.end).then_some(clamped)
}

/// Total number of bases in a set of (non-overlapping) intervals.
pub fn total_width(ivs: &[Interval]) -> i64 {
    ivs.iter().map(|iv| iv.width()).sum()
}

/// Circularly rotate intervals on a chromosome of length `chrom_len` by `offset`.
///
/// An interval that runs past the chromosome end is split in two pieces, so
/// every base is still counted exactly once.
///
/// The null uses [`covered_bp_shifted`], which gives the same counts without
/// building the shifted intervals; this reference version is kept to check it.
#[cfg(test)]
pub fn cyclic_shift(ivs: &[Interval], chrom_len: i64, offset: i64) -> Vec<Interval> {
    let mut parts = Vec::with_capacity(ivs.len() * 2);
    for iv in ivs {
        let w = iv.width();
        let start = (iv.start + offset - 1).rem_euclid(chrom_len) + 1;
        let end = start + w - 1;
        if end <= chrom_len {
            parts.push(Interval { start, end });
        } else {
            parts.push(Interval {
                start,
                end: chrom_len,
            });
            parts.push(Interval {
                start: 1,
                end: end - chrom_len,
            });
        }
    }
    reduce(parts)
}

/// Bases of `a` that fall inside `b`. `a` must be reduced and `b` sorted and
/// non-overlapping; a binary search finds the `b` intervals that touch each `a`.
pub fn covered_bp(a: &[Interval], b: &[Interval]) -> i64 {
    let mut covered = 0;
    for iv in a {
        // one past the last b interval starting at or before iv.end
        let hi = b.partition_point(|x| x.start <= iv.end);
        // first b interval ending at or after iv.start
        let lo = b.partition_point(|x| x.end < iv.start);
        for x in b.iter().take(hi).skip(lo) {
            let width = iv.end.min(x.end) - iv.start.max(x.start) + 1;
            if width > 0 {
                covered += width;
            }
        }
    }
    covered
}

/// Bases of `query` that fall inside `target` after rotating `query` by `shift`
/// on a circular chromosome of length `chrom_len`.
///
/// `query` must be merged (disjoint) and inside `1..=chrom_len`; `target` must be
/// sorted and non-overlapping. A rotation keeps disjoint intervals disjoint, so each
/// shifted interval (or its two pieces, if it wraps past the end) can be counted on
/// its own: no shifted copy is built, sorted or merged, and nothing is allocated.
/// Equal to `covered_bp(&cyclic_shift(query, chrom_len, shift), target)`.
pub fn covered_bp_shifted(
    query: &[Interval],
    target: &[Interval],
    chrom_len: i64,
    shift: i64,
) -> i64 {
    let mut covered = 0;
    for iv in query {
        let start = (iv.start + shift - 1).rem_euclid(chrom_len) + 1;
        let end = start + iv.width() - 1;
        if end <= chrom_len {
            covered += covered_bp(&[Interval { start, end }], target);
        } else {
            let head = Interval {
                start,
                end: chrom_len,
            };
            let tail = Interval {
                start: 1,
                end: end - chrom_len,
            };
            covered += covered_bp(&[head], target) + covered_bp(&[tail], target);
        }
    }
    covered
}

/// `Σ |A ∩ B| / Σ |A|`, with `A` reduced first and `B` sorted non-overlapping.
/// The null works on integer base counts instead; this is kept to check them.
#[cfg(test)]
pub fn coverage_fraction(a: &[Interval], b: &[Interval]) -> f64 {
    let a = reduce(a.to_vec());
    let a_bp = total_width(&a);
    if a_bp == 0 || b.is_empty() {
        return 0.0;
    }
    covered_bp(&a, b) as f64 / a_bp as f64
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand_chacha::ChaCha8Rng;

    fn iv(start: i64, end: i64) -> Interval {
        Interval { start, end }
    }

    #[test]
    fn reduce_merges_overlapping_and_abutting() {
        let out = reduce(vec![iv(20, 30), iv(1, 5), iv(4, 8), iv(9, 10), iv(40, 41)]);
        assert_eq!(out, vec![iv(1, 10), iv(20, 30), iv(40, 41)]);
        assert!(reduce(vec![]).is_empty());
    }

    #[test]
    fn reduce_with_gap_respects_gap() {
        let v = vec![iv(1, 5), iv(8, 10)];
        assert_eq!(reduce_with_gap(v.clone(), 3), vec![iv(1, 10)]);
        assert_eq!(reduce_with_gap(v, 2), vec![iv(1, 5), iv(8, 10)]);
    }

    #[test]
    fn cyclic_shift_wraps() {
        // chrom_len 100, [95,98] + 3 -> start 98, end 101 -> [98,100] + [1,1]
        assert_eq!(
            cyclic_shift(&[iv(95, 98)], 100, 3),
            vec![iv(1, 1), iv(98, 100)]
        );
        // no wrap
        assert_eq!(cyclic_shift(&[iv(10, 20)], 100, 5), vec![iv(15, 25)]);
        // full-circle offset is identity
        assert_eq!(cyclic_shift(&[iv(10, 20)], 100, 100), vec![iv(10, 20)]);
    }

    #[test]
    fn wrapped_intervals_count_every_base_once() {
        let q = [iv(90, 100), iv(3, 4)];
        let q_bp = total_width(&q);
        let whole = [iv(1, 100)];
        for offset in 0..250 {
            let shifted = cyclic_shift(&q, 100, offset);
            assert_eq!(total_width(&shifted), q_bp, "offset {offset}");
            assert_eq!(covered_bp(&shifted, &whole), q_bp, "offset {offset}");
        }
        // the piece that wraps is covered by a target at the start only
        let shifted = cyclic_shift(&[iv(95, 98)], 100, 4);
        assert_eq!(covered_bp(&shifted, &[iv(1, 2)]), 2);
    }

    /// Random merged intervals inside `1..=len`.
    fn random_track(rng: &mut ChaCha8Rng, len: i64, n: usize, max_width: i64) -> Vec<Interval> {
        let raw = (0..n)
            .map(|_| {
                let start = rng.gen_range(1..=len);
                let end = (start + rng.gen_range(0..max_width)).min(len);
                Interval { start, end }
            })
            .collect();
        reduce(raw)
    }

    #[test]
    fn shifted_coverage_matches_shift_then_cover() {
        let mut rng = ChaCha8Rng::seed_from_u64(2024);
        for case in 0..300 {
            let len = rng.gen_range(1..=400);
            let n = rng.gen_range(0..8);
            let query = random_track(&mut rng, len, n, 60);
            let n = rng.gen_range(0..12);
            let target = random_track(&mut rng, len, n, 80);
            for _ in 0..20 {
                let shift = rng.gen_range(0..len);
                let expected = covered_bp(&cyclic_shift(&query, len, shift), &target);
                let got = covered_bp_shifted(&query, &target, len, shift);
                assert_eq!(got, expected, "case {case}, len {len}, shift {shift}");
            }
        }
    }

    #[test]
    fn coverage_fraction_hand_checked() {
        assert_eq!(coverage_fraction(&[iv(1, 10)], &[iv(1, 5)]), 0.5);
        assert_eq!(coverage_fraction(&[iv(1, 10)], &[]), 0.0);
        assert_eq!(coverage_fraction(&[iv(1, 10)], &[iv(11, 20)]), 0.0);
        assert_eq!(
            coverage_fraction(&[iv(1, 10), iv(21, 30)], &[iv(5, 25)]),
            0.55
        );
    }

    #[test]
    fn clamp_trims_or_drops() {
        assert_eq!(clamp(iv(95, 120), 100), Some(iv(95, 100)));
        assert_eq!(clamp(iv(101, 120), 100), None);
        assert_eq!(clamp(iv(1, 50), 100), Some(iv(1, 50)));
    }
}
