//! Readers for genome and BED files (plain or gzip) and writers for the TSV outputs.

use crate::intervals::Interval;
use crate::null::ChromResult;
use crate::stats::{stars, Summary};
use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

/// Query / target intervals keyed by chromosome name.
pub type Track = HashMap<String, Vec<Interval>>;

/// Open a file for line reading, decompressing `.gz` files transparently.
fn open_lines(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    if path.extension().is_some_and(|e| e == "gz") {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

/// Longest chromosome accepted (2^40 bases). No real genome comes close, and the
/// limit keeps every sum of lengths and base counts well inside `i64`.
pub const MAX_CHROM_LEN: i64 = 1 << 40;

/// Read chromosome names and lengths, in file order.
///
/// Accepts a samtools `.fai` or any whitespace-separated file whose first two
/// columns are name and length. A repeated name is an error.
pub fn read_genome(path: &Path) -> Result<Vec<(String, i64)>> {
    let mut genome: Vec<(String, i64)> = Vec::new();
    for (i, line) in open_lines(path)?.lines().enumerate() {
        let here = || format!("{}:{}", path.display(), i + 1);
        let line = line.with_context(|| format!("cannot read {}", path.display()))?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut cols = line.split_whitespace();
        let (Some(name), Some(len)) = (cols.next(), cols.next()) else {
            bail!("{}: expected `name length`", here());
        };
        let len: i64 = len
            .parse()
            .with_context(|| format!("{}: bad chromosome length `{len}`", here()))?;
        if len < 1 {
            bail!("{}: chromosome length must be positive", here());
        }
        if len > MAX_CHROM_LEN {
            bail!(
                "{}: chromosome '{name}' length {len} exceeds the supported maximum of {MAX_CHROM_LEN} (2^40) bases",
                here()
            );
        }
        if genome.iter().any(|(n, _)| n == name) {
            bail!("{}: duplicate chromosome '{name}'", here());
        }
        genome.push((name.to_string(), len));
    }
    if genome.is_empty() {
        bail!("{}: no chromosomes found", path.display());
    }
    Ok(genome)
}

/// Read a BED file (0-based half-open) into 1-based inclusive intervals.
///
/// Blank lines and `#`, `track` and `browser` header lines are skipped, as are
/// zero-length intervals (with a warning). Only the first three columns are used.
pub fn read_bed(path: &Path) -> Result<Track> {
    let mut track = Track::new();
    let mut empty = 0usize;
    for (i, line) in open_lines(path)?.lines().enumerate() {
        let line = line.with_context(|| format!("cannot read {}", path.display()))?;
        let text = line.trim();
        if text.is_empty()
            || text.starts_with('#')
            || text.starts_with("track")
            || text.starts_with("browser")
        {
            continue;
        }
        let (chrom, iv) = parse_bed_line(text)
            .with_context(|| format!("{}:{}: bad BED line", path.display(), i + 1))?;
        match iv {
            Some(iv) => track.entry(chrom.to_string()).or_default().push(iv),
            None => empty += 1,
        }
    }
    if empty > 0 {
        eprintln!(
            "warning: {}: skipped {empty} zero-length interval(s)",
            path.display()
        );
    }
    Ok(track)
}

/// Parse `chrom start end`; the interval is `None` when it has no bases.
fn parse_bed_line(line: &str) -> Result<(&str, Option<Interval>)> {
    let mut cols = line.split_whitespace();
    let (Some(chrom), Some(start), Some(end)) = (cols.next(), cols.next(), cols.next()) else {
        bail!("expected at least `chrom start end`");
    };
    let start: i64 = start.parse().context("start is not an integer")?;
    let end: i64 = end.parse().context("end is not an integer")?;
    if start < 0 || end < start {
        bail!("invalid interval {start}-{end}");
    }
    let iv = (end > start).then_some(Interval {
        start: start + 1,
        end,
    });
    Ok((chrom, iv))
}

/// A number as `NA` when it is not finite, otherwise with `precision` decimals.
pub fn fmt_or_na(x: f64, precision: usize) -> String {
    if x.is_finite() {
        format!("{x:.precision$}")
    } else {
        "NA".to_string()
    }
}

/// Write `stats.tsv`: one row per chromosome plus the pooled `genome` row.
pub fn write_stats(path: &Path, rows: &[(ChromResult, Summary)]) -> Result<()> {
    let mut w = create(path)?;
    writeln!(
        w,
        "chrom\tchrom_len\tn_query\tquery_bp\ttarget_bp\tobserved\tnull_mean\tnull_sd\tfold\tz\tp_greater\tp_less\tstars"
    )?;
    for (r, s) in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{}",
            r.chrom,
            r.chrom_len,
            r.n_query,
            r.query_bp,
            r.target_bp,
            r.observed,
            s.mean,
            s.sd,
            fmt_or_na(s.fold, 4),
            fmt_or_na(s.z, 4),
            s.p_greater,
            s.p_less,
            stars(s.p_greater)
        )?;
    }
    w.flush()
        .with_context(|| format!("cannot write {}", path.display()))
}

/// Write `null.tsv`: every null draw as `chrom perm value` (perm is 1-based).
pub fn write_null(path: &Path, results: &[ChromResult]) -> Result<()> {
    let mut w = create(path)?;
    writeln!(w, "chrom\tperm\tvalue")?;
    for r in results {
        for (t, v) in r.draws.iter().enumerate() {
            writeln!(w, "{}\t{}\t{}", r.chrom, t + 1, v)?;
        }
    }
    w.flush()
        .with_context(|| format!("cannot write {}", path.display()))
}

fn create(path: &Path) -> Result<BufWriter<File>> {
    let file = File::create(path).with_context(|| format!("cannot create {}", path.display()))?;
    Ok(BufWriter::new(file))
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;

    fn iv(start: i64, end: i64) -> Interval {
        Interval { start, end }
    }

    #[test]
    fn bed_skips_headers_and_converts_coordinates() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.bed");
        std::fs::write(
            &path,
            "# comment\ntrack name=x\nbrowser position chr1:1-10\n\nchr1\t0\t10\tgeneA\t5\t+\nchr1 20 30\nchr2\t5\t5\n",
        )
        .unwrap();
        let track = read_bed(&path).unwrap();
        assert_eq!(track["chr1"], vec![iv(1, 10), iv(21, 30)]);
        assert!(!track.contains_key("chr2"));
    }

    #[test]
    fn bed_gz_is_read_transparently() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("a.bed.gz");
        let mut enc = GzEncoder::new(File::create(&path).unwrap(), Compression::default());
        enc.write_all(b"#hdr\nchr1\t99\t200\n").unwrap();
        enc.finish().unwrap();
        assert_eq!(read_bed(&path).unwrap()["chr1"], vec![iv(100, 200)]);
    }

    #[test]
    fn bad_bed_line_names_file_and_line() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("bad.bed");
        std::fs::write(&path, "chr1\t1\t10\nchr1\tx\t10\n").unwrap();
        let err = format!("{:#}", read_bed(&path).unwrap_err());
        assert!(err.contains("bad.bed:2"), "{err}");
    }

    #[test]
    fn genome_reads_fai_and_two_column_files() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("g.fai");
        std::fs::write(&path, "chr1\t1000\t6\t60\t61\nchr2\t500\t1020\t60\t61\n").unwrap();
        assert_eq!(
            read_genome(&path).unwrap(),
            vec![("chr1".to_string(), 1000), ("chr2".to_string(), 500)]
        );
        std::fs::write(&path, "chr1\tabc\n").unwrap();
        assert!(read_genome(&path).is_err());
    }

    #[test]
    fn genome_rejects_duplicate_names_with_line_number() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genome.tsv");
        std::fs::write(&path, "chr1\t1000\nchr1\t7\n").unwrap();
        let err = format!("{:#}", read_genome(&path).unwrap_err());
        assert!(
            err.contains("genome.tsv:2: duplicate chromosome 'chr1'"),
            "{err}"
        );
    }

    #[test]
    fn genome_rejects_absurd_lengths() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genome.tsv");
        std::fs::write(&path, format!("chr1\t{MAX_CHROM_LEN}\n")).unwrap();
        assert_eq!(read_genome(&path).unwrap()[0].1, MAX_CHROM_LEN);
        std::fs::write(&path, format!("chr1\t100\nchr2\t{}\n", MAX_CHROM_LEN + 1)).unwrap();
        let err = format!("{:#}", read_genome(&path).unwrap_err());
        assert!(
            err.contains("genome.tsv:2") && err.contains("exceeds"),
            "{err}"
        );
        std::fs::write(&path, "chr1\t99999999999999999999\n").unwrap();
        assert!(read_genome(&path).is_err());
    }

    #[test]
    fn missing_file_error_mentions_path() {
        let err = format!("{:#}", read_bed(Path::new("/no/such.bed")).unwrap_err());
        assert!(err.contains("/no/such.bed"));
    }

    #[test]
    fn na_formatting() {
        assert_eq!(fmt_or_na(f64::NAN, 3), "NA");
        assert_eq!(fmt_or_na(f64::INFINITY, 3), "NA");
        assert_eq!(fmt_or_na(1.23456, 2), "1.23");
    }
}
