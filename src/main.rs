//! `cyclos`: cyclic-permutation enrichment test of a query track against a target track.
//!
//! For each chromosome the query intervals (genes, gene clusters, ...) are rotated
//! around the circular chromosome by a random offset and the fraction of query bases
//! covered by the target track (repeats, ...) is recomputed. The spread of those
//! values is the null the observed coverage is compared with.

mod intervals;
mod io;
mod null;
mod plot;
mod raster;
mod stats;

use anyhow::{bail, Context, Result};
use clap::Parser;
use intervals::{clamp, reduce, reduce_with_gap, Interval};
use null::{chrom_seed, ChromResult};
use plot::{PlotRow, PALETTE};
use stats::{stars, summarise, Summary};
use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

/// Cyclic-permutation enrichment test of a query track against a target track.
///
/// observed = sum|query ∩ target| / sum|query| per chromosome. The null rotates the
/// query intervals circularly by a random offset (ChaCha8, reproducible per seed)
/// and recomputes it. p is the one-sided empirical (#null >= observed + 1) / (N + 1).
#[derive(Parser, Debug)]
#[command(version)]
struct Cli {
    /// Query track (BED, 0-based half-open; .gz ok): genes or gene clusters
    #[arg(short, long, value_name = "BED")]
    query: PathBuf,
    /// Target track (BED; .gz ok): repeats or any feature whose coverage is measured
    #[arg(short, long, value_name = "BED")]
    target: PathBuf,
    /// Genome file: .fai or `name<TAB>length` per line
    #[arg(short, long, value_name = "FAI")]
    genome: PathBuf,
    /// Output directory
    #[arg(short, long, value_name = "DIR", default_value = "cyclos_out")]
    out: PathBuf,
    /// Number of permutations
    #[arg(short = 'n', long, value_name = "INT", default_value_t = 5000)]
    perms: usize,
    /// Base RNG seed (the per-chromosome seed is derived from it)
    #[arg(short, long, value_name = "INT", default_value_t = 13)]
    seed: u64,
    /// Merge query intervals separated by less than this many bases (0 = plain merge)
    #[arg(long, value_name = "BP", default_value_t = 0)]
    merge_gap: i64,
    /// Comma-separated chromosomes to test [default: all with query intervals]
    #[arg(long, value_name = "LIST", value_delimiter = ',')]
    chroms: Option<Vec<String>>,
    /// Worker threads (0 = all cores)
    #[arg(long, value_name = "INT", default_value_t = 0)]
    threads: usize,
    /// Skip the ridgeline plots
    #[arg(long)]
    no_plot: bool,
    /// Name of the query track, used in plot titles
    #[arg(long, value_name = "TEXT", default_value = "genes")]
    query_label: String,
    /// Name of the target track, used in plot titles
    #[arg(long, value_name = "TEXT", default_value = "repeats")]
    target_label: String,
}

fn main() -> Result<()> {
    run(&Cli::parse())
}

fn run(cli: &Cli) -> Result<()> {
    if cli.perms < 2 {
        bail!("--perms must be at least 2");
    }
    if cli.merge_gap < 0 {
        bail!("--merge-gap must be 0 or more");
    }
    let started = Instant::now();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cli.threads)
        .build()
        .context("cannot build thread pool")?;

    let genome = io::read_genome(&cli.genome)?;
    let query = io::read_bed(&cli.query)?;
    let target = io::read_bed(&cli.target)?;
    let chroms = select_chroms(cli, &genome, &query)?;

    let mut results = Vec::new();
    for (chrom, len) in &chroms {
        let (q, q_past) = prepare(query.get(chrom), *len, cli.merge_gap);
        let (t, t_past) = prepare(target.get(chrom), *len, 0);
        for (name, n) in [("query", q_past), ("target", t_past)] {
            if n > 0 {
                eprintln!("warning: {chrom}: {n} {name} interval(s) extend past the chromosome end ({len} bp); clamped");
            }
        }
        if q.is_empty() {
            eprintln!("warning: {chrom}: no query bases inside the chromosome; skipped");
            continue;
        }
        if t.is_empty() {
            eprintln!("warning: {chrom}: no target intervals; observed and null are 0");
        }
        let t0 = Instant::now();
        let result = pool.install(|| {
            ChromResult::compute(chrom, *len, &q, &t, cli.perms, chrom_seed(cli.seed, chrom))
        });
        eprintln!(
            "{chrom}: {} query intervals, {} perms, {:.2} s",
            result.n_query,
            cli.perms,
            t0.elapsed().as_secs_f64()
        );
        results.push(result);
    }
    if results.is_empty() {
        bail!("no chromosomes could be tested");
    }
    results.push(ChromResult::pooled(&results));

    let rows: Vec<(ChromResult, Summary)> = results
        .iter()
        .map(|r| (r.clone(), summarise(r.observed, &r.draws)))
        .collect();

    fs::create_dir_all(&cli.out).with_context(|| format!("cannot create {}", cli.out.display()))?;
    io::write_stats(&cli.out.join("stats.tsv"), &rows)?;
    io::write_null(&cli.out.join("null.tsv"), &results)?;
    print_table(&rows);

    if !cli.no_plot {
        write_plots(cli, &rows)?;
    }
    eprintln!(
        "done in {:.2} s; results in {}",
        started.elapsed().as_secs_f64(),
        cli.out.display()
    );
    Ok(())
}

/// Chromosomes to test with their lengths: `--chroms` in the order given, otherwise
/// those with query intervals in genome-file order. Unknown names warn and are skipped.
fn select_chroms(
    cli: &Cli,
    genome: &[(String, i64)],
    query: &io::Track,
) -> Result<Vec<(String, i64)>> {
    let length = |name: &str| genome.iter().find(|(n, _)| n == name).map(|(_, l)| *l);
    let wanted: Vec<String> = match &cli.chroms {
        Some(list) => dedup_keep_first(list),
        None => genome
            .iter()
            .filter(|(n, _)| query.contains_key(n))
            .map(|(n, _)| n.clone())
            .collect(),
    };

    let mut missing: Vec<&String> = query.keys().filter(|c| length(c).is_none()).collect();
    missing.sort();
    for chrom in missing {
        eprintln!(
            "warning: query chromosome {chrom} is not in {}; its intervals are ignored",
            cli.genome.display()
        );
    }

    let mut chroms = Vec::new();
    for name in wanted {
        match length(&name) {
            Some(len) if query.contains_key(&name) => chroms.push((name, len)),
            Some(_) => eprintln!("warning: {name}: no query intervals; skipped"),
            None => eprintln!("warning: {name}: not in the genome file; skipped"),
        }
    }
    if chroms.is_empty() {
        bail!("no chromosomes to test (none shared by the genome file and the query)");
    }
    Ok(chroms)
}

/// Drop repeated names, keeping the first occurrence and warning about the rest.
fn dedup_keep_first(names: &[String]) -> Vec<String> {
    let mut seen = HashSet::new();
    let mut unique = Vec::new();
    for name in names {
        if seen.insert(name.as_str()) {
            unique.push(name.clone());
        } else {
            eprintln!("warning: --chroms lists {name} more than once; counting it once");
        }
    }
    unique
}

/// Clamp intervals to the chromosome and merge them (gap 0 = plain merge).
/// Returns the merged intervals and how many extended past the end.
fn prepare(ivs: Option<&Vec<Interval>>, len: i64, gap: i64) -> (Vec<Interval>, usize) {
    let ivs = ivs.map(Vec::as_slice).unwrap_or_default();
    let past_end = ivs.iter().filter(|iv| iv.end > len).count();
    let clamped: Vec<Interval> = ivs.iter().filter_map(|&iv| clamp(iv, len)).collect();
    let merged = if gap > 0 {
        reduce_with_gap(clamped, gap)
    } else {
        reduce(clamped)
    };
    (merged, past_end)
}

/// Print an aligned summary table to stdout.
fn print_table(rows: &[(ChromResult, Summary)]) {
    let header = [
        "chrom",
        "n_query",
        "observed",
        "null_mean",
        "fold",
        "z",
        "p_greater",
        "",
    ];
    let mut table = vec![header.map(String::from).to_vec()];
    for (r, s) in rows {
        table.push(vec![
            r.chrom.clone(),
            r.n_query.to_string(),
            format!("{:.4}", r.observed),
            format!("{:.4}", s.mean),
            io::fmt_or_na(s.fold, 2),
            io::fmt_or_na(s.z, 2),
            format!("{:.4}", s.p_greater),
            stars(s.p_greater).to_string(),
        ]);
    }
    let widths: Vec<usize> = (0..header.len())
        .map(|c| {
            table
                .iter()
                .map(|row| row[c].chars().count())
                .max()
                .unwrap_or(0)
        })
        .collect();
    for row in &table {
        let cells: Vec<String> = row
            .iter()
            .zip(&widths)
            .enumerate()
            .map(|(c, (cell, &w))| {
                if c == 0 || c == row.len() - 1 {
                    format!("{cell:<w$}")
                } else {
                    format!("{cell:>w$}")
                }
            })
            .collect();
        println!("{}", cells.join("  ").trim_end());
    }
}

/// Write `ridgeline.{svg,png}` and `chroms/<chrom>.{svg,png}`.
fn write_plots(cli: &Cli, rows: &[(ChromResult, Summary)]) -> Result<()> {
    let plot_rows: Vec<PlotRow> = rows
        .iter()
        .enumerate()
        .map(|(i, (r, s))| PlotRow {
            label: r.chrom.clone(),
            draws: r.draws.clone(),
            observed: r.observed,
            fold: s.fold,
            p_greater: s.p_greater,
            colour: PALETTE[i % PALETTE.len()].to_string(),
        })
        .collect();

    let title = format!(
        "Cyclic-null enrichment of {} at {}",
        cli.target_label, cli.query_label
    );
    let subtitle = format!(
        "diamond = observed · ridge = cyclic null · merge = {} kb · n = {}",
        format_kb(cli.merge_gap),
        cli.perms
    );
    let xlabel = format!(
        "{} coverage fraction at {}",
        cli.target_label, cli.query_label
    );

    write_figure(
        &cli.out.join("ridgeline"),
        &plot::ridgeline_svg(&plot_rows, &title, &subtitle, &xlabel),
    )?;

    let dir = cli.out.join("chroms");
    fs::create_dir_all(&dir).with_context(|| format!("cannot create {}", dir.display()))?;
    // the pooled genome row (last) has no single-chromosome plot
    let singles = &plot_rows[..plot_rows.len() - 1];
    let labels: Vec<&str> = singles.iter().map(|r| r.label.as_str()).collect();
    for (row, stem) in singles.iter().zip(unique_stems(&labels)) {
        write_figure(
            &dir.join(stem),
            &plot::single_svg(row, &title, &subtitle, &xlabel),
        )?;
    }
    Ok(())
}

/// Write `<stem>.svg` and the 300 dpi `<stem>.png` rendered from it.
fn write_figure(stem: &Path, svg: &str) -> Result<()> {
    let svg_path = stem.with_extension("svg");
    fs::write(&svg_path, svg).with_context(|| format!("cannot write {}", svg_path.display()))?;
    let png_path = stem.with_extension("png");
    let png = raster::svg_to_png(svg, 300.0)?;
    fs::write(&png_path, png).with_context(|| format!("cannot write {}", png_path.display()))
}

/// A chromosome name made safe for use as a file name.
fn file_stem(chrom: &str) -> String {
    chrom
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-') {
                c
            } else {
                '_'
            }
        })
        .collect()
}

/// One file stem per chromosome: sanitised names, made unique by appending
/// `_2`, `_3`, ... when two names collapse to the same stem.
fn unique_stems(names: &[&str]) -> Vec<String> {
    let mut used = HashSet::new();
    names
        .iter()
        .map(|name| {
            let base = file_stem(name);
            let mut stem = base.clone();
            let mut n = 2;
            while !used.insert(stem.clone()) {
                stem = format!("{base}_{n}");
                n += 1;
            }
            stem
        })
        .collect()
}

/// Bases as kilobases with up to two decimals: 39810 -> `39.81`, 0 -> `0`.
fn format_kb(bp: i64) -> String {
    let kb = format!("{:.2}", bp as f64 / 1000.0);
    kb.trim_end_matches('0').trim_end_matches('.').to_string()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kb_formatting() {
        assert_eq!(format_kb(39810), "39.81");
        assert_eq!(format_kb(0), "0");
        assert_eq!(format_kb(1000), "1");
        assert_eq!(format_kb(1500), "1.5");
    }

    #[test]
    fn file_stems_are_sanitised() {
        assert_eq!(file_stem("chr1"), "chr1");
        assert_eq!(file_stem("scaffold/1 x"), "scaffold_1_x");
    }

    #[test]
    fn colliding_stems_are_made_unique() {
        assert_eq!(
            unique_stems(&["chr/a", "chr?a", "chr_a", "chr1", "chr*a"]),
            ["chr_a", "chr_a_2", "chr_a_3", "chr1", "chr_a_4"]
        );
    }

    #[test]
    fn repeated_chroms_are_deduplicated_in_order() {
        let names: Vec<String> = ["chr1", "chr2", "chr1", "chr3", "chr2"]
            .map(String::from)
            .to_vec();
        assert_eq!(dedup_keep_first(&names), ["chr1", "chr2", "chr3"]);
    }

    #[test]
    fn prepare_clamps_and_merges() {
        let iv = |start, end| Interval { start, end };
        let ivs = vec![iv(90, 120), iv(95, 100), iv(150, 160)];
        let (out, past) = prepare(Some(&ivs), 100, 0);
        assert_eq!(out, vec![iv(90, 100)]);
        assert_eq!(past, 2);
        assert!(prepare(None, 100, 0).0.is_empty());
    }
}
