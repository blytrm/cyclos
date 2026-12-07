//! End-to-end tests: run the `cyclos` binary on a tiny generated dataset.

use flate2::write::GzEncoder;
use flate2::Compression;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

/// Write a small dataset: chr1 and chr2 have banded targets with queries sitting in
/// the bands, chr3 has queries but no target, chrX is not in the genome file, and one
/// chr2 query interval runs past the chromosome end.
fn dataset(dir: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let genome = dir.join("genome.tsv");
    fs::write(&genome, "chr1\t100000\nchr2\t80000\nchr3\t50000\n").unwrap();

    // irregular 1.5 kb bands, roughly every 5 kb
    let band = |k: i64| k * 5_000 + (k * k * 997) % 3_000;
    let mut target = String::from("track name=repeats\n");
    for (chrom, len) in [("chr1", 100_000), ("chr2", 80_000)] {
        for k in 0..len / 5_000 {
            target.push_str(&format!("{chrom}\t{}\t{}\tLTR\n", band(k), band(k) + 1_500));
        }
    }
    let target_path = dir.join("target.bed");
    fs::write(&target_path, target).unwrap();

    let mut query = String::from("# genes\n");
    for k in [0, 3, 7, 12, 16] {
        query.push_str(&format!("chr1\t{}\t{}\tg\n", band(k) + 300, band(k) + 900));
    }
    for k in [1, 5, 9, 13] {
        query.push_str(&format!("chr2\t{}\t{}\tg\n", band(k) + 300, band(k) + 900));
    }
    query.push_str("chr2\t79500\t80400\tg\n");
    query.push_str("chr3\t1000\t2000\nchr3\t30000\t31000\nchrX\t10\t20\n");
    let query_path = dir.join("query.bed");
    fs::write(&query_path, query).unwrap();

    (genome, query_path, target_path)
}

fn cyclos(genome: &Path, query: &Path, target: &Path, out: &Path, extra: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_cyclos"))
        .args(["-g", genome.to_str().unwrap()])
        .args(["-q", query.to_str().unwrap()])
        .args(["-t", target.to_str().unwrap()])
        .args(["-o", out.to_str().unwrap()])
        .args(["-n", "300"])
        .args(extra)
        .output()
        .unwrap()
}

fn tsv_rows(path: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

#[test]
fn runs_end_to_end_and_writes_all_outputs() {
    let dir = tempfile::tempdir().unwrap();
    let (genome, query, target) = dataset(dir.path());
    let out = dir.path().join("out");
    let run = cyclos(&genome, &query, &target, &out, &[]);
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert!(run.status.success(), "{stderr}");

    // warnings go to stderr, the table to stdout
    assert!(stderr.contains("chrX"), "{stderr}");
    assert!(stderr.contains("past the chromosome end"), "{stderr}");
    assert!(stderr.contains("chr3: no target"), "{stderr}");
    let stdout = String::from_utf8_lossy(&run.stdout);
    assert!(stdout.starts_with("chrom"), "{stdout}");
    assert!(stdout.contains("genome"));

    let rows = tsv_rows(&out.join("stats.tsv"));
    let names: Vec<&str> = rows.iter().map(|r| r[0].as_str()).collect();
    assert_eq!(names, ["chrom", "chr1", "chr2", "chr3", "genome"]);
    let col = |name: &str| rows[0].iter().position(|c| c == name).unwrap();

    // chr1: 5 queries of 600 bp all inside bands -> observed 1
    let chr1 = &rows[1];
    assert_eq!(chr1[col("n_query")], "5");
    assert_eq!(chr1[col("query_bp")], "3000");
    assert_eq!(chr1[col("observed")].parse::<f64>().unwrap(), 1.0);
    assert!(chr1[col("p_greater")].parse::<f64>().unwrap() < 0.05);
    assert_ne!(chr1[col("stars")], "n.s.");

    // chr3 has query but no target: observed 0, fold and z are NA, never NaN/inf
    let chr3 = &rows[3];
    assert_eq!(chr3[col("observed")].parse::<f64>().unwrap(), 0.0);
    assert_eq!(chr3[col("fold")], "NA");
    assert_eq!(chr3[col("z")], "NA");
    let text = fs::read_to_string(out.join("stats.tsv")).unwrap();
    assert!(!text.contains("NaN") && !text.contains("inf"));

    // null.tsv: 4 rows x 300 draws + header
    assert_eq!(tsv_rows(&out.join("null.tsv")).len(), 1 + 4 * 300);

    for stem in ["ridgeline", "chroms/chr1", "chroms/chr2", "chroms/chr3"] {
        let svg = fs::read_to_string(out.join(format!("{stem}.svg"))).unwrap();
        assert!(svg.starts_with("<svg"), "{stem}");
        let png = fs::read(out.join(format!("{stem}.png"))).unwrap();
        assert_eq!(&png[1..4], b"PNG", "{stem}");
        assert!(png.len() > 1000, "{stem}");
    }
    assert!(!out.join("chroms/genome.png").exists());
}

#[test]
fn same_seed_is_byte_identical_across_thread_counts() {
    let dir = tempfile::tempdir().unwrap();
    let (genome, query, target) = dataset(dir.path());
    let mut outputs = Vec::new();
    for threads in ["1", "4"] {
        let out = dir.path().join(format!("out{threads}"));
        let run = cyclos(
            &genome,
            &query,
            &target,
            &out,
            &["--threads", threads, "--no-plot"],
        );
        assert!(run.status.success());
        assert!(!out.join("ridgeline.png").exists());
        outputs.push((
            fs::read(out.join("stats.tsv")).unwrap(),
            fs::read(out.join("null.tsv")).unwrap(),
        ));
    }
    assert_eq!(outputs[0], outputs[1]);
}

#[test]
fn gzipped_inputs_with_headers_give_the_same_result() {
    let dir = tempfile::tempdir().unwrap();
    let (genome, query, target) = dataset(dir.path());
    let gz = |src: &Path| {
        let path = src.with_extension("bed.gz");
        let mut enc = GzEncoder::new(fs::File::create(&path).unwrap(), Compression::default());
        enc.write_all(&fs::read(src).unwrap()).unwrap();
        enc.finish().unwrap();
        path
    };
    let plain = dir.path().join("plain");
    let zipped = dir.path().join("zipped");
    assert!(cyclos(&genome, &query, &target, &plain, &["--no-plot"])
        .status
        .success());
    assert!(
        cyclos(&genome, &gz(&query), &gz(&target), &zipped, &["--no-plot"])
            .status
            .success()
    );
    assert_eq!(
        fs::read(plain.join("stats.tsv")).unwrap(),
        fs::read(zipped.join("stats.tsv")).unwrap()
    );
}

#[test]
fn chroms_option_restricts_and_missing_input_fails_cleanly() {
    let dir = tempfile::tempdir().unwrap();
    let (genome, query, target) = dataset(dir.path());
    let out = dir.path().join("out");
    let run = cyclos(
        &genome,
        &query,
        &target,
        &out,
        &["--chroms", "chr2,nope", "--no-plot"],
    );
    assert!(run.status.success());
    let names: Vec<String> = tsv_rows(&out.join("stats.tsv"))
        .into_iter()
        .map(|r| r[0].clone())
        .collect();
    assert_eq!(names, ["chrom", "chr2", "genome"]);

    let run = cyclos(&genome, &dir.path().join("absent.bed"), &target, &out, &[]);
    assert!(!run.status.success());
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert!(stderr.contains("absent.bed"), "{stderr}");
    assert!(!stderr.contains("panicked"), "{stderr}");
}

#[test]
fn repeated_chroms_are_counted_once() {
    let dir = tempfile::tempdir().unwrap();
    let (genome, query, target) = dataset(dir.path());
    let out = dir.path().join("out");
    let run = cyclos(
        &genome,
        &query,
        &target,
        &out,
        &["--chroms", "chr1,chr2,chr1", "--no-plot"],
    );
    assert!(run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("chr1 more than once"));
    let rows = tsv_rows(&out.join("stats.tsv"));
    let names: Vec<&str> = rows.iter().map(|r| r[0].as_str()).collect();
    assert_eq!(names, ["chrom", "chr1", "chr2", "genome"]);
    // pooled row: 5 chr1 + 5 chr2 query intervals, each chromosome once
    assert_eq!(rows[3][2], "10");
}

#[test]
fn duplicate_chromosome_in_genome_file_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let (_, query, target) = dataset(dir.path());
    let genome = dir.path().join("dup.tsv");
    fs::write(&genome, "chr1\t100000\nchr1\t5\n").unwrap();
    let run = cyclos(&genome, &query, &target, &dir.path().join("out"), &[]);
    assert!(!run.status.success());
    let stderr = String::from_utf8_lossy(&run.stderr);
    assert!(
        stderr.contains("dup.tsv:2: duplicate chromosome 'chr1'"),
        "{stderr}"
    );
}
