//! PAF, .1aln and TPA outputs hold the same alignments, for FastGA and
//! wfmash, with and without the filter: one filter step, one writer.
//!
//! Input: data/B-3106.fa (9 sequences of ~3.3 kb) with N-runs in the second
//! sequence, at its start and inside, so .1aln records split at N-runs, and
//! wfmash records that start in an N-run, are checked too.
use std::path::{Path, PathBuf};
use std::process::Command;
use sweepga::align_pipeline::{alignment_keys, AlignFormat};
use tempfile::TempDir;

fn input_with_n_run(dir: &Path) -> PathBuf {
    let mut fasta = std::fs::read("data/B-3106.fa").unwrap();
    // Second record: N-runs over sequence positions 0..100 and 1500..1650
    let header = fasta
        .iter()
        .enumerate()
        .filter(|(_, &b)| b == b'>')
        .nth(1)
        .unwrap()
        .0;
    let seq_start = header + fasta[header..].iter().position(|&b| b == b'\n').unwrap() + 1;
    let mut pos = 0;
    for b in fasta[seq_start..].iter_mut().take_while(|b| **b != b'>') {
        if *b != b'\n' {
            if pos < 100 || (1500..1650).contains(&pos) {
                *b = b'N';
            }
            pos += 1;
        }
    }
    assert!(pos > 1650, "second record is {pos} bp");
    let path = dir.join("B-3106.N.fa");
    std::fs::write(&path, fasta).unwrap();
    path
}

fn run(input: &Path, aligner: &str, no_filter: bool, output: &Path) {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_sweepga"));
    cmd.arg(input)
        .args(["--aligner", aligner, "-t", "2", "--output-file"])
        .arg(output);
    if no_filter {
        cmd.arg("--no-filter");
    }
    let out = cmd.output().unwrap();
    assert!(
        out.status.success(),
        "sweepga {aligner} -> {} failed:\n{}",
        output.display(),
        String::from_utf8_lossy(&out.stderr)
    );
}

fn check(aligner: &str, no_filter: bool) {
    let dir = TempDir::new().unwrap();
    let input = input_with_n_run(dir.path());
    let mut keys = Vec::new();
    for format in [AlignFormat::Paf, AlignFormat::OneAln, AlignFormat::Tpa] {
        let out = dir.path().join(format!("out.{format}"));
        run(&input, aligner, no_filter, &out);
        keys.push((format, alignment_keys(&out, format).unwrap()));
    }
    let (_, paf) = &keys[0];
    assert!(!paf.is_empty(), "{aligner}: no alignments");
    for (format, k) in &keys[1..] {
        let first_diff = k.iter().zip(paf.iter()).find(|(a, b)| a != b);
        assert!(
            k == paf,
            "{aligner} (no_filter={no_filter}): {format} holds {} alignments, PAF {}; first difference {first_diff:?}",
            k.len(),
            paf.len()
        );
    }
}

#[test]
fn fastga_filtered() {
    check("fastga", false);
}

#[test]
fn fastga_unfiltered() {
    check("fastga", true);
}

#[test]
fn wfmash_filtered() {
    check("wfmash", false);
}

#[test]
fn wfmash_unfiltered() {
    check("wfmash", true);
}
