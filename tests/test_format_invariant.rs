//! PAF, .1aln and TPA outputs hold the same alignments, for FastGA and
//! wfmash, with and without the filter: one filter step, one writer.
//!
//! Input: data/B-3106.fa (9 sequences of ~3.3 kb) with N-runs in the second
//! sequence, at its start and inside, so .1aln records split at N-runs, and
//! wfmash records that start in an N-run, are checked too.
use std::path::{Path, PathBuf};
use std::process::Command;
use sweepga::align_pipeline::{alignment_keys, trim_record_ends, AlignFormat, GapIndex};
use sweepga::binary_paths::get_embedded_binary_path;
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

/// yeast11 ZP591#0#chrV vs CR85#0#chrV: a wfmash record on '-' whose CIGAR
/// starts with an insertion over a query N-run and 15 bp past it, in another
/// contig. The trim cuts the whole insertion, so the .1aln holds the record.
#[test]
fn terminal_insertion_past_n_run() {
    let dir = TempDir::new().unwrap();
    let mut x = 1u64;
    let mut seq = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 62) as usize]
            })
            .collect()
    };
    // Query: 1000 bp, 100 N, 15 bp. Target: reverse complement of the 1000 bp
    let s = seq(1000);
    let q = [s.clone(), vec![b'N'; 100], seq(15)].concat();
    let t: Vec<u8> = s
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect();
    let fasta = dir.path().join("pair.fa");
    let mut fa = b">q\n".to_vec();
    for part in [&q[..], b"\n>t\n", &t[..], b"\n"] {
        fa.extend_from_slice(part);
    }
    std::fs::write(&fasta, fa).unwrap();
    let paf = dir.path().join("pair.paf");
    std::fs::write(
        &paf,
        "q\t1115\t0\t1115\t-\tt\t1000\t0\t1000\t1000\t1115\t255\tcg:Z:115I1000=\n",
    )
    .unwrap();
    let gaps = GapIndex::from_fastas(&[fasta.clone()]).unwrap();
    assert_eq!(trim_record_ends(&paf, &gaps).unwrap(), 1);
    assert_eq!(
        std::fs::read_to_string(&paf).unwrap(),
        "q\t1115\t0\t1000\t-\tt\t1000\t0\t1000\t1000\t1000\t255\tcg:Z:1000=\n"
    );
    let out = Command::new(get_embedded_binary_path("PAFtoALN").unwrap())
        .arg("-T1")
        .arg(dir.path().join("pair"))
        .arg(&fasta)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "PAFtoALN failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        alignment_keys(&dir.path().join("pair.1aln"), AlignFormat::OneAln).unwrap(),
        alignment_keys(&paf, AlignFormat::Paf).unwrap()
    );
}
