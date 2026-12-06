//! Two FASTA files are a target and a query: only query x target pairs are
//! aligned, each file in place (no joined copy), from different directories.
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::process::Command;

#[path = "synthetic_genomes.rs"]
mod synthetic_genomes;
use synthetic_genomes::{generate_base_sequence, mutate_sequence};

fn names(fasta: &Path) -> HashSet<String> {
    std::fs::read_to_string(fasta)
        .unwrap()
        .lines()
        .filter_map(|l| l.strip_prefix('>'))
        .map(str::to_string)
        .collect()
}

fn files(dir: &Path) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_none_or(|e| e != "fai"))
        .collect();
    v.sort();
    v
}

fn check(aligner: &str, ext: &str) {
    let dir = tempfile::tempdir().unwrap();
    let base = generate_base_sequence(30_000, 5);
    let fa = |sub: &str, sample: &str, seeds: [u64; 2]| {
        let d = dir.path().join(sub);
        std::fs::create_dir_all(&d).unwrap();
        let p = d.join(format!("{sample}.fa"));
        let body: String = seeds
            .iter()
            .enumerate()
            .map(|(i, s)| format!(">{sample}#1#chr{i}\n{}\n", mutate_sequence(&base, 300, *s)))
            .collect();
        std::fs::write(&p, body).unwrap();
        p
    };
    let target = fa("t", "T", [1, 2]);
    let query = fa("q", "Q", [3, 4]);
    let inputs = [files(&dir.path().join("t")), files(&dir.path().join("q"))];
    let out_dir = dir.path().join("out");
    std::fs::create_dir(&out_dir).unwrap();
    let out = out_dir.join(format!("aln.{ext}"));
    let res = Command::new(env!("CARGO_BIN_EXE_sweepga"))
        .args(["--aligner", aligner, "-t", "2", "--output-file"])
        .arg(&out)
        .arg(&target)
        .arg(&query)
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "sweepga {aligner}: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let paf = if ext == "paf" {
        std::fs::read_to_string(&out).unwrap()
    } else {
        let res = Command::new(env!("CARGO_BIN_EXE_sweepga"))
            .arg(&out)
            .arg("--paf")
            .output()
            .unwrap();
        assert!(
            res.status.success(),
            "{}",
            String::from_utf8_lossy(&res.stderr)
        );
        String::from_utf8(res.stdout).unwrap()
    };
    let (t, q) = (names(&target), names(&query));
    assert!(paf.lines().count() > 0, "{aligner} {ext}: no alignments");
    for line in paf.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        assert!(
            q.contains(f[0]) && t.contains(f[5]),
            "{aligner} {ext}: not a query x target record: {line}"
        );
    }
    // Inputs aligned in place: no file but wfmash's .fai left next to them or the output
    assert_eq!(
        [files(&dir.path().join("t")), files(&dir.path().join("q"))],
        inputs
    );
    assert_eq!(files(&out_dir), vec![out.clone()]);
}

#[test]
fn fastga_target_query_paf() {
    check("fastga", "paf");
}

#[test]
fn fastga_target_query_1aln() {
    check("fastga", "1aln");
}

#[test]
fn wfmash_target_query_paf() {
    check("wfmash", "paf");
}

#[test]
fn wfmash_target_query_1aln() {
    check("wfmash", "1aln");
}

#[test]
fn target_query_rejects_batching() {
    let dir = tempfile::tempdir().unwrap();
    let base = generate_base_sequence(5_000, 5);
    let fa = |name: &str| {
        let p = dir.path().join(format!("{name}.fa"));
        std::fs::write(&p, format!(">{name}#1#chr\n{base}\n")).unwrap();
        p
    };
    let (target, query) = (fa("T"), fa("Q"));
    for flag in [&["--all-pairs"][..], &["--batch-size", "1"]] {
        let res = Command::new(env!("CARGO_BIN_EXE_sweepga"))
            .args(flag)
            .arg(&target)
            .arg(&query)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&res.stderr);
        assert!(!res.status.success(), "{flag:?} accepted");
        assert!(
            err.contains("not with a target and a query FASTA"),
            "{flag:?}: {err}"
        );
    }
}
