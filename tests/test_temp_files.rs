//! Temp files stay in --temp-dir and are removed: FastGA indexes a FASTA in a
//! per-run directory (nothing next to the input, concurrent runs on the same
//! input agree), and wfmash's .fai of a joined FASTA goes with it.
use std::path::{Path, PathBuf};
use std::process::Command;

#[path = "synthetic_genomes.rs"]
mod synthetic_genomes;
use synthetic_genomes::{generate_base_sequence, mutate_sequence};

fn ls(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

/// One FASTA per sample in `dir/in`, and an empty `dir/tmp`.
fn inputs(dir: &Path, samples: &[&str]) -> Vec<PathBuf> {
    let base = generate_base_sequence(30_000, 5);
    std::fs::create_dir_all(dir.join("in")).unwrap();
    std::fs::create_dir_all(dir.join("tmp")).unwrap();
    samples
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let p = dir.join("in").join(format!("{s}.fa"));
            let seq = mutate_sequence(&base, 300, i as u64 + 1);
            std::fs::write(&p, format!(">{s}#1#chr1\n{seq}\n")).unwrap();
            p
        })
        .collect()
}

fn sweepga(dir: &Path, aligner: &str, fastas: &[PathBuf], out: &str) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_sweepga"));
    cmd.args(["--aligner", aligner, "-t", "2", "--temp-dir"])
        .arg(dir.join("tmp"))
        .arg("--output-file")
        .arg(dir.join(out))
        .args(fastas);
    cmd
}

#[test]
fn fastga_indexes_in_temp_dir_and_concurrent_runs_agree() {
    let dir = tempfile::tempdir().unwrap();
    let fastas = inputs(dir.path(), &["A", "B", "C"]);
    let joined = dir.path().join("in").join("all.fa");
    let all: String = fastas
        .iter()
        .map(|f| std::fs::read_to_string(f).unwrap())
        .collect();
    std::fs::write(&joined, all).unwrap();
    let runs: Vec<_> = ["1.paf", "2.paf"]
        .iter()
        .map(|out| {
            sweepga(dir.path(), "fastga", std::slice::from_ref(&joined), out)
                .spawn()
                .unwrap()
        })
        .collect();
    for run in runs {
        assert!(run.wait_with_output().unwrap().status.success());
    }
    let paf = |f: &str| std::fs::read_to_string(dir.path().join(f)).unwrap();
    assert!(paf("1.paf").lines().count() > 0, "no alignments");
    assert_eq!(paf("1.paf"), paf("2.paf"), "concurrent runs differ");
    // sweepga's own all.fa.fai (sequence lengths) is the only file added next to the input
    assert_eq!(
        ls(&dir.path().join("in")),
        ["A.fa", "B.fa", "C.fa", "all.fa", "all.fa.fai"]
    );
    assert_eq!(ls(&dir.path().join("tmp")), Vec::<String>::new());
}

#[test]
fn wfmash_joined_fasta_and_fai_removed() {
    let dir = tempfile::tempdir().unwrap();
    let fastas = inputs(dir.path(), &["A", "B", "C"]);
    let res = sweepga(dir.path(), "wfmash", &fastas, "out.paf")
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "{}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert_eq!(ls(&dir.path().join("tmp")), Vec::<String>::new());
}
