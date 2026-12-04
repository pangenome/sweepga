//! FastGA file-pair alignment: each file is indexed once, only the listed pairs are aligned,
//! the output matches aligning each pair on its own, and the indices are removed afterwards.
use std::collections::BTreeSet;
use std::path::PathBuf;
use sweepga::aligner::Aligner;
use sweepga::fastga_integration::FastGAIntegration;

#[path = "synthetic_genomes.rs"]
mod synthetic_genomes;
use synthetic_genomes::{generate_base_sequence, mutate_sequence};

fn name_pairs(paf: &str) -> BTreeSet<(String, String)> {
    paf.lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), f[5].to_string())
        })
        .collect()
}

fn sorted_lines(paf: &str) -> Vec<&str> {
    let mut v: Vec<&str> = paf.lines().collect();
    v.sort_unstable();
    v
}

#[test]
fn fastga_file_pairs_align_only_listed_pairs() {
    let dir = tempfile::tempdir().unwrap();
    let base = generate_base_sequence(20_000, 11);
    let fa = |name: &str, seqs: &[(&str, u64)]| {
        let p = dir.path().join(name);
        let body: String = seqs
            .iter()
            .map(|(id, seed)| format!(">{id}\n{}\n", mutate_sequence(&base, 200, *seed)))
            .collect();
        std::fs::write(&p, body).unwrap();
        p
    };
    let a = fa("a.fa", &[("a#1#x", 1)]);
    let b = fa("b.fa", &[("b#1#x", 2)]);
    let c = fa("c.fa", &[("c#1#x", 3), ("c#1#y", 4)]);
    let pairs: Vec<(PathBuf, PathBuf)> = vec![(a.clone(), b.clone()), (c.clone(), c.clone())];

    let fastga = FastGAIntegration::new(10, 2, 100, None);
    let paf = std::fs::read_to_string(fastga.align_file_pairs_to_temp_paf(&pairs).unwrap().path())
        .unwrap();

    let seen = name_pairs(&paf);
    let allowed: BTreeSet<(String, String)> = [
        ("a#1#x", "b#1#x"),
        ("c#1#x", "c#1#y"),
        ("c#1#y", "c#1#x"),
        ("c#1#x", "c#1#x"),
        ("c#1#y", "c#1#y"),
    ]
    .iter()
    .map(|(q, t)| (q.to_string(), t.to_string()))
    .collect();
    assert!(seen.is_subset(&allowed), "unexpected pairs: {seen:?}");
    assert!(seen.contains(&("a#1#x".into(), "b#1#x".into())), "{seen:?}");
    assert!(seen.iter().any(|(q, _)| q.starts_with("c#")), "{seen:?}");

    // Same records as aligning each pair on its own.
    let mut separate = String::new();
    for (q, t) in &pairs {
        separate +=
            &std::fs::read_to_string(fastga.align_to_temp_paf(q, t).unwrap().path()).unwrap();
    }
    assert_eq!(sorted_lines(&paf), sorted_lines(&separate));

    let alns = fastga.align_file_pairs_to_temp_1aln(&pairs).unwrap();
    assert_eq!(alns.len(), 2);
    assert!(alns.iter().all(|f| f.path().metadata().unwrap().len() > 0));

    let left: Vec<String> = std::fs::read_dir(dir.path())
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.ends_with(".1gdb") || n.ends_with(".gix") || n.contains(".ktab"))
        .collect();
    assert!(left.is_empty(), "indices left behind: {left:?}");
}
