use std::io::Write;
use sweepga::paf_filter::{FilterConfig, FilterMode, PafFilter, ScoringFunction};
use tempfile::NamedTempFile;

#[test]
fn test_inversion_rescue_keeps_only_in_place_reverse() {
    // Two forward anchors, an inversion between them on the diagonal, a reverse copy 4.5 kb off it
    let mut paf = NamedTempFile::new().unwrap();
    for (qs, qe, strand, ts, te) in [
        (0, 10000, '+', 0, 10000),
        (12000, 22000, '+', 12000, 22000),
        (10000, 12000, '-', 10000, 12000),
        (22500, 23500, '-', 27000, 28000),
    ] {
        let len = qe - qs;
        writeln!(
            paf,
            "q\t50000\t{qs}\t{qe}\t{strand}\tt\t50000\t{ts}\t{te}\t{len}\t{len}\t60"
        )
        .unwrap();
    }
    paf.flush().unwrap();

    let config = FilterConfig {
        chain_gap: 0,
        min_block_length: 0,
        mapping_filter_mode: FilterMode::ManyToMany,
        mapping_max_per_query: None,
        mapping_max_per_target: None,
        plane_sweep_secondaries: 0,
        scaffold_filter_mode: FilterMode::ManyToMany,
        scaffold_max_per_query: None,
        scaffold_max_per_target: None,
        overlap_threshold: 0.0,
        sparsity: 1.0,
        no_merge: false,
        scaffold_gap: 10_000,
        min_scaffold_length: 5_000,
        scaffold_overlap_threshold: 0.0,
        scaffold_max_deviation: 0,
        prefix_delimiter: '#',
        skip_prefix: false,
        scoring_function: ScoringFunction::LogLengthIdentity,
        min_identity: 0.0,
        min_scaffold_identity: 0.0,
    };
    let out = NamedTempFile::new().unwrap();
    PafFilter::new(config)
        .filter_paf(paf.path(), out.path())
        .unwrap();

    let kept: Vec<String> = std::fs::read_to_string(out.path())
        .unwrap()
        .lines()
        .map(|l| l.split('\t').take(5).collect::<Vec<_>>().join(" "))
        .collect();
    assert!(
        kept.contains(&"q 50000 10000 12000 -".to_string()),
        "{kept:?}"
    );
    assert!(
        !kept.iter().any(|l| l.starts_with("q 50000 22500")),
        "{kept:?}"
    );
    assert_eq!(kept.len(), 3, "{kept:?}");
}
