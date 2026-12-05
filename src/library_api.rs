//! High-level alignment API consumed by external crates (impg). Runs the
//! alignment pipeline of [`crate::align_pipeline`] on in-memory named
//! sequences.
//!
//! Public surface:
//! - [`SweepgaAlignConfig`] — aligner, pair selection and filter settings.
//! - [`align_files`] — align FASTA files, write PAF, .1aln or TPA.
//! - [`sweepga_align`] — align in-memory sequences, filtered PAF out.
//! - [`filter_settings_from_align_cfg`] — the filter settings of a config.
//! - [`create_aligner_adaptive`] — factory for the boxed `Aligner` trait
//!   object; picks FastGA or wfmash based on the `aligner_name` string.

use anyhow::Result;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::align_pipeline::{AlignFormat, AlignJob, AlignerSettings, FilterSettings};
use crate::aligner::Aligner;
use crate::fastga_integration::FastGAIntegration;
use crate::knn_graph::SparsificationStrategy;
use crate::paf_filter::FilterMode;
use crate::wfmash_integration::WfmashIntegration;

/// Parse a filter mode like `"1:1"`, `"many:many"`, `"5:3"` into
/// `(FilterMode, max_per_query, max_per_target)`.
pub fn parse_filter_mode(s: &str) -> Result<(FilterMode, Option<usize>, Option<usize>)> {
    crate::align_pipeline::parse_filter_mode(s)
}

/// Construct a boxed aligner (FastGA or wfmash) with adaptive-by-avg-seq-len
/// parameters suitable for short-sequence workflows (pangenome excerpts).
#[allow(clippy::too_many_arguments)]
pub fn create_aligner_adaptive(
    aligner_name: &str,
    kmer_frequency: usize,
    num_threads: usize,
    min_aln_length: u64,
    map_pct_identity: Option<String>,
    temp_dir: Option<String>,
    segment_length: Option<u64>,
    avg_seq_len: Option<u64>,
    sparsify: Option<f64>,
    num_mappings: Option<usize>,
    pairs_file: Option<PathBuf>,
) -> Result<Box<dyn Aligner>> {
    match aligner_name {
        "wfmash" => {
            let block_len = if min_aln_length > 0 {
                Some(min_aln_length)
            } else {
                None
            };
            let wfmash = WfmashIntegration::adaptive(
                num_threads,
                block_len,
                map_pct_identity,
                temp_dir,
                segment_length,
                avg_seq_len,
                sparsify,
                num_mappings,
                pairs_file,
            )
            .map_err(|e| anyhow::anyhow!("Failed to create wfmash aligner: {e}"))?;
            Ok(Box::new(wfmash))
        }
        "fastga" => Ok(Box::new(FastGAIntegration::new(
            kmer_frequency,
            num_threads,
            min_aln_length,
            temp_dir,
        ))),
        other => anyhow::bail!(
            "Unknown aligner: {other}. Valid options: wfmash, fastga"
        ),
    }
}

/// Configuration for in-memory sweepga alignment.
pub struct SweepgaAlignConfig {
    /// Number of threads for alignment.
    pub num_threads: usize,
    /// K-mer frequency for FastGA (pre-resolved via
    /// `pansn::resolve_fastga_frequency`).
    pub kmer_frequency: usize,
    /// Minimum alignment length.
    pub min_aln_length: u64,
    /// Skip filtering entirely.
    pub no_filter: bool,
    /// Filter: n:m-best mappings.
    pub num_mappings: String,
    /// Filter: scaffold jump distance.
    pub scaffold_jump: u64,
    /// Filter: minimum scaffold chain length.
    pub scaffold_mass: u64,
    /// Filter: scaffold filter mode.
    pub scaffold_filter: String,
    /// Filter: max overlap ratio.
    pub overlap: f64,
    /// Filter: minimum identity fraction (0..=1).
    pub min_identity: f64,
    /// Filter: max scaffold deviation.
    pub scaffold_dist: u64,
    /// Filter: minimum mapping length.
    pub min_map_length: u64,
    /// Optional temp directory.
    pub temp_dir: Option<String>,
    /// Unified sparsification strategy (pair selection + mapping density).
    pub sparsify: SparsificationStrategy,
    /// Mash distance parameters for sparsification sketching.
    pub mash_params: crate::knn_graph::MashParams,
    /// Aligner backend: `"wfmash"` or `"fastga"`.
    pub aligner: String,
    /// Minimum mapping identity for wfmash (e.g. `"70"`). `None` = wfmash auto-estimates.
    pub map_pct_identity: Option<String>,
    /// Batch alignment: max resource usage per batch (e.g. `"2G"`).
    pub batch_bytes: Option<String>,
    /// wfmash -n. `None` = wfmash default.
    pub wfmash_num_mappings: Option<usize>,
}

impl Default for SweepgaAlignConfig {
    fn default() -> Self {
        SweepgaAlignConfig {
            num_threads: 4,
            kmer_frequency: 10,
            min_aln_length: 0,
            no_filter: false,
            num_mappings: "many:many".to_string(),
            scaffold_jump: 50_000,
            scaffold_mass: 10_000,
            scaffold_filter: "many:many".to_string(),
            overlap: 0.95,
            min_identity: 0.0,
            scaffold_dist: 0,
            min_map_length: 0,
            temp_dir: None,
            sparsify: SparsificationStrategy::None,
            mash_params: crate::knn_graph::MashParams::default(),
            aligner: "wfmash".to_string(),
            map_pct_identity: None,
            batch_bytes: None,
            wfmash_num_mappings: None,
        }
    }
}

/// The filter settings of `cfg`: impg's filter, scaffold lengths clamped
/// to the average sequence length.
pub fn filter_settings_from_align_cfg(cfg: &SweepgaAlignConfig) -> FilterSettings {
    FilterSettings {
        num_mappings: cfg.num_mappings.clone(),
        scaffold_filter: cfg.scaffold_filter.clone(),
        overlap: cfg.overlap,
        min_identity: cfg.min_identity,
        min_scaffold_identity: cfg.min_identity,
        scaffold_jump: cfg.scaffold_jump,
        scaffold_mass: cfg.scaffold_mass,
        scaffold_dist: cfg.scaffold_dist,
        min_block_length: cfg.min_map_length,
        adaptive_scaffolds: true,
        ..FilterSettings::default()
    }
}

/// The aligner settings of `cfg`.
pub fn aligner_settings_from_align_cfg(cfg: &SweepgaAlignConfig) -> AlignerSettings {
    AlignerSettings {
        aligner: cfg.aligner.clone(),
        kmer_frequency: cfg.kmer_frequency,
        num_threads: cfg.num_threads,
        min_aln_length: cfg.min_aln_length,
        map_pct_identity: cfg.map_pct_identity.clone(),
        temp_dir: cfg.temp_dir.clone(),
        batch_bytes: cfg.batch_bytes.clone(),
        batch_size: None,
        max_disk: None,
        zstd_level: None,
        wfmash_num_mappings: cfg.wfmash_num_mappings,
    }
}

/// Align FASTA files with the alignment pipeline: pair selection, alignment,
/// the filter (unless `no_filter`) and the `format` writer to `output`.
/// `raw_paf` also receives the unfiltered alignments as PAF.
pub fn align_files(
    fastas: &[PathBuf],
    config: &SweepgaAlignConfig,
    format: AlignFormat,
    output: &Path,
    raw_paf: Option<&Path>,
) -> Result<crate::align_pipeline::JobReport> {
    crate::align_pipeline::run(&AlignJob {
        fastas,
        aligner: aligner_settings_from_align_cfg(config),
        sparsify: config.sparsify.clone(),
        mash_params: config.mash_params.clone(),
        filter: (!config.no_filter).then(|| filter_settings_from_align_cfg(config)),
        format,
        output,
        raw_paf,
    })
}

/// Align in-memory named sequences with the alignment pipeline and return
/// the (filtered, unless `no_filter`) alignments as a PAF temp file.
pub fn sweepga_align(
    sequences: &[(String, &[u8])],
    config: &SweepgaAlignConfig,
) -> Result<tempfile::NamedTempFile> {
    let dir = config
        .temp_dir
        .clone()
        .map(PathBuf::from)
        .unwrap_or_else(std::env::temp_dir);
    let fasta_dir = tempfile::Builder::new()
        .prefix("sweepga-align-")
        .tempdir_in(&dir)?;
    let fasta = fasta_dir.path().join("sequences.fa");
    {
        let mut w = BufWriter::new(std::fs::File::create(&fasta)?);
        for (name, seq) in sequences {
            writeln!(w, ">{name}")?;
            w.write_all(seq)?;
            writeln!(w)?;
        }
        w.flush()?;
    }
    let output = tempfile::Builder::new()
        .suffix(".paf")
        .tempfile_in(&dir)?;
    align_files(&[fasta], config, AlignFormat::Paf, output.path(), None)?;
    Ok(output)
}
