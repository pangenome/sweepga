//! Filtering of PAF and .1aln files with one metadata definition.
//!
//! A .1aln is read through the PAF lines `ALNtoPAF -x` writes for it, so a
//! .1aln and its PAF give the same filter decisions; kept .1aln records are
//! copied unchanged, trace points included. The filter and writer are the
//! ones of [`crate::align_pipeline`].

use anyhow::{Context, Result};
use std::collections::HashMap;
use std::path::Path;

use crate::align_pipeline::{AlignFormat, AlignmentFilter, RawAlignments};
use crate::paf_filter::{FilterConfig, PafFilter, RecordMeta};

/// Filter metadata of a .1aln (from its `ALNtoPAF -x` lines) and its
/// sequence name -> id map.
pub fn extract_1aln_metadata<P: AsRef<Path>>(
    path: P,
) -> Result<(Vec<RecordMeta>, HashMap<String, i64>)> {
    let raw = RawAlignments::from_file(path.as_ref(), AlignFormat::OneAln)?;
    let filter = PafFilter::new(crate::paf_filter::default_filter_config());
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let (metadata, _) = crate::align_pipeline::read_metadata(&raw, &filter, threads)?;
    let path_str = path.as_ref().to_str().context("Invalid path")?;
    let mut reader = fastga_rs::AlnReader::open(path_str).context("Failed to open .1aln file")?;
    let name_to_id = reader
        .get_all_seq_names()
        .into_iter()
        .map(|(id, name)| (name, id))
        .collect();
    Ok((metadata, name_to_id))
}

/// Write the records of `input_path` whose rank is in `kept` to a new .1aln,
/// unchanged, with the GDB skeleton of the input.
pub fn write_1aln_filtered<P1: AsRef<Path>, P2: AsRef<Path>>(
    input_path: P1,
    output_path: P2,
    kept: &HashMap<usize, RecordMeta>,
) -> Result<()> {
    let path_str = input_path.as_ref().to_str().context("Invalid path")?;
    let mut writer = fastga_rs::AlnWriter::create_with_gdb(
        output_path.as_ref(),
        input_path.as_ref(),
        true, // binary
    )?;
    let written = writer.copy_alignments_from(path_str, |rank| kept.contains_key(&rank))?;
    anyhow::ensure!(
        written == kept.len(),
        "wrote {written} .1aln records, expected {}",
        kept.len()
    );
    writer.finalize();
    Ok(())
}

/// Filter a PAF or .1aln file with `config`.
pub fn filter_file<P1: AsRef<Path>, P2: AsRef<Path>>(
    input_path: P1,
    output_path: P2,
    config: &FilterConfig,
    force_paf_output: bool,
    keep_self: bool,
) -> Result<()> {
    let filter = PafFilter::new(config.clone()).with_keep_self(keep_self);
    filter_file_with(input_path, output_path, &filter, force_paf_output)
}

/// Filter a PAF or .1aln file with a filter built by the caller. The output
/// has the input's format, or PAF with `force_paf_output` or a .paf output path.
pub fn filter_file_with<P1: AsRef<Path>, P2: AsRef<Path>>(
    input_path: P1,
    output_path: P2,
    filter: &PafFilter,
    force_paf_output: bool,
) -> Result<()> {
    let input = input_path.as_ref();
    let format = detect_format(input)?;
    let output = output_path.as_ref();
    let out_format = if force_paf_output || output.to_string_lossy().ends_with(".paf") {
        AlignFormat::Paf
    } else {
        format
    };
    let raw = RawAlignments::from_file(input, format)?;
    let filter = AlignmentFilter {
        filter: filter.clone(),
        tree: None,
    };
    // One ALNtoPAF thread: each thread opens its own temp files, and a thread
    // per core can pass the open-file limit on large machines.
    crate::align_pipeline::filter_and_write(&raw, Some(&filter), out_format, output, 1)?;
    Ok(())
}

/// PAF or .1aln, from the file content (.1aln files start with "1 ").
pub fn detect_format(path: &Path) -> Result<AlignFormat> {
    use std::io::Read;
    let mut header = [0u8; 2];
    let n = std::fs::File::open(path)
        .with_context(|| format!("cannot open {}", path.display()))?
        .read(&mut header)?;
    Ok(if n == 2 && header == *b"1 " {
        AlignFormat::OneAln
    } else {
        AlignFormat::Paf
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::paf_filter::{FilterMode, ScoringFunction};

    #[test]
    fn test_unified_1aln_filtering() {
        // Skip test if test_output.1aln doesn't exist
        if !std::path::Path::new("test_output.1aln").exists() {
            // log::info!("Skipping test - test_output.1aln not found");
            return;
        }

        let config = FilterConfig {
            chain_gap: 0,
            min_block_length: 0,
            mapping_filter_mode: FilterMode::OneToOne,
            mapping_max_per_query: Some(1),
            mapping_max_per_target: Some(1),
            plane_sweep_secondaries: 0,
            scaffold_filter_mode: FilterMode::ManyToMany,
            scaffold_max_per_query: None,
            scaffold_max_per_target: None,
            overlap_threshold: 0.95,
            sparsity: 1.0,
            no_merge: true,
            scaffold_gap: 0,
            min_scaffold_length: 0,
            scaffold_overlap_threshold: 0.95,
            scaffold_max_deviation: 0,
            prefix_delimiter: '#',
            skip_prefix: false,
            scoring_function: ScoringFunction::LogLengthIdentity,
            min_identity: 0.0,
            min_scaffold_identity: 0.0,
        };

        filter_file(
            "test_output.1aln",
            "test_filtered_result.1aln",
            &config,
            false,
            false, // keep_self
        )
        .unwrap();

        // Verify output exists
        assert!(std::path::Path::new("test_filtered_result.1aln").exists());

        // log::info!("✓ Test passed - filtered output created successfully");

        // Clean up
        let _ = std::fs::remove_file("test_filtered_result.1aln");
    }
}
