//! Aligner trait for pluggable alignment backends.

use anyhow::{Context, Result};
use std::io::Write;
use std::path::{Path, PathBuf};
use tempfile::NamedTempFile;

/// Trait for alignment backends (FastGA, wfmash, etc.)
#[allow(dead_code)]
pub trait Aligner: Send + Sync {
    /// Run alignment and write output to a temporary PAF file.
    fn align_to_temp_paf(&self, queries: &Path, targets: &Path) -> Result<NamedTempFile>;

    /// Run alignment and return PAF bytes directly (no temp file).
    fn align_direct_paf(&self, queries: &Path, targets: &Path) -> Result<Vec<u8>>;

    /// Run alignment and return .1aln output (FastGA only).
    fn align_to_temp_1aln(&self, _queries: &Path, _targets: &Path) -> Result<NamedTempFile> {
        anyhow::bail!("This aligner does not support .1aln output")
    }

    /// Align each (query, target) file pair and concatenate the PAF, in pair order.
    fn align_file_pairs_to_temp_paf(&self, pairs: &[(PathBuf, PathBuf)]) -> Result<NamedTempFile> {
        let mut out = NamedTempFile::new().context("Failed to create temporary PAF file")?;
        for (queries, targets) in pairs {
            let paf = self.align_to_temp_paf(queries, targets).with_context(|| {
                format!(
                    "Alignment failed for {} vs {}",
                    queries.display(),
                    targets.display()
                )
            })?;
            std::io::copy(&mut std::fs::File::open(paf.path())?, &mut out)?;
        }
        out.flush()?;
        Ok(out)
    }

    /// Align each (query, target) file pair to its own .1aln (FastGA only), in pair order.
    fn align_file_pairs_to_temp_1aln(
        &self,
        pairs: &[(PathBuf, PathBuf)],
    ) -> Result<Vec<NamedTempFile>> {
        pairs
            .iter()
            .map(|(queries, targets)| {
                self.align_to_temp_1aln(queries, targets).with_context(|| {
                    format!(
                        "Alignment failed for {} vs {}",
                        queries.display(),
                        targets.display()
                    )
                })
            })
            .collect()
    }

    /// Name of this aligner backend.
    fn name(&self) -> &str;
}
