//! One alignment pipeline for every output format: pair selection,
//! alignment, one filter step, one writer.
//!
//! FastGA writes .1aln and wfmash writes PAF. The filter runs once, on the
//! records of that native format, and every output format is written from the
//! filtered native records, so PAF, .1aln and TPA outputs hold the same
//! alignments. Filter metadata has one definition for both native formats: a
//! .1aln is read through the PAF lines `ALNtoPAF -x` writes for it, the same
//! lines its PAF output holds. A new output format needs one arm in
//! [`write_format`].

use anyhow::{bail, ensure, Context, Result};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::Instant;

use crate::knn_graph::{MashParams, SparsificationStrategy};
use crate::paf_filter::{
    annotate_paf_line, FilterConfig, FilterMode, GenomeGrouping, PafFilter, RecordMeta,
    ScoringFunction,
};

/// Alignment file format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlignFormat {
    Paf,
    OneAln,
    Tpa,
}

impl AlignFormat {
    /// Parse `paf`, `1aln` or `tpa`.
    pub fn parse(s: &str) -> Result<Self> {
        match s.to_lowercase().as_str() {
            "paf" => Ok(Self::Paf),
            "1aln" | "onealn" => Ok(Self::OneAln),
            "tpa" => Ok(Self::Tpa),
            other => bail!("unknown alignment format '{other}': use paf, 1aln or tpa"),
        }
    }

    /// The format named by a file extension (.paf, .1aln, .tpa).
    pub fn from_path(path: &Path) -> Option<Self> {
        match path.extension()?.to_str()? {
            "paf" => Some(Self::Paf),
            "1aln" => Some(Self::OneAln),
            "tpa" => Some(Self::Tpa),
            _ => None,
        }
    }

    pub fn extension(self) -> &'static str {
        match self {
            Self::Paf => "paf",
            Self::OneAln => "1aln",
            Self::Tpa => "tpa",
        }
    }
}

impl std::fmt::Display for AlignFormat {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.extension())
    }
}

/// Alignments in the format their aligner (or input file) has: PAF or .1aln.
pub struct RawAlignments {
    pub format: AlignFormat,
    pub path: PathBuf,
    /// Directory FastGA tools run in, so relative source references in a .1aln resolve.
    workdir: PathBuf,
    /// Files removed when the alignments are dropped.
    temps: Vec<tempfile::TempPath>,
    /// FASTA file(s) with the sequences of the alignments, when known.
    pub sources: Vec<PathBuf>,
}

impl RawAlignments {
    /// Alignments in an existing file. The file is kept; a compressed PAF
    /// (.gz, .bgz) is decompressed to a temp file.
    pub fn from_file(path: &Path, format: AlignFormat) -> Result<Self> {
        ensure!(
            format != AlignFormat::Tpa,
            "TPA is an output format only; give PAF or .1aln alignments as input"
        );
        let path = std::fs::canonicalize(path)
            .with_context(|| format!("alignment file {} not found", path.display()))?;
        if format == AlignFormat::Paf
            && matches!(
                path.extension().and_then(|e| e.to_str()),
                Some("gz" | "bgz")
            )
        {
            let plain = tempfile::Builder::new()
                .prefix(".sweepga-input-")
                .suffix(".paf")
                .tempfile()?;
            let mut w = BufWriter::new(plain.as_file());
            std::io::copy(&mut crate::paf::open_paf_input(&path)?, &mut w)?;
            w.flush()?;
            drop(w);
            log::info!(
                "[sweepga::pipeline] decompressed {} to {}",
                path.display(),
                plain.path().display()
            );
            return Ok(Self::from_temp(format, plain.into_temp_path()));
        }
        let workdir = parent_dir(&path);
        Ok(Self {
            format,
            path,
            workdir,
            temps: Vec::new(),
            sources: Vec::new(),
        })
    }

    /// Alignments in a temp file, removed when the alignments are dropped.
    pub fn from_temp(format: AlignFormat, path: tempfile::TempPath) -> Self {
        let workdir = parent_dir(&path);
        Self::temp(format, path, workdir)
    }

    fn temp(format: AlignFormat, path: tempfile::TempPath, workdir: PathBuf) -> Self {
        Self {
            format,
            path: path.to_path_buf(),
            workdir,
            temps: vec![path],
            sources: Vec::new(),
        }
    }

    /// Keep `path` until the alignments are dropped (e.g. the FASTA they refer to).
    pub fn keep(&mut self, path: tempfile::TempPath) {
        self.temps.push(path);
    }

    /// Number of records.
    pub fn count(&self) -> Result<usize> {
        count_records(self.format, &self.path)
    }
}

fn parent_dir(path: &Path) -> PathBuf {
    match path.parent() {
        Some(p) if !p.as_os_str().is_empty() => p.to_path_buf(),
        _ => PathBuf::from("."),
    }
}

/// Copy `src` to a new file `dst` with default permissions (temp files are 0600).
fn copy_file(src: &Path, dst: &Path) -> Result<()> {
    let mut out =
        std::fs::File::create(dst).with_context(|| format!("cannot create {}", dst.display()))?;
    std::io::copy(&mut std::fs::File::open(src)?, &mut out)
        .with_context(|| format!("cannot copy {} to {}", src.display(), dst.display()))?;
    Ok(())
}

/// Number of records of a PAF (lines with 11+ fields) or .1aln (A records).
pub fn count_records(format: AlignFormat, path: &Path) -> Result<usize> {
    match format {
        AlignFormat::Paf => {
            let mut n = 0;
            for line in crate::paf::open_paf_input(path)?.lines() {
                if line?.split('\t').count() >= 11 {
                    n += 1;
                }
            }
            Ok(n)
        }
        // The header count is missing (-1) in FastGA's own output: count A lines
        AlignFormat::OneAln => Ok(chain_of_records(path)?.0.len()),
        AlignFormat::Tpa => bail!("counting TPA records is not supported"),
    }
}

/// Aligner parameters.
#[derive(Clone, Debug)]
pub struct AlignerSettings {
    /// `fastga` or `wfmash`.
    pub aligner: String,
    /// FastGA k-mer frequency cutoff (-f); `None` = haplotypes x `kmer_frequency_multiplier`.
    pub kmer_frequency: Option<usize>,
    pub kmer_frequency_multiplier: usize,
    /// FastGA -H: seeds per target haplotype.
    pub fastga_haplotype_seeds: bool,
    pub num_threads: usize,
    /// Minimum alignment length (FastGA -l, wfmash -l); 0 = aligner default.
    pub min_aln_length: u64,
    /// wfmash -p.
    pub map_pct_identity: Option<String>,
    pub temp_dir: Option<String>,
    /// Batch the alignment by this much sequence per batch (e.g. "2G").
    pub batch_bytes: Option<String>,
    /// Batch the alignment by this many genomes per batch.
    pub batch_size: Option<usize>,
    /// Batch the alignment to keep temp files under this many bytes.
    pub max_disk: Option<u64>,
    /// wfmash -n.
    pub wfmash_num_mappings: WfmashMappings,
}

/// wfmash -n, the mappings kept per query segment and target.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WfmashMappings {
    /// wfmash's default (1).
    Default,
    Fixed(usize),
}

impl WfmashMappings {
    /// -n for the filter's n:m-best `num_mappings`: the larger side when both
    /// sides are bounded, else wfmash's default.
    pub fn from_filter(num_mappings: &str) -> Result<Self> {
        let (_, q, t) = parse_filter_mode(num_mappings).context("--num-mappings")?;
        Ok(match (q, t) {
            (Some(q), Some(t)) => Self::Fixed(q.max(t)),
            _ => Self::Default,
        })
    }

    fn resolve(self) -> Option<usize> {
        match self {
            Self::Default => None,
            Self::Fixed(n) => Some(n),
        }
    }
}

/// The settings of sweepga's filter. One struct for every caller, so a
/// parameter reaches the filter the same way from every command.
#[derive(Clone, Debug)]
pub struct FilterSettings {
    /// n:m-best mappings per genome pair (plane sweep).
    pub num_mappings: String,
    /// n:m-best scaffolds per genome pair.
    pub scaffold_filter: String,
    /// Maximum overlap ratio of the plane sweep.
    pub overlap: f64,
    pub scoring: ScoringFunction,
    /// Minimum mapping identity (0..=1).
    pub min_identity: f64,
    /// Minimum scaffold identity (0..=1).
    pub min_scaffold_identity: f64,
    /// Maximum gap between mappings of a scaffold.
    pub scaffold_jump: u64,
    /// Minimum scaffold length.
    pub scaffold_mass: u64,
    pub scaffold_overlap: f64,
    /// Maximum distance of a rescued mapping from its scaffold.
    pub scaffold_dist: u64,
    /// Minimum mapping block length.
    pub min_block_length: u64,
    /// Clamp scaffold jump and mass to the average sequence length.
    pub adaptive_scaffolds: bool,
    pub keep_self: bool,
    pub scaffolds_only: bool,
    pub grouping: GenomeGrouping,
    /// Sequence name -> genome key, for genomes without PanSN names.
    pub genome_assignment: Option<HashMap<String, String>>,
    /// tree:<near>:<far>:<random> genome-pair sparsification, applied first.
    pub tree: Option<(usize, usize, f64)>,
}

impl Default for FilterSettings {
    fn default() -> Self {
        Self {
            num_mappings: "many:many".to_string(),
            scaffold_filter: "many:many".to_string(),
            overlap: 0.95,
            scoring: ScoringFunction::LogLengthIdentity,
            min_identity: 0.0,
            min_scaffold_identity: 0.0,
            scaffold_jump: 50_000,
            scaffold_mass: 10_000,
            scaffold_overlap: 0.5,
            scaffold_dist: 0,
            min_block_length: 0,
            adaptive_scaffolds: true,
            keep_self: false,
            scaffolds_only: false,
            grouping: GenomeGrouping::default(),
            genome_assignment: None,
            tree: None,
        }
    }
}

/// Parse an n:m filter mode (`1:1`, `1:many`, `many:many`, `3:2`, `5`).
pub fn parse_filter_mode(mode: &str) -> Result<(FilterMode, Option<usize>, Option<usize>)> {
    let side = |s: &str| -> Result<Option<usize>> {
        match s {
            "many" | "n" | "∞" | "infinity" | "-1" => Ok(None),
            n => match n.parse::<usize>() {
                Ok(0) | Err(_) => bail!(
                    "invalid filter mode '{mode}': use 1:1, 1:many, many:many or N:M with N, M > 0"
                ),
                Ok(v) => Ok(Some(v)),
            },
        }
    };
    let lower = mode.to_lowercase();
    let (q, t) = match lower.split_once(':') {
        Some((q, t)) => (side(q)?, side(t)?),
        None if matches!(lower.as_str(), "many" | "∞" | "infinity" | "-1") => (None, None),
        None => (side(&lower)?, None),
    };
    let filter_mode = match (q, t) {
        (Some(1), Some(1)) => FilterMode::OneToOne,
        (Some(1), None) => FilterMode::OneToMany,
        _ => FilterMode::ManyToMany,
    };
    Ok((filter_mode, q, t))
}

/// The filter step: optional tree sparsification of genome pairs, then
/// sweepga's plane sweep and scaffold filter.
pub struct AlignmentFilter {
    pub filter: PafFilter,
    pub tree: Option<(usize, usize, f64)>,
}

impl FilterSettings {
    /// Build the filter. With `adaptive_scaffolds`, scaffold jump and mass
    /// are clamped to `avg_seq_len` (when known).
    pub fn build(&self, avg_seq_len: Option<u64>) -> Result<AlignmentFilter> {
        let (mapping_mode, mapping_q, mapping_t) =
            parse_filter_mode(&self.num_mappings).context("--num-mappings")?;
        let (scaffold_mode, scaffold_q, scaffold_t) =
            parse_filter_mode(&self.scaffold_filter).context("--scaffold-filter")?;
        let (jump, mass) = crate::pansn::clamp_scaffold_params(
            self.scaffold_jump,
            self.scaffold_mass,
            avg_seq_len,
            self.adaptive_scaffolds,
        );
        log::info!(
            "[sweepga::pipeline] filter: num-mappings {} scaffold-filter {} overlap {} scaffold-jump {} (given {}) scaffold-mass {} (given {}) scaffold-overlap {} scaffold-dist {} min-identity {} min-scaffold-identity {} min-block-length {} scoring {:?} keep-self {} tree {:?} (average sequence length {:?})",
            self.num_mappings, self.scaffold_filter, self.overlap, jump, self.scaffold_jump,
            mass, self.scaffold_mass, self.scaffold_overlap, self.scaffold_dist, self.min_identity,
            self.min_scaffold_identity, self.min_block_length, self.scoring, self.keep_self,
            self.tree, avg_seq_len
        );
        let config = FilterConfig {
            chain_gap: jump,
            min_block_length: self.min_block_length,
            mapping_filter_mode: mapping_mode,
            mapping_max_per_query: mapping_q,
            mapping_max_per_target: mapping_t,
            plane_sweep_secondaries: 0,
            scaffold_filter_mode: scaffold_mode,
            scaffold_max_per_query: scaffold_q,
            scaffold_max_per_target: scaffold_t,
            overlap_threshold: self.overlap,
            sparsity: 1.0,
            no_merge: true,
            scaffold_gap: jump,
            min_scaffold_length: mass,
            scaffold_overlap_threshold: self.scaffold_overlap,
            scaffold_max_deviation: self.scaffold_dist,
            prefix_delimiter: '#',
            skip_prefix: false,
            scoring_function: self.scoring,
            min_identity: self.min_identity,
            min_scaffold_identity: self.min_scaffold_identity,
        };
        let mut filter = PafFilter::new(config)
            .with_keep_self(self.keep_self)
            .with_scaffolds_only(self.scaffolds_only)
            .with_genome_grouping(self.grouping);
        if let Some(map) = &self.genome_assignment {
            filter = filter.with_genome_assignment(map.clone());
        }
        Ok(AlignmentFilter {
            filter,
            tree: self.tree,
        })
    }
}

impl AlignmentFilter {
    /// Kept records, by rank.
    pub fn select(&self, mut metadata: Vec<RecordMeta>) -> Result<HashMap<usize, RecordMeta>> {
        if let Some((near, far, random)) = self.tree {
            let before = metadata.len();
            let keep = crate::tree_filter::tree_keep_ranks(&metadata, near, far, random);
            metadata.retain(|m| keep.contains(&m.rank));
            log::info!(
                "[sweepga::pipeline] tree:{near}:{far}:{random} kept {} of {before} records",
                metadata.len()
            );
        }
        self.filter.apply_filters(metadata)
    }
}

/// Run `ALNtoPAF -x` on a .1aln and hand its stdout to `consume`.
fn alntopaf<T>(
    aln: &Path,
    workdir: &Path,
    threads: usize,
    consume: impl FnOnce(&mut dyn BufRead) -> Result<T>,
) -> Result<T> {
    let bin = crate::binary_paths::get_embedded_binary_path("ALNtoPAF")?;
    let mut child = Command::new(&bin)
        .arg("-x")
        .arg(format!("-T{}", threads.max(1)))
        .arg(aln)
        .current_dir(workdir)
        .stdout(Stdio::piped())
        .stderr(Stdio::inherit())
        .spawn()
        .with_context(|| format!("cannot run {}", bin.display()))?;
    let stdout = child.stdout.take().context("ALNtoPAF stdout")?;
    let result = consume(&mut BufReader::with_capacity(1 << 20, stdout));
    let status = child.wait().context("waiting for ALNtoPAF")?;
    ensure!(
        status.success(),
        "ALNtoPAF -x {} failed ({status})",
        aln.display()
    );
    result
}

/// Filter metadata of native alignments. A .1aln is read through its
/// `ALNtoPAF -x` lines, so a .1aln and its PAF give the same metadata.
/// Also returns the byte length of every line of a PAF (none for a .1aln).
pub fn read_metadata(
    raw: &RawAlignments,
    filter: &PafFilter,
    threads: usize,
) -> Result<(Vec<RecordMeta>, Vec<u32>)> {
    match raw.format {
        AlignFormat::Paf => {
            filter.extract_metadata_from_reader(crate::paf::open_paf_input(&raw.path)?)
        }
        AlignFormat::OneAln => {
            let (meta, _) = alntopaf(&raw.path, &raw.workdir, threads, |r| {
                filter.extract_metadata_from_reader(r)
            })?;
            let records = raw.count()?;
            ensure!(
                meta.len() == records,
                "ALNtoPAF wrote {} records for the {records} records of {}",
                meta.len(),
                raw.path.display()
            );
            Ok((meta, Vec::new()))
        }
        AlignFormat::Tpa => bail!("TPA is not a native alignment format"),
    }
}

/// Write all records of `raw` as PAF (`ALNtoPAF -x` for a .1aln).
pub fn write_paf(raw: &RawAlignments, output: &Path, threads: usize) -> Result<usize> {
    write_format(
        &raw.path,
        raw.format,
        &raw.workdir,
        None,
        AlignFormat::Paf,
        output,
        &[],
        &parent_dir(output),
        threads,
    )
}

/// Counts of one filter-and-write step.
#[derive(Clone, Copy, Debug, Default)]
pub struct WriteReport {
    pub raw_records: usize,
    pub kept_records: usize,
}

/// The one filter step and the one writer: filter `raw` in its native format
/// (unless `filter` is `None`) and write the kept records as `format`.
pub fn filter_and_write(
    raw: &RawAlignments,
    filter: Option<&AlignmentFilter>,
    format: AlignFormat,
    output: &Path,
    threads: usize,
) -> Result<WriteReport> {
    let sources = &raw.sources;
    let start = Instant::now();
    let temp_dir = parent_dir(output);
    log::info!(
        "[sweepga::pipeline] filter {} {} alignments ({}) and write {} to {}",
        if filter.is_some() {
            "and keep"
        } else {
            "none of the"
        },
        raw.format,
        raw.path.display(),
        format,
        output.display()
    );
    let (filtered, annotations, report) = match filter {
        None => {
            let n = raw.count()?;
            (
                None,
                None,
                WriteReport {
                    raw_records: n,
                    kept_records: n,
                },
            )
        }
        Some(f) => {
            let (meta, line_lens) = read_metadata(raw, &f.filter, threads)?;
            let raw_records = meta.len();
            let kept = f.select(meta)?;
            log::info!(
                "[sweepga::pipeline] {:.1}s filter kept {} of {raw_records} records",
                start.elapsed().as_secs_f64(),
                kept.len()
            );
            let report = WriteReport {
                raw_records,
                kept_records: kept.len(),
            };
            let out = tempfile::Builder::new()
                .prefix(".sweepga-filtered-")
                .suffix(&format!(".{}", raw.format))
                .tempfile_in(&temp_dir)?
                .into_temp_path();
            match raw.format {
                AlignFormat::Paf => {
                    f.filter.write_filtered_output(
                        raw.path.as_path(),
                        out.as_ref(),
                        kept,
                        &line_lens,
                    )?;
                    (Some(out), None, report)
                }
                AlignFormat::OneAln => {
                    crate::unified_filter::write_1aln_filtered(&raw.path, &out, &kept)?;
                    let mut ann: Vec<RecordMeta> = kept.into_values().collect();
                    ann.sort_by_key(|m| m.rank);
                    (Some(out), Some(ann), report)
                }
                AlignFormat::Tpa => bail!("TPA is not a native alignment format"),
            }
        }
    };
    let native = filtered.as_deref().unwrap_or(&raw.path);
    let written = write_format(
        native,
        raw.format,
        &raw.workdir,
        annotations.as_deref(),
        format,
        output,
        sources,
        &temp_dir,
        threads,
    )?;
    ensure!(
        written == report.kept_records,
        "wrote {written} {format} records, expected {}",
        report.kept_records
    );
    log::info!(
        "[sweepga::pipeline] {:.1}s wrote {written} records ({format}) to {}",
        start.elapsed().as_secs_f64(),
        output.display()
    );
    Ok(report)
}

/// The one writer: write the alignments of `native` (format `native_format`)
/// as `format`. `annotations` (one per record, in order) add the filter's
/// tags to PAF lines made from a .1aln. Returns the number of records written.
#[allow(clippy::too_many_arguments)]
fn write_format(
    native: &Path,
    native_format: AlignFormat,
    workdir: &Path,
    annotations: Option<&[RecordMeta]>,
    format: AlignFormat,
    output: &Path,
    sources: &[PathBuf],
    temp_dir: &Path,
    threads: usize,
) -> Result<usize> {
    match (native_format, format) {
        (AlignFormat::Paf, AlignFormat::Paf) | (AlignFormat::OneAln, AlignFormat::OneAln) => {
            copy_file(native, output)?;
            count_records(format, output)
        }
        (AlignFormat::OneAln, AlignFormat::Paf) => {
            let mut out = BufWriter::new(
                std::fs::File::create(output)
                    .with_context(|| format!("cannot create {}", output.display()))?,
            );
            let n = alntopaf(native, workdir, threads, |r| {
                let mut n = 0;
                for line in r.lines() {
                    let mut line = line?;
                    if let Some(ann) = annotations {
                        let meta = ann.get(n).with_context(|| {
                            format!("ALNtoPAF wrote more than {} records", ann.len())
                        })?;
                        annotate_paf_line(&mut line, meta);
                    }
                    writeln!(out, "{line}")?;
                    n += 1;
                }
                Ok(n)
            })?;
            out.flush()?;
            if let Some(ann) = annotations {
                ensure!(
                    n == ann.len(),
                    "ALNtoPAF wrote {n} records, the filter kept {}",
                    ann.len()
                );
            }
            Ok(n)
        }
        (AlignFormat::Paf, AlignFormat::OneAln) => {
            ensure!(
                matches!(sources.len(), 1 | 2),
                "writing .1aln from PAF alignments needs the FASTA file(s) of their sequences: one, or a query and a target, {} given",
                sources.len()
            );
            let bin = crate::binary_paths::get_embedded_binary_path("PAFtoALN")?;
            // PAFtoALN reads <base>.paf and writes <base>.1aln
            let dir = tempfile::Builder::new()
                .prefix(".sweepga-paftoaln-")
                .tempdir_in(temp_dir)?;
            let base = dir.path().join("alignments");
            std::fs::copy(native, base.with_extension("paf"))?;
            // Query names resolve in the first source, target names in the last
            let status = Command::new(&bin)
                .arg(format!("-T{}", threads.max(1)))
                .arg(&base)
                .args(sources)
                .status()
                .with_context(|| format!("cannot run {}", bin.display()))?;
            ensure!(status.success(), "PAFtoALN failed ({status})");
            let aln = base.with_extension("1aln");
            copy_file(&aln, output)?;
            // Records are pieces split at N-runs and long indels, grouped in one chain per PAF line
            count_chains(output)
        }
        (_, AlignFormat::Tpa) => {
            // TPA is made from CIGAR PAF, as `cigzip compress` does, with the tpa crate defaults
            let paf;
            let paf_path = match native_format {
                AlignFormat::Paf => native,
                _ => {
                    paf = tempfile::Builder::new()
                        .prefix(".sweepga-tpa-")
                        .suffix(".paf")
                        .tempfile_in(temp_dir)?
                        .into_temp_path();
                    write_format(
                        native,
                        native_format,
                        workdir,
                        annotations,
                        AlignFormat::Paf,
                        &paf,
                        sources,
                        temp_dir,
                        threads,
                    )?;
                    &paf
                }
            };
            let config = tpa::CompressionConfig::default();
            log::info!(
                "[sweepga::pipeline] TPA from {}: {:?} tracepoints, max complexity {}, {:?} metric",
                paf_path.display(),
                config.tp_type,
                config.max_complexity,
                config.complexity_metric
            );
            tpa::paf_to_tpa(
                paf_path.to_str().context("non-UTF-8 path")?,
                output.to_str().context("non-UTF-8 path")?,
                config,
            )
            .with_context(|| format!("PAF to TPA failed for {}", paf_path.display()))?;
            count_records(AlignFormat::Paf, paf_path)
        }
        (AlignFormat::Tpa, _) => bail!("TPA is not a native alignment format"),
    }
}

/// Chain index of every A record of a .1aln, in file order: PAFtoALN groups
/// the pieces of one PAF line (split at N-runs and long indels) in one 'a'
/// chain; an A record outside a chain is its own alignment.
fn chain_of_records(path: &Path) -> Result<(Vec<usize>, usize)> {
    let path_str = path.to_str().context("non-UTF-8 .1aln path")?;
    let mut reader = fastga_rs::AlnReader::open(path_str)
        .with_context(|| format!("cannot open {}", path.display()))?;
    let file = &mut reader.file;
    let mut chain_of = Vec::new();
    let mut chain: Option<usize> = None;
    let mut chains = 0;
    loop {
        match file.read_line() {
            '\0' => break,
            'a' => {
                chain = Some(chains);
                chains += 1;
            }
            'A' => match chain {
                Some(c) => chain_of.push(c),
                None => {
                    chain_of.push(chains);
                    chains += 1;
                }
            },
            'g' => chain = None,
            _ => {}
        }
    }
    Ok((chain_of, chains))
}

/// Number of alignments of a .1aln: chains, counting an A record outside a chain as one.
fn count_chains(path: &Path) -> Result<usize> {
    Ok(chain_of_records(path)?.1)
}

/// Alignment key: names, coordinates and strand of one alignment.
pub type AlignmentKey = (String, u64, u64, char, String, u64, u64);

fn paf_key(line: &str) -> Result<Option<AlignmentKey>> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 11 {
        return Ok(None);
    }
    let num = |i: usize| -> Result<u64> {
        f[i].parse()
            .with_context(|| format!("bad PAF field {} in: {line}", i + 1))
    };
    let strand = match f[4] {
        "+" => '+',
        "-" => '-',
        s => bail!("bad PAF strand '{s}' in: {line}"),
    };
    Ok(Some((
        f[0].to_string(),
        num(2)?,
        num(3)?,
        strand,
        f[5].to_string(),
        num(7)?,
        num(8)?,
    )))
}

/// Alignments of a .1aln as keys in scaffold coordinates: one per chain
/// ('a' group, as PAFtoALN writes for one PAF line split at N-runs or long
/// indels), else one per A record. Uses `ALNtoPAF` (without -x) for the
/// coordinates of each record.
fn read_1aln_alignments(path: &Path) -> Result<Vec<AlignmentKey>> {
    let path =
        &std::fs::canonicalize(path).with_context(|| format!("{} not found", path.display()))?;
    let (chain_of, _) = chain_of_records(path)?;
    let bin = crate::binary_paths::get_embedded_binary_path("ALNtoPAF")?;
    let out = Command::new(&bin)
        .arg("-T1")
        .arg(path)
        .current_dir(parent_dir(path))
        .output()
        .with_context(|| format!("cannot run {}", bin.display()))?;
    ensure!(
        out.status.success(),
        "ALNtoPAF {} failed ({}): {}",
        path.display(),
        out.status,
        String::from_utf8_lossy(&out.stderr)
    );
    let mut keys: Vec<AlignmentKey> = Vec::new();
    let mut last_chain = None;
    let mut n = 0;
    for line in String::from_utf8(out.stdout)?.lines() {
        let Some(k) = paf_key(line)? else { continue };
        let c = *chain_of
            .get(n)
            .with_context(|| format!("ALNtoPAF wrote more records than {} has", path.display()))?;
        n += 1;
        if last_chain == Some(c) {
            let cur = keys.last_mut().unwrap();
            ensure!(
                cur.0 == k.0 && cur.4 == k.4 && cur.3 == k.3,
                "chain {c} of {} joins different sequences or strands",
                path.display()
            );
            cur.1 = cur.1.min(k.1);
            cur.2 = cur.2.max(k.2);
            cur.5 = cur.5.min(k.5);
            cur.6 = cur.6.max(k.6);
        } else {
            keys.push(k);
            last_chain = Some(c);
        }
    }
    ensure!(
        n == chain_of.len(),
        "ALNtoPAF wrote {n} records for the {} records of {}",
        chain_of.len(),
        path.display()
    );
    Ok(keys)
}

/// Sorted alignment keys (names, coordinates, strand) of a PAF, .1aln or
/// TPA file, to check that two outputs hold the same alignments.
pub fn alignment_keys(path: &Path, format: AlignFormat) -> Result<Vec<AlignmentKey>> {
    let mut keys = match format {
        AlignFormat::Paf => {
            let mut keys = Vec::new();
            for line in crate::paf::open_paf_input(path)?.lines() {
                if let Some(k) = paf_key(&line?)? {
                    keys.push(k);
                }
            }
            keys
        }
        AlignFormat::OneAln => read_1aln_alignments(path)?,
        AlignFormat::Tpa => {
            let paf = tempfile::Builder::new().suffix(".paf").tempfile()?;
            tpa::tpa_to_paf(
                path.to_str().context("non-UTF-8 path")?,
                paf.path().to_str().context("non-UTF-8 path")?,
            )
            .with_context(|| format!("cannot decode {}", path.display()))?;
            alignment_keys(paf.path(), AlignFormat::Paf)?
        }
    };
    keys.sort();
    Ok(keys)
}

/// Names and lengths of the sequences of FASTA files, in file order.
pub struct SequenceSet {
    pub names: Vec<String>,
    pub lengths: Vec<u64>,
}

impl SequenceSet {
    pub fn avg_len(&self) -> Option<u64> {
        (!self.names.is_empty()).then(|| self.lengths.iter().sum::<u64>() / self.names.len() as u64)
    }

    pub fn haplotypes(&self) -> usize {
        crate::pansn::count_pansn_keys(
            self.names.iter().map(String::as_str),
            crate::pansn::PanSnLevel::Haplotype,
        )
    }
}

fn open_fasta(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = std::fs::File::open(path)
        .with_context(|| format!("cannot open FASTA {}", path.display()))?;
    let gz = matches!(
        path.extension().and_then(|e| e.to_str()),
        Some("gz" | "bgz")
    );
    Ok(if gz {
        Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::new(file))
    })
}

/// Call `f(name, sequence)` for every record of the FASTA files.
fn for_each_record(
    fastas: &[PathBuf],
    mut f: impl FnMut(String, Vec<u8>) -> Result<()>,
) -> Result<()> {
    for path in fastas {
        let mut name: Option<String> = None;
        let mut seq = Vec::new();
        for line in open_fasta(path)?.lines() {
            let line = line.with_context(|| format!("reading {}", path.display()))?;
            if let Some(header) = line.strip_prefix('>') {
                if let Some(n) = name.take() {
                    f(n, std::mem::take(&mut seq))?;
                }
                let n = header.split_whitespace().next().unwrap_or("");
                ensure!(!n.is_empty(), "empty FASTA header in {}", path.display());
                name = Some(n.to_string());
            } else {
                seq.extend_from_slice(line.trim_end().as_bytes());
            }
        }
        if let Some(n) = name.take() {
            f(n, std::mem::take(&mut seq))?;
        }
    }
    Ok(())
}

/// Which sequence pairs of the input FASTA files to align.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PairRule {
    /// Every pair of sequences, of one file or of several, joined into one.
    All,
    /// A target and a query file: only target x query pairs, both files aligned in place.
    TargetQuery,
}

/// Names and lengths of the sequences of `fastas`.
pub fn read_sequence_set(fastas: &[PathBuf]) -> Result<SequenceSet> {
    let mut set = SequenceSet {
        names: Vec::new(),
        lengths: Vec::new(),
    };
    let mut seen = HashSet::new();
    for_each_record(fastas, |name, seq| {
        ensure!(seen.insert(name.clone()), "duplicate sequence name {name}");
        set.names.push(name);
        set.lengths.push(seq.len() as u64);
        Ok(())
    })?;
    Ok(set)
}

/// Whether `strategy` selects pairs from Mash distances (and so needs sequences).
pub fn needs_sketches(strategy: &SparsificationStrategy) -> bool {
    !matches!(
        strategy,
        SparsificationStrategy::None
            | SparsificationStrategy::Random(_)
            | SparsificationStrategy::WfmashDensity(_)
    )
}

/// Sequence pairs (i < j) to align, chosen per PanSN haplotype by `strategy`.
pub fn select_pairs(
    fastas: &[PathBuf],
    set: &SequenceSet,
    strategy: &SparsificationStrategy,
    mash: &MashParams,
) -> Result<Vec<(usize, usize)>> {
    let names: Vec<&str> = set.names.iter().map(String::as_str).collect();
    if names.len() < 2 {
        return Ok(Vec::new());
    }
    if !needs_sketches(strategy) {
        return Ok(crate::knn_graph::select_pairs_haplotype_aware_no_sketch(
            &names, strategy, mash,
        ));
    }
    let mut sketches = Vec::with_capacity(names.len());
    for_each_record(fastas, |_, seq| {
        sketches.push(crate::mash::KmerSketch::from_sequence(
            &seq,
            mash.kmer_size,
            mash.sketch_size,
        ));
        Ok(())
    })?;
    Ok(crate::knn_graph::select_pairs_haplotype_aware(
        &names,
        &sketches,
        strategy,
        mash.sketch_size,
    ))
}

/// Align `query` with `target` (the same file to align it with itself),
/// restricted to `pairs` (indices into `set`, the sequences of both), and
/// return the alignments in the aligner's format: .1aln for FastGA (PAF when
/// batched, as each batch pair has its own GDB), PAF for wfmash.
pub fn align(
    target: &Path,
    query: &Path,
    set: &SequenceSet,
    pairs: &[(usize, usize)],
    settings: &AlignerSettings,
    wfmash_density: Option<f64>,
) -> Result<RawAlignments> {
    let start = Instant::now();
    let canon = |f: &Path| {
        std::fs::canonicalize(f).with_context(|| format!("FASTA {} not found", f.display()))
    };
    let (target, query) = (canon(target)?, canon(query)?);
    let same = target == query;
    let workdir = parent_dir(&query);
    let n = set.names.len();
    let total = if same {
        n * n.saturating_sub(1) / 2
    } else {
        pairs.len()
    };
    let subset = pairs.len() < total;
    if pairs.is_empty() && total > 0 {
        log::info!("[sweepga::pipeline] no sequence pairs selected ({n} sequences)");
        let empty = tempfile::Builder::new()
            .prefix(".sweepga-empty-")
            .suffix(".paf")
            .tempfile_in(&workdir)?
            .into_temp_path();
        return Ok(RawAlignments::temp(AlignFormat::Paf, empty, workdir));
    }
    let fasta_list = [target.to_string_lossy().into_owned()];
    let batch_bytes = settings
        .batch_bytes
        .as_deref()
        .map(crate::cli::parse_metric_number)
        .transpose()
        .map_err(|e| anyhow::anyhow!("invalid --batch-bytes: {e}"))?;
    ensure!(
        settings.batch_size.is_none() || (batch_bytes.is_none() && settings.max_disk.is_none()),
        "--batch-size conflicts with --batch-bytes and --max-disk: give only one"
    );
    let batch_bytes = crate::batch_align::resolve_batch_bytes(
        settings.max_disk,
        batch_bytes,
        &fasta_list,
        settings.num_threads,
        false,
    )?;
    let batches = match (settings.batch_size, batch_bytes) {
        (Some(size), _) => {
            let genomes = crate::batch_align::parse_genome_sizes(&fasta_list)?.len();
            genomes.div_ceil(size.max(1))
        }
        (None, Some(max)) if settings.max_disk.is_none() => {
            let genomes = crate::batch_align::parse_genome_sizes(&fasta_list)?;
            crate::batch_align::partition_into_batches_by_bp(genomes, max).len()
        }
        (None, Some(_)) => usize::MAX, // disk budget: batches chosen while aligning
        (None, None) => 1,
    };
    ensure!(
        same || (settings.batch_size.is_none() && batch_bytes.is_none()),
        "--batch-bytes, --batch-size, --max-disk and --all-pairs split one FASTA into genome batches: not with a target and a query FASTA"
    );
    // With per-haplotype seeds, -f counts per haplotype: FastGA's default 10.
    let kmer_frequency = crate::pansn::fastga_frequency(
        settings.kmer_frequency.or(settings
            .fastga_haplotype_seeds
            .then_some(crate::pansn::MIN_FASTGA_FREQUENCY)),
        settings.kmer_frequency_multiplier,
        set.haplotypes(),
    );
    let wfmash_num_mappings = settings.wfmash_num_mappings.resolve();
    log::info!(
        "[sweepga::pipeline] align {} with {} by {}: {} of {total} sequence pairs, {} batch(es), threads {}, k-mer frequency {}, min length {}, map identity {:?}, wfmash -n {:?}, density {:?}",
        query.display(),
        target.display(),
        settings.aligner,
        pairs.len(),
        if batches == usize::MAX { "budgeted".to_string() } else { batches.to_string() },
        settings.num_threads,
        kmer_frequency,
        settings.min_aln_length,
        settings.map_pct_identity,
        wfmash_num_mappings,
        wfmash_density
    );
    let pairs_file = if subset && settings.aligner == "wfmash" {
        let mut tsv = tempfile::Builder::new()
            .prefix(".sweepga-pairs-")
            .suffix(".tsv")
            .tempfile_in(&workdir)?;
        writeln!(tsv, "# query_name\ttarget_name")?;
        for &(i, j) in pairs {
            writeln!(tsv, "{}\t{}", set.names[i], set.names[j])?;
            writeln!(tsv, "{}\t{}", set.names[j], set.names[i])?;
        }
        tsv.flush()?;
        Some(tsv.into_temp_path())
    } else {
        None
    };
    let pairs_path = pairs_file.as_ref().map(|p| p.to_path_buf());
    if settings.aligner == "fastga" {
        ensure!(
            !subset,
            "FastGA aligns all pairs of its input in one run, but {} of {total} sequence pairs were selected: use wfmash to align a subset, or select every pair",
            pairs.len()
        );
    }
    let raw = if batches > 1 {
        // Each batch pair has its own index, so batches are joined as PAF
        use crate::batch_align as ba;
        let aligner: Box<dyn ba::BatchAligner> = match settings.aligner.as_str() {
            "wfmash" => Box::new(ba::WfmashBatchAligner::new(
                settings.num_threads,
                (settings.min_aln_length > 0).then_some(settings.min_aln_length),
                settings.map_pct_identity.clone(),
                settings.temp_dir.clone(),
                wfmash_density,
                pairs_path,
                wfmash_num_mappings,
            )),
            "fastga" => Box::new(ba::FastGABatchAligner::new(
                kmer_frequency,
                settings.num_threads,
                settings.min_aln_length,
                settings.temp_dir.clone(),
                settings.fastga_haplotype_seeds,
            )),
            other => bail!("unknown aligner '{other}': use fastga or wfmash"),
        };
        let config = ba::BatchAlignConfig {
            keep_self: true,
            quiet: false,
        };
        let tmp = settings.temp_dir.as_deref();
        let paf = match (settings.batch_size, batch_bytes, settings.max_disk) {
            (Some(size), _, _) => {
                ba::run_batch_alignment_by_count(&fasta_list, size, aligner.as_ref(), &config, tmp)?
            }
            (None, Some(max), Some(budget)) => ba::run_batch_alignment_with_budget(
                &fasta_list,
                budget,
                max,
                aligner.as_ref(),
                &config,
                tmp,
            )?,
            (None, Some(max), None) => {
                ba::run_batch_alignment_generic(&fasta_list, max, aligner.as_ref(), &config, tmp)?
            }
            (None, None, _) => unreachable!("batches > 1 needs a batch size or batch bytes"),
        };
        RawAlignments::temp(AlignFormat::Paf, paf.into_temp_path(), workdir)
    } else {
        match settings.aligner.as_str() {
            "fastga" => {
                let fastga = crate::fastga_integration::FastGAIntegration::new(
                    kmer_frequency,
                    settings.num_threads,
                    settings.min_aln_length,
                    settings.temp_dir.clone(),
                )
                .with_haplotype_seeds(settings.fastga_haplotype_seeds);
                // FastGA builds and removes its own GDB: the .1aln then refers to the FASTA
                let aln = fastga.align_in_place_to_1aln(&query, &target)?;
                RawAlignments::temp(
                    AlignFormat::OneAln,
                    tempfile::TempPath::try_from_path(aln)?,
                    workdir,
                )
            }
            "wfmash" => {
                use crate::aligner::Aligner;
                let paf = crate::wfmash_integration::WfmashIntegration::adaptive(
                    settings.num_threads,
                    (settings.min_aln_length > 0).then_some(settings.min_aln_length),
                    settings.map_pct_identity.clone(),
                    settings.temp_dir.clone(),
                    None,
                    set.avg_len(),
                    wfmash_density,
                    wfmash_num_mappings,
                    pairs_path,
                )?
                .align_to_temp_paf(&query, &target)?;
                RawAlignments::temp(AlignFormat::Paf, paf.into_temp_path(), workdir)
            }
            other => bail!("unknown aligner '{other}': use fastga or wfmash"),
        }
    };
    let mut raw = raw;
    // PAFtoALN resolves query names in the first source, target names in the second
    raw.sources = if same {
        vec![target]
    } else {
        vec![query, target]
    };
    if settings.aligner == "wfmash" {
        trim_record_ends(&raw.path, &GapIndex::from_fastas(&raw.sources)?)?;
    }
    log::info!(
        "[sweepga::pipeline] {:.1}s {} wrote {} {} records",
        start.elapsed().as_secs_f64(),
        settings.aligner,
        raw.count()?,
        raw.format
    );
    Ok(raw)
}

/// Runs of N of each sequence. FastGA's GDB, and so PAFtoALN, splits
/// sequences into contigs at every run of N (n): a .1aln has no bases there.
pub struct GapIndex(HashMap<String, Vec<(u64, u64)>>);

impl GapIndex {
    pub fn from_fastas(fastas: &[PathBuf]) -> Result<Self> {
        let mut map = HashMap::new();
        for_each_record(fastas, |name, seq| {
            let mut runs: Vec<(u64, u64)> = Vec::new();
            for (i, b) in seq.iter().enumerate() {
                if matches!(b, b'N' | b'n') {
                    match runs.last_mut() {
                        Some(r) if r.1 == i as u64 => r.1 += 1,
                        _ => runs.push((i as u64, i as u64 + 1)),
                    }
                }
            }
            ensure!(
                map.insert(name.clone(), runs).is_none(),
                "duplicate sequence name {name}"
            );
            Ok(())
        })?;
        Ok(Self(map))
    }

    fn is_gap(&self, name: &str, pos: u64) -> Result<bool> {
        Ok(self.gap_bounds(name, pos, pos + 1)?.is_some())
    }

    /// First and last N of `name` in [a, b), if any.
    fn gap_bounds(&self, name: &str, a: u64, b: u64) -> Result<Option<(u64, u64)>> {
        let runs = self
            .0
            .get(name)
            .with_context(|| format!("sequence {name} is not in the FASTA input"))?;
        let i = runs.partition_point(|r| r.1 <= a);
        let j = runs.partition_point(|r| r.0 < b);
        Ok((i < j).then(|| (runs[i].0.max(a), runs[j - 1].1.min(b) - 1)))
    }
}

/// What trimming did to one PAF record.
#[derive(Debug, PartialEq)]
enum Trim {
    Unchanged,
    /// New line, deleted bp cut, inserted bp cut, alignment columns cut in N-runs
    Trimmed(String, u64, u64, u64),
    /// No aligned base pair outside N-runs is left
    Empty,
}

/// Trim the ends of wfmash PAF records that a .1aln cannot hold, in place.
///
/// Every output format gets the same records, so the native PAF is trimmed
/// before the filter, where .1aln can start and end an alignment:
/// - Columns in N-runs go: a .1aln aligns contigs, and N-runs are gaps between them.
/// - The terminal indel run is cut back to its innermost deletion or inserted
///   N. wfmash patches alignment ends with indels to reach the mapping ends.
///   A deletion at an alignment end has no query base, so a .1aln trace
///   (indexed by query positions, one byte of target span per interval)
///   cannot hold a long one. Inserted bases past a query N-run lie in another
///   contig with no aligned base pair, so a .1aln has no record for them.
///
/// Every other aligned base pair and terminal insertions stay. Records with
/// no aligned base pair outside N-runs are dropped. Coordinates, block
/// length, MAPQ, gi:f and bi:f are recomputed from the CIGAR as wfmash
/// computes them.
pub fn trim_record_ends(paf: &Path, gaps: &GapIndex) -> Result<usize> {
    let text =
        std::fs::read_to_string(paf).with_context(|| format!("cannot read {}", paf.display()))?;
    let mut out = String::with_capacity(text.len());
    let (mut trimmed, mut dropped) = (0usize, 0usize);
    let (mut del_bp, mut ins_bp, mut gap_cols) = (0u64, 0u64, 0u64);
    for line in text.lines() {
        match trim_record(line, gaps)? {
            Trim::Unchanged => out.push_str(line),
            Trim::Trimmed(l, d, i, g) => {
                out.push_str(&l);
                trimmed += 1;
                del_bp += d;
                ins_bp += i;
                gap_cols += g;
            }
            Trim::Empty => {
                dropped += 1;
                continue;
            }
        }
        out.push('\n');
    }
    std::fs::write(paf, out).with_context(|| format!("cannot write {}", paf.display()))?;
    log::info!(
        "[sweepga::pipeline] trimmed the ends of {trimmed} of {} wfmash records: {del_bp} terminal deleted bp, {ins_bp} terminal inserted bp, {gap_cols} alignment columns in N-runs; dropped {dropped} records aligned only in N-runs",
        text.lines().count()
    );
    Ok(trimmed)
}

fn trim_record(line: &str, gaps: &GapIndex) -> Result<Trim> {
    let mut f: Vec<String> = line.split('\t').map(str::to_string).collect();
    let Some(cg) = f.iter().position(|t| t.starts_with("cg:Z:")) else {
        return Ok(Trim::Unchanged);
    };
    let mut ops = std::collections::VecDeque::new();
    let mut n = 0u64;
    for c in f[cg][5..].bytes() {
        if c.is_ascii_digit() {
            n = n * 10 + (c - b'0') as u64;
        } else {
            ensure!(
                matches!(c, b'=' | b'X' | b'I' | b'D'),
                "CIGAR op {}, wfmash writes =/X/I/D: {line}",
                c as char
            );
            ops.push_back((n, c));
            n = 0;
        }
    }
    let num = |i: usize| -> Result<u64> {
        f[i].parse()
            .with_context(|| format!("bad PAF field {} in: {line}", i + 1))
    };
    let (qs, qe, ts, te) = (num(2)?, num(3)?, num(7)?, num(8)?);
    let rev = f[4] == "-";
    // Query and target bp cut at the CIGAR front and back. The CIGAR runs
    // along the target; on '-' its front is the query end.
    let mut used = [(0u64, 0u64); 2];
    let (mut del_bp, mut ins_bp, mut gap_cols) = (0u64, 0u64, 0u64);
    for (e, front) in [(0usize, true), (1, false)] {
        loop {
            // Columns in N-runs
            while let Some(&(len, op)) = if front { ops.front() } else { ops.back() } {
                let (uq, ut) = used[e];
                let q = if front != rev { qs + uq } else { qe - 1 - uq };
                let t = if front { ts + ut } else { te - 1 - ut };
                let gap = match op {
                    b'I' => gaps.is_gap(&f[0], q)?,
                    b'D' => gaps.is_gap(&f[5], t)?,
                    _ => gaps.is_gap(&f[0], q)? || gaps.is_gap(&f[5], t)?,
                };
                if !gap {
                    break;
                }
                let end = if front {
                    ops.front_mut()
                } else {
                    ops.back_mut()
                }
                .unwrap();
                end.0 -= 1;
                if len == 1 {
                    if front {
                        ops.pop_front()
                    } else {
                        ops.pop_back()
                    };
                }
                used[e].0 += (op != b'D') as u64;
                used[e].1 += (op != b'I') as u64;
                gap_cols += 1;
            }
            // Terminal indel run, up to its innermost deletion or inserted N
            let run: Vec<(u64, u8)> = if front {
                ops.iter()
                    .copied()
                    .take_while(|o| matches!(o.1, b'I' | b'D'))
                    .collect()
            } else {
                ops.iter()
                    .rev()
                    .copied()
                    .take_while(|o| matches!(o.1, b'I' | b'D'))
                    .collect()
            };
            // Cut ops before the k-th whole, and its outer bp
            let (mut cut, mut uq) = (None, used[e].0);
            for (k, &(len, op)) in run.iter().enumerate() {
                if op == b'D' {
                    cut = Some((k, len));
                    continue;
                }
                let (a, b) = if front != rev {
                    (qs + uq, qs + uq + len)
                } else {
                    (qe - uq - len, qe - uq)
                };
                if let Some((lo, hi)) = gaps.gap_bounds(&f[0], a, b)? {
                    cut = Some((k, if front != rev { hi + 1 - a } else { b - lo }));
                }
                uq += len;
            }
            let Some((k, bp)) = cut else { break };
            for (i, &(len, op)) in run[..=k].iter().enumerate() {
                let n = if i == k { bp } else { len };
                let end = if front {
                    ops.front_mut()
                } else {
                    ops.back_mut()
                }
                .unwrap();
                end.0 -= n;
                if end.0 == 0 {
                    if front {
                        ops.pop_front()
                    } else {
                        ops.pop_back()
                    };
                }
                if op == b'D' {
                    used[e].1 += n;
                    del_bp += n;
                } else {
                    used[e].0 += n;
                    ins_bp += n;
                }
            }
        }
    }
    if used == [(0, 0); 2] {
        return Ok(Trim::Unchanged);
    }
    let sum = |op: u8| ops.iter().filter(|o| o.1 == op).map(|o| o.0).sum::<u64>();
    let count = |op: u8| ops.iter().filter(|o| o.1 == op).count() as u64;
    let (m, x, i_bp, d_bp) = (sum(b'='), sum(b'X'), sum(b'I'), sum(b'D'));
    if m + x == 0 {
        return Ok(Trim::Empty);
    }
    let (qcut_s, qcut_e) = if rev {
        (used[1].0, used[0].0)
    } else {
        (used[0].0, used[1].0)
    };
    f[2] = (qs + qcut_s).to_string();
    f[3] = (qe - qcut_e).to_string();
    f[7] = (ts + used[0].1).to_string();
    f[8] = (te - used[1].1).to_string();
    let gi = m as f64 / (m + x + count(b'I') + count(b'D')) as f64;
    let bi = m as f64 / (m + x + i_bp + d_bp) as f64;
    let phred = |p: f64| {
        if p == 1.0 {
            255.0
        } else {
            let q = -10.0 * p.log10();
            if !(0.0..=255.0).contains(&q) {
                255.0
            } else {
                q
            }
        }
    };
    f[9] = m.to_string();
    f[10] = (m + x + i_bp + d_bp).to_string();
    f[11] = phred(1.0 - bi).round().to_string();
    let mut cigar = String::new();
    for (n, op) in &ops {
        cigar.push_str(&format!("{n}{}", *op as char));
    }
    for t in f.iter_mut().skip(12) {
        if t.starts_with("gi:f:") {
            *t = format!("gi:f:{}", fmt_g6(gi));
        } else if t.starts_with("bi:f:") {
            *t = format!("bi:f:{}", fmt_g6(bi));
        } else if t.starts_with("cg:Z:") {
            *t = format!("cg:Z:{cigar}");
        } else {
            ensure!(
                !t.starts_with("MD:Z:") && !t.starts_with("cs:Z:"),
                "cannot trim a record with {}: {line}",
                &t[..5]
            );
        }
    }
    Ok(Trim::Trimmed(f.join("\t"), del_bp, ins_bp, gap_cols))
}

/// A number as C++ `std::ostream` writes a double by default (%g, 6 digits).
fn fmt_g6(x: f64) -> String {
    if x == 0.0 {
        return "0".to_string();
    }
    let exp = x.abs().log10().floor() as i32;
    let s = format!("{:.*}", (5 - exp).max(0) as usize, x);
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    }
}

/// One alignment job.
pub struct AlignJob<'a> {
    /// FASTA files with every sequence; several files are joined into one,
    /// unless `pairs` is `PairRule::TargetQuery`.
    pub fastas: &'a [PathBuf],
    pub pairs: PairRule,
    pub aligner: AlignerSettings,
    /// Pair selection; `WfmashDensity` sets wfmash's mapping density instead.
    pub sparsify: SparsificationStrategy,
    pub mash_params: MashParams,
    /// `None` keeps every record (--no-filter).
    pub filter: Option<FilterSettings>,
    pub format: AlignFormat,
    pub output: &'a Path,
    /// Also write the unfiltered alignments here, as PAF.
    pub raw_paf: Option<&'a Path>,
}

/// Counts of an alignment job.
#[derive(Clone, Copy, Debug)]
pub struct JobReport {
    pub sequences: usize,
    pub haplotypes: usize,
    pub selected_pairs: usize,
    pub total_pairs: usize,
    pub native: AlignFormat,
    pub raw_records: usize,
    pub kept_records: usize,
    pub avg_seq_len: Option<u64>,
}

/// Write the records of `fastas` (plain or gzipped) to one plain FASTA, `out`.
pub fn join_fastas(fastas: &[PathBuf], out: &Path) -> Result<()> {
    let start = Instant::now();
    if let Ok(target) = std::fs::canonicalize(out) {
        for f in fastas {
            ensure!(
                std::fs::canonicalize(f)? != target,
                "the joined FASTA {} would overwrite the input {}",
                out.display(),
                f.display()
            );
        }
    }
    let mut w = BufWriter::new(
        std::fs::File::create(out).with_context(|| format!("cannot create {}", out.display()))?,
    );
    for_each_record(fastas, |name, seq| {
        writeln!(w, ">{name}")?;
        w.write_all(&seq)?;
        writeln!(w)?;
        Ok(())
    })?;
    w.flush()?;
    log::info!(
        "[sweepga::pipeline] {:.1}s joined {} FASTA file(s) into {} ({} bytes)",
        start.elapsed().as_secs_f64(),
        fastas.len(),
        out.display(),
        std::fs::metadata(out)?.len()
    );
    Ok(())
}

/// Pair selection and alignment of FASTA files.
///
/// `PairRule::All`: sequence pairs are selected per PanSN haplotype with
/// `sparsify`, and the FASTA is aligned with itself. FastGA indexes one FASTA
/// and wfmash one target, so several files are joined into one temp FASTA.
/// With `joined`, the files (even a single one) are joined into that path
/// instead, and it is kept: a .1aln refers to the FASTA of its sequences.
///
/// `PairRule::TargetQuery`: the second file (query) is aligned with the first
/// (target), in place. The FASTA files aligned are `sources` of the alignments.
pub fn align_fastas(
    fastas: &[PathBuf],
    rule: PairRule,
    settings: &AlignerSettings,
    sparsify: &SparsificationStrategy,
    mash: &MashParams,
    joined: Option<&Path>,
) -> Result<(RawAlignments, JobReport)> {
    let start = Instant::now();
    ensure!(!fastas.is_empty(), "no FASTA files to align");
    let mut files: Vec<PathBuf> = Vec::new();
    for f in fastas {
        let f =
            std::fs::canonicalize(f).with_context(|| format!("FASTA {} not found", f.display()))?;
        if !files.contains(&f) {
            files.push(f);
        }
    }
    if rule == PairRule::TargetQuery {
        ensure!(
            files.len() == 2 && joined.is_none(),
            "a target and a query FASTA are aligned in place: give two different files, {} given",
            files.len()
        );
        ensure!(
            matches!(
                sparsify,
                SparsificationStrategy::None | SparsificationStrategy::WfmashDensity(_)
            ),
            "--sparsify '{sparsify}' selects pairs of one FASTA: with a target and a query FASTA every target x query pair is aligned"
        );
    }
    let joined_temp = match joined {
        _ if rule == PairRule::TargetQuery => None,
        Some(p) => {
            join_fastas(&files, p)?;
            Some(Err(std::fs::canonicalize(p)?))
        }
        None if files.len() > 1 => {
            let dir = settings
                .temp_dir
                .clone()
                .map(PathBuf::from)
                .unwrap_or_else(std::env::temp_dir);
            let out = tempfile::Builder::new()
                .prefix(".sweepga-joined-")
                .suffix(".fa")
                .tempfile_in(&dir)?
                .into_temp_path();
            join_fastas(&files, &out)?;
            // wfmash indexes the joined FASTA in <joined>.fai: removed with it
            let fai = tempfile::TempPath::try_from_path(format!("{}.fai", out.display()))?;
            Some(Ok([out, fai]))
        }
        None => None,
    };
    let fasta = match &joined_temp {
        None => files[0].clone(),
        Some(Ok([t, _])) => t.to_path_buf(),
        Some(Err(p)) => p.clone(),
    };
    let (target, query, pairs, set) = if rule == PairRule::TargetQuery {
        let targets = read_sequence_set(&files[..1])?.names.len();
        let set = read_sequence_set(&files)?;
        let pairs: Vec<_> = (0..targets)
            .flat_map(|t| (targets..set.names.len()).map(move |q| (t, q)))
            .collect();
        (&files[0], &files[1], pairs, set)
    } else {
        let set = read_sequence_set(std::slice::from_ref(&fasta))?;
        let pairs = select_pairs(std::slice::from_ref(&fasta), &set, sparsify, mash)?;
        (&fasta, &fasta, pairs, set)
    };
    let haplotypes = set.haplotypes();
    let n = set.names.len();
    let total_pairs = match rule {
        PairRule::All => n * n.saturating_sub(1) / 2,
        PairRule::TargetQuery => pairs.len(),
    };
    log::info!(
        "[sweepga::pipeline] {:.1}s {n} sequences, {haplotypes} haplotypes, average length {:?}; {sparsify} selected {} of {total_pairs} sequence pairs",
        start.elapsed().as_secs_f64(),
        set.avg_len(),
        pairs.len()
    );
    let density = crate::orchestrator::resolve_wfmash_density(sparsify, haplotypes);
    let mut raw = align(target, query, &set, &pairs, settings, density)?;
    if let Some(Ok(temps)) = joined_temp {
        temps.into_iter().for_each(|t| raw.keep(t));
    }
    let report = JobReport {
        sequences: n,
        haplotypes,
        selected_pairs: pairs.len(),
        total_pairs,
        native: raw.format,
        raw_records: 0,
        kept_records: 0,
        avg_seq_len: set.avg_len(),
    };
    Ok((raw, report))
}

/// The alignment pipeline: pair selection, alignment, one filter step, one writer.
pub fn run(job: &AlignJob) -> Result<JobReport> {
    let start = Instant::now();
    log::info!(
        "[sweepga::pipeline] start: {} FASTA file(s), aligner {}, sparsify {}, filter {}, format {}, output {}",
        job.fastas.len(),
        job.aligner.aligner,
        job.sparsify,
        if job.filter.is_some() { "on" } else { "off" },
        job.format,
        job.output.display()
    );
    // A .1aln output refers to its FASTA: several input files are joined next to it
    let joined =
        (job.format == AlignFormat::OneAln && job.pairs == PairRule::All && job.fastas.len() > 1)
            .then(|| job.output.with_extension("fa"));
    let (raw, mut report) = align_fastas(
        job.fastas,
        job.pairs,
        &job.aligner,
        &job.sparsify,
        &job.mash_params,
        joined.as_deref(),
    )?;
    if let Some(raw_paf) = job.raw_paf {
        let n = write_paf(&raw, raw_paf, job.aligner.num_threads)?;
        log::info!(
            "[sweepga::pipeline] wrote {n} unfiltered records to {}",
            raw_paf.display()
        );
    }
    let filter = job
        .filter
        .as_ref()
        .map(|f| f.build(report.avg_seq_len))
        .transpose()?;
    let written = filter_and_write(
        &raw,
        filter.as_ref(),
        job.format,
        job.output,
        job.aligner.num_threads,
    )?;
    report.raw_records = written.raw_records;
    report.kept_records = written.kept_records;
    log::info!(
        "[sweepga::pipeline] {:.1}s done: {} native records, {} kept, written as {} to {}",
        start.elapsed().as_secs_f64(),
        report.raw_records,
        report.kept_records,
        job.format,
        job.output.display()
    );
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn filter_modes_parse_or_fail() {
        assert_eq!(parse_filter_mode("1:1").unwrap().1, Some(1));
        assert_eq!(parse_filter_mode("1:many").unwrap().2, None);
        let (m, q, t) = parse_filter_mode("many:many").unwrap();
        assert_eq!((m, q, t), (FilterMode::ManyToMany, None, None));
        assert_eq!(
            parse_filter_mode("3:2").unwrap(),
            (FilterMode::ManyToMany, Some(3), Some(2))
        );
        assert_eq!(
            parse_filter_mode("5").unwrap(),
            (FilterMode::ManyToMany, Some(5), None)
        );
        assert!(parse_filter_mode("0:1").is_err());
        assert!(parse_filter_mode("x:y").is_err());
    }

    #[test]
    fn wfmash_mappings_follow_the_filter() {
        use WfmashMappings as W;
        let n = |mode: &str| W::from_filter(mode).unwrap().resolve();
        assert_eq!(n("1:1"), Some(1));
        assert_eq!(n("3:7"), Some(7));
        assert_eq!(n("many:many"), None);
        assert_eq!(n("1:many"), None);
        assert!(W::from_filter("x:y").is_err());
    }

    #[test]
    fn record_ends_trimmed() {
        let gaps = |q: Vec<(u64, u64)>| {
            GapIndex(HashMap::from([
                ("q".to_string(), q),
                ("t".to_string(), vec![]),
            ]))
        };
        let none = gaps(vec![]);
        let trim = |l: &str, g: &GapIndex| match trim_record(l, g).unwrap() {
            Trim::Trimmed(t, d, i, n) => (t, d, i, n),
            other => panic!("{other:?}"),
        };
        // + strand, CIGAR ends 2I3D: the deletion goes, the insertion stays
        let l =
            "q\t100\t10\t30\t+\tt\t100\t20\t41\t15\t23\t9\tgi:f:0.8\tbi:f:0.6\tcg:Z:10=3X5=2I3D";
        assert_eq!(
            trim(l, &none),
            (
                "q\t100\t10\t30\t+\tt\t100\t20\t38\t15\t20\t6\tgi:f:0.789474\tbi:f:0.75\tcg:Z:10=3X5=2I".to_string(),
                3,
                0,
                0
            )
        );
        // CIGAR ends 2D3I: both go, the query end moves by the insertion
        let l = "q\t100\t10\t28\t+\tt\t100\t20\t37\t15\t20\t9\tcg:Z:15=2D3I";
        assert_eq!(
            trim(l, &none).0,
            "q\t100\t10\t25\t+\tt\t100\t20\t35\t15\t15\t255\tcg:Z:15="
        );
        // - strand, CIGAR starts 3I4D: the CIGAR start is the query end
        let l = "q\t100\t10\t28\t-\tt\t100\t20\t39\t15\t22\t9\tgi:f:0.8\tbi:f:0.6\tcg:Z:3I4D15=";
        assert_eq!(
            trim(l, &none).0,
            "q\t100\t10\t25\t-\tt\t100\t24\t39\t15\t15\t255\tgi:f:1\tbi:f:1\tcg:Z:15="
        );
        // Terminal insertions alone stay
        let l = "q\t9\t0\t9\t+\tt\t5\t0\t5\t5\t9\t0\tcg:Z:5=4I";
        assert_eq!(trim_record(l, &none).unwrap(), Trim::Unchanged);
        // + strand starting in a query N-run: its columns go, then the deletion they uncover
        let l = "q\t100\t10\t30\t+\tt\t100\t20\t42\t20\t22\t9\tcg:Z:3=2D17=";
        assert_eq!(
            trim(l, &gaps(vec![(5, 13)])),
            (
                "q\t100\t13\t30\t+\tt\t100\t25\t42\t17\t17\t255\tcg:Z:17=".to_string(),
                2,
                0,
                3
            )
        );
        // - strand, CIGAR starts 9I over query N-run 31..37 and 3 bp past it
        // (yeast11 ZP591#0#chrV vs CR85#0#chrV): the whole insertion goes
        let l = "q\t100\t10\t40\t-\tt\t100\t20\t41\t21\t30\t9\tcg:Z:9I21=";
        assert_eq!(
            trim(l, &gaps(vec![(31, 37)])),
            (
                "q\t100\t10\t31\t-\tt\t100\t20\t41\t21\t21\t255\tcg:Z:21=".to_string(),
                0,
                9,
                0
            )
        );
        // + strand, CIGAR ends 9I with N-run 33..36 inside: bp from the innermost N on go
        let l = "q\t100\t10\t40\t+\tt\t100\t20\t41\t21\t30\t9\tcg:Z:21=9I";
        assert_eq!(
            trim(l, &gaps(vec![(33, 36)])),
            (
                "q\t100\t10\t33\t+\tt\t100\t20\t41\t21\t23\t11\tcg:Z:21=2I".to_string(),
                0,
                7,
                0
            )
        );
        // - strand ending in a query N-run: the CIGAR front is the query end
        let l = "q\t100\t10\t30\t-\tt\t100\t20\t40\t20\t20\t255\tcg:Z:20=";
        assert_eq!(
            trim(l, &gaps(vec![(27, 40)])).0,
            "q\t100\t10\t27\t-\tt\t100\t23\t40\t17\t17\t255\tcg:Z:17="
        );
        // Aligned only in an N-run
        assert_eq!(trim_record(l, &gaps(vec![(0, 100)])).unwrap(), Trim::Empty);
        assert_eq!(fmt_g6(0.990070123), "0.99007");
        assert_eq!(fmt_g6(0.6), "0.6");
    }

    #[test]
    fn formats_parse() {
        assert_eq!(AlignFormat::parse("PAF").unwrap(), AlignFormat::Paf);
        assert_eq!(AlignFormat::parse("1aln").unwrap(), AlignFormat::OneAln);
        assert_eq!(AlignFormat::parse("tpa").unwrap(), AlignFormat::Tpa);
        assert!(AlignFormat::parse("bam").is_err());
        assert_eq!(
            AlignFormat::from_path(Path::new("x.1aln")),
            Some(AlignFormat::OneAln)
        );
    }
}
