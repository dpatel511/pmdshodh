use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{ArgGroup, Args, Parser, Subcommand, ValueEnum};
use noodles_util::alignment;

use noodles::sam::alignment::Record as _;
use noodles::sam::header::record::value::{Map, map};
use pmdshodh::mode_check::ModeCheck;
use pmdshodh::model::Params;
use pmdshodh::reads::{
    Outcome, ReadFilters, SkipReason, check_cigar_length, process, process_bam,
    skipped_before_scoring, skipped_before_scoring_bam,
};
use pmdshodh::reference::Reference;
use pmdshodh::sites::ReadScore;
use pmdshodh::sites::{Library, Settings, Treatment};
use pmdshodh::summary::{RunInfo, Summary};

mod display;

/// Per-read post-mortem damage (PMD) scores for ancient DNA alignments.
#[derive(Parser)]
#[command(name = "pmdshodh", bin_name = "pmdshodh", version, after_help = TOP_EXAMPLES)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Keep reads by PMD score and write them as SAM or BAM.
    #[command(after_help = FILTER_EXAMPLES)]
    Filter(FilterArgs),
    /// Write a table of per-read PMD scores (TSV).
    #[command(after_help = SCORE_EXAMPLES)]
    Score(ScoreArgs),
    /// Write the JSON run summary only: read counts, score histogram and damage table.
    #[command(after_help = DAMAGE_EXAMPLES)]
    Damage(DamageArgs),
    /// Write an HTML damage report from one or more JSON run summaries.
    #[command(after_help = REPORT_EXAMPLES)]
    Report(ReportArgs),
}

const TOP_EXAMPLES: &str = "\
Examples:
  # Keep reads with PMD score >= 3 (reference bases from MD tags, or from -r)
  pmdshodh filter -t 3 -@ 8 in.bam -o out.bam
  pmdshodh filter -t 3 -@ 8 -r ref.fa in.cram -o out.bam

  # Damage tables and a JSON summary, then an HTML report
  pmdshodh damage -@ 8 in.bam -o run.json
  pmdshodh report run.json -o report.html

Run 'pmdshodh <command> --help' for each command's options and examples.";

const FILTER_EXAMPLES: &str = "\
Examples:
  # Keep reads with PMD score >= 3, as
  # samtools view -h in.bam | pmdtools --threshold 3 --header | samtools view -b -o out.bam -
  pmdshodh filter -t 3 -@ 8 in.bam -o out.bam

  # Single-stranded, UDG-half library; add the score as a pm tag and write a JSON summary
  pmdshodh filter -t 3 --library ss --treatment half --tag --summary run.json in.bam -o out.bam

  # In a pipe: SAM or BAM in on stdin, BAM out on stdout
  samtools view -h -q 30 in.bam | pmdshodh filter -t 3 - -o - | samtools sort -o out.bam";

const SCORE_EXAMPLES: &str = "\
Examples:
  # One line per read: read_name, flag, pmds, n_sites
  pmdshodh score -@ 8 in.bam -o scores.tsv

  # Scores as PMDtools 0.60 computes them, including its known bugs (for comparisons)
  pmdshodh score --pmdtools-compat in.bam -o scores.tsv";

const DAMAGE_EXAMPLES: &str = "\
Examples:
  # Substitution rates by position, score histogram and read counts as JSON
  pmdshodh damage -@ 8 in.bam -o damage.json

  # Only the first 100,000 reads (PMDtools -n)
  pmdshodh damage -n 100000 in.bam -o damage.json";

const REPORT_EXAMPLES: &str = "Examples:
  # One sample, from a summary written by damage -o, filter --summary or score --summary
  pmdshodh report run.json -o report.html

  # Several samples in one report, with their damage curves and score histograms overlaid
  pmdshodh report run.json damage.json -o report.html";

#[derive(Args)]
struct ReportArgs {
    /// JSON run summaries (from damage -o, filter --summary or score --summary).
    #[arg(required = true)]
    summaries: Vec<PathBuf>,
    /// Output HTML file ("-" for stdout).
    #[arg(help_heading = "Output", short, long)]
    output: PathBuf,
    /// Do not print the one-line note to stderr.
    #[arg(long)]
    quiet: bool,
}

#[derive(Args)]
struct DamageArgs {
    /// Input SAM, BAM or CRAM file ("-" for stdin; CRAM needs -r).
    input: PathBuf,
    /// Output JSON file (default: stdout).
    #[arg(help_heading = "Output", short, long)]
    output: Option<PathBuf>,
    /// Positions from each read end in the damage table (PMDtools --range).
    #[arg(
        help_heading = "Summary",
        long,
        default_value_t = 30,
        allow_negative_numbers = true
    )]
    range: usize,
    /// Stop after this many input reads (PMDtools -n). Exits normally.
    #[arg(
        help_heading = "Input",
        short = 'n',
        long,
        visible_alias = "number",
        allow_negative_numbers = true
    )]
    max_reads: Option<u64>,
    #[command(flatten)]
    model: ModelArgs,
    /// Do not print the run summary to stderr.
    #[arg(long)]
    quiet: bool,
}

#[derive(Args)]
#[command(group(ArgGroup::new("bounds").args(["threshold", "upper_threshold"]).required(true).multiple(true)))]
struct FilterArgs {
    /// Input SAM, BAM or CRAM file ("-" for stdin; CRAM needs -r).
    input: PathBuf,
    /// Output file; format from the extension (.bam or .sam). "-" writes BAM to stdout.
    #[arg(help_heading = "Output", short, long)]
    output: PathBuf,
    /// Output format for stdout ("-o -") and devices such as /dev/null [default: bam].
    #[arg(help_heading = "Output", long, value_enum)]
    output_format: Option<OutputFormat>,
    /// Keep reads with PMD score >= this (PMDtools -t/--threshold).
    #[arg(
        help_heading = "Filtering",
        short = 't',
        long,
        allow_negative_numbers = true
    )]
    threshold: Option<f64>,
    /// Keep reads with PMD score < this (PMDtools --upperthreshold). Reads with no informative
    /// sites carry no evidence and are not kept (PMDtools keeps them; so does --pmdtools-compat).
    #[arg(
        help_heading = "Filtering",
        long,
        visible_alias = "upperthreshold",
        allow_negative_numbers = true
    )]
    upper_threshold: Option<f64>,
    /// Add the PMD score to kept reads as a tag (overwrites an existing tag of that name).
    #[arg(help_heading = "Output", long)]
    tag: bool,
    /// Tag name: "pm" (pm:f, 32-bit float) or "DS" (DS:Z, 3 decimals, as PMDtools --writesamfield).
    #[arg(
        help_heading = "Output",
        long,
        value_enum,
        default_value = "pm",
        requires = "tag"
    )]
    tag_name: TagName,
    /// Accepted for PMDtools compatibility and ignored: a header is always written.
    #[arg(long, hide = true)]
    header: bool,
    #[command(flatten)]
    summary: SummaryArgs,
    #[command(flatten)]
    model: ModelArgs,
    /// Do not print the run summary to stderr.
    #[arg(long)]
    quiet: bool,
}

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum OutputFormat {
    Bam,
    Sam,
}

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum TagName {
    #[value(name = "pm")]
    Pm,
    #[value(name = "DS")]
    Ds,
}

#[derive(Args)]
struct ScoreArgs {
    /// Input SAM, BAM or CRAM file ("-" for stdin; CRAM needs -r).
    input: PathBuf,
    /// Output TSV file (default: stdout; "-" also writes to stdout).
    #[arg(help_heading = "Output", short, long)]
    output: Option<PathBuf>,
    #[command(flatten)]
    summary: SummaryArgs,
    #[command(flatten)]
    model: ModelArgs,
    /// Do not print the run summary to stderr.
    #[arg(long)]
    quiet: bool,
}

#[derive(Clone, Copy, ValueEnum)]
enum LibraryArg {
    Ds,
    Ss,
}

#[derive(Clone, Copy, ValueEnum)]
enum TreatmentArg {
    None,
    Half,
    Full,
}

/// A SAM flag that `--skip-flags` accepts (names as in `pmdshodh::reads::SKIP_FLAGS`).
#[derive(Clone, Copy, ValueEnum)]
enum SkipFlag {
    Secondary,
    Supplementary,
    Duplicate,
    #[value(name = "qcfail")]
    QcFail,
}

/// Scoring options shared by all subcommands. PMDtools option names are accepted as aliases.
#[derive(Args)]
#[command(group(ArgGroup::new("library_choice").args(["library", "ss"])))]
#[command(group(ArgGroup::new("treatment_choice").args(["treatment", "udg_minus", "udg_half", "udg_plus"])))]
struct ModelArgs {
    /// Library type: double-stranded (ds) or single-stranded (ss). Never guessed from the data.
    #[arg(help_heading = "Scoring model", long, value_enum, default_value = "ds")]
    library: LibraryArg,
    /// Same as --library ss (PMDtools option).
    #[arg(help_heading = "Scoring model", long)]
    ss: bool,
    /// UDG treatment: none (all C/G sites), half (CpG sites plus the terminal base), full (CpG only).
    #[arg(
        help_heading = "Scoring model",
        long,
        value_enum,
        default_value = "none"
    )]
    treatment: TreatmentArg,
    /// Same as --treatment none (PMDtools option).
    #[arg(help_heading = "Scoring model", long = "UDGminus")]
    udg_minus: bool,
    /// Same as --treatment half (PMDtools option).
    #[arg(help_heading = "Scoring model", long = "UDGhalf")]
    udg_half: bool,
    /// Same as --treatment full (PMDtools --UDGplus / --CpG).
    #[arg(
        help_heading = "Scoring model",
        long = "UDGplus",
        visible_alias = "CpG"
    )]
    udg_plus: bool,
    /// Geometric decay of damage away from the read end (PMDtools --PMDpparam).
    #[arg(
        help_heading = "Scoring model",
        long,
        visible_alias = "PMDpparam",
        default_value_t = 0.3,
        allow_negative_numbers = true
    )]
    pmd_p: f64,
    /// Damage added at every position (PMDtools --PMDconstant).
    #[arg(
        help_heading = "Scoring model",
        long,
        visible_alias = "PMDconstant",
        default_value_t = 0.01,
        allow_negative_numbers = true
    )]
    pmd_c: f64,
    /// Polymorphism rate in the ancient model (PMDtools --polymorphism_ancient).
    #[arg(
        help_heading = "Scoring model",
        long,
        visible_alias = "polymorphism_ancient",
        default_value_t = 0.001,
        allow_negative_numbers = true
    )]
    pi_ancient: f64,
    /// Polymorphism rate in the null model (PMDtools --polymorphism_contamination).
    #[arg(
        help_heading = "Scoring model",
        long,
        visible_alias = "polymorphism_contamination",
        default_value_t = 0.001,
        allow_negative_numbers = true
    )]
    pi_contamination: f64,
    /// Skip reads with mapping quality below this (PMDtools -m).
    #[arg(
        help_heading = "Read filters",
        short = 'm',
        long,
        visible_alias = "requiremapq",
        default_value_t = 0,
        allow_negative_numbers = true
    )]
    min_mapq: u8,
    /// Ignore bases with base quality below this (PMDtools -q).
    #[arg(
        help_heading = "Read filters",
        short = 'q',
        long,
        visible_alias = "requirebaseq",
        default_value_t = 0,
        allow_negative_numbers = true
    )]
    min_baseq: u8,
    /// Skip reads with soft or hard clips (PMDtools --noclips).
    #[arg(help_heading = "Read filters", long, visible_alias = "noclips")]
    no_clips: bool,
    /// Skip reads with insertions or deletions (PMDtools --noindels).
    #[arg(help_heading = "Read filters", long, visible_alias = "noindels")]
    no_indels: bool,
    /// Skip mapped reads with any of these SAM flags (comma-separated). Default: none, so flagged
    /// reads are scored, as by PMDtools.
    #[arg(
        help_heading = "Read filters",
        long,
        value_enum,
        value_delimiter = ',',
        value_name = "LIST"
    )]
    skip_flags: Vec<SkipFlag>,
    /// Reproduce PMDtools 0.60 exactly, including its bugs: the reference rebuilt wrongly for reads
    /// combining an insertion or soft clip with a deletion or '=' CIGAR operations, CpG context
    /// wrapping around the read ends, and PMDtools' CpG rule for damage tables. For comparisons.
    #[arg(help_heading = "Scoring model", long)]
    pmdtools_compat: bool,
    /// Threads to use: at most this many do work at once (reading, scoring, BGZF
    /// compression and writing). Output is identical for any value.
    #[arg(
        help_heading = "Performance",
        short = '@',
        long,
        default_value_t = 1,
        allow_negative_numbers = true
    )]
    threads: usize,
    /// Reference FASTA, indexed with samtools faidx (bgzip also needs its .gzi). Reference bases
    /// come from it instead of MD tags, so reads need no MD tag; MD tags are checked against it.
    /// Required for CRAM input.
    #[arg(help_heading = "Input", short = 'r', long)]
    reference: Option<PathBuf>,
}

impl ModelArgs {
    fn settings(&self) -> Result<(Settings, ReadFilters), String> {
        for (name, v) in [
            ("--pmd-p", self.pmd_p),
            ("--pmd-c", self.pmd_c),
            ("--pi-ancient", self.pi_ancient),
            ("--pi-contamination", self.pi_contamination),
        ] {
            if !(0.0..=1.0).contains(&v) {
                return Err(format!("{name} must be between 0 and 1, got {v}"));
            }
        }
        // The damage rate is largest at the read end, p + c; above 1 the scores are NaN.
        if pmdshodh::model::damage(1, self.pmd_p, self.pmd_c) > 1.0 {
            return Err(format!(
                "--pmd-p + --pmd-c is the damage rate at the read end and must be at most 1, got {} + {}",
                self.pmd_p, self.pmd_c
            ));
        }
        let library = if self.ss {
            Library::SingleStranded
        } else {
            match self.library {
                LibraryArg::Ds => Library::DoubleStranded,
                LibraryArg::Ss => Library::SingleStranded,
            }
        };
        let treatment = if self.udg_half {
            Treatment::Half
        } else if self.udg_plus {
            Treatment::Full
        } else if self.udg_minus {
            Treatment::None
        } else {
            match self.treatment {
                TreatmentArg::None => Treatment::None,
                TreatmentArg::Half => Treatment::Half,
                TreatmentArg::Full => Treatment::Full,
            }
        };
        let settings = Settings {
            library,
            treatment,
            params: Params {
                p: self.pmd_p,
                c: self.pmd_c,
                pi_ancient: self.pi_ancient,
                pi_contamination: self.pi_contamination,
            },
            min_baseq: self.min_baseq,
            pmdtools_compat: self.pmdtools_compat,
        };
        let filters = ReadFilters {
            min_mapq: self.min_mapq,
            no_clips: self.no_clips,
            no_indels: self.no_indels,
            skip_flags: self.skip_flags.iter().fold(0, |bits, flag| {
                bits | match flag {
                    SkipFlag::Secondary => 0x100,
                    SkipFlag::Supplementary => 0x800,
                    SkipFlag::Duplicate => 0x400,
                    SkipFlag::QcFail => 0x200,
                }
            }),
        };
        Ok((settings, filters))
    }
}

/// Exit status: 1 for runtime failures, 2 for invalid options or input (docs/design.md 4.5).
enum Failure {
    Input(String),
    Runtime(String),
    /// The reader of stdout closed it (`| head`): exit quietly with status 141, as a process
    /// killed by SIGPIPE does (samtools behaves this way).
    BrokenPipe,
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    clean_up_on_signals();
    let result = match cli.command {
        Command::Filter(args) => run_filter(&args),
        Command::Score(args) => run_score(&args),
        Command::Damage(args) => run_damage(&args),
        Command::Report(args) => run_report(&args),
    };
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(Failure::BrokenPipe) => ExitCode::from(141),
        Err(Failure::Input(msg)) => {
            eprintln!("pmdshodh: error: {msg}");
            ExitCode::from(2)
        }
        Err(Failure::Runtime(msg)) => {
            eprintln!("pmdshodh: error: {msg}");
            ExitCode::from(1)
        }
    }
}

fn open_input(path: &PathBuf) -> Result<Box<dyn Read + Send>, Failure> {
    if path.as_os_str() == "-" {
        Ok(Box::new(io::stdin()))
    } else {
        let file = File::open(path)
            .map_err(|e| Failure::Input(format!("cannot open {}: {e}", path.display())))?;
        if let Ok(m) = file.metadata()
            && m.is_file()
        {
            display::set_input_size(m.len());
        }
        Ok(Box::new(display::Counting(file)))
    }
}

/// Options for the JSON run summary.
#[derive(Args)]
struct SummaryArgs {
    /// Also write a JSON run summary (counts, score histogram, damage table) to this file.
    #[arg(help_heading = "Summary", long)]
    summary: Option<PathBuf>,
    /// Positions from each read end in the damage table (PMDtools --range).
    #[arg(
        help_heading = "Summary",
        long,
        default_value_t = 30,
        allow_negative_numbers = true
    )]
    range: usize,
}

/// BAM without `-r` is cut into records here and read from them on the pool; SAM, BAM with `-r`
/// and BAM without BGZF go through noodles' reader; CRAM is decoded container by container on the
/// pool. There is one per run, so the size of the larger variant does not matter.
#[allow(clippy::large_enum_variant)]
enum InputReader {
    Bam(pmdshodh::bgzf::Reader<io::BufReader<Box<dyn Read + Send>>>),
    Alignment(alignment::io::Reader<Box<dyn Read + Send>>),
    /// With the error of a later container held back until the containers before it are decoded
    /// (see `read_cram_batch`).
    Cram(pmdshodh::cram::Reader, Option<Failure>),
}
type AlignmentRecord = alignment::Record;

/// Input format, detected from the file contents.
#[derive(Clone, Copy)]
enum InputFormat {
    Sam,
    Bam,
    Cram,
}

impl InputFormat {
    fn name(self) -> &'static str {
        match self {
            InputFormat::Sam => "sam",
            InputFormat::Bam => "bam",
            InputFormat::Cram => "cram",
        }
    }
}

/// Open `-r` (if given) and the input, and check the input header against the reference before
/// any record is read. CRAM is decoded with `-r` only (docs/design.md section 11). Also returns
/// how many header sequences are missing from the reference.
fn open_alignments(
    path: &Path,
    model: &ModelArgs,
) -> Result<
    (
        InputReader,
        noodles::sam::Header,
        Option<Reference>,
        InputFormat,
        usize,
    ),
    Failure,
> {
    use std::io::BufRead;
    let reference_path = model.reference.as_deref();
    let mut reference = open_reference(reference_path)?;
    let cannot_read = |e: io::Error| Failure::Input(format!("cannot read {}: {e}", shown(path)));
    let invalid_header = |e: io::Error| Failure::Input(format!("invalid header: {e}"));
    let mut input = io::BufReader::new(open_input(&path.to_path_buf())?);
    let head = input.fill_buf().map_err(cannot_read)?;
    // No bytes at all is not an alignment file (samtools refuses it too); it usually means an
    // upstream step failed. A file with only a header is valid input.
    if head.is_empty() {
        return Err(Failure::Input(empty_input(path)));
    }
    let bgzf = head.starts_with(&[0x1f, 0x8b]);
    // BGZF sets FEXTRA (for its block size); plain gzip, as `gzip` writes it, does not.
    if bgzf && head.get(3).is_some_and(|flags| flags & 0x04 == 0) {
        return Err(Failure::Input(format!(
            "{} is gzip-compressed but not BGZF: recompress it with bgzip",
            shown(path)
        )));
    }
    let mut source: Box<dyn BufRead + Send> = if bgzf {
        let mut source = pmdshodh::bgzf::Reader::new(input, model.threads > 1);
        let start = source.fill_buf().map_err(cannot_read)?;
        if reference.is_none() && start.starts_with(b"BAM\x01") {
            let header = pmdshodh::bam_header::read_header(&mut source).map_err(invalid_header)?;
            return Ok((InputReader::Bam(source), header, None, InputFormat::Bam, 0));
        }
        Box::new(source)
    } else {
        Box::new(input)
    };
    let magic = source.fill_buf().map_err(cannot_read)?;
    if magic.is_empty() {
        return Err(Failure::Input(empty_input(path)));
    }
    let format = if magic.starts_with(b"CRAM") {
        InputFormat::Cram
    } else if magic.starts_with(b"BAM\x01") {
        InputFormat::Bam
    } else {
        if let Some(what) = not_sam(magic) {
            return Err(Failure::Input(format!(
                "{} is not SAM, BAM or CRAM: {what}",
                shown(path)
            )));
        }
        InputFormat::Sam
    };
    let mut source: Box<dyn Read + Send> = Box::new(source);
    let (reader, header) = if let InputFormat::Cram = format {
        let (Some(r), Some(p)) = (reference.as_mut(), reference_path) else {
            return Err(Failure::Input(format!(
                "{} is CRAM, which needs its reference: pass it with -r FILE",
                shown(path)
            )));
        };
        let mut reader = pmdshodh::cram::Reader::new(source);
        let header = reader.read_header().map_err(invalid_header)?;
        r.enable_cram(p, &header)
            .map_err(|e| reference_error(p, e))?;
        (InputReader::Cram(reader, None), header)
    } else {
        use noodles_util::alignment::io::Format;
        // noodles reads a BAM header with a second copy of its reference sequences (#110).
        let bam_header = match format {
            InputFormat::Bam => {
                Some(pmdshodh::bam_header::read_header(&mut source).map_err(invalid_header)?)
            }
            _ => None,
        };
        let mut reader = alignment::io::reader::Builder::default()
            .set_compression_method(None)
            .set_format(match format {
                InputFormat::Bam => Format::Bam,
                _ => Format::Sam,
            })
            .build_from_reader(source)
            .map_err(cannot_read)?;
        let header = match bam_header {
            Some(header) => header,
            None => reader.read_header().map_err(invalid_header)?,
        };
        (InputReader::Alignment(reader), header)
    };
    let missing = match (reference.as_ref(), reference_path) {
        (Some(r), Some(p)) => check_reference(r, p, &header)?,
        _ => 0,
    };
    Ok((reader, header, reference, format, missing))
}

/// The input as the user named it ("-" is standard input).
fn shown(path: &Path) -> String {
    if path.as_os_str() == "-" {
        "standard input".into()
    } else {
        path.display().to_string()
    }
}

fn empty_input(path: &Path) -> String {
    format!(
        "{} is empty (no data): expected SAM, BAM or CRAM",
        shown(path)
    )
}

/// Why the start of an input that is neither BAM nor CRAM cannot be SAM, if it cannot.
fn not_sam(start: &[u8]) -> Option<&'static str> {
    let start = &start[..start.len().min(512)];
    if start
        .iter()
        .any(|&b| (b < 0x20 && !matches!(b, b'\t' | b'\n' | b'\r')) || b == 0x7f)
    {
        return Some("it is binary data");
    }
    match start.first() {
        Some(b'>') => Some("it looks like FASTA (sequences, not alignments)"),
        // SAM header lines are @HD, @SQ, @RG, @PG or @CO followed by a tab; FASTQ starts with @name.
        Some(b'@')
            if start.len() >= 4
                && !(matches!(&start[1..3], b"HD" | b"SQ" | b"RG" | b"PG" | b"CO")
                    && start[3] == b'\t') =>
        {
            Some("it looks like FASTQ (reads that are not aligned yet)")
        }
        _ => None,
    }
}

/// A record names its reference and its mate's by @SQ line; BAM stores the line's index, so a
/// name the header lacks cannot be written.
fn check_reference_ids(
    record: &AlignmentRecord,
    header: &noodles::sam::Header,
) -> Result<(), String> {
    let n = header.reference_sequences().len();
    for (what, id) in [
        ("reference", record.reference_sequence_id(header)),
        (
            "mate's reference",
            record.mate_reference_sequence_id(header),
        ),
    ] {
        match id {
            Some(Ok(i)) if i < n => {}
            None => {}
            _ => {
                return Err(format!(
                    "its {what} is not in the header (no @SQ line for it)"
                ));
            }
        }
    }
    Ok(())
}

/// Records per batch; bounds memory independently of the input size. A batch is one task of the
/// pool.
const BATCH: usize = 2_500;

/// Batches in flight at most. Beyond this many threads, reading the input is the limit.
const MAX_BATCHES: usize = 64;

/// Writes what a scored read adds to the output (`score`'s line, `filter`'s record) to the end of
/// a buffer, and returns whether the read was kept (`None` without filtering). It runs on the pool,
/// so the thread that reads the input only writes the buffers (#119).
type Emit<'a> = &'a (
        dyn Fn(&AlignmentRecord, &ReadScore, &mut Encoder) -> Result<Option<bool>, Failure> + Sync
    );

/// Output bytes: `get_mut` for text, or the BAM writer that appends encoded records to them.
type Encoder = noodles::bam::io::Writer<Vec<u8>>;

/// How to score a run's records.
struct Scoring<'a> {
    header: &'a noodles::sam::Header,
    settings: &'a Settings,
    filters: &'a ReadFilters,
    range: usize,
    /// Damage tables are only written to the JSON summary; counting them is a quarter of the work.
    count_damage: bool,
    emit: Emit<'a>,
    /// Whether `emit` needs the whole record; if not, a CRAM record has only its name and flags.
    full_record: &'a (dyn Fn(&ReadScore) -> bool + Sync),
}

/// What a stretch of the input gives: output, counts, and the error that ends it, if any. The
/// output is that of the records before the error.
struct Part {
    out: Encoder,
    counts: Summary,
    error: Option<Failure>,
}

impl Scoring<'_> {
    fn part(&self) -> Part {
        Part {
            out: Encoder::from(Vec::new()),
            counts: Summary::new(self.range),
            error: None,
        }
    }

    /// Score a record; its bases are also counted in `part`.
    fn process(
        &self,
        part: &mut Part,
        record: &dyn noodles::sam::alignment::Record,
        window: Option<&[u8]>,
    ) -> Result<Outcome, String> {
        let counts = &mut part.counts;
        let damage = self.count_damage.then_some(&mut counts.damage);
        // Counted in every run, for the mode check (src/mode_check.rs).
        let pattern = Some(&mut counts.pattern);
        process(record, self.settings, self.filters, window, damage, pattern)
    }

    /// [`Scoring::process`] for a BAM record (see `process_bam`).
    fn process_bam(
        &self,
        part: &mut Part,
        record: &noodles::bam::Record,
        window: Option<&[u8]>,
    ) -> Result<Outcome, String> {
        let counts = &mut part.counts;
        let damage = self.count_damage.then_some(&mut counts.damage);
        let pattern = Some(&mut counts.pattern);
        process_bam(record, self.settings, self.filters, window, damage, pattern)
    }

    /// Count a scored or skipped record in `part`, and add its output.
    fn add(
        &self,
        part: &mut Part,
        record: &AlignmentRecord,
        flags: noodles::sam::alignment::record::Flags,
        outcome: Result<Outcome, String>,
    ) {
        // Nothing after an error is written.
        if part.error.is_some() {
            return;
        }
        part.counts.add_input(flags);
        match outcome {
            Ok(Outcome::Scored { score, length, md }) => {
                let end = part.out.get_ref().len();
                match (self.emit)(record, &score, &mut part.out) {
                    Ok(kept) => {
                        part.counts.add_scored(&score, length, kept);
                        part.counts.add_md_check(md);
                    }
                    Err(e) => {
                        part.out.get_mut().truncate(end);
                        part.error = Some(e);
                    }
                }
            }
            Ok(Outcome::Skipped(reason)) => part.counts.add_skipped(reason),
            Err(msg) => {
                let name = record.name().map_or_else(|| "*".into(), |n| n.to_string());
                part.error = Some(Failure::Input(format!("read {name}: {msg}")));
            }
        }
    }
}

/// Read every record (or the first `max_reads`), score and count it (`scoring`), add the counts to
/// `summary`, and pass the output to `write` in input order. Output, summary and errors are
/// independent of the thread count.
///
/// With more than one thread, the stages overlap: the pool scores batches while one pool thread
/// reads the next and writes the oldest's output. That thread does all serial work and runs other
/// pool jobs (scoring, BGZF) while it waits. All others wait for it, so it does as little per
/// record as it can, and touches as little as it can of what they read and write: on processors
/// whose cores share a cache only in small groups, that is several times slower (#119).
#[allow(clippy::too_many_arguments)]
fn scan(
    reader: &mut InputReader,
    reference: &mut Option<Reference>,
    scoring: &Scoring,
    summary: &mut Summary,
    max_reads: Option<u64>,
    threads: usize,
    progress: &mut display::Progress,
    mut write: impl FnMut(&[u8]) -> Result<(), Failure> + Send,
) -> Result<(), Failure> {
    // The first error ends the run; the output before it is still written.
    let mut finish = |parts: Vec<Part>| {
        for part in parts {
            write(part.out.get_ref())?;
            if let Some(e) = part.error {
                return Err(e);
            }
            summary.merge(&part.counts);
        }
        Ok(())
    };
    let mut n_read = 0u64;
    if threads == 1 {
        loop {
            let batch = read_batch(reader, reference, scoring, max_reads, &mut n_read)?;
            if batch.is_empty() {
                return Ok(());
            }
            progress.tick(n_read);
            finish(batch.score(scoring)?)?;
        }
    }

    // A CRAM batch is one container per thread, scored by as many tasks.
    let ahead = match reader {
        InputReader::Cram(..) => 2,
        _ => (threads + 2).min(MAX_BATCHES),
    };
    // The serial loop runs on a pool thread, so the pool's `threads` threads are all there is;
    // the calling thread just waits.
    rayon::scope(|s| {
        let spawn = |batch: Batch| {
            let (tx, rx) = std::sync::mpsc::sync_channel(1);
            s.spawn(move |_| {
                let _ = tx.send(batch.score(scoring));
            });
            rx
        };
        let mut in_flight = std::collections::VecDeque::new();
        // A task that panicked drops its sender; the scope then re-raises that panic.
        let mut finish_oldest = |in_flight: &mut std::collections::VecDeque<_>| {
            let rx = in_flight.pop_front().unwrap();
            finish(pmdshodh::bgzf::wait_for(&rx).expect("scoring task panicked")?)
        };
        let end = loop {
            let batch = match read_batch(reader, reference, scoring, max_reads, &mut n_read) {
                Ok(batch) if batch.is_empty() => break Ok(()),
                Ok(batch) => batch,
                Err(e) => break Err(e),
            };
            progress.tick(n_read);
            let last = batch.error.is_some();
            in_flight.push_back(spawn(batch));
            if last {
                break Ok(());
            }
            if in_flight.len() > ahead {
                finish_oldest(&mut in_flight)?;
            }
        };
        // Earlier reads come first: report their errors before a read error.
        while !in_flight.is_empty() {
            finish_oldest(&mut in_flight)?;
        }
        end
    })
}

/// Records read together.
struct Batch {
    records: Records,
    /// Records before this batch.
    first: u64,
    len: usize,
    /// Why the input could not be read past these records.
    error: Option<Failure>,
}

enum Records {
    /// `len` BAM records, still to be read from the decompressed input.
    Bam(pmdshodh::bgzf::Cut),
    /// Records, and with `-r` each mapped record's reference window.
    Read {
        records: Vec<AlignmentRecord>,
        /// All windows back to back; `windows[i]` is record `i`'s range in it.
        bases: Vec<u8>,
        windows: Vec<Option<std::ops::Range<usize>>>,
    },
    /// CRAM containers still to decode.
    Cram(CramBatch),
}

/// CRAM containers read on the serial thread and decoded with the batch's scoring, on the pool,
/// so the serial thread can load the next batch's reference sequences meanwhile.
struct CramBatch {
    containers: Vec<noodles::cram::io::reader::Container>,
    repository: noodles::fasta::Repository,
    /// `M5` checks of the reference sequences this batch loaded, each with the first container
    /// that needs its sequence; a container is decoded only after the checks up to it pass.
    checks: std::sync::Mutex<Vec<(usize, pmdshodh::reference::Md5Check)>>,
}

impl Batch {
    /// Whether the input (or `max_reads`) has ended.
    fn is_empty(&self) -> bool {
        self.len == 0 && self.error.is_none()
    }

    /// Score the batch (on the pool).
    fn score(self, scoring: &Scoring) -> Result<Vec<Part>, Failure> {
        let mut part = scoring.part();
        match self.records {
            Records::Cram(c) => return c.score(scoring, self.first, self.len),
            Records::Bam(cut) => {
                let mut reader = noodles::bam::io::Reader::from(cut);
                let mut record = AlignmentRecord::Bam(Default::default());
                for n in self.first + 1..=self.first + self.len as u64 {
                    let AlignmentRecord::Bam(bam) = &mut record else {
                        unreachable!()
                    };
                    if let Err(e) = reader.read_record(bam) {
                        part.error = Some(Failure::Input(format!("record {n}: {e}")));
                    } else {
                        let flags = bam.flags();
                        let outcome = scoring.process_bam(&mut part, bam, None);
                        scoring.add(&mut part, &record, flags, outcome);
                    }
                    if part.error.is_some() {
                        break;
                    }
                }
            }
            Records::Read {
                records,
                bases,
                windows,
            } => {
                for (i, record) in records.iter().enumerate() {
                    let window = windows.get(i).cloned().flatten().map(|r| &bases[r]);
                    match record.flags() {
                        Err(e) => {
                            let n = self.first + i as u64 + 1;
                            part.error =
                                Some(Failure::Input(format!("record {n}: invalid FLAG: {e}")));
                        }
                        Ok(flags) => {
                            let outcome = match record {
                                AlignmentRecord::Bam(b) => {
                                    scoring.process_bam(&mut part, b, window)
                                }
                                r => scoring.process(&mut part, r, window),
                            };
                            scoring.add(&mut part, record, flags, outcome);
                        }
                    }
                    if part.error.is_some() {
                        break;
                    }
                }
            }
        }
        part.error = part.error.or(self.error);
        Ok(vec![part])
    }
}

impl CramBatch {
    /// Decode and score the containers together, one per task, so a decoded record need not be
    /// kept for scoring, nor its reference window copied (#121). A record is converted whole only
    /// if it was scored and `full_record` is true for its score (for `filter`, a read it writes);
    /// otherwise only its name and flags, which `score`'s line, the counts and errors use.
    /// `first` is the number of records before the batch and `keep` the number kept (fewer than
    /// decoded when `max_reads` ends in this batch).
    fn score(self, scoring: &Scoring, first: u64, keep: usize) -> Result<Vec<Part>, Failure> {
        use noodles::sam::alignment::RecordBuf;
        // Errors name the record or container (decoding) or the reference sequence (M5 checks), not
        // the batch, which depends on the thread count (#133).
        let error = |e: io::Error| Failure::Input(e.to_string());
        // A failed check stops the batch at the first container that needs its sequence; the
        // containers before it are decoded first, and their errors reported first (#164).
        let mut failed: Option<(usize, io::Error)> = None;
        for (k, check) in self.checks.into_inner().unwrap() {
            let result = pmdshodh::bgzf::wait_for(&check)
                .unwrap_or_else(|| Err(io::Error::other("M5 check stopped")));
            if let Err(e) = result
                && failed.as_ref().is_none_or(|(first, _)| k < *first)
            {
                failed = Some((k, e));
            }
        }
        let decoded = failed.as_ref().map_or(self.containers.len(), |(k, _)| *k);
        let each = |part: &mut Part,
                    record: &dyn noodles::sam::alignment::Record,
                    window: io::Result<Option<&[u8]>>| {
            // As in `read_batch`: a read whose window cannot be taken is an error unless it is
            // skipped anyway (#165). It is then not scored, so not converted (audit finding B9).
            let window = match window {
                Ok(window) => window,
                Err(_) if skipped_before_scoring(record, scoring.settings, scoring.filters) => None,
                Err(e) => return Err(e),
            };
            let outcome = scoring.process(part, record, window);
            let whole = matches!(&outcome, Ok(Outcome::Scored { score, .. })
                if (scoring.full_record)(score));
            let record = if whole {
                let mut record = RecordBuf::try_from_alignment_record(scoring.header, record)?;
                if let Some(window) = window {
                    pmdshodh::cram::add_md_nm(&mut record, window);
                }
                record
            } else {
                let mut kept = RecordBuf::default();
                *kept.name_mut() = record.name().map(ToOwned::to_owned);
                *kept.flags_mut() = record.flags()?;
                kept
            };
            let flags = record.flags();
            scoring.add(part, &AlignmentRecord::Cram(record), flags, outcome);
            Ok(())
        };
        let parts = pmdshodh::cram::decode(
            &self.containers[..decoded],
            keep,
            first,
            &self.repository,
            scoring.header,
            || scoring.part(),
            each,
        )
        .map_err(error)?;
        match failed {
            Some((_, e)) => Err(error(e)),
            None => Ok(parts),
        }
    }
}

/// Read up to [`BATCH`] records (CRAM: one container per pool thread); an empty batch means the
/// end of the input (or of `max_reads`). With a reference, fetch each mapped record's window
/// here, on the serial thread (CRAM: on the pool, while decoding). A read that cannot have its
/// window fetched is an input error unless scoring skips it anyway (#165).
fn read_batch(
    reader: &mut InputReader,
    reference: &mut Option<Reference>,
    scoring: &Scoring,
    max_reads: Option<u64>,
    n_read: &mut u64,
) -> Result<Batch, Failure> {
    let first = *n_read;
    let header = scoring.header;
    let room = max_reads.map_or(BATCH, |m| (m - first).min(BATCH as u64) as usize);
    let failed = |n: usize, e: io::Error| {
        Some(Failure::Input(format!(
            "record {}: {e}",
            first + n as u64 + 1
        )))
    };
    let mut error = None;
    let reader = match reader {
        InputReader::Alignment(reader) => reader,
        InputReader::Bam(reader) => {
            let mut cut = pmdshodh::bgzf::Cut::default();
            let mut len = 0;
            while len < room {
                match reader.cut_bam_record(&mut cut) {
                    Ok(true) => len += 1,
                    Ok(false) => break,
                    Err(e) => {
                        error = failed(len, e);
                        break;
                    }
                }
            }
            *n_read += len as u64;
            return Ok(Batch {
                records: Records::Bam(cut),
                first,
                len,
                error,
            });
        }
        InputReader::Cram(reader, held) => {
            if let Some(e) = held.take() {
                return Err(e);
            }
            return read_cram_batch(reader, held, header, reference, max_reads, n_read);
        }
    };
    let skipped = |record: &AlignmentRecord| match record {
        AlignmentRecord::Bam(b) => skipped_before_scoring_bam(b, scoring.settings, scoring.filters),
        r => skipped_before_scoring(r, scoring.settings, scoring.filters),
    };
    let mut records = Vec::with_capacity(room);
    let (mut bases, mut windows) = (Vec::new(), Vec::new());
    while records.len() < room {
        let mut record = AlignmentRecord::default();
        match reader.read_record(header, &mut record) {
            Ok(0) => break,
            Ok(_) => {}
            Err(e) => {
                error = failed(records.len(), e);
                break;
            }
        }
        if let Some(reference) = reference.as_mut() {
            let from = bases.len();
            let window = match fetch_window(reference, header, &record, &mut bases) {
                Ok(window) => window,
                // Checked only when fetching fails, so reads that are fetched are not checked
                // twice on this serial thread.
                Err(_) if skipped(&record) => {
                    bases.truncate(from);
                    None
                }
                Err(e) => {
                    let name = record.name().map_or_else(|| "*".into(), |n| n.to_string());
                    error = Some(Failure::Input(format!(
                        "record {} (read {name}): {e}",
                        first + records.len() as u64 + 1
                    )));
                    break;
                }
            };
            windows.push(window);
        }
        records.push(record);
    }
    *n_read += records.len() as u64;
    Ok(Batch {
        first,
        len: records.len(),
        records: Records::Read {
            records,
            bases,
            windows,
        },
        error,
    })
}

/// Read one CRAM container per pool thread and load their reference sequences; they are decoded
/// on the pool (`Batch::score`). Records are counted from the container headers.
///
/// No container is read past `max_reads` (#133), and containers with no records are read past
/// until one has records or the input ends (#132), so an empty batch is the end of the input.
///
/// A container that cannot be read, or whose reference sequence cannot be loaded, ends the batch
/// before it, and its error goes to `held`, to be returned by the next call. The containers before
/// it are decoded first, so an error in them is reported first, as with one thread, where a batch
/// is one container (#164).
fn read_cram_batch(
    reader: &mut pmdshodh::cram::Reader,
    held: &mut Option<Failure>,
    header: &noodles::sam::Header,
    reference: &mut Option<Reference>,
    max_reads: Option<u64>,
    n_read: &mut u64,
) -> Result<Batch, Failure> {
    let first = *n_read;
    let room = max_reads.map(|m| m - first);
    let mut containers = Vec::new();
    let mut records = 0u64;
    while (containers.len() < rayon::current_num_threads() || records == 0)
        && room.is_none_or(|r| records < r)
    {
        let read = match reader.read_containers(1) {
            Ok(read) => read,
            Err(e) => {
                *held = Some(Failure::Input(format!(
                    "CRAM container after record {}: {e}",
                    first + records
                )));
                break;
            }
        };
        let Some(container) = read.into_iter().next() else {
            break;
        };
        records += container.header().record_count() as u64;
        containers.push(container);
    }
    // The containers with a single reference sequence, and that sequence.
    let (with_id, ids): (Vec<usize>, Vec<usize>) = containers
        .iter()
        .enumerate()
        .filter_map(|(k, c)| Some((k, pmdshodh::cram::reference_sequence_id(c)?)))
        .unzip();
    let pmdshodh::reference::CramBatchReference {
        repository,
        checks,
        failed,
    } = reference
        .as_mut()
        .expect("CRAM input is opened with -r")
        .cram_batch(header, &ids);
    if let Some((i, e)) = failed {
        // Earlier in the input than a container that could not be read, so reported first.
        *held = Some(Failure::Input(format!("reference for the CRAM input: {e}")));
        containers.truncate(with_id[i]);
        records = containers
            .iter()
            .map(|c| c.header().record_count() as u64)
            .sum();
    }
    let checks: Vec<_> = checks.into_iter().map(|(i, c)| (with_id[i], c)).collect();
    let keep = room.map_or(records, |r| records.min(r));
    if keep == 0 {
        // Only empty containers before the error: an empty batch would end the input.
        if let Some(e) = held.take() {
            return Err(e);
        }
    }
    *n_read += keep;
    Ok(Batch {
        records: Records::Cram(CramBatch {
            containers,
            repository,
            checks: checks.into(),
        }),
        first,
        len: keep as usize,
        error: None,
    })
}

/// Append a mapped record's reference bases (alignment start, CIGAR reference span) to `bases`
/// and return their range; `None` for an unmapped record, or one with `N` or `P` in its CIGAR.
fn fetch_window(
    reference: &mut Reference,
    header: &noodles::sam::Header,
    record: &AlignmentRecord,
    bases: &mut Vec<u8>,
) -> io::Result<Option<std::ops::Range<usize>>> {
    use noodles::sam::alignment::record::cigar::op::Kind;
    if record.flags()?.is_unmapped() {
        return Ok(None);
    }
    let invalid = |msg: &str| io::Error::new(io::ErrorKind::InvalidData, msg.to_string());
    for op in record.cigar().iter() {
        let op = op?;
        // Scoring skips these reads (unsupported_cigar) without their reference bases, and the
        // span of an `N` can be a whole intron: 500 reads of 5M1000000N5M took 495 MB (#140).
        if matches!(op.kind(), Kind::Skip | Kind::Pad) {
            return Ok(None);
        }
        // Before `alignment_span` adds the lengths up unchecked.
        check_cigar_length(op.len()).map_err(|e| invalid(&e))?;
    }
    let id = record
        .reference_sequence_id(header)
        .transpose()?
        .ok_or_else(|| invalid("mapped read has no reference sequence"))?;
    let start = record
        .alignment_start()
        .transpose()?
        .ok_or_else(|| invalid("mapped read has no position"))?;
    let span = record.alignment_span().transpose()?.unwrap_or(0);
    let (name, _) = header
        .reference_sequences()
        .get_index(id)
        .ok_or_else(|| invalid("reference sequence ID is not in the header"))?;
    let name = std::str::from_utf8(name).map_err(|_| invalid("reference name is not UTF-8"))?;
    let from = bases.len();
    reference.fetch(name, usize::from(start) - 1, span, bases)?;
    Ok(Some(from..bases.len()))
}

/// Open `-r`; a missing file or index is an input error.
fn open_reference(path: Option<&Path>) -> Result<Option<Reference>, Failure> {
    let Some(path) = path else {
        return Ok(None);
    };
    if !path.exists() {
        return Err(Failure::Input(format!(
            "cannot open reference {}: no such file",
            path.display()
        )));
    }
    Reference::open(path)
        .map(Some)
        .map_err(|e| reference_error(path, e))
}

fn reference_error(path: &Path, e: io::Error) -> Failure {
    Failure::Input(format!(
        "cannot read reference {} or its index: {e} (index it with samtools faidx {})",
        path.display(),
        path.display()
    ))
}

/// Check the input header against the reference (docs/design.md section 11): a sequence in both
/// must have the same length, and at least one header sequence must be in the reference. Header
/// sequences missing from the reference are allowed, as with `samtools calmd` (issue #88); a read
/// mapped to one is an input error when it is read. Returns how many are missing.
fn check_reference(
    reference: &Reference,
    path: &Path,
    header: &noodles::sam::Header,
) -> Result<usize, Failure> {
    let mismatch = |what: String| {
        Failure::Input(format!(
            "reference {} does not match the input header ({what})",
            path.display()
        ))
    };
    // Counts, and the first of each kind for the messages: no string per sequence (#112).
    let (mut differ, mut missing) = (0, 0);
    let (mut first_differ, mut first_missing) = (None, None);
    for (name, seq) in header.reference_sequences() {
        let len = usize::from(seq.length());
        let found = match std::str::from_utf8(name) {
            Ok(name) => reference.length(name),
            Err(_) => reference.length(&name.to_string()),
        };
        match found {
            Some(l) if l == len => {}
            Some(l) => {
                differ += 1;
                first_differ.get_or_insert_with(|| {
                    format!("{name} has {len} bases in the header, {l} in the reference")
                });
            }
            None => {
                missing += 1;
                first_missing.get_or_insert_with(|| name.to_string());
            }
        }
    }
    let n = header.reference_sequences().len();
    if let Some(first) = first_differ {
        return Err(mismatch(format!(
            "{differ} of {n} sequences have a different length; {first}"
        )));
    }
    if n > 0 && missing == n {
        return Err(mismatch(if n == 1 {
            format!(
                "{} is not in the reference",
                first_missing.unwrap_or_default()
            )
        } else {
            format!("none of the {n} header sequences is in the reference")
        }));
    }
    Ok(missing)
}

/// Largest --range: far beyond ancient DNA read lengths; each position costs memory per table.
const MAX_RANGE: usize = 1000;
/// Largest -@: far beyond any node, while still failing fast instead of starting threads for minutes.
const MAX_THREADS: usize = 1024;

/// The damage table needs at least the terminal position.
fn check_range(range: usize) -> Result<(), Failure> {
    if range == 0 {
        return Err(Failure::Input("--range must be at least 1".into()));
    }
    if range > MAX_RANGE {
        return Err(Failure::Input(format!(
            "--range must be at most {MAX_RANGE}, got {range}"
        )));
    }
    Ok(())
}

/// At most `threads` threads do work at once. With one, this thread does everything (the pool
/// thread only runs scoring while this thread waits). With more, the pool's `threads` threads do
/// all the work, one of them the serial part (scan, bgzf.rs), while this thread waits.
fn init_threads(threads: usize) -> Result<(), Failure> {
    if threads == 0 {
        return Err(Failure::Input("--threads must be at least 1".into()));
    }
    if threads > MAX_THREADS {
        return Err(Failure::Input(format!(
            "--threads must be at most {MAX_THREADS}, got {threads}"
        )));
    }
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .map_err(|e| Failure::Runtime(format!("cannot start threads: {e}")))
}

/// The command as given, for the JSON `command`. Arguments that are not valid Unicode (a file name
/// in another encoding) are shown with U+FFFD in place of their invalid bytes; `std::env::args`
/// panicked on them (#134).
fn command_line() -> String {
    std::env::args_os()
        .map(|a| a.to_string_lossy().into_owned())
        .collect::<Vec<_>>()
        .join(" ")
}

/// The command for `@PG CL`. SAM header values are printable ASCII, so other characters (a file
/// name such as `café.sam`, a tab) are written as `\u{…}` escapes; writing them made `filter` fail
/// with "invalid value" (#134).
fn pg_command_line() -> String {
    command_line()
        .chars()
        .map(|c| {
            if (' '..='~').contains(&c) {
                c.to_string()
            } else {
                c.escape_unicode().to_string()
            }
        })
        .collect()
}

/// Add a program to the header after the last program of each chain: one `@PG` line per program
/// that no other program names in its `PP`, or a single line without `PP` if there is none.
/// samtools does the same, but if there are chains it leaves out programs with no link to or from
/// another program in the header. The IDs
/// and their order are those of noodles' `Programs::add`, which refuses a `PP` that names a missing
/// program or closes a loop, never returns for some loops (#190), and refuses an ID in use.
fn add_program(
    programs: &mut noodles::sam::header::Programs,
    name: &str,
    program: &Map<map::Program>,
) {
    let programs = programs.as_mut();
    let mut last: Vec<Vec<u8>> = programs.keys().map(|id| id.to_vec()).collect();
    let mut at: HashMap<Vec<u8>, usize> = last.iter().cloned().zip(0..).collect();
    for (id, program) in programs.iter() {
        let previous = program
            .other_fields()
            .get(&map::program::tag::PREVIOUS_PROGRAM_ID);
        // A program that names itself still ends its chain.
        if let Some(previous) = previous.filter(|previous| *previous != id)
            && let Some(i) = at.remove(previous.as_slice())
        {
            last.swap_remove(i);
            if let Some(moved) = last.get(i) {
                at.insert(moved.clone(), i);
            }
        }
    }
    let name_taken = programs.contains_key(name.as_bytes());
    let previous: Vec<Option<Vec<u8>>> = if last.is_empty() {
        vec![None]
    } else {
        last.into_iter().map(Some).collect()
    };
    for (i, previous) in previous.into_iter().enumerate() {
        let mut id = name.as_bytes().to_vec();
        if let Some(previous) = previous.as_ref().filter(|_| i > 0 || name_taken) {
            id.push(b'-');
            id.extend(previous);
        }
        let taken = id.clone();
        let mut n = 0;
        while programs.contains_key(id.as_slice()) {
            n += 1;
            id = [&taken[..], format!(".{n}").as_bytes()].concat();
        }
        let mut program = program.clone();
        if let Some(previous) = previous {
            program
                .other_fields_mut()
                .insert(map::program::tag::PREVIOUS_PROGRAM_ID, previous.into());
        }
        programs.insert(id.into(), program);
    }
}

/// Write JSON to an output opened before the run, and commit it.
fn write_json(
    (output, mut w): (Output, Box<dyn Write + Send>),
    value: &serde_json::Value,
) -> Result<(), Failure> {
    let text = serde_json::to_string_pretty(value)
        .map_err(|e| Failure::Runtime(format!("cannot format summary: {e}")))?
        + "\n";
    let write_err = output.write_err();
    w.write_all(text.as_bytes()).map_err(&write_err)?;
    w.flush().map_err(&write_err)?;
    drop(w);
    output.commit()
}

/// Facts shared by the end of every subcommand.
struct Finish<'a> {
    subcommand: &'a str,
    input: &'a Path,
    input_format: InputFormat,
    settings: Settings,
    filters: ReadFilters,
    threshold: Option<f64>,
    upper_threshold: Option<f64>,
    reference: Option<&'a Path>,
    /// Header sequences missing from the reference (no read is mapped to them).
    missing_sequences: usize,
    /// The files written, as the user named them, for the summary block.
    outputs: Vec<String>,
}

/// An output as the user named it: `None` and "-" are standard output.
fn output_name(path: Option<&Path>) -> String {
    match path.filter(|p| p.as_os_str() != "-") {
        Some(p) => p.display().to_string(),
        None => "standard output".to_string(),
    }
}

impl Finish<'_> {
    fn json(&self, summary: &Summary) -> serde_json::Value {
        summary.to_json(&RunInfo {
            subcommand: self.subcommand,
            command: command_line(),
            input: self.input.display().to_string(),
            input_format: self.input_format.name(),
            settings: self.settings,
            filters: self.filters,
            threshold: self.threshold,
            upper_threshold: self.upper_threshold,
            reference: self.reference.map(|p| p.display().to_string()),
        })
    }

    /// The summary block on stderr, unless quiet (src/display.rs).
    fn report(
        &self,
        json: &serde_json::Value,
        summary: &Summary,
        quiet: bool,
        elapsed: std::time::Duration,
    ) {
        if quiet {
            return;
        }
        let r = &json["reads"];
        let count = |v: &serde_json::Value| v.as_u64().unwrap_or(0);
        let first = &json["damage"]["first_position"];
        let report = display::RunReport {
            subcommand: self.subcommand.to_string(),
            input: shown(self.input),
            format: self.input_format.name(),
            reference: self.reference.map(|p| p.display().to_string()),
            library: match self.settings.library {
                Library::DoubleStranded => "ds",
                Library::SingleStranded => "ss",
            },
            treatment: match self.settings.treatment {
                Treatment::None => "none",
                Treatment::Half => "half",
                Treatment::Full => "full",
            },
            compat: self.settings.pmdtools_compat,
            threshold: self.threshold,
            upper_threshold: self.upper_threshold,
            reads: count(&r["input"]),
            scored: count(&r["scored"]),
            no_sites: count(&r["no_informative_sites"]),
            kept: r["kept"].as_u64(),
            skipped: SkipReason::ALL
                .iter()
                .zip(summary.skipped())
                .filter(|(_, n)| **n > 0)
                .map(|(reason, n)| (reason.name(), *n))
                .collect(),
            at_threshold: summary.kept_at_threshold(),
            first_base: (count(&first["n"]) > 0).then(|| {
                (
                    first["c_to_t"].as_f64().unwrap_or(0.0),
                    first["se"].as_f64().unwrap_or(0.0),
                    count(&first["n"]),
                )
            }),
            mode_notes: ModeCheck::new(
                &summary.pattern,
                self.settings.library,
                self.settings.treatment,
            )
            .notes(),
            md_disagreeing: summary.md_disagreeing(),
            paired: count(&r["flags"]["paired"]),
            missing_sequences: self.missing_sequences,
            outputs: self.outputs.clone(),
            elapsed,
        };
        eprintln!("{}", report.render(display::Style::detect()));
    }
}

fn run_score(args: &ScoreArgs) -> Result<(), Failure> {
    let (settings, filters) = args.model.settings().map_err(Failure::Input)?;
    check_range(args.summary.range)?;
    init_threads(args.model.threads)?;
    check_outputs(
        &args.input,
        args.model.reference.as_deref(),
        // Without -o the scores go to standard output.
        &[
            Some(args.output.as_deref().unwrap_or(Path::new("-"))),
            args.summary.summary.as_deref(),
        ],
    )?;
    let mut progress = display::Progress::new("score", args.quiet);
    let (mut reader, header, mut reference, input_format, missing_sequences) =
        open_alignments(&args.input, &args.model)?;
    // Both outputs are created before any record is read, so a bad path fails at once.
    let (output, out) = Output::open(args.output.as_deref())?;
    let summary_out = args
        .summary
        .summary
        .as_deref()
        .map(|p| Output::open(Some(p)))
        .transpose()?;
    let mut out = BufWriter::new(out);
    let write_err = output.write_err();

    writeln!(out, "read_name\tflag\tpmds\tn_sites").map_err(&write_err)?;
    let mut summary = Summary::new(args.summary.range);
    let scoring = Scoring {
        header: &header,
        settings: &settings,
        filters: &filters,
        range: args.summary.range,
        count_damage: args.summary.summary.is_some(),
        emit: &|record, s, out| {
            let line = out.get_mut();
            // Writing to a Vec cannot fail.
            let _ = match record.name() {
                Some(name) => write!(line, "{name}"),
                None => write!(line, "*"),
            };
            let flag = record.flags().map(u16::from).unwrap_or_default();
            let _ = writeln!(line, "\t{flag}\t{}\t{}", s.pmds, s.n_sites);
            Ok(None)
        },
        full_record: &|_| false,
    };
    let scanned = scan(
        &mut reader,
        &mut reference,
        &scoring,
        &mut summary,
        None,
        args.model.threads,
        &mut progress,
        |lines| out.write_all(lines).map_err(&write_err),
    );
    if let Err(e) = scanned {
        // Drop what is still buffered instead of flushing it: an error in the first records
        // then leaves stdout empty rather than holding a header and no reads.
        let _ = out.into_parts();
        return Err(e);
    }
    out.flush().map_err(&write_err)?;
    drop(out);
    output.commit()?;
    let fin = Finish {
        subcommand: "score",
        input: &args.input,
        input_format,
        settings,
        filters,
        threshold: None,
        upper_threshold: None,
        reference: args.model.reference.as_deref(),
        missing_sequences,
        outputs: [Some(output_name(args.output.as_deref()))]
            .into_iter()
            .chain([args
                .summary
                .summary
                .as_deref()
                .map(|p| output_name(Some(p)))])
            .flatten()
            .collect(),
    };
    let json = fin.json(&summary);
    if let Some(s) = summary_out {
        write_json(s, &json)?;
    }
    progress.clear();
    fin.report(&json, &summary, args.quiet, progress.elapsed());
    Ok(())
}

fn run_damage(args: &DamageArgs) -> Result<(), Failure> {
    let (settings, filters) = args.model.settings().map_err(Failure::Input)?;
    check_range(args.range)?;
    init_threads(args.model.threads)?;
    check_outputs(
        &args.input,
        args.model.reference.as_deref(),
        &[args.output.as_deref()],
    )?;
    let mut progress = display::Progress::new("damage", args.quiet);
    let (mut reader, header, mut reference, input_format, missing_sequences) =
        open_alignments(&args.input, &args.model)?;
    let json_out = Output::open(args.output.as_deref())?;
    let mut summary = Summary::new(args.range);
    let scoring = Scoring {
        header: &header,
        settings: &settings,
        filters: &filters,
        range: args.range,
        count_damage: true,
        emit: &|_, _, _| Ok(None),
        full_record: &|_| false,
    };
    scan(
        &mut reader,
        &mut reference,
        &scoring,
        &mut summary,
        args.max_reads,
        args.model.threads,
        &mut progress,
        |_| Ok(()),
    )?;
    let fin = Finish {
        subcommand: "damage",
        input: &args.input,
        input_format,
        settings,
        filters,
        threshold: None,
        upper_threshold: None,
        reference: args.model.reference.as_deref(),
        missing_sequences,
        outputs: vec![output_name(args.output.as_deref())],
    };
    let json = fin.json(&summary);
    write_json(json_out, &json)?;
    progress.clear();
    fin.report(&json, &summary, args.quiet, progress.elapsed());
    Ok(())
}

/// The report reads only the summaries, never alignments. The output is opened first, as for
/// the other subcommands, so a failed or interrupted run leaves nothing under its name.
fn run_report(args: &ReportArgs) -> Result<(), Failure> {
    for (i, path) in args.summaries.iter().enumerate() {
        if args.summaries[..i]
            .iter()
            .any(|earlier| earlier == path || same_file(earlier, path))
        {
            return Err(Failure::Input(format!("{} is given twice", path.display())));
        }
        check_outputs(path, None, &[Some(&args.output)])?;
    }
    let (output, mut w) = Output::open(Some(&args.output))?;
    let mut samples = Vec::new();
    for path in &args.summaries {
        let shown = path.display().to_string();
        let text =
            std::fs::read(path).map_err(|e| Failure::Input(format!("cannot read {shown}: {e}")))?;
        let json: serde_json::Value = serde_json::from_slice(&text)
            .map_err(|e| Failure::Input(format!("{shown} is not valid JSON: {e}")))?;
        samples.push(pmdshodh::report::parse(&shown, &json).map_err(Failure::Input)?);
    }
    let names: Vec<(&str, &str)> = samples
        .iter()
        .map(|s| (s.source.as_str(), s.input.as_str()))
        .collect();
    let labels = pmdshodh::report::labels(&names);
    for (s, label) in samples.iter_mut().zip(labels) {
        s.label = label;
    }
    let html = pmdshodh::report::render(&samples);
    let shown = output.shown.clone();
    let write_err = output.write_err();
    w.write_all(html.as_bytes()).map_err(&write_err)?;
    w.flush().map_err(&write_err)?;
    drop(w);
    output.commit()?;
    if !args.quiet {
        eprintln!(
            "pmdshodh report: {} sample{} written to {shown}",
            samples.len(),
            if samples.len() == 1 { "" } else { "s" }
        );
    }
    Ok(())
}

/// `filter --tag` for a BAM record written as BAM (#120). noodles' BAM writer copies a BAM
/// record's CIGAR, sequence, quality scores and data as bytes, but copying the record to a
/// `RecordBuf` to set the tag decoded and re-encoded every field, on the one thread that writes.
/// Here the record is encoded as read and the tag field is appended to its data, with which a BAM
/// record ends (no `CG` field follows: the caller leaves out CIGARs too long for BAM). The encoded
/// record, block size first, is appended to `encoder`. False for a record that is not BAM or already
/// has the tag; the caller then sets it through a `RecordBuf`, which replaces the field where it is.
fn encode_tagged(
    encoder: &mut Encoder,
    header: &noodles::sam::Header,
    record: &AlignmentRecord,
    tag: noodles::sam::alignment::record::data::field::Tag,
    tag_name: TagName,
    pmds: f64,
) -> io::Result<bool> {
    use noodles::sam::alignment::io::Write as _;
    let AlignmentRecord::Bam(bam) = record else {
        return Ok(false);
    };
    if bam.data().get(&tag).is_some() {
        return Ok(false);
    }
    let start = encoder.get_ref().len();
    encoder.write_alignment_record(header, record)?;
    let out = &mut *encoder.get_mut();
    out.extend_from_slice(tag.as_ref());
    match tag_name {
        TagName::Pm => {
            out.push(b'f');
            out.extend_from_slice(&(pmds as f32).to_le_bytes());
        }
        TagName::Ds => {
            out.push(b'Z');
            out.extend_from_slice(pmdtools_ds_text(pmds).as_bytes());
            out.push(0);
        }
    }
    let block_size = u32::try_from(out.len() - start - 4)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    out[start..start + 4].copy_from_slice(&block_size.to_le_bytes());
    Ok(true)
}

/// Format a score as PMDtools --writesamfield does: Python's str(round(x, 3)).
fn pmdtools_ds_text(x: f64) -> String {
    let mut s = format!("{x:.3}");
    while s.ends_with('0') && !s.ends_with(".0") {
        s.pop();
    }
    s
}

/// Where a command writes. A regular file, or a path that does not exist yet, is written under a
/// temporary name and renamed when the run succeeds, so a failed run leaves nothing under the
/// final name; a symlink is followed and the file it points to is replaced. Anything else that
/// exists (a FIFO, a device such as /dev/null, /dev/stdout, a process substitution) is written in
/// place: renaming over it would replace it.
struct Output {
    /// The output as the user named it, for messages.
    shown: String,
    /// Temporary file and final name, when written by rename.
    rename: Option<(PathBuf, PathBuf)>,
    to_stdout: bool,
}

impl Output {
    /// `None`, "-" and the paths that name the process's own streams (see `own_stream`) are
    /// written to the open stream.
    fn open(path: Option<&Path>) -> Result<(Self, Box<dyn Write + Send>), Failure> {
        let Some(path) = path.filter(|p| own_stream(p).is_none()) else {
            let stream = path.and_then(own_stream).unwrap_or(Stream::Stdout);
            let writer: Box<dyn Write + Send> = match stream {
                Stream::Stdout => Box::new(io::stdout()),
                Stream::Stderr => Box::new(io::stderr()),
            };
            let out = Output {
                shown: stream.name().into(),
                rename: None,
                to_stdout: stream == Stream::Stdout,
            };
            return Ok((out, writer));
        };
        let shown = path.display().to_string();
        let cannot = |e: io::Error| Failure::Runtime(format!("cannot create {shown}: {e}"));
        if own_descriptor(path) {
            // Appended to in place: reopening with truncation, or renaming over what the
            // descriptor points to, would lose what is already there (#163).
            let file = std::fs::OpenOptions::new()
                .append(true)
                .open(path)
                .map_err(cannot)?;
            let out = Output {
                shown,
                rename: None,
                to_stdout: false,
            };
            return Ok((out, Box::new(file)));
        }
        let dest = match std::fs::metadata(path) {
            _ if is_windows_device(path) => None,
            Ok(m) if m.is_dir() => {
                return Err(Failure::Input(format!("output {shown} is a directory")));
            }
            Ok(m) if m.is_file() => Some(std::fs::canonicalize(path).map_err(cannot)?),
            Ok(_) => None,
            // A dangling symlink: creating the file creates its target.
            Err(_) if path.symlink_metadata().is_ok() => None,
            Err(_) => Some(path.to_path_buf()),
        };
        let (file, rename) = match dest {
            Some(dest) => {
                let mut name = dest.file_name().unwrap_or_default().to_os_string();
                name.push(".pmdshodh-tmp");
                let tmp = dest.with_file_name(name);
                // Registered before it exists, so a signal at any point can remove it.
                temporary().push(tmp.clone());
                let file = File::create(&tmp).map_err(|e| {
                    forget_temporary(&tmp);
                    cannot(e)
                })?;
                (file, Some((tmp, dest)))
            }
            None => (File::create(path).map_err(cannot)?, None),
        };
        let out = Output {
            shown,
            rename,
            to_stdout: false,
        };
        Ok((out, Box::new(file)))
    }

    /// Error while writing; a reader that closed stdout ends the run quietly.
    fn write_err(&self) -> impl Fn(io::Error) -> Failure + Send + Sync + use<> {
        let (shown, to_stdout) = (self.shown.clone(), self.to_stdout);
        move |e| {
            if to_stdout && e.kind() == io::ErrorKind::BrokenPipe {
                Failure::BrokenPipe
            } else {
                Failure::Runtime(format!("cannot write {shown}: {e}"))
            }
        }
    }

    /// Give a renamed output its final name (call after the writer is closed).
    fn commit(mut self) -> Result<(), Failure> {
        if let Some((tmp, dest)) = self.rename.take() {
            let renamed = std::fs::rename(&tmp, &dest);
            if renamed.is_err() {
                let _ = std::fs::remove_file(&tmp);
            }
            forget_temporary(&tmp);
            if let Err(e) = renamed {
                return Err(Failure::Runtime(format!(
                    "cannot write {}: {e}",
                    self.shown
                )));
            }
        }
        Ok(())
    }
}

impl Drop for Output {
    fn drop(&mut self) {
        // Removes the temporary file if commit() was not reached.
        if let Some((tmp, _)) = &self.rename {
            let _ = std::fs::remove_file(tmp);
            forget_temporary(tmp);
        }
    }
}

/// Temporary files of outputs not yet renamed into place, removed if a signal ends the run.
static TEMPORARY: std::sync::Mutex<Vec<PathBuf>> = std::sync::Mutex::new(Vec::new());

fn temporary() -> std::sync::MutexGuard<'static, Vec<PathBuf>> {
    TEMPORARY.lock().unwrap_or_else(|e| e.into_inner())
}

fn forget_temporary(tmp: &Path) {
    temporary().retain(|p| p != tmp);
}

/// On SIGINT, SIGTERM or SIGHUP (Ctrl-C, a scheduler's time limit, a closed terminal), remove
/// the temporary files and end by the same signal, so the shell or scheduler still sees the
/// process as killed (status 130, 143 or 129). On Windows, Ctrl-C or Ctrl-Break removes them and
/// exits with status 130.
fn clean_up_on_signals() {
    fn remove_temporary() {
        for tmp in temporary().iter() {
            let _ = std::fs::remove_file(tmp);
        }
    }
    #[cfg(unix)]
    {
        use signal_hook::consts::{SIGHUP, SIGINT, SIGTERM};
        if let Ok(mut signals) = signal_hook::iterator::Signals::new([SIGINT, SIGTERM, SIGHUP]) {
            std::thread::spawn(move || {
                if let Some(signal) = signals.forever().next() {
                    remove_temporary();
                    let _ = signal_hook::low_level::emulate_default_handler(signal);
                    std::process::exit(128 + signal);
                }
            });
        }
    }
    #[cfg(windows)]
    {
        let _ = ctrlc::set_handler(|| {
            remove_temporary();
            std::process::exit(130);
        });
    }
}

/// One of the process's own output streams.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Stream {
    Stdout,
    Stderr,
}

impl Stream {
    fn name(self) -> &'static str {
        match self {
            Stream::Stdout => "standard output",
            Stream::Stderr => "standard error",
        }
    }
}

/// The stream an output path names: "-", and on Unix /dev/stdout, /dev/stderr, /dev/fd/1 or 2
/// and /proc/self/fd/1 or 2. Opened again by name, these lead to wherever the stream is
/// redirected; a regular file there was written under a temporary name and renamed over, which
/// lost what was in it before (#163). They are written to the open stream instead.
fn own_stream(path: &Path) -> Option<Stream> {
    if path.as_os_str() == "-" {
        return Some(Stream::Stdout);
    }
    if !cfg!(unix) {
        return None;
    }
    match path.to_str()? {
        "/dev/stdout" | "/dev/fd/1" | "/proc/self/fd/1" => Some(Stream::Stdout),
        "/dev/stderr" | "/dev/fd/2" | "/proc/self/fd/2" => Some(Stream::Stderr),
        _ => None,
    }
}

/// Another of the process's open descriptors, /dev/fd/N or /proc/self/fd/N (as `3>> log` gives):
/// appended to in place, never renamed over (#163).
fn own_descriptor(path: &Path) -> bool {
    cfg!(unix)
        && path.to_str().is_some_and(|p| {
            p.strip_prefix("/dev/fd/")
                .or_else(|| p.strip_prefix("/proc/self/fd/"))
                .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
        })
}

/// An existing output that is not a regular file or directory: a FIFO or a device.
fn is_special(path: &Path) -> bool {
    is_windows_device(path) || std::fs::metadata(path).is_ok_and(|m| !m.is_file() && !m.is_dir())
}

/// Windows device names (NUL, CON, COM1, ...), which have no file metadata; a temporary file
/// next to one (NUL.pmdshodh-tmp) is the device again, so it cannot be renamed into place.
fn is_windows_device(path: &Path) -> bool {
    if !cfg!(windows) {
        return false;
    }
    let Some(name) = path.file_name().and_then(|n| n.to_str()) else {
        return false;
    };
    let name = name.to_ascii_uppercase();
    matches!(name.as_str(), "CON" | "PRN" | "AUX" | "NUL")
        || (name.len() == 4
            && (name.starts_with("COM") || name.starts_with("LPT"))
            && matches!(name.as_bytes()[3], b'1'..=b'9'))
}

/// Whether two paths name the same existing regular file (also through links or `./`).
fn same_file(a: &Path, b: &Path) -> bool {
    let (Ok(ma), Ok(mb)) = (std::fs::metadata(a), std::fs::metadata(b)) else {
        return false;
    };
    if !ma.is_file() || !mb.is_file() {
        return false;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        ma.dev() == mb.dev() && ma.ino() == mb.ino()
    }
    #[cfg(not(unix))]
    {
        std::fs::canonicalize(a).ok() == std::fs::canonicalize(b).ok()
    }
}

/// Whether two paths, which need not exist yet, name the same place: the same file name in the same
/// directory, however the directory is spelled (`./x` and `x`, `d/../x` and `x`; #135).
fn same_place(a: &Path, b: &Path) -> bool {
    fn place(p: &Path) -> Option<PathBuf> {
        let dir = p.parent().filter(|d| !d.as_os_str().is_empty());
        Some(
            std::fs::canonicalize(dir.unwrap_or(Path::new(".")))
                .ok()?
                .join(p.file_name()?),
        )
    }
    a == b || place(a).is_some_and(|pa| place(b) == Some(pa))
}

/// Refuse to write over the input or the reference, or two outputs to one file: renaming the
/// output into place would silently replace the file being read. A stream ("-", /dev/stdout,
/// /dev/stderr, ...) also takes only one output: two would be written one after the other into
/// it (#136, #163).
fn check_outputs(
    input: &Path,
    reference: Option<&Path>,
    outputs: &[Option<&Path>],
) -> Result<(), Failure> {
    for stream in [Stream::Stdout, Stream::Stderr] {
        let on_it: Vec<&Path> = outputs
            .iter()
            .flatten()
            .copied()
            .filter(|p| own_stream(p) == Some(stream))
            .collect();
        if let [first, second, ..] = on_it[..] {
            return Err(Failure::Input(format!(
                "{} is given for two outputs ({} and {}): write one of them to a file",
                stream.name(),
                first.display(),
                second.display()
            )));
        }
    }
    let outputs: Vec<&Path> = outputs
        .iter()
        .flatten()
        .copied()
        .filter(|p| own_stream(p).is_none())
        .collect();
    for (i, out) in outputs.iter().enumerate() {
        for (what, other) in [("input", Some(input)), ("reference", reference)] {
            if other.is_some_and(|o| same_file(out, o)) {
                return Err(Failure::Input(format!(
                    "output {} is the {what} file: write to a different file",
                    out.display()
                )));
            }
        }
        if outputs[i + 1..]
            .iter()
            .any(|later| same_file(out, later) || (same_place(out, later) && !is_special(out)))
        {
            return Err(Failure::Input(format!(
                "{} is given for two outputs",
                out.display()
            )));
        }
    }
    Ok(())
}

fn run_filter(args: &FilterArgs) -> Result<(), Failure> {
    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record_buf::data::field::Value;
    use noodles::sam::header::record::value::map::program::tag as pg;

    let (settings, filters) = args.model.settings().map_err(Failure::Input)?;
    for (name, bound) in [
        ("--threshold", args.threshold),
        ("--upper-threshold", args.upper_threshold),
    ] {
        if bound.is_some_and(|b| !b.is_finite()) {
            return Err(Failure::Input(format!(
                "{name} must be a finite number, got {}",
                bound.unwrap()
            )));
        }
    }
    // PMDtools 0.60 filters only when --threshold > -10000 or --upperthreshold < 1,000,000;
    // otherwise it acts as if neither was given and writes no reads (docs/blackbox.md 1.7b,
    // audit finding B7). Compat does the same; default mode applies any finite bound.
    let compat_keeps_none = settings.pmdtools_compat
        && args.threshold.is_none_or(|t| t <= -10000.0)
        && args.upper_threshold.is_none_or(|u| u >= 1e6);
    if compat_keeps_none && !args.quiet {
        eprintln!(
            "pmdshodh filter: with --pmdtools-compat, --threshold <= -10000 and \
             --upper-threshold >= 1000000 count as not given, as in PMDtools 0.60, so no reads \
             are kept"
        );
    }
    check_range(args.summary.range)?;
    init_threads(args.model.threads)?;
    let format = output_format(&args.output, args.output_format)?;
    check_outputs(
        &args.input,
        args.model.reference.as_deref(),
        &[Some(&args.output), args.summary.summary.as_deref()],
    )?;

    let mut progress = display::Progress::new("filter", args.quiet);
    let (mut reader, mut header, mut reference, input_format, missing_sequences) =
        open_alignments(&args.input, &args.model)?;

    // The @PG line goes into the input header itself: reading uses only its reference
    // sequences, and a copy costs as much as the header (#111).
    let program = Map::<map::Program>::builder()
        .insert(pg::NAME, "pmdshodh")
        .insert(pg::VERSION, env!("CARGO_PKG_VERSION"))
        .insert(pg::COMMAND_LINE, pg_command_line())
        .build()
        .map_err(|e| Failure::Runtime(format!("cannot build @PG line: {e}")))?;
    add_program(header.programs_mut(), "pmdshodh", &program);

    // Both outputs are created before any record is read, so a bad path fails at once.
    let (output, sink) = Output::open(Some(&args.output))?;
    let summary_out = args
        .summary
        .summary
        .as_deref()
        .map(|p| Output::open(Some(p)))
        .transpose()?;
    let mut writer = OutWriter::new(format, sink, args.model.threads);
    let write_err = output.write_err();
    writer.write_header(&header).map_err(&write_err)?;

    let tag = match args.tag_name {
        TagName::Pm => Tag::new(b'p', b'm'),
        TagName::Ds => Tag::new(b'D', b'S'),
    };
    let mut summary = Summary::new(args.summary.range);
    let keep = |score: &ReadScore| {
        !compat_keeps_none
            && args.threshold.is_none_or(|t| score.pmds >= t)
            && args
                .upper_threshold
                .is_none_or(|u| score.pmds < u && (score.n_sites > 0 || settings.pmdtools_compat))
    };
    let emit = |record: &AlignmentRecord, score: &ReadScore, out: &mut Encoder| {
        if !keep(score) {
            return Ok(Some(false));
        }
        // score and damage read SAM without a header (`samtools view | ...`); a kept record
        // can only be written if its references are @SQ lines.
        let bad = |msg: &dyn std::fmt::Display| {
            let name = record.name().map_or_else(|| "*".into(), |n| n.to_string());
            Failure::Input(format!("read {name}: {msg}"))
        };
        check_reference_ids(record, &header).map_err(|msg| bad(&msg))?;
        // A field that scoring does not read can still be one that cannot be written, such as
        // NM:i:x: an input error naming the read, not a failure to write the output (#137).
        let encode_err = |e: io::Error| bad(&e);
        // BAM keeps a CIGAR of more than 65,535 operations in a CG tag. Written as read, such
        // a record got the writer's CG tag besides the one in its data: two CG tags.
        let long_cigar = record.cigar().len() > usize::from(u16::MAX);
        let tagged = args.tag
            && !long_cigar
            && format == noodles_util::alignment::io::Format::Bam
            && encode_tagged(out, &header, record, tag, args.tag_name, score.pmds)
                .map_err(encode_err)?;
        if tagged {
            // Encoded as read with the tag appended.
        } else if args.tag || long_cigar {
            let mut buf =
                RecordBuf::try_from_alignment_record(&header, record).map_err(encode_err)?;
            if long_cigar {
                buf.data_mut().remove(&Tag::new(b'C', b'G'));
            }
            if args.tag {
                let value = match args.tag_name {
                    TagName::Pm => Value::Float(score.pmds as f32),
                    TagName::Ds => Value::String(pmdtools_ds_text(score.pmds).into()),
                };
                buf.data_mut().insert(tag, value);
            }
            encode(format, out, &header, &buf).map_err(encode_err)?;
        } else {
            encode(format, out, &header, record).map_err(encode_err)?;
        }
        Ok(Some(true))
    };
    let scoring = Scoring {
        header: &header,
        settings: &settings,
        filters: &filters,
        range: args.summary.range,
        count_damage: args.summary.summary.is_some(),
        emit: &emit,
        full_record: &keep,
    };
    scan(
        &mut reader,
        &mut reference,
        &scoring,
        &mut summary,
        None,
        args.model.threads,
        &mut progress,
        |records| writer.write_encoded(records).map_err(&write_err),
    )?;
    writer.finish().map_err(&write_err)?;
    drop(writer);
    output.commit()?;

    let fin = Finish {
        subcommand: "filter",
        input: &args.input,
        input_format,
        settings,
        filters,
        threshold: args.threshold,
        upper_threshold: args.upper_threshold,
        reference: args.model.reference.as_deref(),
        missing_sequences,
        outputs: [Some(output_name(Some(&args.output)))]
            .into_iter()
            .chain([args
                .summary
                .summary
                .as_deref()
                .map(|p| output_name(Some(p)))])
            .flatten()
            .collect(),
    };
    let json = fin.json(&summary);
    if let Some(s) = summary_out {
        write_json(s, &json)?;
    }
    progress.clear();
    fin.report(&json, &summary, args.quiet, progress.elapsed());
    Ok(())
}

/// The format of `filter`'s output: from a .bam or .sam extension (any case). Streams and devices
/// such as /dev/null have none, so --output-format decides there, BAM by default.
fn output_format(
    path: &Path,
    flag: Option<OutputFormat>,
) -> Result<noodles_util::alignment::io::Format, Failure> {
    use noodles_util::alignment::io::Format;
    let name = |f: OutputFormat| match f {
        OutputFormat::Bam => "bam",
        OutputFormat::Sam => "sam",
    };
    let to_stream = own_stream(path).is_some();
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase);
    let from_ext = match ext.as_deref() {
        _ if to_stream => None,
        Some("bam") => Some(OutputFormat::Bam),
        Some("sam") => Some(OutputFormat::Sam),
        Some("cram") => {
            return Err(Failure::Input(format!(
                "cannot write {}: CRAM output is not supported; use .bam or .sam",
                path.display()
            )));
        }
        _ => None,
    };
    let format = match (from_ext, flag) {
        (Some(e), Some(f)) if e != f => {
            return Err(Failure::Input(format!(
                "--output-format {} contradicts the .{} extension of {}",
                name(f),
                name(e),
                path.display()
            )));
        }
        (Some(e), _) => e,
        (None, f) if to_stream || is_special(path) => f.unwrap_or(OutputFormat::Bam),
        (None, _) => {
            return Err(Failure::Input(format!(
                "cannot tell the output format of {}: use a .bam or .sam extension",
                path.display()
            )));
        }
    };
    Ok(match format {
        OutputFormat::Bam => Format::Bam,
        OutputFormat::Sam => Format::Sam,
    })
}

/// Append a record to `out` as SAM or BAM. An error is the record's, told apart from an output that
/// cannot be written (#137); `out` can then hold part of the record.
fn encode<R: noodles::sam::alignment::Record>(
    format: noodles_util::alignment::io::Format,
    out: &mut Encoder,
    header: &noodles::sam::Header,
    record: &R,
) -> io::Result<()> {
    use noodles::sam::alignment::io::Write as _;
    use noodles_util::alignment::io::Format;
    match format {
        Format::Bam => out.write_alignment_record(header, record),
        _ => noodles::sam::io::Writer::new(out.get_mut()).write_alignment_record(header, record),
    }
}

/// Alignment output. BAM goes through pmdshodh's BGZF writer, whose bytes do not depend on the
/// number of threads. Records come encoded (`encode`).
enum OutWriter {
    Sam(noodles::sam::io::Writer<BufWriter<Box<dyn Write + Send>>>),
    Bam(noodles::bam::io::Writer<pmdshodh::bgzf::Writer<Box<dyn Write + Send>>>),
}

impl OutWriter {
    fn new(
        format: noodles_util::alignment::io::Format,
        sink: Box<dyn Write + Send>,
        threads: usize,
    ) -> Self {
        use noodles_util::alignment::io::Format;
        match format {
            Format::Bam => OutWriter::Bam(noodles::bam::io::Writer::from(
                pmdshodh::bgzf::Writer::new(sink, threads > 1),
            )),
            _ => OutWriter::Sam(noodles::sam::io::Writer::new(BufWriter::new(sink))),
        }
    }

    fn write_header(&mut self, header: &noodles::sam::Header) -> io::Result<()> {
        match self {
            OutWriter::Sam(w) => w.write_header(header),
            OutWriter::Bam(w) => w.write_header(header),
        }
    }

    fn write_encoded(&mut self, records: &[u8]) -> io::Result<()> {
        match self {
            OutWriter::Sam(w) => w.get_mut().write_all(records),
            OutWriter::Bam(w) => w.get_mut().write_all(records),
        }
    }

    fn finish(&mut self) -> io::Result<()> {
        match self {
            // Dropping the writer would flush what is left and discard any error (#154).
            OutWriter::Sam(w) => w.get_mut().flush(),
            // Writes the BGZF end-of-file block and waits for the compression workers.
            OutWriter::Bam(w) => w.get_mut().finish(),
        }
    }
}
