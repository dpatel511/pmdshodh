//! Command-line behaviour: output content, streams, exit codes (CLAUDE.md §11–12, docs/design.md §4).

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles_util::alignment;

const BIN: &str = env!("CARGO_BIN_EXE_pmdshodh");

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name)
}

/// A fresh directory per test under Cargo's target temp dir.
fn tmp_dir(test: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(test);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn run(args: &[&str]) -> Output {
    Command::new(BIN).args(args).output().unwrap()
}

fn read_records(path: &Path) -> (noodles::sam::Header, Vec<RecordBuf>) {
    let mut reader = alignment::io::reader::Builder::default()
        .build_from_path(path)
        .unwrap();
    let header = reader.read_header().unwrap();
    let records = reader
        .records(&header)
        .map(|r| RecordBuf::try_from_alignment_record(&header, &r.unwrap()).unwrap())
        .collect();
    (header, records)
}

fn name(r: &RecordBuf) -> String {
    r.name().unwrap().to_string()
}

/// PMDtools --threshold 3 --writesamfield output, as (read name, DS text).
fn pmdtools_ds3() -> Vec<(String, String)> {
    fs::read_to_string(data("reads_random_pmdtools_ds3.tsv"))
        .unwrap()
        .lines()
        .filter(|l| l.starts_with("read0"))
        .map(|l| {
            let (n, ds) = l.split_once('\t').unwrap();
            (n.to_string(), ds.to_string())
        })
        .collect()
}

#[test]
fn filter_keeps_the_reads_pmdtools_keeps_with_identical_ds_tags() {
    let dir = tmp_dir("filter_ds");
    let out = dir.join("kept.bam");
    let input = data("reads_random.sam");
    let o = run(&[
        "filter",
        "--pmdtools-compat",
        "-t",
        "3",
        "--tag",
        "--tag-name",
        "DS",
        input.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let (_, records) = read_records(&out);
    let got: Vec<(String, String)> = records
        .iter()
        .map(|r| {
            let ds = match r.data().get(&Tag::new(b'D', b'S')) {
                Some(Value::String(s)) => s.to_string(),
                other => panic!("{}: DS tag {other:?}", name(r)),
            };
            (name(r), ds)
        })
        .collect();
    let want = pmdtools_ds3();
    assert_eq!(got.len(), 483);
    assert_eq!(got, want);
}

#[test]
fn kept_records_are_unchanged_apart_from_the_score_tag() {
    let dir = tmp_dir("filter_unchanged");
    let out = dir.join("kept.bam");
    let input = data("reads_random.sam");
    let o = run(&[
        "filter",
        "-t",
        "3",
        "--tag",
        input.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let (_, inputs) = read_records(&input);
    let (_, outputs) = read_records(&out);
    let pm = Tag::new(b'p', b'm');
    let mut it = inputs.iter();
    for o in &outputs {
        let i = it
            .by_ref()
            .find(|i| name(i) == name(o))
            .expect("input order kept");
        assert!(
            matches!(o.data().get(&pm), Some(Value::Float(_))),
            "{}: pm:f tag",
            name(o)
        );
        let mut stripped = o.clone();
        stripped.data_mut().remove(&pm);
        assert_eq!(&stripped, i, "{} changed", name(o));
    }
    assert!(!outputs.is_empty());
}

/// #120: with BAM input and output, `--tag` appends the tag to each record as read instead of
/// copying the record to a RecordBuf. The records are byte for byte those written through a
/// RecordBuf (from SAM input), for both tag names, and also when the input records already have
/// the tag (which goes through a RecordBuf, replacing it where it is).
#[test]
fn tagged_bam_records_are_those_written_through_a_record_buf() {
    let dir = tmp_dir("filter_tag_bam");
    let sam = data("reads_random.sam");
    let sam = sam.to_str().unwrap();
    let path = |n: &str| dir.join(n).to_str().unwrap().to_string();
    let ok = |args: &[&str]| {
        let o = run(args);
        assert!(
            o.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
    };
    let records = |p: &str| -> Vec<noodles::bam::Record> {
        let mut reader = noodles::bam::io::reader::Builder
            .build_from_path(p)
            .unwrap();
        reader.read_header().unwrap();
        reader.records().map(Result::unwrap).collect()
    };
    let bam = path("all.bam");
    ok(&["filter", "--quiet", "-t", "-1000", sam, "-o", &bam]);
    let n = records(&bam).len();
    assert!(n > 900, "{n} records");
    for tag in ["pm", "DS"] {
        let filter = |input: &str, out: &str, threads: &str| {
            let args = ["filter", "--quiet", "-@", threads, "-t", "-1000", "--tag"];
            ok(&[&args[..], &["--tag-name", tag, input, "-o", out]].concat());
        };
        let want = path(&format!("{tag}_from_sam.bam"));
        filter(sam, &want, "1");
        let want = records(&want);
        assert_eq!(want.len(), n);
        for threads in ["1", "2"] {
            let (tagged, again) = (
                path(&format!("{tag}_{threads}.bam")),
                path(&format!("{tag}_{threads}_again.bam")),
            );
            filter(&bam, &tagged, threads);
            assert!(records(&tagged) == want, "{tag}, -@ {threads}");
            filter(&tagged, &again, threads);
            assert!(records(&again) == want, "{tag} again, -@ {threads}");
        }
    }
}

#[test]
fn output_header_gains_one_pg_line() {
    let dir = tmp_dir("filter_pg");
    let out = dir.join("kept.sam");
    let input = data("reads_random.sam");
    let o = run(&[
        "filter",
        "-t",
        "3",
        input.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(o.status.success());
    let text = fs::read_to_string(&out).unwrap();
    let pg: Vec<&str> = text.lines().filter(|l| l.starts_with("@PG")).collect();
    assert_eq!(pg.len(), 1);
    assert!(pg[0].contains("ID:pmdshodh") && pg[0].contains("CL:") && pg[0].contains("filter"));
}

/// The `@PG` lines of the input stay as they are, and filter's own line follows every program that
/// no other one names in its PP. samtools accepts all these headers too. noodles refuses a PP that names a missing
/// program or closes a loop, and never returned for a program outside a loop that links into it
/// (#190).
#[test]
fn pg_line_is_added_to_any_program_chains() {
    let dir = tmp_dir("filter_pg_chains");
    let program = |(id, previous): &(&str, &str)| match *previous {
        "" => format!("@PG\tID:{id}"),
        previous => format!("@PG\tID:{id}\tPP:{previous}"),
    };
    type Programs = &'static [(&'static str, &'static str)];
    let cases: [(&str, Programs, Programs); 11] = [
        ("none", &[], &[("pmdshodh", "")]),
        ("one", &[("a", ""), ("b", "a")], &[("pmdshodh", "b")]),
        (
            "several",
            &[("a", ""), ("b", ""), ("c", ""), ("d", "a")],
            &[("pmdshodh", "d"), ("pmdshodh-b", "b"), ("pmdshodh-c", "c")],
        ),
        (
            "again",
            &[("pmdshodh", ""), ("b", "pmdshodh")],
            &[("pmdshodh-b", "b")],
        ),
        ("missing", &[("a", "gone")], &[("pmdshodh", "a")]),
        (
            "missing and more",
            &[("a", "gone"), ("b", "a"), ("c", "")],
            &[("pmdshodh", "c"), ("pmdshodh-b", "b")],
        ),
        ("itself", &[("a", "a")], &[("pmdshodh", "a")]),
        ("loop", &[("b", "c"), ("c", "b")], &[("pmdshodh", "")]),
        (
            "loop beside a chain",
            &[("x", ""), ("b", "c"), ("c", "b")],
            &[("pmdshodh", "x")],
        ),
        (
            "into a loop",
            &[("a", "b"), ("b", "c"), ("c", "b")],
            &[("pmdshodh", "a")],
        ),
        (
            "name taken",
            &[("pmdshodh", "c"), ("c", "pmdshodh")],
            &[("pmdshodh.1", "")],
        ),
    ];
    for (case, before, added) in cases {
        let before: Vec<String> = before.iter().map(program).collect();
        let (input, bam, out) = (dir.join("in.sam"), dir.join("out.bam"), dir.join("out.sam"));
        let mut text = "@SQ\tSN:c1\tLN:100\n".to_string();
        before.iter().for_each(|l| text += &format!("{l}\n"));
        text += "r\t0\tc1\t1\t60\t8M\t*\t0\t0\tACGGACGT\tIIIIIIII\tMD:Z:3T4\n";
        fs::write(&input, text).unwrap();
        for out in [&out, &bam] {
            let o = run(&["filter", "--quiet", "-t", "-100", s(&input), "-o", s(out)]);
            assert!(o.status.success(), "{case}: {}", stderr(&o));
        }
        let text = fs::read_to_string(&out).unwrap();
        let lines: Vec<&str> = text.lines().filter(|l| l.starts_with("@PG")).collect();
        assert_eq!(lines[..before.len()], before[..], "{case}");
        // ID and PP of the new lines; PN, VN and CL are between them.
        let new: Vec<(&str, &str)> = lines[before.len()..]
            .iter()
            .map(|l| {
                let field = |tag| l.split('\t').find_map(|f| f.strip_prefix(tag));
                assert_eq!(field("PN:"), Some("pmdshodh"));
                (field("ID:").unwrap(), field("PP:").unwrap_or(""))
            })
            .collect();
        assert_eq!(new, added, "{case}");
        let (header, records) = read_records(&bam);
        assert_eq!(header.programs().as_ref().len(), lines.len(), "{case}");
        assert_eq!(records.len(), 1, "{case}");
    }
}

#[test]
fn stdout_carries_only_the_bam_and_the_summary_goes_to_stderr() {
    let input = data("reads_random.sam");
    let o = run(&["filter", "-t", "3", input.to_str().unwrap(), "-o", "-"]);
    assert!(o.status.success());
    assert_eq!(&o.stdout[..2], &[0x1f, 0x8b], "BGZF/gzip magic on stdout");
    let stderr = String::from_utf8(o.stderr).unwrap();
    assert!(stderr.contains("1,500 read") && stderr.contains("524 of 1,500 scored"));
    // Reads kept at other thresholds (#97); at 3, the same count as the filter's.
    let row = stderr
        .lines()
        .find(|l| l.starts_with("  threshold ≥1 "))
        .unwrap_or_else(|| panic!("no threshold row in {stderr}"));
    assert!(
        row.contains(" · ≥2 ")
            && row.contains(" · ≥3 524 (34.9%) · ≥5 ")
            && row.ends_with("%) of scored reads"),
        "{row}"
    );
    // The summary block names the output; stdout is not a terminal, so no progress line or colour.
    assert!(stderr.contains("written   standard output"), "{stderr}");
    assert!(
        !stderr.contains('\r') && !stderr.contains('\x1b'),
        "{stderr:?}"
    );

    let quiet = run(&[
        "filter",
        "-t",
        "3",
        "--quiet",
        input.to_str().unwrap(),
        "-o",
        "-",
    ]);
    assert!(quiet.status.success());
    assert!(quiet.stderr.is_empty());
    // The @PG command line differs (it records --quiet), so compare the decoded records.
    let dir = tmp_dir("filter_stdout");
    let (a, b) = (dir.join("a.bam"), dir.join("b.bam"));
    fs::write(&a, &o.stdout).unwrap();
    fs::write(&b, &quiet.stdout).unwrap();
    let (_, ra) = read_records(&a);
    let (_, rb) = read_records(&b);
    assert!(!ra.is_empty());
    assert_eq!(ra, rb, "--quiet must not change the records");
}

#[test]
fn invalid_input_exits_2_and_leaves_no_output_file() {
    let dir = tmp_dir("filter_invalid");
    let sam = dir.join("no_md.sam");
    fs::write(
        &sam,
        "@HD\tVN:1.6\n@SQ\tSN:c\tLN:100\nok\t0\tc\t1\t37\t4M\t*\t0\t0\tTAAC\tIIII\tMD:Z:0C3\nbad\t0\tc\t1\t37\t4M\t*\t0\t0\tTAAC\tIIII\n",
    )
    .unwrap();
    let out = dir.join("out.bam");
    let o = run(&[
        "filter",
        "-t",
        "0",
        sam.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("read bad"));
    assert!(!out.exists(), "no partial output under the final name");
    assert_eq!(
        fs::read_dir(&dir).unwrap().count(),
        1,
        "temporary file removed"
    );
}

#[test]
fn bam_records_with_a_zero_block_size_are_input_errors() {
    // noodles-bam 0.98 skipped such a record; 0.100 refuses it, as samtools does (#142).
    use noodles::sam::alignment::io::Write as _;
    use std::io::Write as _;
    let (header, records) = read_records(&data("reads_random.sam"));
    let mut writer = noodles::bam::io::Writer::from(Vec::new());
    writer.write_header(&header).unwrap();
    writer.write_alignment_record(&header, &records[0]).unwrap();
    let second = writer.get_ref().len();
    writer.write_alignment_record(&header, &records[1]).unwrap();
    let mut raw = writer.into_inner();
    raw.splice(second..second, [0; 4]);
    let dir = tmp_dir("zero_block_size");
    let bam = dir.join("zero.bam");
    let mut bgzf = noodles::bgzf::io::Writer::new(fs::File::create(&bam).unwrap());
    bgzf.write_all(&raw).unwrap();
    bgzf.finish().unwrap();
    let o = run(&[
        "score",
        bam.to_str().unwrap(),
        "-o",
        dir.join("out.tsv").to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("record 2"));
}

#[test]
fn usage_errors_exit_2() {
    let input = data("reads_random.sam");
    let input = input.to_str().unwrap();
    for args in [
        vec!["filter", input, "-o", "x.bam"], // no threshold
        vec![
            "filter",
            "-t",
            "3",
            "--ss",
            "--library",
            "ds",
            input,
            "-o",
            "x.bam",
        ],
        vec!["filter", "-t", "3", input, "-o", "x.cram"], // unsupported output
        vec!["score", "--pmd-p", "1.5", input],           // parameter out of range
        vec!["score", "missing-file.sam"],
        vec!["score", "--skip-flags", "unmapped", input], // unknown flag name
    ] {
        let o = run(&args);
        assert_eq!(o.status.code(), Some(2), "{args:?}");
        assert!(o.stdout.is_empty() || args[0] == "score", "{args:?}");
    }
}

#[test]
fn unwritable_output_exits_1() {
    let input = data("reads_random.sam");
    let o = run(&[
        "filter",
        "-t",
        "3",
        input.to_str().unwrap(),
        "-o",
        "no/such/dir/out.bam",
    ]);
    assert_eq!(o.status.code(), Some(1));
}

#[test]
fn empty_input_gives_an_empty_valid_bam() {
    let dir = tmp_dir("filter_empty");
    let sam = dir.join("empty.sam");
    fs::write(&sam, "@HD\tVN:1.6\n@SQ\tSN:c\tLN:100\n").unwrap();
    let out = dir.join("out.bam");
    let o = run(&[
        "filter",
        "-t",
        "3",
        sam.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let (header, records) = read_records(&out);
    assert!(records.is_empty());
    assert_eq!(header.reference_sequences().len(), 1);
}

#[test]
fn help_and_version_go_to_stdout_with_status_0() {
    for flag in ["--help", "--version"] {
        let o = run(&[flag]);
        assert!(o.status.success());
        assert!(!o.stdout.is_empty() && o.stderr.is_empty());
    }
}

#[test]
fn ds_tag_text_matches_python_round_formatting() {
    // Cases from PMDtools output: trailing zeros dropped, at least one decimal kept.
    let dir = tmp_dir("filter_ds_text");
    let out = dir.join("kept.sam");
    let input = data("reads_random.sam");
    let o = run(&[
        "filter",
        "--pmdtools-compat",
        "-t",
        "3",
        "--tag",
        "--tag-name",
        "DS",
        input.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(o.status.success());
    let text = fs::read_to_string(&out).unwrap();
    let ours: Vec<String> = text
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| l.rsplit_once("DS:Z:").unwrap().1.to_string())
        .collect();
    let want: Vec<String> = pmdtools_ds3().into_iter().map(|(_, ds)| ds).collect();
    assert_eq!(ours, want);
}

fn damage_json(args: &[&str]) -> serde_json::Value {
    let input = data("reads_random.sam");
    let mut all = vec!["damage", "--quiet"];
    all.extend_from_slice(args);
    all.push(input.to_str().unwrap());
    let o = run(&all);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    serde_json::from_slice(&o.stdout).unwrap()
}

/// With --pmdtools-compat, the damage table equals PMDtools --deamination --range 30
/// (5′ columns at reference C, 3′ columns at reference G; PMDtools prints 5 decimals).
/// UDG-half tables are not compared: PMDtools' rule for them is not yet known (docs/blackbox.md 1.6d).
#[test]
fn damage_table_matches_pmdtools_deamination() {
    let table = fs::read_to_string(data("reads_random_pmdtools_deamination.tsv")).unwrap();
    // UDG-half takes a C's CpG context from the reference, --CpG from the next read base
    // (docs/blackbox.md 1.6d); UDG-half was not compared until that was found (2026-11-20).
    for (treatment, flag) in [
        ("none", "--UDGminus"),
        ("half", "--UDGhalf"),
        ("full", "--CpG"),
    ] {
        let j = damage_json(&["--pmdtools-compat", "--range", "30", flag]);
        let d = &j["damage"];
        let frac = |end: &str, refb: &str, readb: &str, z: usize| {
            let col = |b: &str| d[end][refb][b][z].as_u64().unwrap() as f64;
            col(readb) / ["A", "C", "G", "T"].iter().map(|b| col(b)).sum::<f64>()
        };
        let rows: Vec<Vec<&str>> = table
            .lines()
            .filter(|l| l.starts_with(&format!("{treatment}\t")))
            .map(|l| l.split('\t').collect())
            .collect();
        assert_eq!(rows.len(), 30);
        for row in rows {
            let z: usize = row[1].parse().unwrap();
            let ours = [
                frac("five_prime", "C", "T", z),
                frac("five_prime", "C", "A", z),
                frac("five_prime", "C", "G", z),
                frac("five_prime", "C", "C", z),
                frac("three_prime", "G", "A", z),
                frac("three_prime", "G", "T", z),
                frac("three_prime", "G", "C", z),
                frac("three_prime", "G", "G", z),
            ];
            for (k, (o, want)) in ours.iter().zip(&row[2..]).enumerate() {
                let want: f64 = want.parse().unwrap();
                assert!(
                    (o - want).abs() <= 5e-6,
                    "{treatment} z={z} column {k}: pmdshodh {o:.6}, PMDtools {want}"
                );
            }
        }
    }
}

#[test]
fn summary_json_counts_and_versions() {
    let j = damage_json(&[]);
    assert_eq!(j["format_version"], 5);
    assert_eq!(j["filters"]["skip_flags"], serde_json::json!([]));
    assert_eq!(j["reads"]["skipped"]["skip_flags"], 0);
    assert_eq!(j["reference"]["bases_from"], "md");
    assert!(j["reference"]["md_tags"].is_null());
    assert_eq!(j["reads"]["input"], 1500);
    assert_eq!(j["reads"]["scored"], 1500);
    assert!(j["reads"]["kept"].is_null());
    let hist: u64 = j["score_histogram"]["counts"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_u64().unwrap())
        .sum::<u64>()
        + j["score_histogram"]["underflow"].as_u64().unwrap()
        + j["score_histogram"]["overflow"].as_u64().unwrap();
    assert_eq!(hist, 1500, "every scored read is in the histogram");
    assert_eq!(j["mode"]["library"], "ds");
    assert_eq!(j["model"]["null_background"], 0.001);
}

/// The frozen JSON run summary, `format_version` 5 (#102): every field and the JSON types it may
/// take. `int` and `float` are told apart as serde_json reads them. `x[]` is an element of array
/// `x`, and `*` a key of a map whose keys are data (read lengths). Under the compatibility policy
/// (README, "JSON run summary"), a new field keeps version 5 and is added here; removing or
/// renaming a field, or a new type for it, needs a new `format_version`.
const FORMAT_5_FIELDS: &str = "
command string
damage object
damage.first_position object
damage.first_position.c_to_t float|null
damage.first_position.n int
damage.first_position.se float|null
damage.five_prime object
damage.five_prime.C object
damage.five_prime.C.A array
damage.five_prime.C.A[] int
damage.five_prime.C.C array
damage.five_prime.C.C[] int
damage.five_prime.C.G array
damage.five_prime.C.G[] int
damage.five_prime.C.T array
damage.five_prime.C.T[] int
damage.five_prime.G object
damage.five_prime.G.A array
damage.five_prime.G.A[] int
damage.five_prime.G.C array
damage.five_prime.G.C[] int
damage.five_prime.G.G array
damage.five_prime.G.G[] int
damage.five_prime.G.T array
damage.five_prime.G.T[] int
damage.orientation string
damage.range int
damage.reads_used string
damage.three_prime object
damage.three_prime.C object
damage.three_prime.C.A array
damage.three_prime.C.A[] int
damage.three_prime.C.C array
damage.three_prime.C.C[] int
damage.three_prime.C.G array
damage.three_prime.C.G[] int
damage.three_prime.C.T array
damage.three_prime.C.T[] int
damage.three_prime.G object
damage.three_prime.G.A array
damage.three_prime.G.A[] int
damage.three_prime.G.C array
damage.three_prime.G.C[] int
damage.three_prime.G.G array
damage.three_prime.G.G[] int
damage.three_prime.G.T array
damage.three_prime.G.T[] int
filters object
filters.min_baseq int
filters.min_mapq int
filters.no_clips bool
filters.no_indels bool
filters.skip_flags array
filters.skip_flags[] string
filters.threshold float|null
filters.upper_threshold float|null
format_version int
input string
input_format string
length_histogram object
length_histogram.kept object|null
length_histogram.kept.* int
length_histogram.scored object
length_histogram.scored.* int
mode object
mode.library string
mode.pmdtools_compat bool
mode.treatment string
mode_check object
mode_check.library object
mode_check.library.agrees bool|null
mode_check.library.c_sites int
mode_check.library.cpg_c_to_t float|null
mode_check.library.cpg_g_to_a float|null
mode_check.library.cpg_sites int
mode_check.library.g_sites int
mode_check.library.pattern string|null
mode_check.library.three_prime_c_to_t float|null
mode_check.library.three_prime_g_to_a float|null
mode_check.treatment object
mode_check.treatment.agrees bool|null
mode_check.treatment.background float|null
mode_check.treatment.cpg_sites int
mode_check.treatment.first_base float|null
mode_check.treatment.first_base_cpg float|null
mode_check.treatment.pattern string|null
mode_check.treatment.second_base float|null
mode_check.treatment.sites int
model object
model.null_background float
model.pi_ancient float
model.pi_contamination float
model.pmd_c float
model.pmd_p float
reads object
reads.flags object
reads.flags.duplicate int
reads.flags.paired int
reads.flags.qc_fail int
reads.flags.reverse int
reads.flags.secondary int
reads.flags.supplementary int
reads.input int
reads.kept int|null
reads.kept_at_threshold object
reads.kept_at_threshold.1 int
reads.kept_at_threshold.2 int
reads.kept_at_threshold.3 int
reads.kept_at_threshold.5 int
reads.no_informative_sites int
reads.removed_by_threshold int|null
reads.scored int
reads.skipped object
reads.skipped.clips int
reads.skipped.indels int
reads.skipped.min_mapq int
reads.skipped.no_qualities int
reads.skipped.no_reference_bases int
reads.skipped.no_sequence int
reads.skipped.skip_flags int
reads.skipped.too_short int
reads.skipped.unmapped int
reads.skipped.unsupported_cigar int
reference object
reference.bases_from string
reference.md_tags object|null
reference.md_tags.absent int
reference.md_tags.agree int
reference.md_tags.disagree int
reference.path string|null
score_histogram object
score_histogram.bin_width float
score_histogram.counts array
score_histogram.counts[] int
score_histogram.max float
score_histogram.min float
score_histogram.overflow int
score_histogram.underflow int
subcommand string
tool object
tool.name string
tool.version string
";

/// Path of every value in `v` (see `FORMAT_5_FIELDS`), with the JSON types seen there.
fn field_types(
    v: &serde_json::Value,
    path: &str,
    out: &mut std::collections::BTreeMap<String, std::collections::BTreeSet<&'static str>>,
) {
    use serde_json::Value as J;
    let t = match v {
        J::Null => "null",
        J::Bool(_) => "bool",
        J::Number(n) if n.is_f64() => "float",
        J::Number(_) => "int",
        J::String(_) => "string",
        J::Array(_) => "array",
        J::Object(_) => "object",
    };
    if !path.is_empty() {
        out.entry(path.to_string()).or_default().insert(t);
    }
    match v {
        J::Object(m) => {
            for (k, x) in m {
                let key = if path.starts_with("length_histogram.") {
                    "*"
                } else {
                    k
                };
                let p = if path.is_empty() {
                    key.to_string()
                } else {
                    format!("{path}.{key}")
                };
                field_types(x, &p, out);
            }
        }
        J::Array(a) => a
            .iter()
            .for_each(|x| field_types(x, &format!("{path}[]"), out)),
        _ => {}
    }
}

/// #102: `format_version` 5 is frozen. Summaries from every subcommand, input format and kind of
/// run have exactly the fields of `FORMAT_5_FIELDS`, with those types and fixed values, and
/// together they show every type listed.
#[test]
fn summary_format_5_fields_are_frozen() {
    use std::collections::{BTreeMap, BTreeSet};
    let dir = tmp_dir("format_5_frozen");
    let s = |p: &Path| p.to_str().unwrap().to_string();
    let (sam, cram, fa) = (
        data("reads_random.sam"),
        data("pairs.cram"),
        data("pairs.fa"),
    );
    let (kept, js) = (dir.join("kept.bam"), dir.join("s.json"));
    let runs: Vec<Vec<String>> = vec![
        // SAM, MD tags, ds untreated, no thresholds.
        vec!["damage".into(), s(&sam), "-o".into(), s(&js)],
        // ss, half, compat, every skip flag.
        [
            "score",
            "--library",
            "ss",
            "--treatment",
            "half",
            "--pmdtools-compat",
        ]
        .iter()
        .map(|x| x.to_string())
        .chain([
            "--skip-flags".into(),
            "secondary,supplementary,duplicate,qcfail".into(),
            s(&sam),
            "-o".into(),
            "-".into(),
            "--summary".into(),
            s(&js),
        ])
        .collect(),
        // CRAM with -r, both thresholds, full treatment; reads kept.
        [
            "filter",
            "-t",
            "-1000",
            "--upper-threshold",
            "1000",
            "--treatment",
            "full",
        ]
        .iter()
        .map(|x| x.to_string())
        .chain(["-r".into(), s(&fa), s(&cram), "-o".into(), s(&kept)])
        .chain(["--summary".into(), s(&js)])
        .collect(),
        // BAM input (the BAM just written), -r.
        vec![
            "damage".into(),
            "-r".into(),
            s(&fa),
            s(&kept),
            "-o".into(),
            s(&js),
        ],
        // No reads: rates and the first-base rate are null.
        vec![
            "damage".into(),
            "-r".into(),
            s(&fa),
            s(&data("pairs_empty.cram")),
            "-o".into(),
            s(&js),
        ],
    ];
    let spec: BTreeMap<&str, BTreeSet<&str>> = FORMAT_5_FIELDS
        .lines()
        .filter(|l| !l.is_empty())
        .map(|l| {
            let (p, t) = l.split_once(' ').unwrap();
            (p, t.split('|').collect())
        })
        .collect();
    let mut seen: BTreeMap<String, BTreeSet<&str>> = BTreeMap::new();
    let mut values: BTreeMap<&str, BTreeSet<String>> = BTreeMap::new();
    for args in &runs {
        let mut all = vec![args[0].clone(), "--quiet".to_string()];
        all.extend(args[1..].iter().cloned());
        let o = run(&all.iter().map(String::as_str).collect::<Vec<_>>());
        assert!(
            o.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        let j: serde_json::Value = serde_json::from_str(&fs::read_to_string(&js).unwrap()).unwrap();
        let mut here = BTreeMap::new();
        field_types(&j, "", &mut here);
        for (p, ts) in &here {
            let want = spec
                .get(p.as_str())
                .unwrap_or_else(|| panic!("{args:?}: new field {p}"));
            assert!(
                ts.is_subset(want),
                "{args:?}: {p} is {ts:?}, frozen as {want:?}"
            );
            seen.entry(p.clone()).or_default().extend(ts);
        }
        // Every field is present whenever the object holding it is.
        for p in spec
            .keys()
            .filter(|p| !p.contains('*') && !p.contains("[]"))
        {
            let parent = p.rsplit_once('.').map(|(a, _)| a);
            let parent_is_object =
                parent.is_none_or(|a| here.get(a).is_some_and(|t| t.contains("object")));
            assert!(
                !parent_is_object || here.contains_key(*p),
                "{args:?}: no field {p}"
            );
        }
        // `reads.skipped` is an open map: input = scored + every skipped count, whatever its name.
        let r = &j["reads"];
        let skipped: u64 = r["skipped"]
            .as_object()
            .unwrap()
            .values()
            .map(|v| v.as_u64().unwrap())
            .sum();
        assert_eq!(
            r["input"].as_u64(),
            Some(r["scored"].as_u64().unwrap() + skipped),
            "{args:?}"
        );
        // Fixed values.
        assert_eq!(j["format_version"], 5);
        assert_eq!(j["tool"]["name"], "pmdshodh");
        assert_eq!(j["damage"]["orientation"], "molecule");
        assert_eq!(j["damage"]["reads_used"], "scored");
        let h = &j["score_histogram"];
        assert_eq!(
            (
                h["bin_width"].as_f64(),
                h["min"].as_f64(),
                h["max"].as_f64()
            ),
            (Some(0.5), Some(-20.0), Some(40.0))
        );
        assert_eq!(h["counts"].as_array().unwrap().len(), 120);
        let range = j["damage"]["range"].as_u64().unwrap() as usize;
        for end in ["five_prime", "three_prime"] {
            for (r, b) in ["C", "G"]
                .iter()
                .flat_map(|r| ["A", "C", "G", "T"].map(|b| (*r, b)))
            {
                assert_eq!(
                    j["damage"][end][r][b].as_array().unwrap().len(),
                    range,
                    "{end}.{r}.{b}"
                );
            }
        }
        for (field, v) in [
            ("subcommand", &j["subcommand"]),
            ("input_format", &j["input_format"]),
            ("reference.bases_from", &j["reference"]["bases_from"]),
            ("mode.library", &j["mode"]["library"]),
            ("mode.treatment", &j["mode"]["treatment"]),
        ] {
            values
                .entry(field)
                .or_default()
                .insert(v.as_str().unwrap().to_string());
        }
        for f in j["filters"]["skip_flags"].as_array().unwrap() {
            values
                .entry("filters.skip_flags[]")
                .or_default()
                .insert(f.as_str().unwrap().to_string());
        }
    }
    // The enumerated strings: a new value needs a new format_version.
    let set = |v: &[&str]| v.iter().map(|x| x.to_string()).collect::<BTreeSet<_>>();
    assert_eq!(values["subcommand"], set(&["damage", "filter", "score"]));
    assert_eq!(values["input_format"], set(&["bam", "cram", "sam"]));
    assert_eq!(values["reference.bases_from"], set(&["md", "reference"]));
    assert_eq!(values["mode.library"], set(&["ds", "ss"]));
    assert_eq!(values["mode.treatment"], set(&["full", "half", "none"]));
    assert_eq!(
        values["filters.skip_flags[]"],
        set(&["duplicate", "qcfail", "secondary", "supplementary"])
    );
    // Every listed type was seen, so the list has no stale entries. A mode_check call (`pattern`
    // and `agrees` not null) needs more sites than the test data has; the mode_check unit tests
    // pin those values.
    for (p, want) in &spec {
        let mut want = want.clone();
        if p.starts_with("mode_check.") && (p.ends_with(".pattern") || p.ends_with(".agrees")) {
            want.retain(|t| *t == "null");
        }
        let got = seen.get(*p).cloned().unwrap_or_default();
        assert!(
            want.is_subset(&got),
            "{p}: listed as {want:?}, seen only as {got:?}"
        );
    }
}

#[test]
fn filter_summary_counts_kept_and_removed() {
    let dir = tmp_dir("filter_summary");
    let (out, js) = (dir.join("kept.bam"), dir.join("s.json"));
    let input = data("reads_random.sam");
    let o = run(&[
        "filter",
        "--pmdtools-compat",
        "-t",
        "3",
        "--summary",
        js.to_str().unwrap(),
        input.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(o.status.success());
    let j: serde_json::Value = serde_json::from_str(&fs::read_to_string(&js).unwrap()).unwrap();
    assert_eq!(j["reads"]["kept"], 483);
    assert_eq!(j["reads"]["removed_by_threshold"], 1500 - 483);
    assert_eq!(j["filters"]["threshold"], 3.0);
}

/// #97: `reads.kept_at_threshold[T]` in any run's summary is the number of reads `filter -t T`
/// keeps, in each mode.
#[test]
fn kept_at_threshold_equals_what_filter_keeps() {
    let dir = tmp_dir("kept_at_threshold");
    let input = data("reads_random.sam");
    let input = input.to_str().unwrap();
    let read_json = |p: &Path| -> serde_json::Value {
        serde_json::from_str(&fs::read_to_string(p).unwrap()).unwrap()
    };
    let (tsv, js, bam) = (dir.join("s.tsv"), dir.join("s.json"), dir.join("kept.bam"));
    let modes: [&[&str]; 4] = [
        &[],
        &["--pmdtools-compat"],
        &["--library", "ss"],
        &["--library", "ss", "--pmdtools-compat"],
    ];
    for mode in modes {
        let mut args = vec!["score", "--quiet"];
        args.extend_from_slice(mode);
        args.extend([
            "--summary",
            js.to_str().unwrap(),
            "-o",
            tsv.to_str().unwrap(),
            input,
        ]);
        let o = run(&args);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let at = read_json(&js)["reads"]["kept_at_threshold"].clone();
        assert_eq!(at.as_object().unwrap().len(), 4, "{mode:?}: {at}");
        let counts = ["1", "2", "3", "5"].map(|t| at[t].as_u64().unwrap());
        // Not vacuous: reads at every threshold, fewer at higher ones.
        assert!(
            counts[3] > 0 && counts.windows(2).all(|w| w[0] > w[1]),
            "{mode:?}: {counts:?}"
        );
        assert_eq!(
            damage_json(mode)["reads"]["kept_at_threshold"],
            at,
            "{mode:?}"
        );
        for t in ["1", "2", "3", "5"] {
            let mut args = vec!["filter", "--quiet", "-t", t];
            args.extend_from_slice(mode);
            args.extend([
                "--summary",
                js.to_str().unwrap(),
                input,
                "-o",
                bam.to_str().unwrap(),
            ]);
            let o = run(&args);
            assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
            let f = read_json(&js);
            assert_eq!(f["reads"]["kept"], at[t], "{mode:?} -t {t}");
            assert_eq!(read_records(&bam).1.len() as u64, at[t].as_u64().unwrap());
            assert_eq!(f["reads"]["kept_at_threshold"], at, "{mode:?} -t {t}");
        }
    }
}

#[test]
fn damage_max_reads_stops_early_with_status_0() {
    let j = damage_json(&["-n", "100"]);
    assert_eq!(j["reads"]["input"], 100);
}

/// Multi-threaded output must be byte-identical to single-threaded output (CLAUDE.md §12).
/// The input repeats the fixture's records to span several batches and many BGZF blocks.
#[test]
fn output_is_identical_for_any_thread_count() {
    let dir = tmp_dir("threads");
    let text = fs::read_to_string(data("reads_random.sam")).unwrap();
    let (header, body): (Vec<&str>, Vec<&str>) = text.lines().partition(|l| l.starts_with('@'));
    let mut big = header.join("\n") + "\n";
    for _ in 0..17 {
        big += &(body.join("\n") + "\n");
    }
    let sam = dir.join("big.sam");
    fs::write(&sam, big).unwrap();

    let mut outputs = Vec::new();
    for threads in ["1", "4"] {
        let bam = dir.join(format!("out{threads}.bam"));
        let json = dir.join(format!("out{threads}.json"));
        let o = run(&[
            "filter",
            "-t",
            "3",
            "--tag",
            "-@",
            threads,
            "--quiet",
            "--summary",
            json.to_str().unwrap(),
            sam.to_str().unwrap(),
            "-o",
            bam.to_str().unwrap(),
        ]);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        // Score the BAM we just wrote, exercising multi-threaded BGZF reading.
        let tsv = run(&["score", "-@", threads, "--quiet", bam.to_str().unwrap()]);
        assert!(tsv.status.success());
        let mut summary: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(&json).unwrap()).unwrap();
        summary["command"] = serde_json::Value::Null; // the command line records -@
        outputs.push((fs::read(&bam).unwrap(), summary, tsv.stdout));
    }
    let (a, b) = (&outputs[0], &outputs[1]);
    assert_eq!(a.1["reads"]["input"], 25_500);
    // Includes `reads.kept_at_threshold` (#97), counted in input order like every other count.
    assert_eq!(a.1["reads"]["kept_at_threshold"]["3"], a.1["reads"]["kept"]);
    assert!(a.1["reads"]["kept_at_threshold"]["5"].as_u64().unwrap() > 0);
    assert_eq!(a.1, b.1, "summary differs between 1 and 4 threads");
    assert!(a.2 == b.2, "score table differs between 1 and 4 threads");
    // The BAM bytes differ only because @PG CL records the command line (-@ 1 vs -@ 4).
    let decode = |t: &str| {
        let (h, records) = read_records(&dir.join(format!("out{t}.bam")));
        let mut w = noodles::sam::io::Writer::new(Vec::new());
        w.write_header(&h).unwrap();
        let text = String::from_utf8(w.get_ref().clone()).unwrap();
        let header: Vec<String> = text
            .lines()
            .map(|l| {
                l.split('\t')
                    .filter(|f| !f.starts_with("CL:"))
                    .collect::<Vec<_>>()
                    .join("\t")
            })
            .collect();
        (header, records)
    };
    let (ha, ra) = decode("1");
    let (hb, rb) = decode("4");
    assert_eq!(ha, hb, "header differs beyond the @PG command line");
    assert_eq!(ra.len(), rb.len());
    assert!(ra == rb, "records differ between 1 and 4 threads");
}

/// A one-read SAM file (all bases Q40, all-M CIGAR).
fn one_read_sam(path: &Path, flag: u16, seq: &str, md: &str) -> PathBuf {
    let path = path.to_path_buf();
    let n = seq.len();
    let qual = "I".repeat(n);
    let sam = format!(
        "@SQ\tSN:r\tLN:1000\nx\t{flag}\tr\t100\t60\t{n}M\t*\t0\t0\t{seq}\t{qual}\tMD:Z:{md}\n"
    );
    fs::write(&path, sam).unwrap();
    path
}

fn single_score(input: &Path, extra: &[&str]) -> f64 {
    let mut args = vec!["score", "--quiet"];
    args.extend_from_slice(extra);
    args.push(input.to_str().unwrap());
    let o = run(&args);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let out = String::from_utf8(o.stdout).unwrap();
    out.lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .nth(2)
        .unwrap()
        .parse()
        .unwrap()
}

// Lowercase MD bases (outside the SAM spec; seen in real data, docs/benchmarks). PMDtools 0.60 never
// counts them as C or G (--printDS, 2026-11-13). Default mode reads them as uppercase (departure,
// docs/design.md §5); --pmdtools-compat reproduces PMDtools.
#[test]
fn lowercase_md_bases_default_reads_uppercase_compat_matches_pmdtools() {
    let dir = tmp_dir("lowercase_md");
    let a = "A".repeat(28);
    // (flag, seq, lowercase MD, uppercase MD, options, PMDtools score with uppercase MD)
    let cases = [
        (
            0,
            format!("T{a}A"),
            "0c29",
            "0C29",
            vec![],
            5.029717285061266,
        ),
        (
            16,
            format!("{a}AA"),
            "29g0",
            "29G0",
            vec![],
            5.029717285061266,
        ),
        (
            0,
            format!("CA{a}"),
            "1g28",
            "1G28",
            vec!["--CpG"],
            1.3220303836508658,
        ),
    ];
    for (flag, seq, lower, upper, opts, pmdtools_upper) in cases {
        let lc = one_read_sam(&dir.join(format!("lower_{lower}.sam")), flag, &seq, lower);
        let uc = one_read_sam(&dir.join(format!("upper_{upper}.sam")), flag, &seq, upper);
        let mut compat = vec!["--pmdtools-compat"];
        compat.extend(&opts);
        let close = |x: f64, y: f64| (x - y).abs() < 1e-12;
        assert!(
            close(single_score(&uc, &compat), pmdtools_upper),
            "{upper} compat"
        );
        assert!(
            close(single_score(&lc, &opts), pmdtools_upper),
            "{lower} default"
        );
        // PMDtools 0.60 --printDS gives 0.0 for each lowercase case.
        assert_eq!(single_score(&lc, &compat), 0.0, "{lower} compat");
    }
}

#[test]
fn score_dash_output_writes_to_stdout() {
    let dir = tmp_dir("score_dash");
    let input = data("reads_random.sam");
    let o = Command::new(BIN)
        .current_dir(&dir)
        .args(["score", "--quiet", input.to_str().unwrap(), "-o", "-"])
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(
        String::from_utf8(o.stdout)
            .unwrap()
            .starts_with("read_name\tflag\tpmds\tn_sites\n")
    );
    assert!(!dir.join("-").exists(), "a file named '-' was created");
}

// PMDtools 0.60 drops reference characters other than ACGTNRY/acgt (e.g. lowercase n) when it
// reverse-complements a reverse-strand read, shifting the reference (docs/blackbox.md; seen on
// ENA ERR1892229). --printDS values from 2026-11-13. Default mode does not shift.
#[test]
fn reverse_read_lowercase_n_shift_only_in_pmdtools_compat() {
    let dir = tmp_dir("lowercase_n");
    let seq = "ACGTTGCAACGTTGCAACGTTGCAACGTAA";
    let close = |x: f64, y: f64| (x - y).abs() < 1e-12;
    let rev_n = one_read_sam(&dir.join("rev_n.sam"), 16, seq, "28n0n0");
    let rev_upper = one_read_sam(&dir.join("rev_upper.sam"), 16, seq, "28N0N0");
    let fwd_n = one_read_sam(&dir.join("fwd_n.sam"), 0, seq, "n0n28");
    let compat = ["--pmdtools-compat"];
    assert!(close(single_score(&rev_n, &compat), 20.935623477213277));
    assert!(close(
        single_score(&rev_upper, &compat),
        -0.5514281743729341
    ));
    assert!(close(single_score(&rev_n, &[]), -0.5514281743729341));
    assert!(close(single_score(&fwd_n, &compat), -0.30397668401849764));
}

// Departure from PMDtools (docs/design.md §5): a read with no informative sites scores 0 but
// carries no evidence, so --upper-threshold does not keep it. PMDtools (and --pmdtools-compat)
// keeps it.
#[test]
fn upper_threshold_drops_reads_without_evidence_except_in_compat() {
    let dir = tmp_dir("upper_threshold");
    let input = dir.join("two.sam");
    let (a, q) = ("A".repeat(30), "I".repeat(30));
    let c = format!("C{}", "A".repeat(29));
    fs::write(
        &input,
        format!(
            "@SQ\tSN:r\tLN:1000\nno_sites\t0\tr\t100\t60\t30M\t*\t0\t0\t{a}\t{q}\tMD:Z:30\n\
             one_match\t0\tr\t200\t60\t30M\t*\t0\t0\t{c}\t{q}\tMD:Z:30\n"
        ),
    )
    .unwrap();
    let kept = |extra: &[&str]| -> Vec<String> {
        let out = dir.join("kept.sam");
        let mut args = vec!["filter", "--quiet", "--upper-threshold", "1"];
        args.extend_from_slice(extra);
        args.extend([input.to_str().unwrap(), "-o", out.to_str().unwrap()]);
        let o = run(&args);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        read_records(&out).1.iter().map(name).collect()
    };
    assert_eq!(kept(&[]), ["one_match"]);
    assert_eq!(kept(&["--pmdtools-compat"]), ["no_sites", "one_match"]);
}

/// Audit finding B7: PMDtools 0.60 filters only when `--threshold` is above -10000 or
/// `--upperthreshold` is below 1,000,000. Otherwise it acts as if neither was given and writes no
/// reads (docs/blackbox.md 1.7b; probes 2026-11-22). `--pmdtools-compat` now does the same, with
/// a stderr note; default mode applies any finite bound.
#[test]
fn compat_filter_ignores_thresholds_outside_pmdtools_range() {
    let dir = tmp_dir("threshold_range");
    let input = dir.join("in.sam");
    let (a, q) = ("A".repeat(29), "I".repeat(30));
    fs::write(
        &input,
        format!(
            "@SQ\tSN:r\tLN:1000\ndamaged\t0\tr\t100\t60\t30M\t*\t0\t0\tT{a}\t{q}\tMD:Z:0C29\n\
             no_sites\t0\tr\t200\t60\t30M\t*\t0\t0\tA{a}\t{q}\tMD:Z:30\n"
        ),
    )
    .unwrap();
    let out = dir.join("kept.sam");
    let filter = |bounds: &[&str]| -> (Vec<String>, String) {
        let mut args = vec!["filter"];
        args.extend_from_slice(bounds);
        args.extend([input.to_str().unwrap(), "-o", out.to_str().unwrap()]);
        let o = run(&args);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let names = read_records(&out).1.iter().map(name).collect();
        (names, String::from_utf8_lossy(&o.stderr).into_owned())
    };
    let compat = |bounds: &[&str]| filter(&[&["--pmdtools-compat"][..], bounds].concat()).0;
    // PMDtools 0.60 keeps these reads with the same options.
    let both = ["damaged", "no_sites"];
    assert_eq!(compat(&["--threshold=-9999.999"]), both);
    assert_eq!(compat(&["--upper-threshold", "999999.999"]), both);
    assert_eq!(
        compat(&["--threshold=-10000", "--upper-threshold", "10"]),
        both
    );
    assert_eq!(
        compat(&["-t", "1", "--upper-threshold", "1e6"]),
        ["damaged"]
    );
    let none: [&str; 0] = [];
    for bounds in [
        &["--threshold=-10000"][..],
        &["--threshold=-1e6"],
        &["--upper-threshold", "1e6"],
        &["--threshold=-10000", "--upper-threshold", "1e6"],
    ] {
        assert_eq!(compat(bounds), none, "{bounds:?}");
    }
    let (_, err) = filter(&["--pmdtools-compat", "--threshold=-1e6"]);
    assert!(err.contains("no reads are kept"), "{err}");
    // Default mode applies the bounds as given.
    assert_eq!(filter(&["--quiet", "--threshold=-1e6"]).0, both);
    assert_eq!(
        filter(&["--quiet", "--upper-threshold", "1e6"]).0,
        ["damaged"]
    );
}

// BAM records are read through a BAM-specific path (reads::process_bam); it must give the same
// results as the generic path used for SAM.
#[test]
fn bam_and_sam_input_give_identical_scores_and_damage() {
    let dir = tmp_dir("bam_vs_sam");
    let sam = data("reads_random.sam");
    let bam = dir.join("all.bam");
    // Every scored read passes this threshold, so the BAM holds all reads the SAM scores.
    let o = run(&[
        "filter",
        "--quiet",
        "-t",
        "-1e9",
        sam.to_str().unwrap(),
        "-o",
        bam.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    for mode in [&[][..], &["--pmdtools-compat"], &["--ss"], &["--UDGhalf"]] {
        let scores = |input: &Path| {
            let mut args = vec!["score", "--quiet"];
            args.extend_from_slice(mode);
            args.push(input.to_str().unwrap());
            let o = run(&args);
            assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
            o.stdout
        };
        assert_eq!(scores(&sam), scores(&bam), "scores differ for {mode:?}");
        let table = |input: &Path| {
            let mut args = vec!["damage", "--quiet"];
            args.extend_from_slice(mode);
            args.push(input.to_str().unwrap());
            let o = run(&args);
            assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
            let json: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
            (json["damage"].clone(), json["reads"]["scored"].clone())
        };
        assert_eq!(
            table(&sam),
            table(&bam),
            "damage table differs for {mode:?}"
        );
    }
}

/// A SAM file of `n` 30-bp reads (several batches of 10,000), with optional broken lines:
/// `no_md` drops the MD tag of that read; `garbage` replaces that line with an unparsable one.
fn many_reads_sam(path: &Path, n: usize, no_md: Option<usize>, garbage: Option<usize>) {
    let (seq, qual) = (format!("T{}", "A".repeat(29)), "I".repeat(30));
    let mut sam = String::from("@HD\tVN:1.6\n@SQ\tSN:c\tLN:100000\n");
    for i in 1..=n {
        let md = if Some(i) == no_md { "" } else { "\tMD:Z:0C29" };
        if Some(i) == garbage {
            sam.push_str("garbage\tline\n");
        } else {
            sam.push_str(&format!(
                "r{i}\t0\tc\t{i}\t37\t30M\t*\t0\t0\t{seq}\t{qual}{md}\n"
            ));
        }
    }
    fs::write(path, sam).unwrap();
}

// With several threads, reading, scoring and output overlap (main.rs scan). Errors must still be
// reported in input order, stop the run with exit 2 and leave no output, as with one thread.
#[test]
fn errors_are_reported_in_input_order_with_any_thread_count() {
    let dir = tmp_dir("pipeline_errors");
    let both = dir.join("both.sam");
    many_reads_sam(&both, 25_000, Some(12_000), Some(21_000));
    let parse_only = dir.join("parse.sam");
    many_reads_sam(&parse_only, 25_000, None, Some(21_000));
    for threads in ["1", "2", "4"] {
        for (input, expect) in [(&both, "read r12000"), (&parse_only, "record 21000")] {
            let out = dir.join("out.bam");
            let o = run(&[
                "filter",
                "-t",
                "0",
                "-@",
                threads,
                input.to_str().unwrap(),
                "-o",
                out.to_str().unwrap(),
            ]);
            let err = String::from_utf8_lossy(&o.stderr);
            assert_eq!(o.status.code(), Some(2), "-@ {threads}: {err}");
            assert!(
                err.contains(expect),
                "-@ {threads}: expected {expect:?} in {err}"
            );
            assert!(
                !out.exists(),
                "-@ {threads}: no output under the final name"
            );
        }
    }
}

#[test]
fn multi_batch_results_do_not_depend_on_thread_count() {
    let dir = tmp_dir("pipeline_batches");
    let input = dir.join("many.sam");
    many_reads_sam(&input, 25_000, None, None);
    let summary = |threads: &str, extra: &[&str]| {
        let mut args = vec!["damage", "--quiet", "-@", threads];
        args.extend_from_slice(extra);
        args.push(input.to_str().unwrap());
        let o = run(&args);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let mut json: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
        json.as_object_mut().unwrap().remove("command");
        json
    };
    for extra in [&[][..], &["-n", "15000"]] {
        let one = summary("1", extra);
        assert_eq!(one, summary("2", extra), "{extra:?}");
        assert_eq!(one, summary("4", extra), "{extra:?}");
        let expected = if extra.is_empty() { 25_000 } else { 15_000 };
        assert_eq!(one["reads"]["input"], expected);
    }
    let scores =
        |threads: &str| run(&["score", "--quiet", "-@", threads, input.to_str().unwrap()]).stdout;
    assert_eq!(scores("1"), scores("2"));
    assert_eq!(scores("1"), scores("4"));
}

/// Damage tables are only counted when a summary is written; scores, kept reads and the summary's
/// tables must not depend on that.
#[test]
fn results_do_not_depend_on_summary() {
    let dir = tmp_dir("summary_or_not");
    let input = data("reads_random.sam");
    let input = input.to_str().unwrap();
    let from_damage = damage_json(&[])["damage"].clone();
    assert_ne!(from_damage["first_position"]["n"], 0);
    for threads in ["1", "2"] {
        let js = dir.join(format!("score{threads}.json"));
        let with = run(&[
            "score",
            "--quiet",
            "-@",
            threads,
            "--summary",
            js.to_str().unwrap(),
            input,
        ]);
        let without = run(&["score", "--quiet", "-@", threads, input]);
        assert!(with.status.success() && without.status.success());
        assert!(
            with.stdout == without.stdout,
            "score output depends on --summary (-@ {threads})"
        );
        let j: serde_json::Value = serde_json::from_str(&fs::read_to_string(&js).unwrap()).unwrap();
        assert_eq!(
            j["damage"], from_damage,
            "score --summary damage table (-@ {threads})"
        );

        let (a, b) = (
            dir.join(format!("with{threads}.bam")),
            dir.join(format!("without{threads}.bam")),
        );
        let fjs = dir.join(format!("filter{threads}.json"));
        let fa = ["filter", "-t", "3", "--tag", "--quiet", "-@", threads];
        let o = run(&[
            &fa[..],
            &[
                "--summary",
                fjs.to_str().unwrap(),
                input,
                "-o",
                a.to_str().unwrap(),
            ],
        ]
        .concat());
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let o = run(&[&fa[..], &[input, "-o", b.to_str().unwrap()]].concat());
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let (ra, rb) = (read_records(&a).1, read_records(&b).1);
        assert!(
            !ra.is_empty() && ra == rb,
            "kept reads depend on --summary (-@ {threads})"
        );
        let j: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(&fjs).unwrap()).unwrap();
        assert_eq!(
            j["damage"], from_damage,
            "filter --summary damage table (-@ {threads})"
        );
    }
}

/// `--range 0` would give empty damage tables; it is rejected before any input is read.
#[test]
fn range_must_be_at_least_1() {
    let dir = tmp_dir("range_0");
    let input = data("reads_random.sam");
    let input = input.to_str().unwrap();
    let out = |name: &str| dir.join(name).to_str().unwrap().to_string();
    let (s, f, d) = (out("s.tsv"), out("f.bam"), out("d.json"));
    let cases = [
        vec!["score", "--range", "0", input, "-o", &s],
        vec!["filter", "-t", "3", "--range", "0", input, "-o", &f],
        vec!["damage", "--range", "0", input, "-o", &d],
    ];
    for args in cases {
        let o = run(&args);
        assert_eq!(o.status.code(), Some(2), "{args:?}");
        assert!(String::from_utf8_lossy(&o.stderr).contains("--range must be at least 1"));
    }
    assert_eq!(
        fs::read_dir(&dir).unwrap().count(),
        0,
        "no output file is left behind"
    );
}

#[test]
fn subcommand_help_groups_options_and_shows_examples() {
    for (cmd, headings) in [
        (
            "filter",
            &[
                "Output:",
                "Filtering:",
                "Summary:",
                "Scoring model:",
                "Read filters:",
                "Performance:",
            ][..],
        ),
        (
            "score",
            &[
                "Output:",
                "Summary:",
                "Scoring model:",
                "Read filters:",
                "Performance:",
            ][..],
        ),
        (
            "damage",
            &[
                "Input:",
                "Output:",
                "Summary:",
                "Scoring model:",
                "Read filters:",
                "Performance:",
            ][..],
        ),
        ("report", &["Output:"][..]),
    ] {
        let o = run(&[cmd, "--help"]);
        assert!(o.status.success() && o.stderr.is_empty());
        let help = String::from_utf8(o.stdout).unwrap();
        assert!(help.contains(&format!("Usage: pmdshodh {cmd} ")), "{help}");
        for h in headings.iter().chain(&["Examples:"]) {
            assert!(help.contains(&format!("\n{h}\n")), "{cmd}: no {h}");
        }
    }
}

/// Every `pmdshodh ...` line in the help examples runs (inputs replaced by a test fixture).
/// The samtools pipe example is skipped: tests do not depend on samtools.
#[test]
fn help_examples_run() {
    let dir = tmp_dir("help_examples");
    let input = data("reads_random.sam");
    let mut ran = 0;
    // report last: its examples read the summaries written by the filter and damage examples.
    for cmd in ["filter", "score", "damage", "report"] {
        let help = String::from_utf8(run(&[cmd, "--help"]).stdout).unwrap();
        let examples = help.split("\nExamples:\n").nth(1).unwrap();
        for line in examples.lines().map(str::trim) {
            let Some(rest) = line.strip_prefix("pmdshodh ") else {
                continue;
            };
            let args: Vec<String> = rest
                .split_whitespace()
                .map(|a| match a {
                    "in.bam" => input.to_str().unwrap().to_string(),
                    a if a.ends_with(".bam")
                        || a.ends_with(".json")
                        || a.ends_with(".tsv")
                        || a.ends_with(".html") =>
                    {
                        dir.join(a).to_str().unwrap().to_string()
                    }
                    a => a.to_string(),
                })
                .collect();
            let args: Vec<&str> = args.iter().map(String::as_str).collect();
            let o = run(&args);
            assert!(
                o.status.success(),
                "{line}: {}",
                String::from_utf8_lossy(&o.stderr)
            );
            ran += 1;
        }
    }
    assert_eq!(ran, 8, "two runnable examples per command");
}

/// A synthetic reference (one 2,000-base contig, indexed) and SAM reads aligned to it with damage-like
/// C->T changes near the 5' end, mismatches, deletions, insertions and soft clips. MD tags are
/// written from the reference as samtools calmd writes them. Returns (fasta, sam).
fn reference_and_reads(dir: &Path) -> (PathBuf, PathBuf) {
    let mut x: u64 = 0x2545F4914F6CDD1D;
    let mut rand = |n: u64| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x % n
    };
    let refseq: Vec<u8> = (0..2000).map(|_| b"ACGT"[rand(4) as usize]).collect();
    let fasta = dir.join("ref.fa");
    // The second half is soft-masked (lowercase); the MD tags below are uppercase, as calmd
    // writes them.
    let masked: Vec<u8> = refseq
        .iter()
        .enumerate()
        .map(|(i, b)| if i < 1000 { *b } else { b.to_ascii_lowercase() })
        .collect();
    fs::write(&fasta, [b">chrT\n".as_slice(), &masked, b"\n"].concat()).unwrap();
    fs::write(dir.join("ref.fa.fai"), "chrT\t2000\t6\t2000\t2001\n").unwrap();

    let mut sam = String::from("@HD\tVN:1.6\n@SQ\tSN:chrT\tLN:2000\n");
    for i in 0..400 {
        let pos = rand(1900) as usize;
        let shape = rand(4);
        // (CIGAR, read length, reference span)
        let (cigar, ops): (&str, &[(u8, usize)]) = match shape {
            0 => ("40M", &[(b'M', 40)]),
            1 => ("20M2D20M", &[(b'M', 20), (b'D', 2), (b'M', 20)]),
            2 => ("3S37M", &[(b'S', 3), (b'M', 37)]),
            _ => ("15M1I24M", &[(b'M', 15), (b'I', 1), (b'M', 24)]),
        };
        // MD as the SAM spec and samtools calmd write it: the match count before every mismatch
        // and every deletion (0 if none), the reference base(s), and the final count.
        let (mut seq, mut md, mut run, mut r) = (Vec::new(), String::new(), 0, pos);
        for &(op, n) in ops {
            match op {
                b'M' => {
                    for _ in 0..n {
                        let refb = refseq[r];
                        let mut b = refb;
                        if refb == b'C' && seq.len() < 3 && rand(2) == 0 {
                            b = b'T';
                        } else if rand(25) == 0 {
                            b = b"ACGT"[rand(4) as usize];
                        }
                        if b == refb {
                            run += 1;
                        } else {
                            md += &format!("{run}{}", refb as char);
                            run = 0;
                        }
                        seq.push(b);
                        r += 1;
                    }
                }
                b'D' => {
                    md += &format!("{run}^{}", String::from_utf8_lossy(&refseq[r..r + n]));
                    run = 0;
                    r += n;
                }
                _ => seq.extend((0..n).map(|_| b"ACGT"[rand(4) as usize])),
            }
        }
        md += &run.to_string();
        let flag = if i % 2 == 0 { 0 } else { 16 };
        let qual = "I".repeat(seq.len());
        sam += &format!(
            "r{i}\t{flag}\tchrT\t{}\t60\t{cigar}\t*\t0\t0\t{}\t{qual}\tMD:Z:{md}\n",
            pos + 1,
            String::from_utf8(seq).unwrap()
        );
    }
    let path = dir.join("reads.sam");
    fs::write(&path, sam).unwrap();
    (fasta, path)
}

/// `-r` gives the same scores as correct MD tags (default and --pmdtools-compat, 1 and 2
/// threads), scores reads without MD, counts stale MD tags, and rejects a bad reference before
/// reading any record.
#[test]
fn reference_scores_equal_md_scores_and_bad_references_are_rejected() {
    let dir = tmp_dir("reference_r");
    let (fasta, sam) = reference_and_reads(&dir);
    let (fasta, sam_s) = (fasta.to_str().unwrap(), sam.to_str().unwrap());
    let score = |extra: &[&str], input: &str| {
        let mut args = vec!["score", "--quiet"];
        args.extend_from_slice(extra);
        args.push(input);
        let o = run(&args);
        assert!(
            o.status.success(),
            "{extra:?}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        o.stdout
    };
    for compat in [&[][..], &["--pmdtools-compat"][..]] {
        let from_md = score(compat, sam_s);
        for threads in ["1", "2"] {
            let with_r = score(&[compat, &["-r", fasta, "-@", threads]].concat(), sam_s);
            assert!(
                with_r == from_md,
                "{compat:?} -@ {threads}: -r differs from MD"
            );
        }
    }
    let lines = String::from_utf8(score(&[], sam_s)).unwrap();
    assert_eq!(lines.lines().count(), 401);
    assert!(
        lines
            .lines()
            .skip(1)
            .any(|l| l.split('\t').nth(2) != Some("0")),
        "no read has a score"
    );

    // Without MD tags: -r scores them the same; without -r the error names -r.
    let text = fs::read_to_string(&sam).unwrap();
    let no_md: String = text
        .lines()
        .map(|l| match l.find("\tMD:Z:") {
            Some(i) => &l[..i],
            None => l,
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    let no_md_path = dir.join("no_md.sam");
    fs::write(&no_md_path, no_md).unwrap();
    let no_md_s = no_md_path.to_str().unwrap();
    assert!(score(&["-r", fasta], no_md_s) == score(&[], sam_s));
    let o = run(&["score", "--quiet", no_md_s]);
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("-r"));

    // A stale MD tag (first read's MD shifted by one base) is scored from the reference and counted.
    let stale: String = text.replacen("\tMD:Z:", "\tMD:Z:1A", 1);
    let stale_path = dir.join("stale.sam");
    fs::write(&stale_path, stale).unwrap();
    let js = dir.join("stale.json");
    let o = run(&[
        "score",
        "-r",
        fasta,
        "--summary",
        js.to_str().unwrap(),
        stale_path.to_str().unwrap(),
        "-o",
        dir.join("stale.tsv").to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(
        String::from_utf8_lossy(&o.stderr).contains("1 scored reads have an MD tag that disagrees")
    );
    assert!(fs::read(dir.join("stale.tsv")).unwrap() == score(&[], sam_s));
    let j: serde_json::Value = serde_json::from_str(&fs::read_to_string(&js).unwrap()).unwrap();
    assert_eq!(j["reference"]["bases_from"], "reference");
    assert_eq!(j["reference"]["md_tags"]["disagree"], 1);
    assert_eq!(j["reference"]["md_tags"]["agree"], 399);
    assert_eq!(j["reference"]["md_tags"]["absent"], 0);

    // Bad references: exit 2 before any output is written.
    let other = dir.join("other.fa");
    fs::write(&other, ">chrT\nACGT\n").unwrap();
    fs::write(dir.join("other.fa.fai"), "chrT\t4\t6\t4\t5\n").unwrap();
    let noindex = dir.join("noindex.fa");
    fs::write(&noindex, ">chrT\nACGT\n").unwrap();
    for (reference, message) in [
        (other.to_str().unwrap(), "does not match the input header"),
        (noindex.to_str().unwrap(), "samtools faidx"),
        ("missing.fa", "no such file"),
    ] {
        let out = dir.join("bad.bam");
        let o = run(&[
            "filter",
            "-t",
            "3",
            "-r",
            reference,
            sam_s,
            "-o",
            out.to_str().unwrap(),
        ]);
        assert_eq!(o.status.code(), Some(2), "{reference}");
        assert!(
            String::from_utf8_lossy(&o.stderr).contains(message),
            "{reference}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        assert!(!out.exists());
    }
}

/// Write `sam` as CRAM, encoded against an uppercase copy of `fasta` (the CRAM checksums do not
/// depend on case).
fn write_cram(dir: &Path, fasta: &Path, sam: &Path) -> PathBuf {
    use noodles::fasta;
    use noodles::sam::alignment::io::Write as _;
    let upper = dir.join("upper.fa");
    fs::write(&upper, fs::read(fasta).unwrap().to_ascii_uppercase()).unwrap();
    let mut fai = fasta.as_os_str().to_owned();
    fai.push(".fai");
    fs::copy(&fai, dir.join("upper.fa.fai")).unwrap();
    let reader = fasta::io::indexed_reader::Builder::default()
        .build_from_path(&upper)
        .unwrap();
    let repository =
        fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(reader));
    let (header, records) = read_records(sam);
    let path = dir.join("reads.cram");
    let mut w = noodles::cram::io::writer::Builder::default()
        .set_reference_sequence_repository(repository)
        .build_from_path(&path)
        .unwrap();
    w.write_header(&header).unwrap();
    for r in &records {
        w.write_alignment_record(&header, r).unwrap();
    }
    w.try_finish(&header).unwrap();
    path
}

/// CRAM input, decoded with -r against a soft-masked reference, gives the same scores and the same
/// kept records as the SAM it was written from, for 1 and 2 threads. CRAM without -r, or with a
/// reference that differs under the reads (slice MD5), is an input error, and the summary records
/// the input format.
#[test]
fn cram_input_matches_its_sam_and_needs_the_reference() {
    let dir = tmp_dir("cram_input");
    let (fasta, sam) = reference_and_reads(&dir);
    let cram = write_cram(&dir, &fasta, &sam);
    let (fasta, sam, cram) = (
        fasta.to_str().unwrap(),
        sam.to_str().unwrap(),
        cram.to_str().unwrap(),
    );
    let ok = |args: &[&str]| {
        let o = run(args);
        assert!(
            o.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        o.stdout
    };
    for compat in [&[][..], &["--pmdtools-compat"][..]] {
        let from_sam = ok(&[&["score", "--quiet", "-r", fasta], compat, &[sam]].concat());
        for threads in ["1", "2"] {
            let from_cram = ok(&[
                &["score", "--quiet", "-r", fasta, "-@", threads],
                compat,
                &[cram],
            ]
            .concat());
            assert!(
                from_cram == from_sam,
                "{compat:?} -@ {threads}: CRAM scores differ from SAM"
            );
        }
    }
    // Kept records are the SAM records (sequences uppercase although the reference is soft-masked).
    let records = |input: &str| {
        let out = ok(&[
            "filter",
            "--quiet",
            "-r",
            fasta,
            "-t",
            "1",
            "--output-format",
            "sam",
            input,
            "-o",
            "-",
        ]);
        let text = String::from_utf8(out).unwrap();
        text.lines()
            .filter(|l| !l.starts_with('@'))
            .map(str::to_string)
            .collect::<Vec<_>>()
    };
    let kept = records(sam);
    assert!(!kept.is_empty() && kept.len() < 400, "{} kept", kept.len());
    // The SAM has MD but no NM; from CRAM, NM is added as `samtools view` does (#146).
    let without_nm = |lines: Vec<String>| -> Vec<String> {
        lines
            .iter()
            .map(|l| {
                let (nm, rest): (Vec<&str>, Vec<&str>) =
                    l.split('\t').partition(|f| f.starts_with("NM:i:"));
                assert_eq!(nm.len(), 1, "{l}");
                rest.join("\t")
            })
            .collect()
    };
    assert_eq!(without_nm(records(cram)), kept);

    // CRAMs written by samtools 1.25 (htslib 1.25) from these same reads.sam and ref.fa, in a
    // directory holding just those files:
    //   samtools view --no-PG -C --output-fmt-option version=3.0 -T ref.fa -o reads_htslib_3.0.cram reads.sam
    // and likewise for 3.1. htslib does not store an MD tag it can regenerate from the reference;
    // `filter` adds it back.
    for version in ["3.0", "3.1"] {
        let htslib = data(&format!("reads_htslib_{version}.cram"));
        let htslib = htslib.to_str().unwrap();
        for compat in [&[][..], &["--pmdtools-compat"][..]] {
            let from_sam = ok(&[&["score", "--quiet", "-r", fasta], compat, &[sam]].concat());
            let from_htslib = ok(&[&["score", "--quiet", "-r", fasta], compat, &[htslib]].concat());
            assert!(
                from_htslib == from_sam,
                "CRAM {version} {compat:?}: scores differ from SAM"
            );
        }
        assert_eq!(without_nm(records(htslib)), kept, "CRAM {version}");
    }

    let o = run(&["score", "--quiet", cram]);
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("needs its reference"));
    assert!(o.stdout.is_empty());

    // A reference with the same names and lengths but one base changed under the reads.
    let wrong = dir.join("wrong.fa");
    let mut text = fs::read(fasta).unwrap();
    let at = ">chrT\n".len() + 500;
    text[at] = if text[at] == b'A' { b'C' } else { b'A' };
    fs::write(&wrong, text).unwrap();
    fs::copy(format!("{fasta}.fai"), dir.join("wrong.fa.fai")).unwrap();
    // Caught by the header M5 check before noodles' slice MD5 check; with several threads the
    // check runs on the pool.
    for threads in ["1", "2"] {
        let o = run(&[
            "score",
            "--quiet",
            "-@",
            threads,
            "-r",
            wrong.to_str().unwrap(),
            cram,
        ]);
        assert_eq!(o.status.code(), Some(2), "-@ {threads}");
        assert!(
            String::from_utf8_lossy(&o.stderr).contains("M5 checksum"),
            "-@ {threads}"
        );
    }

    // --max-reads stops at the same read in CRAM (counted from container headers) as in SAM.
    let mut summaries = Vec::new();
    for (input, format) in [(cram, "cram"), (sam, "sam")] {
        let js = dir.join(format!("{format}.json"));
        ok(&[
            "damage",
            "--quiet",
            "-r",
            fasta,
            "--max-reads",
            "150",
            "-@",
            "2",
            input,
            "-o",
            js.to_str().unwrap(),
        ]);
        let j: serde_json::Value = serde_json::from_str(&fs::read_to_string(&js).unwrap()).unwrap();
        assert_eq!(j["input_format"], format);
        assert_eq!(j["reads"]["input"], 150);
        summaries.push((
            j["reads"].clone(),
            j["damage"].clone(),
            j["score_histogram"].clone(),
        ));
    }
    assert_eq!(summaries[0], summaries[1]);
}

/// A samtools CRAM with one multi-reference slice (two contigs), a proper pair, both strands and
/// an unmapped read. Files: tests/data/pairs.{fa,fa.fai,sam,cram}; the SAM is synthetic (no MD
/// tags), and the CRAM was written by samtools 1.25 in a directory holding just those files:
///   samtools view --no-PG -C --output-fmt-option version=3.1 \
///     --output-fmt-option multi_seq_per_slice=1 -T pairs.fa -o pairs.cram pairs.sam
/// htslib decodes it back to pairs.sam (`--input-fmt-option decode_md=0`). pairs_empty.cram is
/// the same command on the SAM's header lines only.
///
/// Scores and kept records (mate fields included) equal those from the SAM, with MD and NM added. Multi-reference
/// slices carry no reference MD5, so a reference with one base changed under a read was decoded
/// silently (wrong read bases and scores, exit 0); it must be rejected via the header's M5.
#[test]
fn cram_multi_reference_slice_pairs_and_wrong_reference() {
    let dir = tmp_dir("cram_pairs");
    let (fasta, sam, cram) = (data("pairs.fa"), data("pairs.sam"), data("pairs.cram"));
    let (fasta, sam, cram) = (
        fasta.to_str().unwrap(),
        sam.to_str().unwrap(),
        cram.to_str().unwrap(),
    );
    let ok = |args: &[&str]| {
        let o = run(args);
        assert!(
            o.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        o.stdout
    };
    for threads in ["1", "2"] {
        let score = |input: &str| ok(&["score", "--quiet", "-@", threads, "-r", fasta, input]);
        let from_cram = score(cram);
        assert_eq!(from_cram, score(sam), "-@ {threads}");
        // Five mapped reads scored; the unmapped one is skipped.
        assert_eq!(String::from_utf8(from_cram).unwrap().lines().count(), 6);
        let kept = |input: &str| {
            let out = ok(&[
                "filter",
                "--quiet",
                "-@",
                threads,
                "-r",
                fasta,
                "-t",
                "-1000",
                input,
                "-o",
                "-",
                "--output-format",
                "sam",
            ]);
            String::from_utf8(out)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('@'))
                .map(str::to_string)
                .collect::<Vec<_>>()
        };
        let from_cram = kept(cram);
        assert_eq!(from_cram.len(), 5);
        // The SAM has no MD or NM; from the CRAM they are those `samtools view` gives (#146).
        let tags = [
            "MD:Z:20T19\tNM:i:1",
            "MD:Z:20C16G2\tNM:i:2",
            "MD:Z:0C19A19\tNM:i:2",
            "MD:Z:20A19\tNM:i:1",
            "MD:Z:2C17G19\tNM:i:2",
        ];
        let with_tags: Vec<String> = kept(sam)
            .iter()
            .zip(tags)
            .map(|(l, tags)| format!("{l}\t{tags}"))
            .collect();
        assert_eq!(from_cram, with_tags, "-@ {threads}");
    }

    // One base changed on c2, inside read s1 (c2:11-50).
    let wrong = dir.join("wrong.fa");
    let mut text = fs::read(fasta).unwrap();
    let at = text.windows(4).position(|w| w == b">c2\n").unwrap() + 4 + 20;
    text[at] = if text[at] == b'A' { b'C' } else { b'A' };
    fs::write(&wrong, text).unwrap();
    fs::copy(format!("{fasta}.fai"), dir.join("wrong.fa.fai")).unwrap();
    let out = dir.join("wrong.bam");
    let o = run(&[
        "filter",
        "-t",
        "3",
        "--quiet",
        "-r",
        wrong.to_str().unwrap(),
        cram,
        "-o",
        out.to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("M5 checksum"));
    assert!(!out.exists());

    // An empty CRAM (header only; same samtools command from the SAM header) gives a valid,
    // empty BAM and exit 0.
    let empty = data("pairs_empty.cram");
    let out = dir.join("empty.bam");
    ok(&[
        "filter",
        "--quiet",
        "-r",
        fasta,
        "-t",
        "3",
        empty.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    let (header, records) = read_records(&out);
    assert_eq!(header.reference_sequences().len(), 2);
    assert!(records.is_empty());
}

/// #145: CRAM does not store the CIGAR or mapping quality of a read flagged unmapped, so a placed
/// unmapped read, which `--pmdtools-compat` scores from SAM or BAM as PMDtools does, has CIGAR
/// `*` when read from CRAM and counts as unmapped (as a SAM record with CIGAR `*` does; design.md
/// §5). tests/data/unmapped_placed.sam is `samtools calmd --no-PG` of pairs.sam against pairs.fa
/// with the flag of `s3` set to 4 (it keeps `c1:201`, `40M` and its MD);
/// tests/data/unmapped_placed.cram is `samtools view -C --no-PG -T pairs.fa` of it (samtools
/// 1.25), reheadered without `@PG` lines or the `UR` path. samtools decodes `s3` with MAPQ 0 and
/// CIGAR `*`, keeping its MD.
#[test]
fn compat_counts_a_placed_unmapped_cram_read_as_unmapped() {
    let (fa, sam, cram) = (
        data("pairs.fa"),
        data("unmapped_placed.sam"),
        data("unmapped_placed.cram"),
    );
    // (scored, skipped as unmapped)
    let counts = |compat: bool, input: &Path| {
        let mut args = vec!["damage", "--quiet", "-r", s(&fa), s(input)];
        if compat {
            args.push("--pmdtools-compat");
        }
        let o = run(&args);
        assert!(o.status.success(), "{args:?}: {}", stderr(&o));
        let j: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
        (
            j["reads"]["scored"].as_u64().unwrap(),
            j["reads"]["skipped"]["unmapped"].as_u64().unwrap(),
        )
    };
    assert_eq!(counts(true, &sam), (5, 1));
    assert_eq!(counts(true, &cram), (4, 2));
    // Default mode counts it as unmapped from either.
    assert_eq!(counts(false, &sam), (4, 2));
    assert_eq!(counts(false, &cram), (4, 2));
}

/// Audit finding B9: a CRAM whose mapped read runs past the end of its reference sequence made
/// noodles panic while decoding (exit 101). It is now an input error (exit 2) naming the read and
/// leaving no output, as for SAM and BAM with -r. tests/data/past_end.{cram,fa,fa.fai} are
/// synthetic: `samtools view -C -T past_end.fa --no-PG` (samtools 1.25) of a 20-base reference
/// `c` with read `ok` (6M at 5) and read `over` (8M at 17, so it ends at 24), then
/// `samtools reheader -i` to drop the header's UR path. samtools reads the file back.
#[test]
fn cram_read_past_its_reference_end_is_an_input_error() {
    let dir = tmp_dir("cram_past_end");
    let (fa, cram) = (data("past_end.fa"), data("past_end.cram"));
    for threads in ["1", "2"] {
        let o = run(&["score", "-@", threads, "-r", s(&fa), s(&cram)]);
        assert_eq!(o.status.code(), Some(2), "-@ {threads}: {}", stderr(&o));
        // The same message as for SAM and BAM, naming the record (#133).
        assert_eq!(
            stderr(&o),
            "pmdshodh: error: record 2 (read over): alignment ends at 24 but reference sequence c \
             has 20 bases\n",
            "-@ {threads}"
        );
        // Records past -n are not decoded (#133).
        let o = run(&[
            "damage",
            "--quiet",
            "-@",
            threads,
            "-n",
            "1",
            "-r",
            s(&fa),
            s(&cram),
        ]);
        assert!(o.status.success(), "-@ {threads}: {}", stderr(&o));
    }
    let out = dir.join("kept.bam");
    let o = run(&["filter", "-t", "0", "-r", s(&fa), s(&cram), "-o", s(&out)]);
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert_eq!(
        fs::read_dir(&dir).unwrap().count(),
        0,
        "no output or temporary file"
    );
}

/// With more than one bad record in a CRAM, the error named a later one from 2 threads up, which
/// one depending on timing: containers were decoded in parallel, and the first error met in time
/// was reported (#164). It is now the first bad record in the file, as with one thread and with
/// SAM or BAM. tests/data/past_ends.{cram,fa,fa.fai} are synthetic: a random 3,000-base reference
/// `c` and 2,400 reads `r0`… of 30M in 8 containers of 300 (`samtools view -C --no-PG
/// --output-fmt-option no_ref=1 --output-fmt-option seqs_per_slice=300 --output-fmt-option
/// slices_per_container=1`, samtools 1.25, then `samtools reheader --no-PG` to drop the header's UR
/// path). The last read of the first container and the first read of each later one start at
/// 2,991, so they end past the reference.
#[test]
fn cram_error_names_the_first_bad_record_with_any_thread_count() {
    let (fa, cram) = (data("past_ends.fa"), data("past_ends.cram"));
    for round in 0..5 {
        for threads in ["1", "2", "4", "8", "16"] {
            let o = run(&["score", "-@", threads, "-r", s(&fa), s(&cram), "-o", "-"]);
            assert_eq!(o.status.code(), Some(2), "-@ {threads}: {}", stderr(&o));
            assert_eq!(
                stderr(&o),
                "pmdshodh: error: record 300 (read r299): alignment ends at 3019 but reference \
                 sequence c has 3000 bases\n",
                "-@ {threads}, round {round}"
            );
        }
    }
}

/// Before a CRAM batch (one container per thread) is decoded, its containers are read and their
/// reference sequences loaded and checked against the header's `M5`. An error there was reported
/// before a bad record in an earlier container of the batch, so the error named depended on -@
/// (#164). The earlier containers are now decoded first, and the held error is reported only if
/// they decode without one: the message is the one a single thread gives.
///
/// tests/data/two_refs_{bad,ok}.cram are synthetic: 300 reads `a0`… of 30M on `c` and 300 `b0`… on
/// `d` (random 3,000-base sequences, two_refs.fa), one container each (`samtools view -C --no-PG
/// --output-fmt-option no_ref=1 --output-fmt-option seqs_per_slice=300 --output-fmt-option
/// slices_per_container=1`, samtools 1.25), then `samtools reheader --no-PG` with `M5` tags of
/// two_refs.fa. In `bad`, `a299` starts at 2,991, so it ends past `c`. two_refs_c.fa has only `c`;
/// two_refs_wrong_d.fa has another random `d`.
#[test]
fn cram_batch_errors_come_after_earlier_containers() {
    let dir = tmp_dir("cram_batch_errors");
    let cut = |name: &str, keep: fn(usize) -> usize| {
        let bytes = fs::read(data(name)).unwrap();
        let path = dir.join(format!("cut_{name}"));
        fs::write(&path, &bytes[..keep(bytes.len())]).unwrap();
        path
    };
    // Cut inside the fifth of eight containers, and inside the second of two.
    let past_ends_cut = cut("past_ends.cram", |n| n * 5 / 8);
    let ok_cut = cut("two_refs_ok.cram", |n| n - 50);
    let (bad, ok) = (data("two_refs_bad.cram"), data("two_refs_ok.cram"));
    let (c_only, wrong_d) = (data("two_refs_c.fa"), data("two_refs_wrong_d.fa"));
    let first_bad = |read: &str, record: u32| {
        format!(
            "pmdshodh: error: record {record} (read {read}): alignment ends at 3019 but reference \
             sequence c has 3000 bases\n"
        )
    };
    let cases: Vec<(PathBuf, PathBuf, Option<String>)> = vec![
        // A later container is cut short.
        (
            data("past_ends.fa"),
            past_ends_cut,
            Some(first_bad("r299", 300)),
        ),
        // A later container's sequence is not in the reference.
        (c_only.clone(), bad.clone(), Some(first_bad("a299", 300))),
        // A later container's sequence does not match its M5.
        (wrong_d.clone(), bad.clone(), Some(first_bad("a299", 300))),
        // Without a bad record before them, the same errors as with one thread.
        (data("two_refs.fa"), ok_cut, None),
        (c_only, ok.clone(), None),
        (wrong_d, ok.clone(), None),
    ];
    for (fa, cram, expected) in cases {
        let one = run(&["score", "-@", "1", "-r", s(&fa), s(&cram), "-o", "-"]);
        assert_eq!(one.status.code(), Some(2), "{cram:?}: {}", stderr(&one));
        if let Some(expected) = &expected {
            assert_eq!(&stderr(&one), expected, "{cram:?} with {fa:?}, -@ 1");
        }
        for threads in ["2", "4", "8"] {
            let o = run(&["score", "-@", threads, "-r", s(&fa), s(&cram), "-o", "-"]);
            assert_eq!(o.status.code(), Some(2), "{cram:?}: {}", stderr(&o));
            assert_eq!(
                stderr(&o),
                stderr(&one),
                "{cram:?} with {fa:?}, -@ {threads}"
            );
        }
    }
    // The complete reference reads both files without error.
    let o = run(&[
        "score",
        "-@",
        "4",
        "-r",
        s(&data("two_refs.fa")),
        s(&ok),
        "-o",
        "-",
    ]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(String::from_utf8_lossy(&o.stdout).lines().count(), 601);
}

/// As above for containers with reads on several reference sequences (as samtools writes for
/// many small contigs), whose sequences are loaded while decoding (#164). The four containers
/// hold two of contigs `m0`..`m7` each; in `mixed_refs_bad.cram` the last read on `m1`
/// (record 20) runs past its end.
#[test]
fn cram_errors_in_mixed_reference_containers_come_in_input_order() {
    let (bad, ok) = (data("mixed_refs_bad.cram"), data("mixed_refs_ok.cram"));
    let b = fs::read(&bad).unwrap();
    let (_, mut o, _) = cram_container(&b, 26);
    let mut mixed = 0;
    while o < b.len() {
        // Reference sequence ID -2 (ITF8): several reference sequences.
        mixed += usize::from(b[o + 4..o + 9] == [0xff, 0xff, 0xff, 0xff, 0x0e]);
        o = cram_container(&b, o).1;
    }
    assert_eq!(mixed, 4, "the fixture's containers are not multi-reference");
    let dir = tmp_dir("cram_mixed_errors");
    let cut = |path: &Path| {
        let bytes = fs::read(path).unwrap();
        let cut = dir.join(path.file_name().unwrap());
        // Inside the third of four containers.
        fs::write(&cut, &bytes[..bytes.len() * 5 / 8]).unwrap();
        cut
    };
    let (fa, no_m6, wrong_m6) = (
        data("mixed_refs.fa"),
        data("mixed_refs_no_m6.fa"),
        data("mixed_refs_wrong_m6.fa"),
    );
    let first_bad = "pmdshodh: error: record 20 (read x19): alignment ends at 319 but reference \
                     sequence m1 has 300 bases\n";
    let cases: Vec<(&PathBuf, PathBuf, Option<&str>)> = vec![
        // A later container is cut short, its sequence is missing, or it does not match its M5.
        (&fa, cut(&bad), Some(first_bad)),
        (&no_m6, bad.clone(), Some(first_bad)),
        (&wrong_m6, bad.clone(), Some(first_bad)),
        // Without a bad record before them, the same errors as with one thread.
        (&fa, cut(&ok), None),
        (&no_m6, ok.clone(), None),
        (&wrong_m6, ok.clone(), None),
    ];
    for (fa, cram, expected) in cases {
        let one = run(&["score", "-@", "1", "-r", s(fa), s(&cram), "-o", "-"]);
        assert_eq!(one.status.code(), Some(2), "{cram:?}: {}", stderr(&one));
        if let Some(expected) = expected {
            assert_eq!(stderr(&one), expected, "{cram:?} with {fa:?}, -@ 1");
        }
        for threads in ["2", "4", "8"] {
            let o = run(&["score", "-@", threads, "-r", s(fa), s(&cram), "-o", "-"]);
            assert_eq!(o.status.code(), Some(2), "{cram:?}: {}", stderr(&o));
            assert_eq!(
                stderr(&o),
                stderr(&one),
                "{cram:?} with {fa:?}, -@ {threads}"
            );
        }
    }
    let o = run(&["score", "-@", "4", "-r", s(&fa), s(&ok), "-o", "-"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(String::from_utf8_lossy(&o.stdout).lines().count(), 81);
}

/// An ITF8 integer (CRAM 3 §2.3) at `*o`.
fn itf8(b: &[u8], o: &mut usize) -> u32 {
    let extra = b[*o].leading_ones().min(4) as usize;
    let mut n = u32::from(b[*o]) & (0xff >> (extra + 1));
    for i in 1..=extra {
        n = if i == 4 {
            n << 4 | u32::from(b[*o + i] & 0x0f)
        } else {
            n << 8 | u32::from(b[*o + i])
        };
    }
    *o += 1 + extra;
    n
}

/// The container at `o`: where its header ends, where it ends, and its landmarks (CRAM 3 §7.3).
fn cram_container(b: &[u8], mut o: usize) -> (usize, usize, Vec<usize>) {
    let len = i32::from_le_bytes(b[o..o + 4].try_into().unwrap()) as usize;
    o += 4;
    for _ in 0..4 {
        itf8(b, &mut o); // reference sequence ID, start, span, records
    }
    for _ in 0..2 {
        o += 1 + b[o].leading_ones() as usize; // LTF8 record counter, bases
    }
    itf8(b, &mut o); // blocks
    let landmarks = (0..itf8(b, &mut o))
        .map(|_| itf8(b, &mut o) as usize)
        .collect();
    o += 4; // CRC-32
    (o, o + len, landmarks)
}

/// A CRAM with one container per group of reads (each group written by noodles as its own CRAM,
/// whose data container is spliced in), and, if `empty`, a container with no records (a valid one:
/// unmapped, with a compression header block and a correct checksum) after the header container.
/// The reads are on `c1` and `c2` of `fa`.
fn multi_container_cram(fa: &Path, groups: &[&[(&str, &str, usize)]], empty: bool) -> Vec<u8> {
    use noodles::sam::alignment::io::Write as _;
    let seqs: Vec<String> = fs::read_to_string(fa)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('>'))
        .map(String::from)
        .collect();
    let record = |name: &str, seq: &str| {
        let definition = noodles::fasta::record::Definition::new(name, None);
        noodles::fasta::Record::new(definition, seq.as_bytes().to_vec().into())
    };
    let repository =
        noodles::fasta::Repository::new(noodles::fasta::repository::adapters::Records::from(vec![
            record("c1", &seqs[0]),
            record("c2", &seqs[1]),
        ]));
    let head = format!(
        "@HD\tVN:1.6\n@SQ\tSN:c1\tLN:{}\n@SQ\tSN:c2\tLN:{}\n",
        seqs[0].len(),
        seqs[1].len()
    );
    let mut out = Vec::new();
    let mut eof = Vec::new();
    for (k, group) in groups.iter().enumerate() {
        let mut text = head.clone();
        for &(name, rname, pos) in *group {
            let seq = &seqs[usize::from(rname == "c2")][pos - 1..pos + 9];
            text.push_str(&format!(
                "{name}\t0\t{rname}\t{pos}\t60\t10M\t*\t0\t0\t{seq}\tIIIIIIIIII\n"
            ));
        }
        let mut r = noodles::sam::io::Reader::new(text.as_bytes());
        let header = r.read_header().unwrap();
        let mut w = noodles::cram::io::writer::Builder::default()
            .set_reference_sequence_repository(repository.clone())
            .build_from_writer(Vec::new());
        w.write_header(&header).unwrap();
        for record in r.record_bufs(&header) {
            w.write_alignment_record(&header, &record.unwrap()).unwrap();
        }
        w.try_finish(&header).unwrap();
        let b = w.into_inner();
        let (_, header_end, _) = cram_container(&b, 26);
        let (body, data_end, landmarks) = cram_container(&b, header_end);
        assert_eq!(
            b.len() - data_end,
            38,
            "one data container, then end-of-file"
        );
        if k == 0 {
            out.extend_from_slice(&b[..header_end]);
            if empty {
                // Reference sequence -1 (ITF8 0xFFFFFFFF), start 0, span 0, 0 records, counter 0,
                // 0 bases, 1 block, no landmarks; the block is the data container's compression
                // header.
                let block = &b[body..body + landmarks[0]];
                let mut h = (block.len() as i32).to_le_bytes().to_vec();
                h.extend_from_slice(&[0xff, 0xff, 0xff, 0xff, 0x0f, 0, 0, 0, 0, 0, 1, 0]);
                h.extend_from_slice(&zlib_rs::crc32::crc32(0, &h).to_le_bytes());
                out.extend_from_slice(&h);
                out.extend_from_slice(block);
            }
            eof = b[data_end..].to_vec();
        }
        out.extend_from_slice(&b[header_end..data_end]);
    }
    out.extend_from_slice(&eof);
    out
}

/// CRAM input read the same with any thread count (#132, #133): a container with no records does
/// not end the input at -@ 1; -n reads no container past the limit, so what lies beyond it (here
/// a reference sequence that fails its M5 check) cannot fail the run; and errors name what failed,
/// not the thread-dependent batch of containers.
#[test]
fn cram_containers_are_read_the_same_with_any_thread_count() {
    let dir = tmp_dir("cram_containers");
    let c1 = "ACGTACGTTGCAACGTACGTTGCAACGTAC";
    let c2 = "TTGCAACGTTGCAACGTTGCAACGTTGCAA";
    let fasta = |name: &str, c2: &str| {
        let fa = dir.join(name);
        fs::write(&fa, format!(">c1\n{c1}\n>c2\n{c2}\n")).unwrap();
        fs::write(
            dir.join(format!("{name}.fai")),
            "c1\t30\t4\t30\t31\nc2\t30\t39\t30\t31\n",
        )
        .unwrap();
        fa
    };
    let good = fasta("good.fa", c2);
    // c2 with one base changed: the same length, but not the sequence the CRAM's M5 names.
    let bad = fasta("bad.fa", &format!("G{}", &c2[1..]));
    let groups: [&[(&str, &str, usize)]; 3] = [
        &[("a1", "c1", 1), ("a2", "c1", 5), ("a3", "c1", 9)],
        &[("b1", "c1", 13), ("b2", "c1", 17)],
        &[("d1", "c2", 1), ("d2", "c2", 11)],
    ];
    let cram = dir.join("multi.cram");
    let empty = dir.join("empty.cram");
    fs::write(&cram, multi_container_cram(&good, &groups, false)).unwrap();
    fs::write(&empty, multi_container_cram(&good, &groups, true)).unwrap();
    let names = |o: &Output| {
        String::from_utf8_lossy(&o.stdout)
            .lines()
            .skip(1)
            .map(|l| l.split('\t').next().unwrap().to_string())
            .collect::<Vec<_>>()
    };
    let all = ["a1", "a2", "a3", "b1", "b2", "d1", "d2"];
    for threads in ["1", "2", "4"] {
        for input in [&cram, &empty] {
            let o = run(&["score", "--quiet", "-@", threads, "-r", s(&good), s(input)]);
            assert!(o.status.success(), "-@ {threads}: {}", stderr(&o));
            assert_eq!(names(&o), all, "-@ {threads} {}", input.display());
            // The bad sequence is in the third container, after read 5.
            for n in ["1", "3", "4", "5"] {
                let o = run(&[
                    "damage",
                    "--quiet",
                    "-@",
                    threads,
                    "-n",
                    n,
                    "-r",
                    s(&bad),
                    s(input),
                ]);
                assert!(o.status.success(), "-@ {threads} -n {n}: {}", stderr(&o));
                let j: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
                for count in ["input", "scored"] {
                    assert_eq!(j["reads"][count].to_string(), n, "-@ {threads} -n {n}");
                }
            }
            let o = run(&["score", "--quiet", "-@", threads, "-r", s(&bad), s(input)]);
            assert_eq!(o.status.code(), Some(2), "-@ {threads}");
            let err = stderr(&o);
            assert!(
                err.starts_with(
                    "pmdshodh: error: reference sequence c2 does not match the CRAM header's M5"
                ),
                "-@ {threads}: {err}"
            );
        }
    }
}

/// `score -o FILE` leaves no file when the run fails part-way, as filter does; a gzip (not BGZF)
/// input is an input error that names bgzip.
#[test]
fn score_output_is_atomic_and_plain_gzip_is_named() {
    let dir = tmp_dir("score_atomic");
    let sam = dir.join("bad.sam");
    many_reads_sam(&sam, 25_000, None, Some(20_001));
    let out = dir.join("scores.tsv");
    let o = run(&["score", sam.to_str().unwrap(), "-o", out.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(2));
    assert!(!out.exists());
    assert!(fs::read_dir(&dir).unwrap().all(|e| {
        !e.unwrap()
            .file_name()
            .to_string_lossy()
            .contains("pmdshodh-tmp")
    }));
    // A good run still writes the file.
    let good = dir.join("good.sam");
    many_reads_sam(&good, 10, None, None);
    let o = run(&[
        "score",
        "--quiet",
        good.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(o.status.success());
    assert_eq!(fs::read_to_string(&out).unwrap().lines().count(), 11);

    // gzip header (FLG without FEXTRA) in front of SAM text.
    let gz = dir.join("reads.sam.gz");
    fs::write(&gz, [0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0x03]).unwrap();
    let o = run(&["score", gz.to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("not BGZF: recompress it with bgzip"));
}

/// `=` read bases (same as the reference; `samtools calmd -e` writes them). PMDtools 0.60 never
/// counts them as C, so a read whose matching Cs are `=` scored 5.0297 from 1 site, not 4.2201
/// from 10 like the same read spelled out (both PMDtools values, measured 2026-11-16). Default
/// mode now resolves them from -r and rejects them without -r (MD does not give their reference
/// bases); --pmdtools-compat keeps PMDtools' value. Kept records still carry the `=` bases.
#[test]
fn equals_read_bases_are_resolved_from_the_reference() {
    let dir = tmp_dir("equals_bases");
    let fasta = dir.join("ref.fa");
    fs::write(&fasta, ">c\nCCCCCCCCCCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n").unwrap();
    fs::write(dir.join("ref.fa.fai"), "c\t40\t3\t40\t41\n").unwrap();
    let sam = |name: &str, seq: &str| {
        let path = dir.join(name);
        fs::write(
            &path,
            format!(
                "@SQ\tSN:c\tLN:40\nr\t0\tc\t1\t60\t10M\t*\t0\t0\t{seq}\tIIIIIIIIII\tMD:Z:0C9\n"
            ),
        )
        .unwrap();
        path
    };
    let (eq, spelled) = (
        sam("eq.sam", "T========="),
        sam("spelled.sam", "TCCCCCCCCC"),
    );
    let (eq, spelled, fasta) = (
        eq.to_str().unwrap(),
        spelled.to_str().unwrap(),
        fasta.to_str().unwrap(),
    );
    let score = |args: &[&str]| -> (f64, u32) {
        let o = run(&[&["score", "--quiet"], args].concat());
        assert!(
            o.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        let text = String::from_utf8(o.stdout).unwrap();
        let f: Vec<&str> = text.lines().nth(1).unwrap().split('\t').collect();
        (f[2].parse().unwrap(), f[3].parse().unwrap())
    };
    let close = |a: f64, b: f64| (a - b).abs() < 1e-12;
    let (s, n) = score(&["-r", fasta, eq]);
    assert!(close(s, 4.2200864108613265) && n == 10, "{s} {n}");
    assert_eq!(score(&["-r", fasta, eq]), score(&[spelled]));
    for args in [
        &["--pmdtools-compat", eq][..],
        &["--pmdtools-compat", "-r", fasta, eq][..],
    ] {
        let (s, n) = score(args);
        assert!(close(s, 5.029717285061266) && n == 1, "{args:?}: {s} {n}");
    }
    let o = run(&["score", "--quiet", eq]);
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("pass the reference with -r"));

    let o = run(&[
        "filter",
        "--quiet",
        "-r",
        fasta,
        "-t",
        "3",
        eq,
        "-o",
        "-",
        "--output-format",
        "sam",
    ]);
    assert!(o.status.success());
    let text = String::from_utf8(o.stdout).unwrap();
    assert!(
        text.lines()
            .any(|l| l.starts_with("r\t") && l.contains("\tT=========\t"))
    );
}

/// A BAM whose blocks are whole but whose BGZF end-of-file marker is missing (e.g. a copy cut at
/// a block boundary) used to be read silently, losing the reads after the cut. It is now an input
/// error, and filter leaves no output file.
#[test]
fn bam_without_eof_marker_is_an_error() {
    let dir = tmp_dir("bam_no_eof");
    let bam = dir.join("all.bam");
    let o = run(&[
        "filter",
        "--quiet",
        "-t",
        "-1000",
        data("reads_random.sam").to_str().unwrap(),
        "-o",
        bam.to_str().unwrap(),
    ]);
    assert!(o.status.success());
    let bytes = fs::read(&bam).unwrap();
    let cut = dir.join("cut.bam");
    fs::write(&cut, &bytes[..bytes.len() - 28]).unwrap();
    let out = dir.join("out.bam");
    for args in [
        &["score", "--quiet", cut.to_str().unwrap(), "-o", "-"][..],
        &[
            "filter",
            "-t",
            "3",
            cut.to_str().unwrap(),
            "-o",
            out.to_str().unwrap(),
        ][..],
    ] {
        let o = run(args);
        assert_eq!(o.status.code(), Some(2), "{args:?}");
        assert!(
            String::from_utf8_lossy(&o.stderr).contains("without the BGZF end-of-file marker"),
            "{args:?}"
        );
    }
    assert!(!out.exists());
}

// Edge cases found by the CLI audit of 2026-11-18 (CHANGELOG.md).

fn stderr(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// The output used to be renamed over the input, replacing it (exit 0): 2,912 reads became 34.
#[test]
fn output_equal_to_input_or_another_output_is_rejected() {
    let dir = tmp_dir("same_file");
    let input = dir.join("in.sam");
    fs::copy(data("reads_random.sam"), &input).unwrap();
    let before = fs::read(&input).unwrap();
    let dotted = dir.join(".").join("in.sam");
    for args in [
        vec!["filter", "-t", "3", s(&input), "-o", s(&input)],
        vec!["filter", "-t", "3", s(&input), "-o", s(&dotted)],
        vec!["score", s(&input), "-o", s(&input)],
        vec!["score", s(&input), "--summary", s(&input)],
        vec!["damage", s(&input), "-o", s(&input)],
    ] {
        let o = run(&args);
        assert_eq!(o.status.code(), Some(2), "{args:?}");
        assert!(
            stderr(&o).contains("is the input file"),
            "{args:?}: {}",
            stderr(&o)
        );
    }
    #[cfg(unix)]
    {
        let link = dir.join("hard.sam");
        fs::hard_link(&input, &link).unwrap();
        let o = run(&["filter", "-t", "3", s(&input), "-o", s(&link)]);
        assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    }
    assert_eq!(fs::read(&input).unwrap(), before, "input untouched");
    let out = dir.join("out.bam");
    let o = run(&[
        "filter",
        "-t",
        "3",
        s(&input),
        "-o",
        s(&out),
        "--summary",
        s(&out),
    ]);
    assert_eq!(o.status.code(), Some(2));
    assert!(
        stderr(&o).contains("given for two outputs"),
        "{}",
        stderr(&o)
    );
    assert!(!out.exists());
    // The same new file spelled two ways was taken for two files: both outputs went through one
    // temporary file, and the run failed leaving the summary in it (#135). Also for a relative
    // path, from the output's directory.
    fs::create_dir_all(dir.join("sub")).unwrap();
    let out = dir.join("x.tsv");
    for (a, b) in [
        (out.clone(), dir.join(".").join("x.tsv")),
        (dir.join("sub").join("..").join("x.tsv"), out.clone()),
    ] {
        let o = run(&["score", s(&input), "-o", s(&a), "--summary", s(&b)]);
        assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
        assert!(
            stderr(&o).contains("given for two outputs"),
            "{}",
            stderr(&o)
        );
        assert!(!out.exists());
    }
    let o = Command::new(BIN)
        .current_dir(&dir)
        .args(["score", s(&input), "-o", "./x.tsv", "--summary", "x.tsv"])
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("given for two outputs"),
        "{}",
        stderr(&o)
    );
    assert!(!out.exists());
    // Different files in one directory are still two outputs.
    let o = run(&[
        "score",
        "--quiet",
        s(&input),
        "-o",
        s(&out),
        "--summary",
        s(&dir.join("x.json")),
    ]);
    assert!(o.status.success(), "{}", stderr(&o));
}

/// `--summary -` was let through when the main output also went to standard output: filter's BAM
/// followed by the JSON could not be read back, and score printed the TSV then the JSON, exit 0
/// (#136). Both are refused before any reading.
#[test]
fn summary_and_main_output_cannot_both_go_to_stdout() {
    let input = data("pairs.sam");
    let reference = data("pairs.fa");
    for args in [
        vec!["filter", "-t", "3", "-r", s(&reference), s(&input)],
        vec!["score", "-r", s(&reference), s(&input)],
    ] {
        for out in [&["-o", "-"][..], &[]] {
            if args[0] == "filter" && out.is_empty() {
                continue; // filter's -o is required
            }
            let args: Vec<&str> = args
                .iter()
                .chain(out)
                .chain(&["--summary", "-"])
                .copied()
                .collect();
            let o = run(&args);
            assert_eq!(o.status.code(), Some(2), "{args:?}: {}", stderr(&o));
            assert!(
                stderr(&o).contains("given for two outputs"),
                "{args:?}: {}",
                stderr(&o)
            );
            assert!(o.stdout.is_empty(), "{args:?}");
        }
    }
    // The summary alone on standard output is fine.
    let dir = tmp_dir("summary_on_stdout");
    for (sub, out) in [("filter", "out.bam"), ("score", "out.tsv")] {
        let out = dir.join(out);
        let mut args = vec![
            sub,
            "--quiet",
            "-r",
            s(&reference),
            s(&input),
            "-o",
            s(&out),
        ];
        if sub == "filter" {
            args.extend(["-t", "3"]);
        }
        args.extend(["--summary", "-"]);
        let o = run(&args);
        assert!(o.status.success(), "{args:?}: {}", stderr(&o));
        let json: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
        assert!(json["command"].as_str().unwrap().contains(sub));
        assert!(out.exists());
    }
}

/// An argument that is not valid Unicode (here a file name) made pmdshodh panic while recording
/// the command line, with exit 101, after the whole scan for score and damage (#134). It is now
/// recorded with U+FFFD in place of the invalid byte.
#[cfg(unix)]
#[test]
fn non_unicode_arguments_are_recorded_lossily() {
    use std::os::unix::ffi::OsStrExt;
    let dir = tmp_dir("non_unicode_argument");
    let input = dir.join(std::ffi::OsStr::from_bytes(b"\xff.sam"));
    let copied = fs::copy(data("reads_random.sam"), &input);
    // macOS (APFS) refuses file names that are not valid UTF-8 ("Illegal byte sequence"), so no
    // such file can be named there; Linux file systems take any bytes.
    if cfg!(target_os = "macos") && copied.is_err() {
        return;
    }
    copied.unwrap();
    let summary = dir.join("summary.json");
    let o = Command::new(BIN)
        .args(["score", "--quiet", "-o", "-", "--summary"])
        .arg(&summary)
        .arg(&input)
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", stderr(&o));
    let j: serde_json::Value = serde_json::from_slice(&fs::read(&summary).unwrap()).unwrap();
    assert!(
        j["command"].as_str().unwrap().ends_with("\u{fffd}.sam"),
        "{}",
        j["command"]
    );
    let out = dir.join("out.sam");
    let o = Command::new(BIN)
        .args(["filter", "--quiet", "-t", "3", "-o"])
        .arg(&out)
        .arg(&input)
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(pg_command_line(&out).ends_with("\\u{fffd}.sam"));
}

/// The command line of the last `@PG` line of a SAM file.
fn pg_command_line(sam: &Path) -> String {
    let text = fs::read_to_string(sam).unwrap();
    let pg = text.lines().rfind(|l| l.starts_with("@PG")).unwrap();
    let cl = pg.split('\t').find_map(|f| f.strip_prefix("CL:")).unwrap();
    cl.to_string()
}

/// filter failed with "cannot write out.bam: invalid value" (exit 1) for any argument outside
/// printable ASCII, such as `café.sam`: SAM header values are printable ASCII, and the command
/// went into `@PG CL` as given. It is written there with `\u{…}` escapes, and in the JSON as
/// given (#134).
#[test]
fn non_ascii_arguments_are_escaped_in_the_pg_line() {
    let dir = tmp_dir("non_ascii_argument");
    let input = dir.join("café.sam");
    fs::copy(data("reads_random.sam"), &input).unwrap();
    let (out, summary) = (dir.join("out.sam"), dir.join("summary.json"));
    let o = run(&[
        "filter",
        "--quiet",
        "-t",
        "3",
        s(&input),
        "-o",
        s(&out),
        "--summary",
        s(&summary),
    ]);
    assert!(o.status.success(), "{}", stderr(&o));
    let cl = pg_command_line(&out);
    assert!(cl.contains("caf\\u{e9}.sam"), "{cl}");
    assert!(cl.bytes().all(|b| (b' '..=b'~').contains(&b)), "{cl}");
    let j: serde_json::Value = serde_json::from_slice(&fs::read(&summary).unwrap()).unwrap();
    assert!(
        j["command"].as_str().unwrap().contains("café.sam"),
        "{}",
        j["command"]
    );
}

/// Writing under a temporary name and renaming replaced a symlink output with a regular file
/// (for score since 0.2.1). The link is now followed: its target is replaced and the link kept.
#[cfg(unix)]
#[test]
fn symlink_output_replaces_its_target_and_keeps_the_link() {
    let dir = tmp_dir("symlink_output");
    let input = data("reads_random.sam");

    let real = dir.join("real.tsv");
    fs::write(&real, "old\n").unwrap();
    let link = dir.join("link.tsv");
    std::os::unix::fs::symlink(&real, &link).unwrap();
    let o = run(&["score", "--quiet", s(&input), "-o", s(&link)]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(
        fs::symlink_metadata(&link)
            .unwrap()
            .file_type()
            .is_symlink()
    );
    assert!(
        fs::read_to_string(&real)
            .unwrap()
            .starts_with("read_name\t")
    );
}

/// What a reader of the FIFO `fifo` gets from a run with `args` that writes to it.
///
/// On macOS under load, the reader has been left waiting after pmdshodh had exited, so with no
/// writer left (#195). There the run is tried again, on a new FIFO that the old reader does not
/// have open.
#[cfg(unix)]
fn read_through_fifo(fifo: &Path, args: &[&str]) -> Vec<u8> {
    use std::os::unix::fs::FileTypeExt;
    for _ in 0..3 {
        let _ = fs::remove_file(fifo);
        assert!(Command::new("mkfifo").arg(fifo).status().unwrap().success());
        let (tx, rx) = std::sync::mpsc::channel();
        let path = fifo.to_path_buf();
        std::thread::spawn(move || tx.send(fs::read(path).unwrap()));
        let o = run(args);
        assert!(o.status.success(), "{}", stderr(&o));
        assert!(
            fs::metadata(fifo).unwrap().file_type().is_fifo(),
            "FIFO kept"
        );
        if let Ok(got) = rx.recv_timeout(std::time::Duration::from_secs(20)) {
            return got;
        }
        if !cfg!(target_os = "macos") {
            break;
        }
    }
    panic!("the FIFO's reader still waits after pmdshodh has exited");
}

/// Renaming replaced FIFOs (its reader got nothing) and, as root, devices (/dev/full became a
/// regular file). An existing non-regular output is now written in place.
#[cfg(unix)]
#[test]
fn fifo_output_is_written_in_place() {
    let dir = tmp_dir("fifo_output");
    let input = data("reads_random.sam");
    // A FIFO without an extension: written in place, as BAM by default.
    let fifo = dir.join("pipe");
    let got = read_through_fifo(
        &fifo,
        &["filter", "--quiet", "-t", "3", s(&input), "-o", s(&fifo)],
    );
    assert!(got.starts_with(&[0x1f, 0x8b]), "BAM through the FIFO");
    assert!(fs::read_dir(&dir).unwrap().all(|e| {
        !e.unwrap()
            .file_name()
            .to_string_lossy()
            .contains("pmdshodh-tmp")
    }));
}

/// The paths that name pmdshodh's own standard output, where this system has them.
#[cfg(unix)]
fn stdout_paths() -> Vec<&'static str> {
    ["/dev/stdout", "/dev/fd/1", "/proc/self/fd/1"]
        .into_iter()
        .filter(|p| Path::new(p).exists())
        .collect()
}

/// `-o /dev/stdout` (or /dev/fd/1, /proc/self/fd/1) with stdout redirected to a file was written
/// under a temporary name and renamed over that file: whatever was in it before was lost, and
/// what the shell wrote after went to the old, unlinked file. Exit 0 (#163). These paths are now
/// the open stream, as "-" is.
#[cfg(unix)]
#[test]
fn stdout_path_writes_to_the_open_stream_and_keeps_earlier_content() {
    use std::io::Write;
    use std::os::unix::fs::MetadataExt;
    let dir = tmp_dir("stdout_path_stream");
    let input = data("reads_random.sam");
    for path in stdout_paths() {
        // `echo PRE > f; pmdshodh score -o /dev/stdout >> f; echo done >> f`, through one handle.
        let file = dir.join("out.tsv");
        let mut handle = fs::File::create(&file).unwrap();
        handle.write_all(b"PRE\n").unwrap();
        let inode = fs::metadata(&file).unwrap().ino();
        let o = Command::new(BIN)
            .args(["score", "--quiet", s(&input), "-o", path])
            .stdout(handle.try_clone().unwrap())
            .output()
            .unwrap();
        assert!(o.status.success(), "{path}: {}", stderr(&o));
        handle.write_all(b"done\n").unwrap();
        drop(handle);
        assert_eq!(
            fs::metadata(&file).unwrap().ino(),
            inode,
            "{path}: same file"
        );
        let text = fs::read_to_string(&file).unwrap();
        assert!(text.starts_with("PRE\nread_name\t"), "{path}: {text:.40}");
        assert!(text.ends_with("\ndone\n"), "{path}");
        assert_eq!(text.lines().count(), 2 + 1 + 1500, "{path}"); // PRE, header, reads, done
        assert!(fs::read_dir(&dir).unwrap().all(|e| {
            !e.unwrap()
                .file_name()
                .to_string_lossy()
                .contains("pmdshodh-tmp")
        }));
    }
}

/// `--summary /dev/stderr` with stderr appended to a log replaced the log (#163).
#[cfg(unix)]
#[test]
fn stderr_path_appends_the_summary_to_the_open_stream() {
    use std::io::Write;
    let dir = tmp_dir("stderr_path_stream");
    let input = data("reads_random.sam");
    let log = dir.join("run.log");
    let mut handle = fs::File::create(&log).unwrap();
    handle.write_all(b"start\n").unwrap();
    let o = Command::new(BIN)
        .args(["score", "--quiet", s(&input), "-o", "/dev/null"])
        .args(["--summary", "/dev/stderr"])
        .stderr(handle.try_clone().unwrap())
        .output()
        .unwrap();
    assert!(o.status.success());
    let text = fs::read_to_string(&log).unwrap();
    let json = text.strip_prefix("start\n").expect("earlier content kept");
    let j: serde_json::Value = serde_json::from_str(json).unwrap();
    assert!(j["command"].as_str().unwrap().contains("score"));
}

/// filter to /dev/stdout redirected to a file stopped with "cannot tell the output format": the
/// redirected file looked like a file without an extension. It is standard output, so BAM by
/// default, as for "-" (#163).
#[cfg(unix)]
#[test]
fn filter_to_stdout_path_writes_bam_to_the_stream() {
    let dir = tmp_dir("filter_stdout_path");
    let input = data("reads_random.sam");
    for path in stdout_paths() {
        let out = dir.join("out.bam");
        let o = Command::new(BIN)
            .args(["filter", "--quiet", "-t", "3", s(&input), "-o", path])
            .stdout(fs::File::create(&out).unwrap())
            .output()
            .unwrap();
        assert!(o.status.success(), "{path}: {}", stderr(&o));
        let (_, records) = read_records(&out);
        assert!(!records.is_empty(), "{path}");
    }
}

/// Two outputs on one stream, through "-" or a path that names it, were not refused: filter's BAM
/// and the JSON summary went into one file, which could not be read back, with exit 0 (#163, as
/// #136 for "-" twice). They are refused before any reading.
#[cfg(unix)]
#[test]
fn two_outputs_on_one_stream_are_refused_whatever_they_are_called() {
    let input = data("reads_random.sam");
    let input = s(&input);
    let mut cases: Vec<Vec<&str>> = vec![
        // score's TSV goes to standard output when -o is not given.
        vec!["score", input, "--summary", "/dev/stdout"],
        vec![
            "score",
            input,
            "-o",
            "/dev/stderr",
            "--summary",
            "/dev/stderr",
        ],
    ];
    for path in stdout_paths() {
        cases.push(vec![
            "filter",
            "-t",
            "3",
            input,
            "-o",
            "-",
            "--summary",
            path,
        ]);
        cases.push(vec!["score", input, "-o", path, "--summary", "-"]);
    }
    for args in cases {
        let o = run(&args);
        assert_eq!(o.status.code(), Some(2), "{args:?}: {}", stderr(&o));
        assert!(
            stderr(&o).contains("given for two outputs"),
            "{args:?}: {}",
            stderr(&o)
        );
        assert!(o.stdout.is_empty(), "{args:?}");
    }
}

/// Another descriptor of the process (`3>> log`, then `-o /dev/fd/3`) is written in place and
/// appended to, not renamed over (#163).
#[cfg(unix)]
#[test]
fn other_descriptor_path_is_appended_to_in_place() {
    if !Path::new("/dev/fd/1").exists() {
        return;
    }
    let dir = tmp_dir("fd3_output");
    let input = data("reads_random.sam");
    let log = dir.join("fd3.tsv");
    fs::write(&log, "PRE\n").unwrap();
    let o = Command::new("sh")
        .arg("-c")
        .arg(r#""$0" score --quiet "$1" -o /dev/fd/3 3>>"$2""#)
        .args([BIN, s(&input), s(&log)])
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", stderr(&o));
    let text = fs::read_to_string(&log).unwrap();
    assert!(text.starts_with("PRE\nread_name\t"), "{text:.40}");
}

/// Values in range one by one could still make the damage rate at the read end, p + c, exceed 1,
/// giving NaN scores that filter silently dropped; a NaN threshold kept nothing.
#[test]
fn parameters_that_make_scores_undefined_are_rejected() {
    let input = data("reads_random.sam");
    let input = s(&input);
    for args in [
        vec!["score", "--pmd-p", "0.6", "--pmd-c", "0.5", input],
        vec!["score", "--pmd-p", "1", input],
        vec!["filter", "-t", "nan", input, "-o", "x.bam"],
        vec!["filter", "-t", "-inf", input, "-o", "x.bam"],
        vec!["filter", "--upper-threshold", "inf", input, "-o", "x.bam"],
    ] {
        let o = run(&args);
        assert_eq!(o.status.code(), Some(2), "{args:?}");
        assert!(o.stdout.is_empty(), "{args:?}");
    }
    let o = run(&["score", "--pmd-p", "0.6", "--pmd-c", "0.5", input]);
    assert!(
        stderr(&o).contains("damage rate at the read end"),
        "{}",
        stderr(&o)
    );
    // At most 1 is fine, and a negative value given with a space gets the range message.
    let o = run(&[
        "score", "--quiet", "--pmd-p", "0.5", "--pmd-c", "0.5", input,
    ]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(!String::from_utf8_lossy(&o.stdout).contains("NaN"));
    let o = run(&["score", "--pmd-p", "-0.1", input]);
    assert_eq!(o.status.code(), Some(2));
    assert!(stderr(&o).contains("between 0 and 1"), "{}", stderr(&o));
}

/// --range 100000000 was killed for lack of memory; -@ 100000 tried to start threads for minutes.
#[test]
fn range_and_threads_have_upper_limits() {
    let input = data("reads_random.sam");
    let input = s(&input);
    for (args, msg) in [
        (
            vec!["score", "--range", "1001", input],
            "--range must be at most 1000",
        ),
        (
            vec!["damage", "--range", "100000000", input],
            "--range must be at most 1000",
        ),
        (
            vec!["score", "-@", "1025", input],
            "--threads must be at most 1024",
        ),
    ] {
        let o = run(&args);
        assert_eq!(o.status.code(), Some(2), "{args:?}");
        assert!(stderr(&o).contains(msg), "{args:?}: {}", stderr(&o));
    }
    let o = run(&["damage", "--quiet", "--range", "1000", input]);
    assert!(o.status.success(), "{}", stderr(&o));
}

/// A bad --summary path used to fail only after the whole run, with the BAM already written.
#[test]
fn summary_path_is_created_before_any_read() {
    let dir = tmp_dir("summary_early");
    let input = data("reads_random.sam");
    let out = dir.join("out.bam");
    let tsv = dir.join("scores.tsv");
    let bad = Path::new("no").join("such").join("s.json");
    for args in [
        vec![
            "filter",
            "-t",
            "3",
            s(&input),
            "-o",
            s(&out),
            "--summary",
            s(&bad),
        ],
        vec!["score", s(&input), "-o", s(&tsv), "--summary", s(&bad)],
    ] {
        let o = run(&args);
        assert_eq!(o.status.code(), Some(1), "{args:?}");
        assert!(
            stderr(&o).contains(&format!("cannot create {}", bad.display())),
            "{}",
            stderr(&o)
        );
        assert!(
            !stderr(&o).contains("pmdshodh-tmp"),
            "error names the user's path"
        );
    }
    assert_eq!(
        fs::read_dir(&dir).unwrap().count(),
        0,
        "no output, no temporary files"
    );
}

/// 0 bytes is not an alignment file (samtools refuses it); it used to give exit 0 and an empty BAM.
#[test]
fn zero_byte_input_is_an_error() {
    let dir = tmp_dir("zero_bytes");
    let empty = dir.join("empty.bam");
    fs::write(&empty, b"").unwrap();
    let o = run(&["score", s(&empty)]);
    assert_eq!(o.status.code(), Some(2));
    assert!(stderr(&o).contains("is empty"), "{}", stderr(&o));
    let o = Command::new(BIN)
        .args(["filter", "-t", "3", "-", "-o", "-"])
        .stdin(std::process::Stdio::null())
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(2));
    assert!(
        stderr(&o).contains("standard input is empty"),
        "{}",
        stderr(&o)
    );
    assert!(o.stdout.is_empty());
}

/// With -r, a read with N in its CIGAR had its whole reference span fetched before it was skipped
/// as unsupported_cigar, so spliced reads could take gigabytes (#140), and one running past the
/// end of its reference sequence was an input error. It is now skipped without its reference
/// bases, as it is without -r.
#[test]
fn reads_with_n_are_skipped_without_their_reference_bases() {
    let dir = tmp_dir("n_cigar_reference");
    let sam = dir.join("in.sam");
    fs::write(
        &sam,
        "@SQ\tSN:c1\tLN:300\n\
         n1\t0\tc1\t250\t60\t5M1000N5M\t*\t0\t0\tAAAGCCGTGC\tIIIIIIIIII\tMD:Z:10\n\
         p1\t0\tc1\t21\t60\t5M2P5M\t*\t0\t0\tAAAGCCGTGC\tIIIIIIIIII\tMD:Z:10\n",
    )
    .unwrap();
    let reference = data("pairs.fa");
    for args in [
        vec!["damage", "-r", s(&reference), s(&sam)],
        vec!["damage", s(&sam)],
    ] {
        let o = run(&args);
        assert!(o.status.success(), "{args:?}: {}", stderr(&o));
        let j: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
        assert_eq!(j["reads"]["skipped"]["unsupported_cigar"], 2, "{args:?}");
    }
}

/// With -r, a read that is skipped anyway (here by `-m`, `--skip-flags`, SEQ `*` and
/// `--no-clips`) stopped the run when it ran past the end of its reference sequence; without -r
/// it was skipped (#165). It is now skipped with -r too, from SAM and BAM. A read past the end
/// that would be scored is still an input error.
#[test]
fn skipped_reads_past_their_reference_end_are_skipped_with_r() {
    use noodles::sam::alignment::io::Write as _;
    let dir = tmp_dir("skipped_past_end");
    let fa = data("past_end.fa"); // c: ACGTACGTACCAAAAAAAAC (20 bases)
    let sam = dir.join("in.sam");
    // Each read but `ok` is 6M (or 2S6M) at 17, so it ends at 22.
    fs::write(
        &sam,
        "@SQ\tSN:c\tLN:20\n\
         ok\t0\tc\t1\t60\t6M\t*\t0\t0\tACGTAC\tIIIIII\tMD:Z:6\n\
         lowq_over\t0\tc\t17\t3\t6M\t*\t0\t0\tAAACAA\tIIIIII\n\
         secondary_over\t256\tc\t17\t60\t6M\t*\t0\t0\tAAACAA\tIIIIII\n\
         noseq_over\t0\tc\t17\t60\t6M\t*\t0\t0\t*\t*\n\
         clipped_over\t0\tc\t17\t60\t2S6M\t*\t0\t0\tGGAAACAA\tIIIIIIII\n",
    )
    .unwrap();
    let bam = dir.join("in.bam");
    {
        let mut reader =
            noodles::sam::io::Reader::new(std::io::BufReader::new(fs::File::open(&sam).unwrap()));
        let header = reader.read_header().unwrap();
        let mut writer = noodles::bam::io::Writer::new(fs::File::create(&bam).unwrap());
        writer.write_header(&header).unwrap();
        for record in reader.record_bufs(&header) {
            writer
                .write_alignment_record(&header, &record.unwrap())
                .unwrap();
        }
        writer.try_finish().unwrap();
    }
    let filters = ["-m", "30", "--skip-flags", "secondary", "--no-clips"];
    for input in [&sam, &bam] {
        for reference in [&[][..], &["-r", s(&fa)]] {
            let mut args = vec!["damage", "--quiet"];
            args.extend_from_slice(&filters);
            args.extend_from_slice(reference);
            args.push(s(input));
            let o = run(&args);
            assert!(o.status.success(), "{args:?}: {}", stderr(&o));
            let j: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
            assert_eq!(j["reads"]["scored"], 1, "{args:?}");
            let skipped = &j["reads"]["skipped"];
            for reason in ["min_mapq", "skip_flags", "no_sequence", "clips"] {
                assert_eq!(skipped[reason], 1, "{reason}, {args:?}");
            }
        }
        // Without -m, `lowq_over` is scored: with -r, it is still an input error.
        let o = run(&["score", "-r", s(&fa), s(input), "-o", "-"]);
        assert_eq!(o.status.code(), Some(2), "{input:?}: {}", stderr(&o));
        assert_eq!(
            stderr(&o),
            "pmdshodh: error: record 2 (read lowq_over): alignment ends at 22 but reference \
             sequence c has 20 bases\n",
            "{input:?}"
        );
    }
}

/// The same holds for a read on a reference sequence that -r lacks (#165): a skipped one is
/// skipped as without -r, and one that would be scored is still an input error, so no read is
/// scored without its reference.
#[test]
fn skipped_reads_on_a_sequence_missing_from_r_are_skipped() {
    let dir = tmp_dir("skipped_missing_sequence");
    let fa = data("past_end.fa"); // c only
    let sam = dir.join("in.sam");
    fs::write(
        &sam,
        "@SQ\tSN:c\tLN:20\n@SQ\tSN:d\tLN:20\n\
         ok\t0\tc\t1\t60\t6M\t*\t0\t0\tACGTAC\tIIIIII\tMD:Z:6\n\
         lowq_d\t0\td\t1\t3\t6M\t*\t0\t0\tACGTAC\tIIIIII\tMD:Z:6\n",
    )
    .unwrap();
    for reference in [&[][..], &["-r", s(&fa)]] {
        let mut args = vec!["damage", "--quiet", "-m", "30"];
        args.extend_from_slice(reference);
        args.push(s(&sam));
        let o = run(&args);
        assert!(o.status.success(), "{args:?}: {}", stderr(&o));
        let j: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
        assert_eq!(j["reads"]["scored"], 1, "{args:?}");
        assert_eq!(j["reads"]["skipped"]["min_mapq"], 1, "{args:?}");
    }
    let o = run(&["score", "-r", s(&fa), s(&sam), "-o", "-"]);
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert_eq!(
        stderr(&o),
        "pmdshodh: error: record 2 (read lowq_d): reference has no sequence named d\n"
    );
}

/// As above for CRAM: `over` in tests/data/past_end.cram (see
/// `cram_read_past_its_reference_end_is_an_input_error`) ends past its reference sequence, and
/// both reads have MAPQ 37. With `-m 38` both are skipped, and `over` is not converted, which
/// panics in noodles (audit finding B9).
#[test]
fn skipped_cram_read_past_its_reference_end_is_skipped() {
    let dir = tmp_dir("cram_skipped_past_end");
    let (fa, cram) = (data("past_end.fa"), data("past_end.cram"));
    for threads in ["1", "2"] {
        let o = run(&[
            "damage",
            "--quiet",
            "-@",
            threads,
            "-m",
            "38",
            "-r",
            s(&fa),
            s(&cram),
        ]);
        assert!(o.status.success(), "-@ {threads}: {}", stderr(&o));
        let j: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
        assert_eq!(j["reads"]["skipped"]["min_mapq"], 2, "-@ {threads}");
    }
    let out = dir.join("kept.bam");
    let o = run(&[
        "filter",
        "--quiet",
        "-t",
        "0",
        "-m",
        "38",
        "-r",
        s(&fa),
        s(&cram),
        "-o",
        s(&out),
    ]);
    assert!(o.status.success(), "{}", stderr(&o));
}

/// filter failed late on a kept read naming a reference the header lacks, as "cannot write output:
/// invalid reference sequence name" with exit 1. It is now an input error naming the read. score
/// and damage still read such SAM (`samtools view in.bam | pmdshodh score -`, as with PMDtools).
#[test]
fn kept_reads_naming_references_missing_from_the_header_are_input_errors() {
    let dir = tmp_dir("unknown_reference");
    let head = "@HD\tVN:1.6\n@SQ\tSN:c\tLN:100\n";
    let read = |rname: &str, rnext: &str| {
        format!("r1\t1\t{rname}\t1\t37\t4M\t{rnext}\t1\t0\tTAAC\tIIII\tMD:Z:0C3\n")
    };
    for (body, msg) in [
        (
            format!("{head}{}", read("x", "*")),
            "read r1: its reference is not in the header",
        ),
        (
            format!("{head}{}", read("c", "y")),
            "read r1: its mate's reference is not in the header",
        ),
        (
            read("c", "*"),
            "read r1: its reference is not in the header",
        ),
    ] {
        let sam = dir.join("in.sam");
        fs::write(&sam, body).unwrap();
        let o = run(&["filter", "-t", "-100", s(&sam), "-o", "-"]);
        assert_eq!(o.status.code(), Some(2));
        assert!(stderr(&o).contains(msg), "{}", stderr(&o));
        // Not kept, not written: no error.
        let o = run(&["filter", "--quiet", "-t", "100", s(&sam), "-o", "-"]);
        assert!(o.status.success(), "{}", stderr(&o));
        for args in [
            vec!["score", "--quiet", s(&sam)],
            vec!["damage", "--quiet", s(&sam)],
        ] {
            let o = run(&args);
            assert!(o.status.success(), "{args:?}: {}", stderr(&o));
        }
    }
}

/// filter reported a kept record whose field scoring never reads could not be encoded as a failure
/// to write the output, with exit 1, or as "cannot copy record" with --tag; neither named the read
/// (#137). It is now an input error naming the read, with no output left behind.
#[test]
fn kept_records_that_cannot_be_encoded_are_input_errors() {
    let dir = tmp_dir("unencodable_record");
    let head = "@HD\tVN:1.6\n@SQ\tSN:c\tLN:100\n";
    let out_bam = dir.join("out.bam");
    let out_sam = dir.join("out.sam");
    for (tlen, field) in [
        ("0", "\tNM:i:x"),
        ("0", "\tXY:Q:1"),
        ("0", "\tNM:i:99999999999"),
        ("x", ""),
    ] {
        let sam = dir.join("in.sam");
        fs::write(
            &sam,
            format!(
                "{head}r0\t0\tc\t1\t37\t4M\t*\t0\t0\tTAAC\tIIII\tMD:Z:0C3\n\
                 r1\t0\tc\t1\t37\t4M\t*\t0\t{tlen}\tTAAC\tIIII\tMD:Z:0C3{field}\n"
            ),
        )
        .unwrap();
        let o = run(&["score", "--quiet", s(&sam)]);
        assert!(o.status.success(), "{field}: {}", stderr(&o));
        for out in [&out_bam, &out_sam] {
            for tag in [&[][..], &["--tag"]] {
                let mut args = vec!["filter", "-t", "-100", s(&sam), "-o", s(out)];
                args.extend(tag);
                let o = run(&args);
                assert_eq!(o.status.code(), Some(2), "{args:?} {field}: {}", stderr(&o));
                assert!(
                    stderr(&o).starts_with("pmdshodh: error: read r1: "),
                    "{args:?} {field}: {}",
                    stderr(&o)
                );
                assert!(!out.exists(), "{args:?} {field}");
            }
        }
        // Not kept, not written: no error.
        let none = dir.join("none.bam");
        let o = run(&["filter", "--quiet", "-t", "100", s(&sam), "-o", s(&none)]);
        assert!(o.status.success(), "{field}: {}", stderr(&o));
    }
}

/// A match count in MD too large to read was skipped, so the read was scored as if MD ended
/// there, in both modes (#138). It is now an input error, as an MD running past the CIGAR is.
#[test]
fn md_match_counts_too_large_to_read_are_input_errors() {
    let dir = tmp_dir("md_overflow");
    let sam = dir.join("in.sam");
    fs::write(
        &sam,
        "@SQ\tSN:c\tLN:100\nr1\t0\tc\t1\t37\t4M\t*\t0\t0\tTAAC\tIIII\tMD:Z:3A99999999999999999999999\n",
    )
    .unwrap();
    for compat in [&[][..], &["--pmdtools-compat"]] {
        let mut args = vec!["score", s(&sam)];
        args.extend(compat);
        let o = run(&args);
        assert_eq!(o.status.code(), Some(2), "{args:?}: {}", stderr(&o));
        assert!(
            stderr(&o).contains("read r1: MD has a match count too large to read"),
            "{args:?}: {}",
            stderr(&o)
        );
    }
}

/// Standard input was named "-" in two input errors; elsewhere it is "standard input" (#138).
#[test]
fn standard_input_is_named_in_input_errors() {
    let dir = tmp_dir("stdin_named");
    let gz = dir.join("reads.sam.gz");
    fs::write(&gz, [0x1f, 0x8b, 0x08, 0x00, 0, 0, 0, 0, 0, 0x03]).unwrap();
    for (input, msg) in [
        (
            data("pairs.cram"),
            "pmdshodh: error: standard input is CRAM, which needs its reference: pass it with -r FILE\n",
        ),
        (
            gz,
            "pmdshodh: error: standard input is gzip-compressed but not BGZF: recompress it with bgzip\n",
        ),
    ] {
        let o = Command::new(BIN)
            .args(["score", "-"])
            .stdin(fs::File::open(&input).unwrap())
            .output()
            .unwrap();
        assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
        assert_eq!(stderr(&o), msg);
    }
}

/// SAM output was flushed for the last time when its writer was dropped, which discards errors:
/// on a full disk filter exited 0, and a regular file was renamed into place truncated (#154).
#[cfg(target_os = "linux")]
#[test]
fn a_failure_to_write_the_end_of_sam_output_is_reported() {
    let input = data("pairs.sam");
    let reference = data("pairs.fa");
    let args = [
        "filter",
        "--quiet",
        "-t",
        "-100",
        "-r",
        s(&reference),
        s(&input),
    ];
    let o = run(&[&args[..], &["--output-format", "sam", "-o", "/dev/full"]].concat());
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("cannot write /dev/full: No space left on device"),
        "{}",
        stderr(&o)
    );
    let o = Command::new(BIN)
        .args(args)
        .args(["--output-format", "sam", "-o", "-"])
        .stdout(fs::File::create("/dev/full").unwrap())
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("cannot write standard output: No space left on device"),
        "{}",
        stderr(&o)
    );
}

/// FASTQ, FASTA and binary data used to be parsed as SAM: "invalid header: invalid record" or
/// "record 1: unexpected EOL".
#[test]
fn input_that_is_not_alignments_is_named() {
    let dir = tmp_dir("not_alignments");
    let bytes: Vec<u8> = (0..=255).collect();
    for (content, msg) in [
        (b"@r1\nACGT\n+\nIIII\n".to_vec(), "looks like FASTQ"),
        (b">chr1\nACGT\n".to_vec(), "looks like FASTA"),
        (bytes, "binary data"),
    ] {
        let f = dir.join("in.dat");
        fs::write(&f, content).unwrap();
        let o = run(&["score", s(&f)]);
        assert_eq!(o.status.code(), Some(2));
        assert!(
            stderr(&o).contains("is not SAM, BAM or CRAM"),
            "{}",
            stderr(&o)
        );
        assert!(stderr(&o).contains(msg), "{}", stderr(&o));
    }
}

/// A BAM cut inside a BGZF block now says that the file is probably truncated.
#[test]
fn bam_cut_inside_a_block_says_it_is_truncated() {
    let dir = tmp_dir("bam_cut_block");
    let bam = dir.join("all.bam");
    let input = data("reads_random.sam");
    let o = run(&["filter", "--quiet", "-t", "-1000", s(&input), "-o", s(&bam)]);
    assert!(o.status.success());
    let bytes = fs::read(&bam).unwrap();
    let cut = dir.join("cut.bam");
    fs::write(&cut, &bytes[..bytes.len() / 2]).unwrap();
    let o = run(&["score", "--quiet", s(&cut), "-o", "-"]);
    assert_eq!(o.status.code(), Some(2));
    assert!(stderr(&o).contains("probably truncated"), "{}", stderr(&o));
}

/// A CRAM cut anywhere in its file definition or header container said only "failed to fill whole
/// buffer", "unexpected end of file" or "incomplete deflate stream"; a cut late in the header
/// container even passed the header and failed on the records. Each cut now says where the input
/// ends, before any output.
#[test]
fn cram_cut_inside_its_header_says_where_it_ends() {
    let dir = tmp_dir("cram_cut_header");
    let (fa, cram) = (data("pairs.fa"), data("pairs.cram"));
    let bytes = fs::read(&cram).unwrap();
    let header_end = 26 + 4 + 252 + 4; // well inside: the length field says 252 body bytes
    for (cut, msg) in [
        (
            10,
            "CRAM file definition is cut short: the input ends after 10 of 26 bytes",
        ),
        (
            20,
            "CRAM file definition is cut short: the input ends after 20 of 26 bytes",
        ),
        (
            26,
            "the input ends before the CRAM header container; it is probably truncated",
        ),
        (28, "CRAM container header is cut short"),
        (33, "CRAM container header is cut short"),
        (60, "container of 252 bytes is cut short"),
        (120, "container of 252 bytes is cut short"),
        (200, "container of 252 bytes is cut short"),
    ] {
        assert!(cut < header_end);
        let path = dir.join(format!("cut{cut}.cram"));
        fs::write(&path, &bytes[..cut]).unwrap();
        let o = run(&["score", "--quiet", "-r", s(&fa), s(&path), "-o", "-"]);
        assert_eq!(o.status.code(), Some(2), "cut at {cut}: {}", stderr(&o));
        assert!(
            stderr(&o).contains("invalid header"),
            "cut at {cut}: {}",
            stderr(&o)
        );
        assert!(stderr(&o).contains(msg), "cut at {cut}: {}", stderr(&o));
        assert!(o.stdout.is_empty(), "cut at {cut}: stdout {:?}", o.stdout);
    }
}

/// A CRAM whose 38-byte end-of-file container is missing said "failed to fill whole buffer".
#[test]
fn cram_without_its_end_of_file_container_says_so() {
    let dir = tmp_dir("cram_no_eof");
    let (fa, cram) = (data("pairs.fa"), data("pairs.cram"));
    let bytes = fs::read(&cram).unwrap();
    let path = dir.join("no_eof.cram");
    fs::write(&path, &bytes[..bytes.len() - 38]).unwrap();
    let o = run(&[
        "score",
        "--quiet",
        "-r",
        s(&fa),
        s(&path),
        "-o",
        s(&dir.join("o.tsv")),
    ]);
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("the input ends without the CRAM end-of-file container"),
        "{}",
        stderr(&o)
    );
}

/// `score -o -` wrote its TSV header line to stdout before stopping on an error in the first
/// records (here, reads without MD tags and no `-r`). Output buffered when the run fails is now
/// dropped, so a failure early in the input leaves stdout empty.
#[test]
fn score_to_stdout_writes_nothing_when_the_first_reads_fail() {
    let dir = tmp_dir("score_no_md_stdout");
    let sam = dir.join("no_md.sam");
    fs::write(
        &sam,
        "@SQ\tSN:chr1\tLN:100\nr1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tTACG\tIIII\n",
    )
    .unwrap();
    let o = run(&["score", "--quiet", s(&sam), "-o", "-"]);
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert!(
        o.stdout.is_empty(),
        "stdout {:?}",
        String::from_utf8_lossy(&o.stdout)
    );
}

/// The summary notes paired mates and a filter that keeps nothing (roadmap milestone 12); neither
/// changes the exit status.
#[test]
fn summary_notes_paired_mates_and_an_empty_filter_result() {
    let dir = tmp_dir("notes_paired_empty");
    let sam = dir.join("pair.sam");
    fs::write(
        &sam,
        "@SQ\tSN:chr1\tLN:100\n\
         r1\t99\tchr1\t1\t60\t4M\t=\t20\t23\tTACG\tIIII\tMD:Z:4\n\
         r1\t147\tchr1\t20\t60\t4M\t=\t1\t-23\tTACG\tIIII\tMD:Z:4\n",
    )
    .unwrap();
    let out = dir.join("out.sam");
    let o = run(&["filter", "-t", "3", s(&sam), "-o", s(&out)]);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    let e = stderr(&o);
    assert!(
        e.contains("2 input reads are paired mates, not merged into one read"),
        "{e}"
    );
    assert!(
        e.contains("so one mate can be kept without the other"),
        "{e}"
    );
    assert!(
        e.contains("no read passed the filter: the output has no reads"),
        "{e}"
    );
    let o = run(&["score", s(&sam), "-o", s(&dir.join("s.tsv"))]);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    let e = stderr(&o);
    assert!(
        e.contains("2 input reads are paired mates") && !e.contains("kept without"),
        "{e}"
    );
    assert!(!e.contains("no read"), "{e}");
}

/// Forward reads of 40 bases from random reference, with single-stranded damage: C→T at both
/// ends, falling by half per base (30% at the terminal base), and no G→A. MD tags, no `-r`.
fn single_stranded_sam(path: &Path, reads: usize) {
    let mut x: u64 = 0x9E3779B97F4A7C15;
    let mut rand = |n: u64| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x % n
    };
    let n = 40;
    let mut sam = String::from(
        "@HD	VN:1.6
@SQ	SN:c	LN:100000
",
    );
    for r in 1..=reads {
        let reference: Vec<u8> = (0..n).map(|_| b"ACGT"[rand(4) as usize]).collect();
        let mut read = reference.clone();
        for (i, b) in read.iter_mut().enumerate() {
            let from_end = i.min(n - 1 - i) as i32;
            if *b == b'C' && (rand(1_000) as f64) < 300.0 * 0.5f64.powi(from_end) {
                *b = b'T';
            }
        }
        let (mut md, mut run) = (String::new(), 0);
        for (rb, b) in reference.iter().zip(&read) {
            if rb == b {
                run += 1;
            } else {
                md += &format!("{run}{}", *rb as char);
                run = 0;
            }
        }
        md += &run.to_string();
        sam += &format!(
            "r{r}	0	c	{}	37	{n}M	*	0	0	{}	{}	MD:Z:{md}
",
            r % 90_000 + 1,
            String::from_utf8(read).unwrap(),
            "I".repeat(n)
        );
    }
    fs::write(path, sam).unwrap();
}

/// The damage pattern is compared with --library and --treatment after every run (milestone 16,
/// #96). Single-stranded reads scored as ds get a note on stderr and `agrees: false`, with or
/// without --summary, in every subcommand; scored as ss they get neither. The result does not
/// depend on the thread count, and --quiet prints nothing.
#[test]
fn damage_pattern_that_disagrees_with_the_library_is_noted() {
    let dir = tmp_dir("mode_check");
    let sam = dir.join("ss.sam");
    // More than one batch of 10,000 reads.
    single_stranded_sam(&sam, 12_000);
    let note = "as single-stranded libraries do; the reads were scored as --library ds";
    let js = dir.join("ds.json");
    let o = run(&[
        "filter",
        "-t",
        "3",
        "--library",
        "ds",
        "--summary",
        s(&js),
        s(&sam),
        "-o",
        s(&dir.join("ds.bam")),
    ]);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    let e = stderr(&o);
    assert!(e.contains("note      the 3′ ends show C→T ("), "{e}");
    assert!(e.contains(note), "{e}");
    assert!(!e.contains("--treatment"), "{e}");
    let j: serde_json::Value = serde_json::from_str(&fs::read_to_string(&js).unwrap()).unwrap();
    assert_eq!(j["format_version"], 5);
    let m = &j["mode_check"];
    assert_eq!(m["library"]["pattern"], "ss", "{m}");
    assert_eq!(m["library"]["agrees"], false, "{m}");
    assert!(
        m["library"]["three_prime_c_to_t"].as_f64().unwrap() > 0.25,
        "{m}"
    );
    assert_eq!(m["library"]["three_prime_g_to_a"], 0.0, "{m}");
    assert!(m["library"]["c_sites"].as_u64().unwrap() >= 500, "{m}");
    assert_eq!(m["treatment"]["pattern"], "none", "{m}");
    assert_eq!(m["treatment"]["agrees"], true, "{m}");

    // Scored as ss: no note, and the same pattern.
    let js = dir.join("ss.json");
    let o = run(&[
        "score",
        "--library",
        "ss",
        "--summary",
        s(&js),
        s(&sam),
        "-o",
        s(&dir.join("ss.tsv")),
    ]);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    let e = stderr(&o);
    assert!(!e.contains("--library") && !e.contains("3′ ends"), "{e}");
    let j: serde_json::Value = serde_json::from_str(&fs::read_to_string(&js).unwrap()).unwrap();
    assert_eq!(j["mode_check"]["library"]["pattern"], "ss");
    assert_eq!(j["mode_check"]["library"]["agrees"], true);
    assert_eq!(
        j["mode_check"]["treatment"], m["treatment"],
        "the pattern does not depend on the mode"
    );

    // Without --summary the counters are still counted.
    for (cmd, out) in [
        (&["filter", "-t", "3"][..], "plain.bam"),
        (&["score"], "plain.tsv"),
    ] {
        let out = dir.join(out);
        let o = run(&[cmd, &["--library", "ds", s(&sam), "-o", s(&out)]].concat());
        assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
        assert!(stderr(&o).contains(note), "{cmd:?}: {}", stderr(&o));
        let o = run(&[cmd, &["--quiet", "--library", "ds", s(&sam), "-o", s(&out)]].concat());
        assert!(o.status.success() && o.stderr.is_empty(), "{}", stderr(&o));
    }

    let damage = |threads: &str| {
        let o = run(&["damage", "--library", "ds", "-@", threads, s(&sam)]);
        assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
        assert!(stderr(&o).contains(note), "{}", stderr(&o));
        let mut j: serde_json::Value = serde_json::from_slice(&o.stdout).unwrap();
        j.as_object_mut().unwrap().remove("command");
        j
    };
    let one = damage("1");
    assert_eq!(one["mode_check"], *m);
    assert_eq!(one, damage("4"), "-@ 4 differs from -@ 1");
}

/// `score | head` printed "cannot write output: Broken pipe" and exited 1. Like samtools (killed
/// by SIGPIPE), pmdshodh now stops quietly with status 141.
#[cfg(unix)]
#[test]
fn closed_stdout_ends_the_run_quietly_with_status_141() {
    use std::io::Read;
    let dir = tmp_dir("broken_pipe");
    let sam = dir.join("many.sam");
    many_reads_sam(&sam, 50_000, None, None);
    for args in [
        vec!["score", "--quiet", s(&sam)],
        vec![
            "filter",
            "--quiet",
            "-t",
            "-100",
            "-@",
            "2",
            "--output-format",
            "sam",
            s(&sam),
            "-o",
            "-",
        ],
        vec![
            "filter",
            "--quiet",
            "-t",
            "-100",
            "-@",
            "2",
            s(&sam),
            "-o",
            "-",
        ],
    ] {
        let mut child = Command::new(BIN)
            .args(&args)
            .stdout(std::process::Stdio::piped())
            .stderr(std::process::Stdio::piped())
            .spawn()
            .unwrap();
        let mut first = [0u8; 100];
        child.stdout.take().unwrap().read_exact(&mut first).unwrap();
        let o = child.wait_with_output().unwrap();
        assert_eq!(o.status.code(), Some(141), "{args:?}: {}", stderr(&o));
        assert!(o.stderr.is_empty(), "{args:?}: {}", stderr(&o));
    }
}

#[test]
fn output_format_from_extension_in_any_case() {
    let dir = tmp_dir("output_format");
    let input = data("reads_random.sam");
    let upper = dir.join("out.BAM");
    let o = run(&["filter", "--quiet", "-t", "3", s(&input), "-o", s(&upper)]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(fs::read(&upper).unwrap().starts_with(&[0x1f, 0x8b]));
    for (args, msg) in [
        (
            vec!["--output-format", "bam", "-o", "x.sam"],
            "contradicts the .sam extension",
        ),
        (vec!["-o", "x.cram"], "CRAM output is not supported"),
        (vec!["-o", "x.txt"], "use a .bam or .sam extension"),
        (
            vec!["--output-format", "sam", "-o", "x.txt"],
            "use a .bam or .sam extension",
        ),
    ] {
        let mut full = vec!["filter", "-t", "3", s(&input)];
        full.extend(args.iter());
        let o = run(&full);
        assert_eq!(o.status.code(), Some(2), "{full:?}");
        assert!(stderr(&o).contains(msg), "{full:?}: {}", stderr(&o));
    }
}

/// On Windows, NUL has no file metadata and NUL.pmdshodh-tmp is the device again, so renaming
/// failed ("cannot move the file to a different disk drive"). Device names are written in place.
#[cfg(windows)]
#[test]
fn windows_device_names_are_written_in_place() {
    let input = data("reads_random.sam");
    for args in [
        vec!["score", "--quiet", s(&input), "-o", "NUL"],
        vec![
            "filter",
            "--quiet",
            "-t",
            "3",
            s(&input),
            "-o",
            "nul",
            "--summary",
            "NUL",
        ],
        vec!["damage", "--quiet", s(&input), "-o", "NUL"],
    ] {
        let o = run(&args);
        assert!(o.status.success(), "{args:?}: {}", stderr(&o));
    }
}

/// BAM stores a CIGAR of more than 65,535 operations in a CG tag. Read from BAM and written as BAM
/// or SAM, such a record gained a second CG tag (264,008 bytes larger for 66,000 operations), so
/// samtools showed CG as an ordinary tag (found 2026-11-18). Kept records must be unchanged.
#[test]
fn long_cigar_records_keep_a_single_cg_tag() {
    use std::io::Read;
    let dir = tmp_dir("long_cigar");
    let ops = 33_000;
    let seq: String = "AC".repeat(ops);
    let sam = dir.join("long.sam");
    fs::write(
        &sam,
        format!(
            "@HD\tVN:1.6\n@SQ\tSN:c\tLN:100000\nlong\t0\tc\t1\t37\t{}\t*\t0\t0\t{seq}\t{}\tMD:Z:{ops}\n",
            "1M1I".repeat(ops),
            "I".repeat(2 * ops)
        ),
    )
    .unwrap();
    let cg_tags = |bam: &Path| {
        let mut bytes = Vec::new();
        noodles::bgzf::io::Reader::new(fs::File::open(bam).unwrap())
            .read_to_end(&mut bytes)
            .unwrap();
        bytes.windows(4).filter(|w| w == b"CGBI").count()
    };
    let a = dir.join("a.bam");
    let o = run(&["filter", "--quiet", "-t", "-1000000", s(&sam), "-o", s(&a)]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(cg_tags(&a), 1, "SAM to BAM");
    let (b, c) = (dir.join("b.bam"), dir.join("c.sam"));
    for out in [&b, &c] {
        let o = run(&["filter", "--quiet", "-t", "-1000000", s(&a), "-o", s(out)]);
        assert!(o.status.success(), "{}", stderr(&o));
    }
    assert_eq!(cg_tags(&b), 1, "BAM to BAM");
    let line = fs::read_to_string(&c).unwrap();
    let line = line.lines().find(|l| l.starts_with("long\t")).unwrap();
    assert_eq!(line.split('\t').nth(5).unwrap(), "1M1I".repeat(ops));
    assert!(!line.contains("CG:B"), "BAM to SAM: no CG tag in SAM");
}

/// A run ended by SIGINT, SIGTERM or SIGHUP (Ctrl-C, a scheduler's time limit) left its
/// `.pmdshodh-tmp` files behind. They are now removed, and the process still ends by the signal.
#[cfg(unix)]
#[test]
fn a_signal_mid_run_removes_temporary_files() {
    use std::io::Write;
    use std::os::unix::process::ExitStatusExt;
    let mut head = String::from("@HD\tVN:1.6\n@SQ\tSN:c\tLN:100000\n");
    for i in 1..=50 {
        head.push_str(&format!(
            "r{i}\t0\tc\t{i}\t37\t4M\t*\t0\t0\tTAAC\tIIII\tMD:Z:0C3\n"
        ));
    }
    for (signal, name) in [(15, "TERM"), (2, "INT"), (1, "HUP")] {
        let dir = tmp_dir(&format!("signal_{name}"));
        let out = dir.join("out.bam");
        let summary = dir.join("run.json");
        let mut child = Command::new(BIN)
            .args([
                "filter",
                "-t",
                "3",
                "-",
                "-o",
                s(&out),
                "--summary",
                s(&summary),
            ])
            .stdin(std::process::Stdio::piped())
            .stderr(std::process::Stdio::piped())
            .spawn()
            .unwrap();
        // The header and a few reads, then stdin stays open: the run waits with its outputs open.
        let mut stdin = child.stdin.take().unwrap();
        stdin.write_all(head.as_bytes()).unwrap();
        stdin.flush().unwrap();
        let temporary = || {
            fs::read_dir(&dir)
                .unwrap()
                .filter(|e| {
                    e.as_ref()
                        .unwrap()
                        .file_name()
                        .to_string_lossy()
                        .ends_with("pmdshodh-tmp")
                })
                .count()
        };
        let start = std::time::Instant::now();
        while temporary() < 2 && start.elapsed().as_secs() < 20 {
            std::thread::sleep(std::time::Duration::from_millis(20));
        }
        assert_eq!(temporary(), 2, "both outputs open before the signal");
        let pid = child.id().to_string();
        assert!(
            Command::new("kill")
                .args([&format!("-{name}"), &pid])
                .status()
                .unwrap()
                .success()
        );
        let status = child.wait().unwrap();
        drop(stdin);
        assert_eq!(status.signal(), Some(signal), "SIG{name} ends the process");
        assert_eq!(temporary(), 0, "SIG{name}: temporary files removed");
        assert!(
            !out.exists() && !summary.exists(),
            "SIG{name}: no output under the final names"
        );
    }
}

/// Write `damage` summaries of the test reads: one per (file name, extra arguments).
fn damage_summaries(dir: &Path, runs: &[(&str, &[&str])]) -> Vec<PathBuf> {
    let input = data("reads_random.sam");
    runs.iter()
        .map(|(name, extra)| {
            let out = dir.join(name);
            let mut args = vec!["damage", "--quiet"];
            args.extend_from_slice(extra);
            args.extend([s(&input), "-o", s(&out)]);
            let o = run(&args);
            assert!(o.status.success(), "{}", stderr(&o));
            out
        })
        .collect()
}

/// Values of `data-series="name"` in the report, as numbers (`None` for a gap, "n/a").
fn plotted(html: &str, series: &str) -> Vec<Option<f64>> {
    let key = format!("data-series=\"{series}\" data-values=\"");
    let start = html.find(&key).unwrap_or_else(|| panic!("no {series}")) + key.len();
    let end = start + html[start..].find('"').unwrap();
    html[start..end]
        .split(' ')
        .map(|v| v.parse().ok())
        .collect()
}

#[test]
fn report_from_a_damage_summary_plots_its_rates() {
    let dir = tmp_dir("report_one");
    let json_path = &damage_summaries(&dir, &[("run.json", &[])])[0];
    let html_path = dir.join("report.html");
    let o = run(&["report", s(json_path), "-o", s(&html_path)]);
    assert!(o.status.success(), "{}", stderr(&o));
    let html = fs::read_to_string(&html_path).unwrap();
    assert!(html.starts_with("<!DOCTYPE html>"));
    assert!(html.contains("reads_random.sam"));
    assert!(!html.contains("<script") && !html.contains("http"));
    // Every plotted damage rate equals the rate from the JSON counts (3 decimals of a percent).
    let j: serde_json::Value = serde_json::from_slice(&fs::read(json_path).unwrap()).unwrap();
    let range = j["damage"]["range"].as_u64().unwrap() as usize;
    for (series, end, refb, readb) in [
        ("5′ C→T", "five_prime", "C", "T"),
        ("3′ G→A", "three_prime", "G", "A"),
    ] {
        let t = &j["damage"][end][refb];
        let got = plotted(&html, series);
        assert_eq!(got.len(), range, "{series}");
        for (i, g) in got.iter().enumerate() {
            let n: u64 = ["A", "C", "G", "T"]
                .iter()
                .map(|b| t[b][i].as_u64().unwrap())
                .sum();
            let want = 100.0 * t[readb][i].as_u64().unwrap() as f64 / n as f64;
            assert!((g.unwrap() - want).abs() <= 0.0005, "{series} {i}");
        }
    }
    // The first-base rate in the JSON is the first plotted 5′ point, and is shown.
    let first = j["damage"]["first_position"]["c_to_t"].as_f64().unwrap();
    assert!((plotted(&html, "5′ C→T")[0].unwrap() - 100.0 * first).abs() <= 0.0005);
    assert!(html.contains(&format!("{:.2}%", 100.0 * first)));
}

#[test]
fn report_on_several_summaries_overlays_them_and_is_reproducible() {
    let dir = tmp_dir("report_many");
    let inputs = damage_summaries(&dir, &[("ds.json", &[]), ("ss.json", &["--ss"])]);
    let out = |name: &str| {
        let p = dir.join(name);
        let o = run(&["report", s(&inputs[0]), s(&inputs[1]), "-o", s(&p)]);
        assert!(o.status.success(), "{}", stderr(&o));
        fs::read(p).unwrap()
    };
    let (a, b) = (out("a.html"), out("b.html"));
    assert_eq!(a, b, "byte-identical");
    let html = String::from_utf8(a).unwrap();
    assert!(html.contains("id=\"overlays\""));
    assert!(html.contains("reads_random.sam (ds.json)"));
    assert!(html.contains("reads_random.sam (ss.json)"));
    assert!(html.contains("3′ C→T"), "ss sample shows 3′ C→T");
}

#[test]
fn report_dash_output_writes_html_to_stdout_only() {
    let dir = tmp_dir("report_stdout");
    let json_path = &damage_summaries(&dir, &[("run.json", &[])])[0];
    let o = run(&["report", s(json_path), "-o", "-"]);
    assert!(o.status.success(), "{}", stderr(&o));
    assert!(o.stdout.starts_with(b"<!DOCTYPE html>"));
    assert!(!stderr(&o).contains('<'));
    let q = run(&["report", "--quiet", s(json_path), "-o", "-"]);
    assert!(q.status.success() && q.stderr.is_empty());
}

#[test]
fn report_rejects_bad_summaries_with_status_2_and_writes_nothing() {
    let dir = tmp_dir("report_bad");
    let good = &damage_summaries(&dir, &[("run.json", &[])])[0];
    let mut j: serde_json::Value = serde_json::from_slice(&fs::read(good).unwrap()).unwrap();
    j["format_version"] = serde_json::json!(99);
    let future = dir.join("future.json");
    fs::write(&future, j.to_string()).unwrap();
    let broken = dir.join("broken.json");
    fs::write(&broken, "{\"format_version\": 2,").unwrap();
    let missing = dir.join("missing.json");
    let out = dir.join("report.html");
    for (bad, says) in [
        (&future, "format_version"),
        (&broken, "broken.json"),
        (&missing, "missing.json"),
    ] {
        let o = run(&["report", s(good), s(bad), "-o", s(&out)]);
        assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
        assert!(stderr(&o).contains(says), "{}", stderr(&o));
        assert!(!out.exists(), "no output");
        assert!(fs::read_dir(&dir).unwrap().all(|e| {
            !e.unwrap()
                .file_name()
                .to_string_lossy()
                .contains("pmdshodh-tmp")
        }));
    }
    // Output over an input, or one summary twice.
    let before = fs::read(good).unwrap();
    let o = run(&["report", s(good), "-o", s(good)]);
    assert_eq!(o.status.code(), Some(2));
    assert!(stderr(&o).contains("is the input file"), "{}", stderr(&o));
    assert_eq!(fs::read(good).unwrap(), before);
    let o = run(&["report", s(good), s(good), "-o", s(&out)]);
    assert_eq!(o.status.code(), Some(2));
    assert!(stderr(&o).contains("given twice"), "{}", stderr(&o));
    // No summary, or no -o: usage errors.
    assert_eq!(run(&["report", "-o", s(&out)]).status.code(), Some(2));
    assert_eq!(run(&["report", s(good)]).status.code(), Some(2));
}

#[cfg(unix)]
#[test]
fn report_fifo_output_and_signal_cleanup() {
    use std::io::Write;
    use std::os::unix::process::ExitStatusExt;
    let dir = tmp_dir("report_fifo");
    let good = damage_summaries(&dir, &[("run.json", &[])]).remove(0);
    // FIFO output is written in place.
    let fifo = dir.join("pipe");
    let html = read_through_fifo(&fifo, &["report", "--quiet", s(&good), "-o", s(&fifo)]);
    assert!(html.starts_with(b"<!DOCTYPE html>"));
    // A signal while a summary is still being read removes the temporary output.
    let slow = dir.join("slow.json");
    assert!(
        Command::new("mkfifo")
            .arg(&slow)
            .status()
            .unwrap()
            .success()
    );
    let out = dir.join("report.html");
    let mut child = Command::new(BIN)
        .args(["report", s(&good), s(&slow), "-o", s(&out)])
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    let mut writer = fs::OpenOptions::new().write(true).open(&slow).unwrap();
    writer.write_all(b"{").unwrap();
    let tmp = dir.join("report.html.pmdshodh-tmp");
    let start = std::time::Instant::now();
    while !tmp.exists() && start.elapsed().as_secs() < 20 {
        std::thread::sleep(std::time::Duration::from_millis(20));
    }
    assert!(tmp.exists(), "output open before the summaries are read");
    assert!(
        Command::new("kill")
            .args(["-TERM", &child.id().to_string()])
            .status()
            .unwrap()
            .success()
    );
    let status = child.wait().unwrap();
    drop(writer);
    assert_eq!(status.signal(), Some(15));
    assert!(!tmp.exists() && !out.exists());
}

/// With -r, the report shows how many MD tags agreed with the reference, as in the summary.
#[test]
fn report_shows_md_tag_agreement_with_reference() {
    let dir = tmp_dir("report_md");
    let (fasta, sam) = reference_and_reads(&dir);
    let json_path = dir.join("run.json");
    let o = run(&[
        "damage",
        "--quiet",
        "-r",
        s(&fasta),
        s(&sam),
        "-o",
        s(&json_path),
    ]);
    assert!(o.status.success(), "{}", stderr(&o));
    let j: serde_json::Value = serde_json::from_slice(&fs::read(&json_path).unwrap()).unwrap();
    let md = &j["reference"]["md_tags"];
    let html_path = dir.join("report.html");
    let o = run(&["report", "--quiet", s(&json_path), "-o", s(&html_path)]);
    assert!(o.status.success(), "{}", stderr(&o));
    let html = fs::read_to_string(&html_path).unwrap();
    let want = format!(
        "{} agree, {} disagree, {} absent",
        md["agree"], md["disagree"], md["absent"]
    );
    assert!(html.contains(&want), "{want}");
    assert!(md["agree"].as_u64().unwrap() > 0, "fixture has MD tags");
}
