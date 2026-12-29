# Changelog

All notable changes to pmdshodh are recorded here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/).

Changes to the JSON run summary are listed with its `format_version`.

## [Unreleased]

### Fixed
- A CIGAR length above 268,435,455 (2^28 − 1) in SAM or CRAM input is now an input error (exit 2), as in samtools ([#194](https://github.com/dpatel511/pmdshodh/issues/194)). BAM cannot store such a length, and no aligner writes one. With SAM input and `-r`, lengths that add up to 2^64 or more wrapped round to a short alignment: the read got a meaningless score, or `--pmdtools-compat` crashed (exit 101). A read that is skipped before its CIGAR is used, such as one below `-m`, is still skipped. Output for other input is unchanged.

## [0.5.0] - 2026-12-29

First beta release (GitHub milestone 0.5.0). `score`, `filter` and `damage` are much faster with many threads: on a server, `score -@16` on 14 M reads takes 3.4 s instead of 17.2 s. `filter` on CRAM input now writes the MD and NM tags that the CRAM leaves out. pmdshodh builds with Rust 1.91 again. Scores are unchanged from 0.4.3, and the JSON summary keeps `format_version` 5. Some inputs that stopped a run are now accepted, and some corrupt ones that crashed it are now input errors (see Changed and Fixed).

### Changed
- `score`, `filter` and `damage` are faster with many threads ([#119](https://github.com/dpatel511/pmdshodh/issues/119)). One thread reads the input and writes the output, and all others wait for it; it also built every record, counted every score and formatted `score`'s lines, and adding threads made that work slower. Now it only steps over each record's length (BAM without `-r`) and writes finished output; the thread pool does the rest. On BER11_L_NOuser (14 M reads, 16 threads, WSL, median of 3 runs), `score -@16 -o /dev/null` takes 4.3 s instead of 12.3 s, and `-@8` 6.3 s instead of 8.8 s; `filter --tag -t 0 -@16`, which keeps every read, takes 8.0 s instead of 12.8 s. On two cluster nodes (same reads, median of 3 runs), `score -@16` takes 3.4 s instead of 17.2 s (2 × AMD EPYC 7742) and 3.3 s instead of 11.3 s (2 × Intel Xeon E5-2690 v4). More than 16 to 32 threads gain little, because the reading thread is then the limit. Outputs are unchanged, byte for byte. Peak memory grows more with the thread count: 54 MB instead of 38 MB for `damage -@16`, and about 250 MB from `-@128`. With `-r`, BAM records are still built on the reading thread.
- After an input error, `score` to standard output can hold more of the reads before the error than before; the exit status is the same. If the input has two errors close together, the first in the input is now reported.
- `filter` on CRAM input adds the MD and NM tags that the CRAM does not store, as `samtools view` does ([#146](https://github.com/dpatel511/pmdshodh/issues/146)). htslib leaves these tags out when it writes a CRAM, so tools that need MD, pmdshodh without `-r` among them, could not read the output without `samtools calmd`. Tags the CRAM stores are kept as they are. On 1 M reads of a horse CRAM and 20,000 random alignments, every written record equals the line `samtools view` gives. Scores, kept reads, the JSON summary, and output from SAM and BAM input are unchanged.
- With `-r`, a read that is skipped anyway is no longer an input error when it runs past the end of its reference sequence; it is skipped as it is without `-r`, and the run exits 0 ([#165](https://github.com/dpatel511/pmdshodh/issues/165)). This covers reads skipped by `-m`, `--skip-flags`, `--no-clips` or `--no-indels`, for having no SEQ or no qualities, and, with `--pmdtools-compat`, for a hard clip or a one-base SEQ. Before, such a read stopped the run with exit 2 (`alignment ends at … but reference sequence … has … bases`); [#140](https://github.com/dpatel511/pmdshodh/issues/140) already did this for reads with `N` or `P` in their CIGAR. The same holds for a skipped read on a reference sequence that `-r` lacks, which stopped the run with `reference has no sequence named …`. A read that would be scored is still an input error in both cases, so no read is scored without its reference. The same applies to CRAM input. Outputs for other input are unchanged.
- noodles 0.122 (noodles-bam 0.101, noodles-cram 0.105, noodles-sam 0.96, noodles-bgzf 0.55, noodles-fasta 0.71) instead of 0.121. **The minimum supported Rust version goes back from 1.99 to 1.91**, so pmdshodh builds again where the newest Rust is not available, such as on Bioconda's macOS machines. CI tests 1.91 and the latest stable release. Outputs for valid input are unchanged: 274 runs of `score`, `filter` and `damage` on SAM, BAM and CRAM gave the same tables, records and JSON summaries as before, and so did `score` on all 14M reads of a horse CRAM. CRAM input is somewhat faster: `score -@ 8` on that CRAM took 19.3 s instead of 24.9 s (median of 3 alternating runs, WSL), with the same peak memory.

### Fixed
- An output named `/dev/stdout`, `/dev/stderr`, `/dev/fd/1`, `/dev/fd/2`, `/proc/self/fd/1` or `/proc/self/fd/2` is now written to pmdshodh's own open stream, as `-` is ([#163](https://github.com/dpatel511/pmdshodh/issues/163)). When that stream was redirected to a regular file, the output was written under a temporary name and renamed over the file, with exit 0: whatever the file held before was lost (`>> file`, `2>> log`), and what the shell wrote afterwards went to the old, unlinked file and was lost too. `filter -o /dev/stdout > out.bam` stopped with "cannot tell the output format"; it now writes BAM, as `-o -` does. Other descriptors (`/dev/fd/3` with `3>> file`) are appended to in place.
- CRAM input with more than one error: the error reported is now the first in the input with any `-@`, as with one thread and with SAM or BAM input ([#164](https://github.com/dpatel511/pmdshodh/issues/164)). The exit status was already 2. From 2 threads up, a later error could be reported instead:
  - a later bad record, from containers decoded at the same time, which one depending on timing;
  - a later container that was cut short;
  - a later container whose reference sequence was missing from `-r`, or did not match the header's `M5` checksum.
- A BAM record with a corrupt size of up to 4 GB no longer takes that much memory before the input error is reported (BAM without `-r`, [#119](https://github.com/dpatel511/pmdshodh/issues/119)).
- A BAM file whose first BGZF blocks hold fewer than 4 bytes is recognised as BAM; it was read as SAM and refused.
- The CRAM fuzz target compiles again; it still used the reference loading API from before the #164 fix.
- Two outputs on one stream are refused (exit 2) whatever they are called, as two `-` already were ([#136](https://github.com/dpatel511/pmdshodh/issues/136)): for example `filter -o - --summary /dev/stdout`, whose BAM and JSON ended up in one file, or `score --summary /dev/stdout` without `-o`. The message names both outputs.
- Some corrupt CRAM files made pmdshodh crash (exit 101) and are now an input error (exit 2), because noodles 0.122 checks more of the compressed data. A read that lies outside the part of the reference its CRAM slice claims to cover is also an input error; before, it was scored. No CRAM written by samtools 1.25 was affected in our tests.
- `filter` now accepts a header whose `@PG` lines do not form proper chains, as samtools does ([#190](https://github.com/dpatel511/pmdshodh/issues/190)). It crashed (exit 101) when a `PP` named a program the header does not have, stopped with an error when programs named each other in a loop, never finished when another program linked into such a loop, and stopped with an error when the ID for its own line was taken. The existing `@PG` lines are kept as they are, and filter's own line follows each program that no other one names. Output for other headers is unchanged.
- An array tag written with a trailing comma and no values (`XB:B:c,`), which SAM does not allow, makes `filter` stop with an input error when it writes the read; it was written as an empty array. With `-r`, the JSON summary counts an MD tag that follows it, or a missing one, as `disagree`; scores do not change.

### Documentation
- The status in the README and on PyPI is now beta instead of alpha. The roadmap says what beta means for the versions to come.
- `CITATION.cff` gives the citation that GitHub shows under "Cite this repository", and `CONTRIBUTING.md` says how to report a bug and make a change.
- Statements out of date since 0.4.0 are fixed or dated ([#166](https://github.com/dpatel511/pmdshodh/issues/166)). The user guide and the PMDtools migration page no longer say that `--skip-flags` and the other 0.4.0 additions are unreleased. In the README, the CRAM speed and memory numbers and the benchmark line say they were measured with 0.2.1 on 2026-11-17, and the single-stranded line lists the four real libraries tested. `docs/status-2026-11-24.md` is marked as superseded, and the roadmap records the milestone 20 rerun on 0.4.3.
- With `--pmdtools-compat`, an unmapped read that keeps its position is scored from SAM or BAM but counted as `unmapped` from CRAM ([#145](https://github.com/dpatel511/pmdshodh/issues/145)). This is now documented as a departure from PMDtools (README, Limitations; design.md §5) and tested. CRAM stores no CIGAR or mapping quality for unmapped reads: samtools decodes such a read with MAPQ 0 and CIGAR `*`, and pmdshodh counts the same reads from the CRAM and from samtools' decoded SAM. PMDtools, given that decoded SAM, scores the read from its MD tag, as it does a mapped read with CIGAR `*`, which pmdshodh does not score either. Scores and counts are unchanged.

## [0.4.3] - 2026-12-18

Speed and memory fixes (GitHub milestone 0.4.3), noodles 0.121, and serde_json 1.0.157, which clears three RustSec advisories that did not affect pmdshodh. Outputs for valid input are unchanged from 0.4.2: scores, kept reads, headers apart from `@PG`, and JSON summaries apart from the version. `-r` on unsorted input is about 90 times faster, scoring takes about a quarter fewer instructions, and CRAM input takes about a fifth less CPU time. Two input edge cases change (see Fixed). The minimum supported Rust version rises from 1.91 to 1.99, which only matters when building from source.

### Changed
- `-r` reads the reference in 4 KiB blocks instead of 1 MiB blocks, so unsorted input no longer reads a whole megabase for nearly every read ([#139](https://github.com/dpatel511/pmdshodh/issues/139)). On the first 2M reads of a horse BAM against equCab2, shuffled with `samtools collate`, `score -@ 1 -r` took 17–18 s instead of 1,581 s; sorted, it took 7 s either way. The cache still holds 64 MiB of sequence. Outputs are unchanged.
- `-r` no longer reads the reference bases of reads with `N` or `P` in their CIGAR, which are skipped as `unsupported_cigar` ([#140](https://github.com/dpatel511/pmdshodh/issues/140)). An `N` can span a whole intron: on 500 reads of `5M1000000N5M`, `score -r` peaked at 5 MB instead of 495 MB, as without `-r`. Such a read that runs past the end of its reference sequence is now skipped, as it is without `-r`, instead of being an input error. CRAM input is unchanged: its reference sequences are loaded whole anyway.
- Scoring reads from MD tags takes about a quarter fewer instructions ([#141](https://github.com/dpatel511/pmdshodh/issues/141)): BAM bases are decoded two per byte, MD match runs are copied at once, the score tables are looked up once per read, and the per-base loops run without bounds checks. On the first 2M reads of a horse BAM, `score -@ 1` used 4.9 s of CPU instead of 5.8 s; on all 14M reads, `score -@ 8` used 39 s instead of 47 s. Outputs are unchanged.
- noodles 0.121 (noodles-bam 0.100, noodles-cram 0.104, noodles-sam 0.95, noodles-bgzf 0.54) instead of 0.119 ([#142](https://github.com/dpatel511/pmdshodh/issues/142)). Its CRAM decoder validates name-tokenizer data, takes the sign of template lengths from segment positions, and decodes a single trailing missing quality score correctly. On 13 real BAM, CRAM and SAM inputs, 208 runs of `score`, `filter` and `damage` gave byte-identical outputs. The minimum supported Rust version rises from 1.91 to 1.99: noodles-cram 0.104 declares 1.91 but needs 1.99 to build.
- serde_json 1.0.157 and serde 1.0.230 instead of 1.0.154 and 1.0.229. serde_json before 1.0.156/1.0.157 is listed in RUSTSEC-2026-0649, -0650 and -0659, and serde 1.0.229 was yanked. pmdshodh was not affected: the one advisory that applies to its code (-0650, deeply nested input to `report`) needs serde_json's `raw_value` feature, which pmdshodh does not enable, and the advisory's input is rejected as an input error by 0.4.2. Outputs, JSON summaries and `report` HTML are unchanged.

### Fixed
- A kept one-base read with base quality 9 was written to SAM output with QUAL `*`, which means no qualities; it is now written as `+` (noodles-sam 0.94, [#142](https://github.com/dpatel511/pmdshodh/issues/142)). BAM output was correct.
- A BAM record whose block size is 0 was skipped; it is now an input error (exit 2), as in samtools (noodles-bam 0.100, [#142](https://github.com/dpatel511/pmdshodh/issues/142)).

## [0.4.2] - 2026-12-17

Bug fixes from the audit after 0.4.1 (GitHub milestone 0.4.2). Outputs for valid input are unchanged from 0.4.1: scores, kept reads, headers apart from `@PG`, and JSON summaries apart from the version. Some input that was accepted, made pmdshodh panic, or failed with the wrong exit code or message is now an input error that says what is wrong. One use that exited 0 is now refused: `--summary -` with the main output also on standard output, as for `score --summary -` without `-o`.

### Fixed
- CRAM input: a container with no records no longer ends the input ([#132](https://github.com/dpatel511/pmdshodh/issues/132)). With one thread, the reads after such a container were never read, and the run still exited 0; with more threads they were read. Containers with no records are now read past.
- CRAM input with `-n`: no container past the limit is read, and records past it are not decoded ([#133](https://github.com/dpatel511/pmdshodh/issues/133)). Before, a problem past the limit, such as a read running past the end of its reference sequence or a sequence failing its `M5` check, could fail the run, depending on `-@`. Errors now name the failing record, as for SAM and BAM (`record 2 (read over): …`), or the container or reference sequence, instead of a range of records that also depended on `-@`.
- The CRAM fuzz target compiles again; it still used the decoding API from before 0.4.1.
- Arguments outside printable ASCII ([#134](https://github.com/dpatel511/pmdshodh/issues/134)):
  - An argument that is not valid Unicode, such as a file name in another encoding, made pmdshodh panic (exit 101). For `score` and `damage` this happened after the whole scan. It is now recorded with U+FFFD in place of the invalid bytes.
  - `filter` failed with "invalid value" (exit 1) for any argument outside printable ASCII, even a valid one such as `café.sam`, because SAM header values are printable ASCII. `@PG CL` now writes such characters as `\u{…}` escapes (`caf\u{e9}.sam`), and the JSON `command` keeps them as given.
- Two outputs naming the same new file in different ways, such as `-o ./x.tsv --summary x.tsv`, are refused like two outputs naming it the same way ([#135](https://github.com/dpatel511/pmdshodh/issues/135)). Before, both were written through one temporary file, and the run failed leaving the summary in `x.tsv`.
- `--summary -` is refused when the main output also goes to standard output, as for `score` without `-o` or with `-o -`, and `filter -o -` ([#136](https://github.com/dpatel511/pmdshodh/issues/136)). Before, both were written to standard output one after the other with exit 0: `score` printed the TSV then the JSON, and `filter`'s BAM could not be read back. The run now stops before reading the input, with exit 2. `--summary -` with the main output in a file still works.
- `filter`: a kept read with a field that scoring does not read but that cannot be written, such as `NM:i:x`, a field of unknown type or a TLEN of `x`, is an input error that names the read, with exit 2 ([#137](https://github.com/dpatel511/pmdshodh/issues/137)). It was reported as a failure to write the output ("cannot write out.bam: invalid field terminator", exit 1), or as "cannot copy record" with `--tag`, without the read's name. Each kept record is now encoded before it is written.
- `filter` with SAM output reports a failure to write the end of its output, such as on a full disk, with exit 1 ([#154](https://github.com/dpatel511/pmdshodh/issues/154)). The last part was written when the writer was dropped, which discards errors: the run exited 0, and a SAM file was renamed into place truncated.
- An MD tag with a match count too large to read, such as `MD:Z:3A99999999999999999999999`, is an input error in both modes ([#138](https://github.com/dpatel511/pmdshodh/issues/138)). The count was skipped and the read scored as if MD ended before it.
- Standard input is named "standard input", not "-", in the errors for CRAM input without `-r`, gzip input that is not BGZF and a failure to read ([#138](https://github.com/dpatel511/pmdshodh/issues/138)).

## [0.4.1] - 2026-12-05

Faster CRAM input and faster `filter --tag`, from the real-data audit before 0.4.0 (roadmap milestone 20). Outputs are unchanged from 0.4.0: scores, kept reads, headers apart from `@PG`, and JSON summaries apart from the version.

### Changed
- CRAM input looks up each reference sequence in the FASTA index by name instead of scanning the index for it ([#118](https://github.com/dpatel511/pmdshodh/issues/118)). On a CRAM with 2 million reference sequences, `score -r` on 2,000 reads spread over 2,000 of them took 6–7 s instead of 18–21 s. Scores, outputs and messages are unchanged.
- `filter --tag` from BAM to BAM adds the tag to each kept record as read, instead of copying the record to set it, which took about 2 µs per record on one thread ([#120](https://github.com/dpatel511/pmdshodh/issues/120)). On a BAM with 14.5 million reads (5.3 million kept at `-t 3`), `filter --tag -@ 8` took 8–12 s instead of 19–21 s, about as long as without the tag, and the bamdam recipe (`-t -9999 --tag --tag-name DS`) took 22 s instead of 42 s. The output is byte for byte the same.
- CRAM input is scored as each container is decoded, and only the reads `filter` writes are kept whole ([#121](https://github.com/dpatel511/pmdshodh/issues/121)). Before, every decoded read was copied, with its reference bases, and held until its batch was scored. On a CRAM of 14 million reads, `score -r` took 134 s instead of 156 s with one thread and 32 s instead of 50 s with eight, and peaked at 0.96 GB instead of 1.26 GB with eight and 1.43 GB instead of 1.86 GB with sixteen. Outputs, summaries and messages are unchanged. Most of the remaining cost of CRAM input is in decoding its compressed blocks, in noodles.

## [0.4.0] - 2026-12-05

Options and checks for choosing reads and thresholds, faster reading of BAM headers with many reference sequences, user docs, and a frozen JSON run summary (`format_version` 5, with a compatibility policy).

Without the new options, scores, kept reads and stdout are unchanged from 0.3.5. The JSON run summary differs only by its version 5 additions. This was checked on ten real BAMs (ss and ds; untreated, UDG-half and full-UDG), in default and compat mode, with `score`, `filter -t 3 --tag --tag-name DS` and `damage`. All 120 comparisons were identical:
- scores;
- kept records with their `DS` tags;
- headers apart from `@PG`;
- summaries apart from the new fields.

### Changed
- BAM headers with many reference sequences are read faster and with half the memory ([#110](https://github.com/dpatel511/pmdshodh/issues/110)). The reference sequences of the header text are checked against the BAM's binary list as it is read, instead of against a second copy of the list. On a BAM with 17.3 million `@SQ` lines, `score` took 13 s instead of 28–32 s and `damage` 16 s instead of 26 s, and both peaked at 2.7 GB instead of 5.5 GB. `filter -@ 4` took 24 s instead of 38 s. Scores, outputs, the header, and the error for a header that does not match its list are the same as before.
- `filter` adds its `@PG` line to the input header instead of to a copy of it ([#111](https://github.com/dpatel511/pmdshodh/issues/111)). The copy took as much memory as the header: on the BAM above, `filter` now peaks at 3.3 GB instead of 6.0 GB, and `filter --tag -@ 4` takes 20 s instead of 26 s. Its output is unchanged.
- With `-r`, the check of the input header against the reference no longer makes a string for each header sequence ([#112](https://github.com/dpatel511/pmdshodh/issues/112)). On the BAM above, against a FASTA with one of its sequences, `score -r` took 15 s instead of 18 s and peaked at 2.7 GB instead of 3.7 GB. The messages are unchanged.
- CRAM input builds the table of the header's `M5` checksums once instead of twice ([#113](https://github.com/dpatel511/pmdshodh/issues/113)). On a CRAM with 2 million reference sequences, `score -r` took 14 s instead of 17 s and peaked at 2.05 GB instead of 2.41 GB.

### Added
- A user guide ([docs/user-guide.md](docs/user-guide.md)) and a page on migrating from PMDtools, with each PMDtools option and its pmdshodh equivalent ([docs/migrating-from-pmdtools.md](docs/migrating-from-pmdtools.md)). docs/design.md and docs/features.md are marked as dated design records ([#100](https://github.com/dpatel511/pmdshodh/issues/100)).
- Tested on BAMs from aligners that write no MD tags ([#98](https://github.com/dpatel511/pmdshodh/issues/98)): UKY001 mtDNA reads, single-end and paired, aligned with strobealign 0.20.0, minimap2 2.31 (`-ax sr`) and bowtie2 2.5.5 (MD tags removed). Scored with `-r`, in `--library ds` and `ss`, default and compat mode, every read's score, the reads `filter -t 3` keeps, and the damage tables and counts equal those of the same BAMs after `samtools calmd`, and without `-r` each fails with an error naming the missing MD tag (`docs/benchmarks/audit_no_md.py`, 108 checks). No bugs were found. The README lists the aligners tested.
- `--skip-flags LIST` for `filter`, `score` and `damage` skips mapped reads with any of the listed SAM flags: `secondary`, `supplementary`, `duplicate`, `qcfail` (comma-separated; [#94](https://github.com/dpatel511/pmdshodh/issues/94)). It also applies with `--pmdtools-compat`, which then no longer scores a placed unmapped read with a listed flag. Skipped reads are counted under a new skip reason, `skip_flags`; an unmapped read still counts as `unmapped`. The default is unchanged: without the option every read is scored as before, and scores and kept reads are the same. On five real-read BAMs carrying duplicate, supplementary, secondary and (set by script) QC-fail reads, in default and compat mode, scores, kept reads and counts equal those after removing the reads with `samtools view -F` (`docs/benchmarks/audit_skip_flags.py`, 98 checks).
- After every `filter`, `score` and `damage` run, the damage pattern is compared with `--library` and `--treatment` ([#96](https://github.com/dpatel511/pmdshodh/issues/96)). 3′ C→T against G→A tells single- from double-stranded libraries, at CpG sites when the ends are otherwise undamaged, as after full UDG treatment. 5′ C→T at the first and second base, outside and at CpG sites, tells untreated, UDG-half and full-UDG libraries. When the pattern disagrees with the chosen mode, the summary on stderr has a note, such as "the 3′ ends show C→T (17.8%) more than G→A (1.3%), as single-stranded libraries do; the reads were scored as --library ds". Too few sites or no clear pattern, as in modern DNA, gives no call and no note. The mode is never changed and the library type is never inferred, so scores, kept reads and outputs are unchanged. The counts behind the check are the same in every mode and are counted in every run, also without `--summary`. On ten real libraries (ss and ds; untreated, UDG-half and full-UDG; modern DNA), each run in all six modes and with `--pmdtools-compat`, the pattern is the same in every mode and a note appears exactly in the modes that differ from the library's known type (`docs/benchmarks/audit_mode_check.py`, 70 checks).
- After every `filter`, `score` and `damage` run, the summary on stderr, the JSON run summary and the HTML report give how many scored reads `filter -t T` would keep for T = 1, 2, 3 and 5, as counts and as a share of scored reads ([#97](https://github.com/dpatel511/pmdshodh/issues/97)). The counts use the comparison `filter` makes (score ≥ T), not the score histogram, so at each T they equal the reads `filter -t T` keeps without `--upper-threshold`. Scores, kept reads and outputs are unchanged. On eight real libraries (ss and ds, in default and compat mode), the counts equal the reads `filter -t T` keeps and writes at every T (`docs/benchmarks/audit_thresholds.py`, 120 checks).
- JSON run summary `format_version` 5 (was 4): `filters.skip_flags` lists the flags given (empty without the option), and `reads.skipped` has the new reason `skip_flags`. `reads.kept_at_threshold` maps each of the thresholds 1, 2, 3 and 5 to the number of scored reads at or above it. A new object, `mode_check`, holds the damage pattern, the rates behind it, and whether it agrees with `--library` and `--treatment` (null without a call). Other fields are unchanged. `report` reads versions 1 to 5 and lists skipped flags with the read filters when set. It shows the counts at each threshold with the read counts when the summary has them, and leaves them out otherwise.
- `format_version` 5 is frozen, with a compatibility policy in the README ("Compatibility of the JSON run summary"; [#102](https://github.com/dpatel511/pmdshodh/issues/102)).
  - **Keeps version 5:** a new field, or a new key in the open maps `reads.skipped` and `reads.flags`. Readers ignore fields they do not know, treat fields added later as optional, and read those maps by key.
  - **Needs a new version:** a field removed, renamed, given another type, meaning, unit or scale, or a new value for a field with a fixed set of names.
  - **Releases:** a new field comes in a minor release or a new `1.0.0-beta`; a new version, in a minor release before 1.0.0, a new `1.0.0-beta`, or a major release. `report` reads every version from 1 on.
  - **Tests:** every field and its JSON type are pinned against summaries from `filter`, `score` and `damage` on SAM, BAM and CRAM input. Another test checks that `report` ignores fields it does not know.
- Releases are also published to crates.io by the release workflow, with trusted publishing ([#92](https://github.com/dpatel511/pmdshodh/pull/92)).
- Tested with bamdam 0.4.3 ([#99](https://github.com/dpatel511/pmdshodh/issues/99)) on its tutorial data (794,305 records). `bamdam compute` reads the `DS:Z` tags that `filter -t -9999 --tag --tag-name DS` writes, and with `--pmdtools-compat` they equal PMDtools 0.60 on every record.

### Documentation
- The roadmap has a versioning policy and a release plan in Semantic Versioning order: 0.4.x, 0.5.0, then 1.0.0-beta, 1.0.0-rc and 1.0.0 ([#123](https://github.com/dpatel511/pmdshodh/pull/123), [#124](https://github.com/dpatel511/pmdshodh/pull/124); docs/roadmap.md).
- Before release, all 17 real BAMs at hand were run through every subcommand, and through its options (on the first 2M reads of the large BAMs; roadmap milestone 20). No bug was found. Speed findings are open as [#119](https://github.com/dpatel511/pmdshodh/issues/119)–[#121](https://github.com/dpatel511/pmdshodh/issues/121).

## [0.3.5] - 2026-12-03

`-r` accepts BAMs mapped to a whole genome with a FASTA of only the sequences their reads are on, and the run summary notes unmerged paired mates and empty results. Scores, kept reads, stdout and the JSON run summary (`format_version` 4) are unchanged from 0.3.4 for inputs 0.3.4 accepted.

### Changed
- With `-r`, header sequences that are missing from the reference are allowed, as with `samtools calmd`, so a BAM mapped to a whole genome can be scored against a FASTA with only the sequences its reads are on ([#88](https://github.com/dpatel511/pmdshodh/issues/88)). The summary on stderr counts them. A read mapped to one is an input error that names the read and the sequence. A sequence whose length differs from the reference, or a header that shares no sequence with it, is still an input error before any record is read.
- The README's `--pmd-c 0.05` note for untreated single-stranded libraries is qualified. On two more libraries it kept fewer ancient reads: 2–3 points on wolf library MCJ066-2 (two nuclear chromosomes) and 1–2 points on ZKU002.A0102 mtDNA. On UKY001.B0102 it kept 3–4 more. So the default is kept unless a test on your own data shows a gain ([fit-validation.md](https://github.com/dpatel511/pmdshodh/blob/main/docs/fit-validation.md) §6). On both libraries, `--pmdtools-compat --library ss` equals PMDtools 0.60 `--ss` read for read: 1,438,894 and 26,753 reads.
- The README states what default mode does to filtering ([default-vs-compat.md](https://github.com/dpatel511/pmdshodh/blob/main/docs/default-vs-compat.md)). Double-stranded libraries keep nearly the same reads as with `--pmdtools-compat`. Single-stranded libraries keep fewer reads at the same threshold but separate ancient from modern reads as well, so this is a change of scale: a PMDtools ss threshold of 3 matched about 1.6 in default mode on two mtDNA libraries.

### Added
- The README lists `cargo install pmdshodh` (crates.io).
- The run summary on stderr notes paired mates that were not merged into one read: each mate is scored on its own, `filter` can keep one mate without the other, and a mate's 3′ end is the end of the molecule only when the insert is no longer than the read. It also notes when the input has no reads, when no read was scored, and when `filter` kept no read. Scores, kept reads, exit status and the JSON run summary are unchanged.

## [0.3.4] - 2026-11-26

Clearer terminal output and two fixes for error cases. Scores, kept reads, stdout and the JSON run summary (`format_version` 4) are unchanged from 0.3.3.

### Changed
- The run summary on stderr is now a short block instead of one line. It shows:
  - the command, version, library, treatment and filter bounds;
  - the input and where its reference bases come from;
  - reads read, scored and skipped, with reasons;
  - reads kept and their share of scored reads;
  - the 5′ first-base C→T rate when damage was counted;
  - the files written, elapsed time and reads per second.

  Scripts should read the JSON run summary rather than this text, which is for people.
- In a terminal, a progress line shows reads, rate, the share of the input file read, and elapsed time. It appears after one second and is erased before the summary. The summary is coloured; `NO_COLOR` turns colour off. Without a terminal (pipes, pipeline logs) there is no progress line and no colour.
  - Speed is unchanged: `filter -@ 8` on BER11_L_NOuser took 7.48–7.51 s against 0.3.3's 7.50–7.60 s, three alternating runs each.
- `pmdshodh --help` ends with examples, as each command's help already did.

### Fixed
- A CRAM cut short in its file definition or header container stopped with noodles' raw message: "failed to fill whole buffer", "unexpected end of file" or "incomplete deflate stream". A cut late in the header container even passed the header and failed on the records. The file definition and header container are now read before noodles parses them, so each cut says where the input ends, for example "container of 252 bytes is cut short: the input ends after 155" (exit 2, as before).
- A CRAM that ends without its end-of-file container now says so, instead of "failed to fill whole buffer".
- `score -o -` wrote its TSV header line to stdout before stopping on an error in the first records, such as reads without MD tags and no `-r`. Output still buffered when the run fails is now dropped, so such a failure leaves stdout empty. Errors later in the input still leave the reads written so far, with exit status 2.

### Documentation
- The damage-curve study (roadmap milestone 6, docs/fit-validation.md) measured how well the PMD score separates damaged from undamaged reads. It used simulated reads (tests/sim) and real ancient and modern reads mixed with known labels.
  - Fitting the damage parameters to each sample gained about 1 percentage point of kept ancient reads, so it is not implemented.
  - On double-stranded libraries the default curve is within 0.3–4.3 points of the best any curve can do.
  - For an untreated single-stranded library, `--pmd-c 0.05` kept 3–4 points more ancient reads; the README notes this under Model parameters.
  - Scores and defaults are unchanged.

## [0.3.3] - 2026-11-23

One fix, found by fuzzing CRAM input after the 0.3 audit (docs/audit-0.3.md, B10). A corrupt or truncated CRAM is now an input error at once, instead of first allocating up to 2 GB. Scores, kept reads and the JSON run summary (`format_version` 4) are unchanged from 0.3.2.

### Fixed
- A CRAM container claiming a body longer than the input made pmdshodh allocate the claimed length, up to 2 GB, before stopping with an input error. A corrupt 7.7 KB CRAM used 1.6 GB with `-@ 2`. The body is now read only as far as the input goes, so such a file is an input error (exit 2) at once, "container of N bytes is cut short", using memory only for the bytes it has. Output for valid CRAMs is unchanged. Found by fuzzing CRAM input in the 0.3 audit (docs/audit-0.3.md, B10).

## [0.3.2] - 2026-11-23

Two more fixes from the 0.3 audit (docs/audit-0.3.md, B8 and B9), which is now complete. For valid input, default-mode scores and kept reads are unchanged from 0.3.1. `--pmdtools-compat` now drops reads with a 1-base SEQ, as PMDtools 0.60 does (B8), so the JSON run summary is now `format_version` 4, with one new compat-only skip reason. A CRAM with a mapped read past the end of its reference sequence is now an input error instead of a crash (B9).

### Changed
- JSON run summary `format_version` 4 (was 3): `reads.skipped` has a new reason, `too_short`, counted only with `--pmdtools-compat` (see Fixed, B8). Other fields are unchanged. `report` reads versions 1 to 4.

### Fixed
- `--pmdtools-compat` scored reads whose SEQ is 1 base, but PMDtools 0.60 drops them silently, whatever their CIGAR operation, strand or flags. A 2-base SEQ with a single aligned base (`1S1M`, `1M1I`) is still scored (rule found by black-box probes, docs/blackbox.md 1.6g). Compat now drops them, counted as `skipped.too_short`, and leaves them out of `filter` output and the damage table, as PMDtools does. Default mode still scores them. Found by the 0.3 audit's edge-case map (docs/audit-0.3.md, B8).
- A CRAM whose mapped read runs past the end of its reference sequence made pmdshodh panic while decoding it (exit 101), with `-@ 1` and more threads. samtools writes such files and reads them back. Such a read is now an input error (exit 2) that names it, and `filter` leaves no output, as with SAM and BAM input and `-r`. Output for valid CRAMs is unchanged. Found on a synthetic record by the 0.3 audit, while writing the reason for an untested check (docs/audit-0.3.md, B9).

## [0.3.1] - 2026-11-22

Fixes from the 0.3 audit (docs/audit-0.3.md, findings B1–B7). For valid input, default-mode scores and kept reads are unchanged. With `-r`, a FASTA whose index no longer matches it is now an input error instead of giving wrong reference bases (B1), and an absurd CIGAR is an input error at once (B3). `--pmdtools-compat` now matches PMDtools 0.60 in five more cases: `N` over `N` with `-r` (B2), placed unmapped reads (B4), reads without reference bases (B5), hard-clipped reads (B6) and out-of-range filter thresholds (B7). The JSON run summary is now `format_version` 3, with one new skip reason, counted only in compat mode.

### Changed
- JSON run summary `format_version` 3 (was 2): `reads.skipped` has a new reason, `no_reference_bases`, counted only with `--pmdtools-compat` (see Fixed, B5). Other fields are unchanged. `report` reads versions 1 to 3.

### Fixed
- With `-r`, a FASTA that no longer matched its `.fai` index (for example, rewrapped after indexing) was read with wrong reference bases, with no error, from its second 1 MiB block on. In a synthetic 2.5 Mb test, one read scored 6.55 from 8 sites instead of −1.17 from 22. `samtools faidx` returns wrong bases in this case too. pmdshodh now checks that every line break is where the index puts it, and that each sequence starts after its header line. A mismatch stops the run with an input error (exit 2) asking to index the FASTA again. This was already the case for CRAM input from an uncompressed FASTA, and now also covers bgzip-compressed FASTA. Output for correctly indexed FASTAs is unchanged. Found by the 0.3 audit (docs/audit-0.3.md, B1).
- `--pmdtools-compat -r` treated an `N` read base over an `N` reference base as a match when it built the MD tag, but `samtools calmd` writes it as a mismatch. Only reads that also have PMDtools' combined-CIGAR reconstruction (docs/blackbox.md 1.6c) were affected: an insertion or soft clip together with a deletion, which shifts MD letters along the read. On 583 generated reads, 15 differed from `samtools calmd | pmdtools` 0.60, by up to 0.085. They now match, with a largest difference of 2e-14. Default mode is unchanged, because `N` is never a C or G site. Found by the 0.3 audit (docs/audit-0.3.md, B2).
- With `-r`, a record whose CIGAR covers far more read bases than its SEQ had a per-base vector built before its length was checked. A 4,000,000,000-base insertion used 7.3 GB for 39 s before the error, and a 2×10¹⁶-base one aborted the run (exit 134) instead of stopping with an input error. CIGAR lengths are now checked first, and summed without overflow, so they can no longer wrap round to SEQ's length. The reference window end is computed with an overflow check too. Such records are now an input error (exit 2) at once, with or without `-r`. Valid reads are unaffected. Found by fuzzing in the 0.3 audit (docs/audit-0.3.md, B3).
- `--pmdtools-compat` skipped reads flagged unmapped that still have a CIGAR and MD tag, but PMDtools ignores flags and scores them. bwa writes such reads when they overhang a reference end, which is common with many short references. On a BAM of Motala3's chr21 reads aligned to 3,511 contigs of 10 kb, compat scored 307,139 reads against PMDtools' 309,320. It now scores them from MD, also with `-r`, and matches PMDtools on all 309,320 reads (largest difference 4.1e-14). Unmapped reads without an alignment, or with one that cannot be scored, are still counted as unmapped. Default mode still skips all unmapped reads; this is now listed as a departure in docs/design.md §5. Found by the 0.3 audit (docs/audit-0.3.md, B4).
- `--pmdtools-compat` scored reads that PMDtools drops with "bad reference sequence reconstruction": reads whose rebuilt reference has no uppercase A, C, G or T, for example reads aligned only to `N` (20 of 755,825 reads of ENA ERR4589292), reads made only of `=` bases, or reads with only lowercase MD letters (rule found by black-box probes, docs/blackbox.md 1.6e). Compat now drops them, counted as `skipped.no_reference_bases`. They have no informative sites, so no score changes and kept reads are unaffected. Default mode still scores them (0 from 0 sites). Found by the 0.3 audit (docs/audit-0.3.md, B5).
- `--pmdtools-compat` scored reads with a hard clip (`H`) in their CIGAR, but PMDtools drops every such read, whatever its flags, with the message it prints for `N` and `P` CIGARs (rule found by black-box probes, docs/blackbox.md 1.6f). bwa mem writes hard clips on supplementary alignments: on the aligner sweep's `bwa_mem_pe.bam`, compat scored 197,064 reads against PMDtools' 197,046, and on `bwa_mem_se.bam` 95,177 against 95,168. Compat now drops them, counted as `skipped.unsupported_cigar` (or `skipped.clips` with `--no-clips`), and matches PMDtools by read name and flag on both files (largest difference 4.2e-14). No other read changes. Default mode still scores hard-clipped reads (departure D3, docs/design.md §5). Found by the 0.3 audit (docs/audit-0.3.md, B6).
- `filter --pmdtools-compat` applied any `--threshold` or `--upper-threshold`, but PMDtools filters only when `--threshold` is above −10000 or `--upperthreshold` is below 1,000,000. Otherwise it acts as if neither was given and writes no reads (rule found by black-box probes, docs/blackbox.md 1.7b). So `-t -1000000`, a common way to keep every read, kept all reads in compat and none in PMDtools. Compat now keeps no reads in that case, and prints a note on stderr explaining why. Thresholds inside the range are unaffected: `filter -t 3` writes identical records before and after on three real BAMs, in both modes. Default mode still applies any finite bound. Found by the 0.3 audit (docs/audit-0.3.md, B7).

## [0.3.0] - 2026-11-20

A new `report` subcommand turns JSON run summaries into an HTML damage report. Scores, filtering and the JSON summary format are unchanged from 0.2.4. The report was checked on the nf-core/eager test BAMs (mammoth mtDNA and human 1240k) and on a real single-stranded library: every plotted number matched the JSON counts (docs/report-proposal.md §9).

### Added
- `pmdshodh report run.json [more.json ...] -o report.html`: an HTML damage report from one or more JSON run summaries (`format_version` 1 or 2), without re-reading alignments. Per sample: run settings, read counts, damage by position in percent (5′ C→T; 3′ G→A for ds, C→T for ss) against all other substitutions, the first-base C→T rate, the score histogram with thresholds and the kept fraction, and read lengths. Several summaries add overlay plots. One self-contained file with inline SVG and no JavaScript; byte-identical for the same summaries. Invalid summaries exit with status 2, naming the file and field. Outputs follow the same rules as the other subcommands (written by rename, removed on a signal, never over an input). The JSON summary format is unchanged.

## [0.2.4] - 2026-11-20

Two fixes; scores are unchanged. A run ended by Ctrl-C, SIGTERM or SIGHUP now removes its temporary output files, and still ends by that signal (status 130, 143 or 129). With `--pmdtools-compat`, UDG-half damage tables now match PMDtools 0.60, which closes the last known difference in its damage tables. New dependencies: signal-hook (Linux, macOS) and ctrlc (Windows).

### Fixed
- `--pmdtools-compat` damage tables (`damage`, `--summary`) in UDG-half mode now match PMDtools 0.60 `--deamination --UDGhalf`. PMDtools takes a C site's CpG context from the next reference base there, as in scoring, and only its `--CpG` table uses the next read base. Compat had used the `--CpG` rule, so 57 of 1,500 fixture reads counted differently: the table differed at positions 1–5, by up to 0.009. The tables now agree to PMDtools' 5 decimals on the fixture and on the first 200,054 reads of BER11_L_NOuser and 200,012 of Motala3. Default-mode tables and all scores are unchanged.
- A run ended by Ctrl-C, SIGTERM (a scheduler's time limit) or SIGHUP left its temporary files (`<output>.pmdshodh-tmp`, and since 0.2.2 one for `--summary` too) behind. They are now removed, and the process still ends by the same signal, so the shell or scheduler sees it as killed (status 130, 143 or 129). On Windows, Ctrl-C or Ctrl-Break removes them and exits with status 130. New dependencies: signal-hook (Linux, macOS) and ctrlc (Windows).

## [0.2.3] - 2026-11-18

`filter` no longer adds a second CG tag to reads with more than 65,535 CIGAR operations read from BAM; kept records are written unchanged. Scores are unchanged. This release also records checks on the output of bwa, bowtie2 and samtools against PMDtools 0.60, and documents a `--pmdtools-compat` limitation on `=` read bases.

### Added
- Checks on the output of real aligners (WSL Ubuntu 24.04; bwa 0.7.19, bowtie2 2.5.5, samtools 1.25, PMDtools 0.60). 100,000 reads of ENA ERR3991018 (single-stranded, no UDG) were aligned to the rCRS (`MT` of human_g1k_v37), single-end and as fully overlapping pairs.
  - The inputs were:
    - `bwa aln` (eager's `-l 1024 -n 0.01`), `bwa mem` (supplementary alignments with hard clips) and `bowtie2` (end-to-end, `--local`, `-k 5`);
    - then `samtools` sort, merge, markdup (single-end and paired), name-sort, `calmd -e`, and CRAM 3.0 and 3.1;
    - and 14 crafted reads: a 66,000 bp read with 66,000 CIGAR operations, 1,500 and 5,000 bp reads, IUPAC codes in reads and reference, an N run, a soft-masked region, `X`/`=` and padding CIGARs, clips next to indels, a secondary read without SEQ, and a 1 bp read.
  - For each input, `score` and `filter` gave the same output at `-@ 1` and `-@ 4`, with no NaN scores, and every output passed `samtools quickcheck`.
  - `--pmdtools-compat` against PMDtools, on the reads PMDtools scores: 0 reads above 1e-6 and identical kept reads on 17 of the 18 aligner outputs, all but `calmd -e` (up to 199,865 reads each, largest difference 4.2e-14), and on the 7 crafted reads PMDtools can read. PMDtools crashed on the reads over 1,000 bp, a known PMDtools bug (docs/design.md §5).
  - The `calmd -e` output differs in compat mode; this is documented instead of reproduced (docs/design.md §5).
  - `-r` against MD: identical scores for bowtie2. For bwa output, about 1% of reads differ (968 of 99,935 single-end), all covering MT:3107. There the rCRS has `N`, which bwa replaces with a random base when indexing, so its MD tags give that base; `-r` does not score the site.

### Changed
- The stderr note on MD tags that disagree with `-r` names both usual causes: MD written before realignment, or against reference `N` bases that the aligner replaced, as bwa does. It used to say "usually stale after realignment".

### Fixed
- `filter`: a read with more than 65,535 CIGAR operations, which BAM stores in a CG tag, gained a second CG tag when read from BAM and written as BAM or SAM (264,008 bytes more for 66,000 operations), so samtools showed CG as an ordinary tag. Kept records are now written unchanged. SAM input and `--tag` were not affected.

## [0.2.2] - 2026-11-18

Fixes from an edge-case audit of the command line; scores are unchanged. Writing output no longer replaces FIFOs, devices or symlinks, and an output that is the input file is refused instead of overwriting it. Three behaviour changes: input with no data at all is an input error (exit 2); a closed stdout (`| head`) ends the run quietly with exit 141, as in samtools; and `--range` (at most 1000) and `-@` (at most 1024) have upper limits.

### Added
- Real-data check of single-stranded scoring, on library UKY001.B0102 (ENA PRJEB37007, single-stranded and not UDG-treated per its ENA record). Its damage pattern fits that: C→T at both ends (25.5% at the 5′ and 17.7% at the 3′ terminal base of the 1240K BAM), G→A at 1.3% or below. PMDtools 0.60 `--ss` was run under WSL Ubuntu 24.04, and every read was compared.
  - `score --library ss --pmdtools-compat` against `--printDS --ss`: 0 reads above 1e-6 on the mtDNA BAM (ERR3991018, 281,906 reads, largest difference 6.2e-14) and on the 1240K-capture BAM (ERR3977849, 14,461,790 reads, 8.2e-14).
  - `filter --library ss --pmdtools-compat --threshold 3` keeps the same reads as `--threshold 3 --ss`, identical including tags: 162,734 and 7,169,568.
  - In default mode, which scores each C site once, `--threshold 3` keeps 117,380 and 5,327,200 reads. All but 2 of those are also kept by PMDtools, and 1,842,370 reads kept by PMDtools are not. Every read with an informative site scores differently from PMDtools; the reads that score the same have none.
  - `filter --library ss` output is identical at `-@ 1` and `-@ 8`.

### Changed
- Input with no data at all (0 bytes, or empty standard input) is an input error (exit 2), as in samtools; it usually means an upstream step failed. Input with only a header is still valid and gives empty output.
- When the reader of standard output closes it early (`pmdshodh score in.bam | head`), pmdshodh stops without a message and exits 141, as samtools does when SIGPIPE ends it. Before, it printed "cannot write output: Broken pipe" and exited 1.
- Options are checked before any input is read:
  - `--pmd-p` + `--pmd-c`, the damage rate at the read end, must be at most 1. Larger values gave NaN scores, which `filter` silently dropped; `--pmd-p 1` with the default `--pmd-c 0.01` did this for 1,081 of 2,912 reads.
  - `--threshold` and `--upper-threshold` must be finite numbers: `-t nan` used to keep nothing.
  - `--range` is at most 1000 (`--range 100000000` was killed for lack of memory), and `-@` at most 1024 (`-@ 100000` tried to start threads for 4 minutes, then failed).
  - A negative value given with a space (`--pmd-p -0.1`) gets the range message instead of "unexpected argument '-0'".
- `filter` output format: `.BAM` and `.SAM` extensions are accepted in any case. Devices have no extension, so `--output-format` decides there as for stdout, BAM by default: `-o /dev/null --summary run.json` keeps only the summary. `--output-format` that contradicts the extension, and `-o x.cram`, are input errors instead of being ignored or reported as an unknown format.
- Error messages name the path given, not the temporary file (`out.bam.pmdshodh-tmp`). Input that is not SAM, BAM or CRAM is reported as such ("it looks like FASTQ", "it looks like FASTA", "it is binary data") instead of "invalid header: invalid record" or "record 1: unexpected EOL", and a BAM cut inside a BGZF block says that the file is probably truncated.

### Fixed
- Output to an existing FIFO or device was renamed over it: `filter -o x.sam` replaced a FIFO named `x.sam` (its reader got nothing), and as root `score -o /dev/full`, `--summary` or `damage -o` to a device replaced the device node with a regular file. A symlink output was replaced by a regular file instead of updating its target (for `score` since 0.2.1, which made `score -o` write by rename; `filter`, `damage` and `--summary` already did this), and `score -o >(...)` failed (since 0.2.1). `-o /dev/stdout` failed for users other than root, and `-o NUL` on Windows failed ("cannot move the file to a different disk drive"). Only regular files are now written under a temporary name and renamed; a symlink is followed, and anything else is written in place.
- An output that is the input file (also through `./`, and on Linux and macOS through a hard link) replaced the input with exit 0: `filter -t 3 same.bam -o same.bam` left 34 of 2,912 reads. This, the reference as output, and one file given for two outputs (`-o x.bam --summary x.bam`) are now input errors.
- `--summary` (and `damage -o`) are created before the first record is read. A summary in a missing directory used to fail only after the whole run, with the BAM already written and exit 1.
- `filter`: a kept read whose reference or mate's reference is not an `@SQ` line of the header is an input error that names the read (exit 2). It used to fail with "cannot write output: invalid reference sequence name" (exit 1). `score` and `damage` do not write records and still read SAM without a header (`samtools view in.bam | pmdshodh score -`).
- docs/benchmarks.md said 32 checks passed in the 0.2.1 round: `check.py` ran 24 checks, all passed, and printed 8 informational lines.
- `docs/benchmarks/check.py` fails on a NaN or infinite score; it used to count it as a small difference. No NaN or infinite score was found in any earlier benchmark or parity output.

## [0.2.1] - 2026-11-17

Bug fixes and speed-ups. Two inputs that used to be read silently are now input errors (exit 2): BGZF input that ends without its end-of-file marker (usually a truncated file), and reads with `=` bases when no reference is given with `-r`. Default scores change only for reads with `=` bases scored with `-r`.

### Added
- Benchmarks of `--library ss`, `-r` and CRAM input, and a new benchmark round on this release: [docs/benchmarks.md](docs/benchmarks.md).

### Changed
- Read bases written as `=` (same as the reference, as `samtools calmd -e` writes them) are scored in default mode. With `-r` they take their reference base; without `-r` a read with `=` bases is an input error naming `-r`, because MD does not give their reference bases. PMDtools never counts `=` as C or G: a read with nine `=` at reference C scored 5.03 from 1 site instead of 4.22 from 10. `--pmdtools-compat` keeps that. Kept records are written with their `=` bases.
- Damage tables (`--summary`, `damage`) count only positions within `--range` of the read ends instead of looking at every base. Output is identical. `score -@ 1 --summary` on 2 M BER11_L_NOuser reads: median 9.16 → 8.33 s (5 alternating runs each; WSL Ubuntu 24.04, i5-13500H).
- CRAM input: reference sequences are checked against the header `M5` on the thread pool instead of the reading thread. `score -@ 8 -r` on BER11_L_NOuser.cram: median 45.9 → 38.8 s (5 alternating runs each; WSL Ubuntu 24.04, i5-13500H). A wrong reference is still an input error before any record of the batch is used.
- Single-stranded scoring (`--library ss`) is faster. The damage, error and null terms are computed once per run instead of at every site (bit-identical), and reads are no longer copied into molecule orientation. `score -@ 1 --library ss` on 2 M BER11_L_NOuser reads: median 6.98 → 5.53 s (5 alternating runs each; WSL Ubuntu 24.04, i5-13500H).

### Fixed
- BGZF input (BAM, bgzipped SAM) that ends without the end-of-file marker is now an input error (exit 2), and `filter` leaves no output file. Before, a file cut at a block boundary was read silently: on a samtools-written BAM cut that way, 1,261 of 1,500 reads were scored with exit 0. samtools only warns in this case. CRAM input cut before its end-of-file container was already an error.
- `score -o FILE` writes under a temporary name and renames on success, as `filter` does, so a failed run no longer leaves a partial table.
- gzip-compressed input that is not BGZF (as `gzip` writes it) is reported as such, with a hint to recompress with bgzip, instead of "invalid BGZF header".
- CRAM input: the cache of whole reference sequences is also cleared past its limit (256 Mi bases) when a batch has only multi-reference containers, as samtools writes for many small contigs. Before, such input kept every sequence it had used, up to the whole reference. On a synthetic 1 Gb reference of 10,000 contigs (100 multi-reference containers, samtools 1.25), peak RSS of `score -@ 4 -r` fell from 1,010 MB to 392 MB, with identical scores.

## [0.2.0] - 2026-11-16

Reference-based scoring (`-r`) and CRAM input: `pmdshodh filter -r ref.fa in.bam` replaces `samtools calmd | pmdtools | samtools view`.

### Added
- `-r, --reference FILE`: take reference bases from an indexed FASTA (`samtools faidx`; bgzip with `.gzi` too) instead of MD tags, so reads need no MD tag. MD tags that are present are compared with the reference; disagreeing (usually stale) tags are reported on stderr and counted in the summary, and those reads are scored from the reference. Every header sequence must be in the index with the same length; this is checked before any record is read. With `--pmdtools-compat`, the reference bases go through an MD tag written the way `samtools calmd` writes it (reference bases in uppercase, soft-masked ones included), so scores match PMDtools run on calmd output.
- CRAM input for `filter`, `score` and `damage`, detected from the file contents and decoded with `-r` (required). Each reference sequence is checked against the header's `M5` checksum when it is loaded (and single-reference slices against their own MD5), so a different reference is an input error. Containers are decoded on the thread pool; output is identical for any thread count. `filter` still writes SAM or BAM.
  - Kept records are written as stored in the CRAM: MD and NM tags that htslib left out (it regenerates them on decoding) are not added back.
  - CRAM decoding loads whole reference sequences: with `score -@ 8 -r`, peak RSS was 1,181 MB on BER11_L_NOuser.cram and 1,247 MB on Motala3.cram, against 110 MB and 105 MB for the same BAMs (median of 3 runs; MB = 1024 KiB, as in docs/benchmarks.md). The `M5` check added about 19% to CRAM wall time (median of 3: 35.6 → 42.3 s and 54.5 → 64.7 s at `-@ 8`).
- PyPI packaging: wheels that carry the `pmdshodh` binary (Linux x86_64 and aarch64 with glibc 2.17 or newer, macOS arm64 and x86_64, Windows x86_64), built and published by a workflow with PyPI trusted publishing. 0.1.0 was published to PyPI on 2026-11-15 from the `v0.1.0` tag.
- Real-data checks of `-r`: samtools calmd and PMDtools 0.60 under WSL Ubuntu 24.04, every read compared.
  - BER11_L_NOuser (14,006,183 reads, soft-masked equCab2) and Motala3 (23,622,338 reads, human_g1k_v37): `-r` on the original BAM against the MD path on calmd output gives 0 reads differing in score or site count in default mode on both. In `--pmdtools-compat`, Motala3 also has 0 differing reads.
  - PMDtools on calmd output against `--pmdtools-compat -r`: Motala3 has 0 reads above 1e-6 (largest difference 4.97e-14). BER11 has 339 above 1e-6. All 339 have an MD tag in the input BAM with lowercase reference bases; calmd left those tags as they were, and PMDtools never counts a lowercase base as C or G. With MD removed from those reads (483 have lowercase MD) and recomputed by calmd, PMDtools and `--pmdtools-compat -r` agree on all 483 (largest difference 2.29e-14).
  - Motala3 has 107 reads whose MD tag disagrees with the reference.
- Real-data check of CRAM: samtools 1.25 CRAMs of BER11_L_NOuser and Motala3 give byte-identical `score -r` output to their BAMs (14,006,183 and 23,622,338 reads; default and `--pmdtools-compat` at `-@ 8`, default at `-@ 1`). `filter -r -t 3` keeps 1,029,380 and 301,706 reads, identical in every field and tag to `samtools view --input-fmt-option decode_md=0` of the same CRAMs. Unit tests decode CRAM 3.0 and 3.1 files written by samtools, including one with a multi-reference slice, a proper pair and an unmapped read, and an empty CRAM.

### Changed
- JSON run summary `format_version` 2 (was 1). New fields: `input_format` (`sam`, `bam` or `cram`), and a `reference` section with the `-r` path, whether reference bases came from MD tags or the FASTA, and (with `-r`) how many scored reads had MD tags that agree, disagree or are absent. For CRAM, the MD tag counts cover only MD tags stored in the file. Fields from version 1 are unchanged.
- The error for a mapped read without an MD tag now suggests `-r` as well as `samtools calmd`.

## [0.1.0] - 2026-11-14

First release.

### Added
- `filter` command: keep reads by PMD score and write SAM or BAM, with an `@PG` header line and an optional score tag.
- `score` command: per-read PMD scores as TSV.
- `damage` command: JSON run summary only.
- PMD score following the likelihood model of Skoglund et al. (2014), with PMDtools-compatible options for double-stranded and single-stranded libraries and CpG/UDG-treated data.
- `--pmdtools-compat` to reproduce PMDtools 0.60 exactly, including its known bugs, for comparisons.
- Multi-threaded scoring and BGZF compression; output is identical for any thread count.
- JSON run summary (`format_version` 1) with read counts, skipped reads by reason, a score histogram and damage tables.
- Parity tests against PMDtools on synthetic and real reads.
- Prebuilt binaries on GitHub Releases for Linux x86_64 and aarch64 (glibc 2.17 or newer), macOS arm64 and x86_64, and Windows x86_64, with SHA-256 checksums. Scores agree across these platforms to within 2e-15: Linux and macOS give byte-identical output on the test fixture, and Windows differs in the last digits.
- Minimum supported Rust version 1.91 (the minimum of noodles 0.119), declared in `Cargo.toml` and tested in CI. The README used to say 1.85, which was never true.
- README, design notes, benchmark plan and roadmap.

### Changed
- `--ss` scores each C site once, following the paper's single-stranded model (SI Eq. S1). PMDtools 0.60 adds the double-stranded term as well, which roughly doubles ss scores and makes them depend on which end the damage is at. Default ss scores are therefore lower than PMDtools'; `--pmdtools-compat` keeps PMDtools' scores.
- `filter --upper-threshold` no longer keeps reads with no informative sites; they carry no evidence of being undamaged. They are still counted as `no_informative_sites`. `--pmdtools-compat` keeps them, as PMDtools does.
- Faster scoring, with byte-identical output: double-stranded site terms are precomputed once per run, damage counting no longer copies each read, and BAM records are read directly instead of through the generic record interface. On the first 2,000,000 reads of ENA ERR1892229 (i5-13500H laptop, WSL, medians of 7 interleaved runs), `score -@ 1` went from 11.05 s to 8.19 s, `filter -@ 1` from 10.71 s to 7.29 s and `filter -@ 8` from 3.00 s to 2.18 s.
- With `-@` above 1, reading, scoring and output now overlap (a reader thread and a scoring thread run alongside output), so multi-threaded runs scale further; `-@ 1` is unchanged. Output is byte-identical; peak memory rises from 12–22 MB to 21–33 MB (at most three batches of 10,000 records in flight). On the first 2,000,000 reads of ENA ERR1892229 (i5-13500H laptop, WSL, medians of 5 interleaved runs, monotonic clock), `score -@ 8` went from 3.08 s to 1.75 s and `filter -t 3 -@ 8` from 2.03 s to 1.45 s.
- `-@ N` now means at most N threads doing work at once, so pipelines can pass their CPU allocation.
  - Before, scoring, BGZF decompression and BGZF compression each had their own pool of N threads, and `-@ 8` used about 9 cores.
  - They now share one pool. The new `src/bgzf.rs` compresses exactly as noodles-bgzf did, so output bytes are unchanged.
  - At the same `-@`, runs are slower than before because they use fewer cores. For the same number of cores they are as fast or faster.
  - Measured on the first 2,000,000 reads of ENA ERR1892229 (i5-13500H laptop, WSL, medians of 5 interleaved runs, monotonic clock):
    - `score -@ 8`: 1.71 s on 6.3 cores (before: 1.65 s on 7.9);
    - `filter -t 3 -@ 8`: 1.45 s on 7.1 cores (before: 1.38 s on 9.4);
    - `filter -t 3 -@ 12`: 1.25 s on 9.6 cores (before: 1.33 s on 10.2);
    - `filter -t 3 -@ 1`: 7.58 s → 8.43 s (it used to take 1.2 cores).
  - Peak memory at `-@ 8` is 33–38 MB, because up to four batches are in memory.
- Errors for MD tags that disagree with the alignment now suggest recomputing MD with `samtools calmd`. Such tags are usually stale after realignment.
- `score` and `filter` count damage tables only when `--summary` is given; the `damage` command always counts them. Output is byte-identical. On the first 2,000,000 reads of BER11_L_NOuser (i5-13500H laptop, WSL, medians of 5 interleaved runs, monotonic clock):
  - `score -@ 1`: 8.77 s → 6.18 s (metaDMG `pmd -@ 1`: 8.23 s; before the shared thread pool: 8.68 s);
  - `filter -t 3 -@ 1`: 8.77 s → 6.17 s (before the shared thread pool: 7.95 s);
  - `score -@ 8`: 1.60 s → 1.26 s; `filter -t 3 -@ 8`: 1.42 s → 1.04 s;
  - with `--summary`, unchanged (1.43 s for `filter -t 3 -@ 8`).
- Each command's `--help` groups its options under headings (Output, Filtering, Summary, Scoring model, Read filters, Performance) and ends with examples. A test runs every example. Usage lines say `pmdshodh` on every platform.
- `--range 0` is rejected as invalid input (exit 2) before any input is read; it used to give empty damage tables.

### Fixed
- `--pmdtools-compat` with several threads no longer slows down 2–5× from contention on glibc's allocator lock. The shared thread pool above made this worse, and the fix sizes compat's per-read buffers up front instead of growing them. On BER11_L_NOuser (14.0 M reads, 5 alternating runs), `filter --pmdtools-compat -@ 8` took 10.8–11.8 s instead of 23.9–66.6 s. Scores are unchanged.
- `score -o -` writes to stdout; it used to create a file named `-`.
- `--pmdtools-compat` now also reproduces PMDtools 0.60 for lowercase reference bases in MD (never counted as C or G) and for reverse-strand reads whose MD contains characters PMDtools drops when reverse-complementing (e.g. lowercase `n`). Default scoring is unchanged; both are listed as departures in docs/design.md.

[Unreleased]: https://github.com/dpatel511/pmdshodh/compare/v0.5.0...HEAD
[0.5.0]: https://github.com/dpatel511/pmdshodh/compare/v0.4.3...v0.5.0
[0.4.3]: https://github.com/dpatel511/pmdshodh/compare/v0.4.2...v0.4.3
[0.4.2]: https://github.com/dpatel511/pmdshodh/compare/v0.4.1...v0.4.2
[0.4.1]: https://github.com/dpatel511/pmdshodh/compare/v0.4.0...v0.4.1
[0.4.0]: https://github.com/dpatel511/pmdshodh/compare/v0.3.5...v0.4.0
[0.3.5]: https://github.com/dpatel511/pmdshodh/compare/v0.3.4...v0.3.5
[0.3.4]: https://github.com/dpatel511/pmdshodh/compare/v0.3.3...v0.3.4
[0.3.3]: https://github.com/dpatel511/pmdshodh/compare/v0.3.2...v0.3.3
[0.3.2]: https://github.com/dpatel511/pmdshodh/compare/v0.3.1...v0.3.2
[0.3.1]: https://github.com/dpatel511/pmdshodh/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/dpatel511/pmdshodh/compare/v0.2.4...v0.3.0
[0.2.4]: https://github.com/dpatel511/pmdshodh/compare/v0.2.3...v0.2.4
[0.2.3]: https://github.com/dpatel511/pmdshodh/compare/v0.2.2...v0.2.3
[0.2.2]: https://github.com/dpatel511/pmdshodh/compare/v0.2.1...v0.2.2
[0.2.1]: https://github.com/dpatel511/pmdshodh/compare/v0.2.0...v0.2.1
[0.2.0]: https://github.com/dpatel511/pmdshodh/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/dpatel511/pmdshodh/releases/tag/v0.1.0
