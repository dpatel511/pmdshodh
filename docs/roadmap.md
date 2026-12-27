# Roadmap — agreed 2026-11-11, versioning and release plan agreed 2026-12-05

**Positioning (narrowed 2026-11-15): the maintained per-read damage filter.**
- **Scores:** the same as PMDtools, plus documented fixes.
- **Speed and install:** much faster, and installable with pip and Bioconda.
- **Input:** one step from BAM or CRAM with `-r`, with no separate `samtools calmd`.
- **QC:** damage QC built in, for MultiQC.
- **Drop-in:** it is a drop-in replacement for PMDtools in pipelines such as nf-core/eager.
- **Not a general damage profiler:** pmdshodh does not compete with DamageProfiler, mapDamage2 or AdDeam on that. Its damage tables and the planned HTML report are QC around filtering.
- **What sets it apart from PMDtools:** fitted damage parameters (milestone 6).

The 2026-11-11 plan also aimed to compete directly with metaDMG, DamageProfiler and mapDamage. The landscape checked on 2026-11-15:
- Only PMDtools and ngsBriggs (a preprint, which needs an external contamination estimate) filter individual reads.
- metaDMG `pmd` scores reads but does not filter them.
- PyDamage works on contigs, and bamRefine masks damaged positions.

Each milestone ends with passing tests and, where a claim is made, measured evidence (CLAUDE.md §5, §7).

## Principles
- **The default score stays PMDtools-equivalent for double-stranded libraries**, so published thresholds (e.g. PMD ≥ 3) keep their meaning there. **Single-stranded scores follow the paper's model** (one term per C site, SI Eq. S1) and are on about half of PMDtools' scale; `--pmdtools-compat` keeps PMDtools' ss scale for thresholds tuned on it ([default-vs-compat.md](default-vs-compat.md), reworded 2026-12-02). Alternative models and fitted parameters are opt-in and labelled in every output.
- **Scope** stays per-read PMD scoring, filtering and damage summaries (CLAUDE.md §7). Taxonomy, contamination estimates, genotyping and quality rescaling remain out of scope unless explicitly agreed.
- **No performance or accuracy claim without measurements** (hardware, versions, commands, repeated runs).

## Milestones

| # | Milestone | Content | Done when |
|---|---|---|---|
| 1 | **CI** | GitHub Actions on Linux and macOS: `fmt`, `clippy`, `test`; `samtools quickcheck` on BAMs written by the tests | Green on every PR |
| 2 | **Benchmarks** | [benchmark-plan.md](benchmark-plan.md): vs the PMDtools pipeline and metaDMG `pmd`, thread scaling, memory | `docs/benchmarks.md` (raw logs kept locally, not committed) |
| 3 | **Easy installation → v0.1.0** | Prebuilt binaries (Linux x86_64/aarch64, macOS, Windows) on GitHub Releases; crates.io; Bioconda recipe; pip (maturin) considered | Users can install without Rust; names re-checked before publishing |
| 4 | **Reference-based scoring and CRAM** | `-r/--reference ref.fa`: score from the reference instead of MD, count stale MD tags, check the header against the reference; CRAM input (CRAM output deferred). Design: docs/design.md §11. **Done 2026-11-16** (v0.2.0): parity results in CHANGELOG.md | Parity: scores with `-r` equal scores after `samtools calmd` on the same data; `--pmdtools-compat -r` equals `calmd \| pmdtools` |
| 5 | **Damage report** | HTML report (`pmdshodh report`): C→T/G→A by position, score histogram, read counts, first-base rate; generated from the JSON summary. PNG deferred (D2, 2026-11-20: it needs a rasterising dependency). **Done 2026-11-20** (v0.3.0): validated on the eager test BAMs, docs/report-proposal.md §9 | Report checked on the eager test BAMs; JSON stays the source of truth |
| 6 | **Damage-curve study** (re-scoped 2026-11-24 from "fitted damage parameters"; [damage-curve-study.md](damage-curve-study.md)) | Measure how much better than the default any per-read damage curve separates damaged from undamaged reads (default, fitted P, true curve, true curve plus length), on simulated reads and labelled real reads. Fitting or a model change follows only if the results justify it | **Done 2026-11-24** ([fit-validation.md](fit-validation.md)): fitting P gains about 1 point, so it is not implemented; ds defaults are within 0.3–4.3 points of the best possible; `--pmd-c 0.05` is documented for untreated ss libraries (+3–4 points on one library); estimating C and using read length are deferred |
| 7 | **Integration** | MultiQC module; nf-core module `pmdshodh/filter`; proposal to nf-core/eager (contact needs approval) | Modules accepted upstream |
| 8 | **Default mode against compat: reads kept** (planned 2026-11-30) | Which reads each mode keeps at thresholds 1, 3 and 5, and why; for ss libraries, separation at equal removal of modern reads. **Done 2026-12-02** ([default-vs-compat.md](default-vs-compat.md)): ds libraries keep nearly the same reads; ss libraries keep far fewer in default mode (each C site counts once) but separate as well as compat, so it is a change of scale (PMDtools ss 3 ≈ default 1.6 on two mtDNA libraries) | Results and commands in docs; README states the effect |
| 9 | **Broader benchmarks** | [benchmark-plan.md](benchmark-plan.md) on 2 or more machines (one Linux server) and 4 or more libraries: 2 ds, 1 ss, 1 metagenomic BAM with many references; threads, peak memory, BAM against CRAM. No features. **On hold until HPC access (2026-12-03)** | benchmarks.md updated; the README states only measured numbers; whether CRAM streaming becomes an item is decided from the CRAM numbers; #119 (`score` above `-@8`) and #121 (CRAM overhead) are rechecked there |
| 10 | **Second real untreated ss library** | Compat parity with PMDtools 0.60, then the damage-curve study's real-read measure with `--pmd-c 0.05`. Library: public, no UDG/USER treatment stated in its paper, ss protocol, at least 1 M mapped reads, another lab than UKY001. Cancel rule: +3 points or more keeps the `--pmd-c` note; under +2 qualifies or withdraws it; estimating C for ss libraries is reopened only at +5 or more, as a user decision. **Done 2026-12-03** ([fit-validation.md](fit-validation.md) §6) on wolf library MCJ066-2 (SC19.MCJ015, UCSC SCR protocol, ENA ERZ7932076): compat equals PMDtools on all 1,438,894 reads; `--pmd-c 0.05` kept 2.4–2.8 points fewer on two nuclear chromosomes (ZKU002.A0102 mtDNA, which misses the read-count and lab criteria: 1.0–1.7 fewer; UKY001: 3.3–3.5 more), so the README note is qualified and C stays unestimated | Parity passes; numbers in fit-validation.md; README ss line updated |
| 11 | **Technical description / benchmark preprint** | Method (clean-room black-box), parity, the default-mode fixes (8), benchmarks (9), the damage-curve study, ss results (10); verified sources only; no new model claims. Venue, authorship and any AI-assistance statement are user decisions; JOSS's policy on prior publication is checked first | Posted with a DOI; README Citation updated. After 8–10 |
| 12 | **Input warnings** | A stderr warning and a summary flag when unmerged paired reads are scored, and when no reads are kept. No change to scores or filtering. First check what pmdshodh already reports and drop what is covered. **Done 2026-12-02:** neither was reported (only the JSON `paired` count); both are now notes in the stderr summary, with no change to the JSON or the exit status | Tests for both warnings; README updated |
| 13 | **Alpha → beta** | Criteria (user decision), proposed: milestone 7 modules merged; at least one outside user or pipeline run reported; 8–10 done; JSON `format_version` frozen with a compatibility policy; no open correctness bug for 4 weeks | Criteria agreed here; when they are met, 1.0.0-beta.1 is released (release plan) |
| 14 | **Per-reference output, reframed** (was "later: per-reference summaries") | bamdam (De Sanctis et al. 2025) already reports per-taxon PMD score shares, and metaDMG and PyDamage test damage per reference, so per-reference statistics add little. First, a black-box test on one public metagenomic BAM: does bamdam accept PMD scores written by pmdshodh, do they match compat read by read, and what share of bamdam's runtime is PMD annotation? Without reading bamdam's PMD code. Cancel if bamdam rejects external scores or annotation is a small share of its runtime (cutoff: user decision). Only then, per-reference kept counts in the JSON. **Done 2026-12-04** ([#99](https://github.com/dpatel511/pmdshodh/issues/99)): pass. bamdam reads pmdshodh's `DS:Z` tags; compat equals PMDtools on all 794,305 records; annotation is 42% of bamdam's annotated `shrink`. Recipe: `filter -t -9999 --tag --tag-name DS`. Per-reference kept counts were not added; they are left for a minor release after 0.4.0 (decided 2026-12-05) | A tested recipe documented, or the cancellation recorded |
| 15 | **Skip flagged reads** (design.md D2, agreed 2026-11-11, never implemented) | `--skip-flags` with any of `secondary`, `supplementary`, `duplicate`, `qcfail` drops those reads before scoring, with their own skip reason in the summary. The default stays "score every read", as in PMDtools. Metagenomic BAMs carry many secondary alignments, which are now scored once per alignment. **Done 2026-12-03** ([#94](https://github.com/dpatel511/pmdshodh/issues/94), PR #95; 98 real-data checks) | Tests per flag; README options table; CHANGELOG |
| 16 | **Library and treatment check** | A stderr note and a JSON flag when the damage pattern contradicts `--library` or `--treatment`: ss libraries show C→T at both ends, ds libraries G→A at the 3′ end, full UDG little C→T outside CpG. It never changes the mode or the scores (the library type is never inferred, design.md). Cutoffs set on the real libraries already used (UKY001, ZKU002, MCJ066-2, I19359, the eager test BAMs). First check what pmdshodh already reports. **Done 2026-12-03** ([#96](https://github.com/dpatel511/pmdshodh/issues/96), PRs #105, #106; 70 real-data checks) | No note on those libraries in their right mode, and a note on each in a wrong one; tests; README |
| 17 | **Reads kept by threshold** | Reads kept at thresholds 1, 2, 3 and 5 in the stderr summary and the HTML report, to help choose a threshold: the common choice of 3 comes with no guidance, and ss scores are on a different scale from PMDtools'. From the existing score histogram if its bins allow it; otherwise a JSON field, added before the freeze. **Done 2026-12-03** ([#97](https://github.com/dpatel511/pmdshodh/issues/97), PR #107): a JSON field, `reads.kept_at_threshold`; 120 real-data checks | Counts equal `filter` runs at those thresholds; README |
| 18 | **Aligners without MD tags** | End-to-end runs on BAMs from strobealign, minimap2 and bowtie2 for one public library, scored with `-r` (PMDtools issue #15: an empty damage table from a strobealign BAM). Bugs found are opened as issues, one at a time. **Done 2026-12-03** ([#98](https://github.com/dpatel511/pmdshodh/issues/98), PR #108): 108 checks, no bugs | Results and commands in docs |
| 19 | **User docs** | A short user guide and a "migrating from PMDtools" page: each PMDtools option and its pmdshodh equivalent, and the ss threshold scale (PMDtools 3 ≈ default 1.6 on two mtDNA libraries). design.md and features.md are marked as dated design records. **Done 2026-12-03** ([#100](https://github.com/dpatel511/pmdshodh/issues/100), PR #109) | Both pages linked from the README |
| 20 | **Real-data audit before release** (2026-12-04) | Every sample on hand (17 BAMs, 2,284 to 57.4M reads; ds and ss; untreated, half and full UDG; one with 17.3M `@SQ` lines) through every subcommand and option, in default and compat mode: count invariants, threads, reruns, old against new build, input and output formats, aliases, error cases; the existing real-data checks rerun; speed and memory by thread count and option. No comparison with other tools (that is milestone 9). Section B ran on the first 2M reads of the large BAMs and left out the 17.3M-`@SQ` one; `-r` checks were skipped for two BAMs with no matching reference on hand. **Done 2026-12-05:** 3,415 of 3,416 checks passed; the one failure was the harness (two `samtools view` runs on the 17.3M-`@SQ` header exhausted memory) and passed when rerun alone. No pmdshodh bug was found; the #110–#113 fixes halve time and memory on the 17.3M-`@SQ` BAM. Speed findings opened as [#119](https://github.com/dpatel511/pmdshodh/issues/119)–[#121](https://github.com/dpatel511/pmdshodh/issues/121), a check-script bug as [#122](https://github.com/dpatel511/pmdshodh/issues/122). The harness and raw results are kept locally. **Rerun 2026-12-19 to 20** on 0.4.3 against 0.4.2: 3,365 checks passed on all 17 BAMs and the error cases; the 51 differences were the `score`, `filter` and `damage` JSON summaries of each BAM, which differ only in the program version and command line. | Findings opened as issues, one at a time |

## Versioning (agreed 2026-12-05)

pmdshodh follows [Semantic Versioning 2.0.0](https://semver.org/). Each release takes the next number after the last one: the next patch, the next minor or the next major, with no number skipped. The table below gives content in order, not fixed patch numbers, so an urgent fix can take the next patch number at any time.

**Before 1.0.0** (SemVer §4: anything may change, so the minor number carries the changes users notice):
- **Minor, 0.y.0:** new options or subcommands, and any intended change to scores, kept reads, output formats, defaults or the JSON run summary.
- **Patch, 0.y.z:** bug fixes, speed and memory work, and documentation. Scores, kept reads, stdout and the JSON run summary stay the same as in the previous release, except where a fix corrects them; each such change is listed under "Fixed" in the CHANGELOG. The `tool` field that names the version changes, and the stderr summary is for people and may change. Speed and memory patches are checked byte for byte against the previous release on the real BAMs of milestone 20.
- Check scripts in `docs/benchmarks` ship with no release and can merge at any time.

**From 1.0.0:**
- **Major:** an option, output or JSON field removed or given a new meaning.
- **Minor:** additions that existing commands and scripts do not notice.
- **Patch:** fixes.

**Deprecation:** an option or field that will go is first deprecated, with a warning on stderr and a CHANGELOG entry. Before 1.0.0 it can go in the next minor release; from 1.0.0, in the next major one.

**Pre-releases** (SemVer §9, which orders `1.0.0-beta.N` < `1.0.0-rc.N` < `1.0.0`):
- **`1.0.0-beta.N`:** the CLI, outputs and JSON summary are the candidate public API. Changes to them are still possible, each in a new beta.
- **`1.0.0-rc.N`:** only fixes.

The status word in the README and the PyPI classifier follow the version: alpha until 2026-12-27, beta from then through the release candidates (0.5.0 is the first beta release), stable from 1.0.0. Before, beta was to begin at `1.0.0-beta.1`. Milestone 13's criteria still decide when `1.0.0-beta.1` is released.

**JSON `format_version`** is numbered apart from the program version. #102 freezes it with a compatibility policy; from then on it changes only in a minor release (before 1.0.0), in a new beta, or in a major release.

## Release plan (agreed 2026-12-05; replaces the plan agreed 2026-12-03)

The 2026-12-03 plan went from 0.4.0 to "beta", a status rather than a version, and then to 1.0. Here every step is a release number, in SemVer order.

| Version | Content, in order | Released when |
|---|---|---|
| **0.4.0** | Milestones 14–19 (done); the header and memory fixes #110–#113 (done); JSON `format_version` 5 frozen with its compatibility policy ([#102](https://github.com/dpatel511/pmdshodh/issues/102)); the MultiQC module reads version 5 ([#101](https://github.com/dpatel511/pmdshodh/issues/101)); the nf-core module bumped to the new release ([#103](https://github.com/dpatel511/pmdshodh/issues/103), text approved first). Per-reference kept counts (milestone 14) are not in 0.4.0; they can come in a later minor release (decided 2026-12-05) | [#104](https://github.com/dpatel511/pmdshodh/issues/104) checklist done |
| **0.4.x** | Audit fixes with outputs unchanged, one or two per patch: the FASTA-index lookup for CRAM ([#118](https://github.com/dpatel511/pmdshodh/issues/118)); `--tag` on one thread ([#120](https://github.com/dpatel511/pmdshodh/issues/120)); CRAM decoding overhead and memory ([#121](https://github.com/dpatel511/pmdshodh/issues/121)). [#119](https://github.com/dpatel511/pmdshodh/issues/119) (`score` slower above `-@8`) only if its cause is found and fixed here without a change of default; otherwise it waits for milestone 9. The check-script fix ([#122](https://github.com/dpatel511/pmdshodh/issues/122)) needs no release | Byte-identical outputs to the previous release on the milestone 20 BAMs; times measured as in milestone 20 |
| **0.5.0** | Milestone 9 (HPC benchmarks, when access comes) and what it decides: CRAM streaming, thread defaults, what is left of #119 and #121. User decisions that change behaviour: `filter` regenerating MD/NM tags for CRAM input (design.md §11 item 8), CRAM output. Options or fields to drop before 1.0.0 are deprecated here. A 0.6.0 and later minors are added only if more changes of this kind come up | Milestone 9 done, or the user releases without it |
| **0.5.x** | Fixes | — |
| **1.0.0-beta.1** | The candidate public API, documented: the CLI, the outputs and the JSON summary. Further betas only for changes found in outside use | Milestone 13's criteria: milestone 7 modules merged; an outside user or pipeline run reported; 8–10 done; JSON frozen; no open correctness bug for 4 weeks |
| **1.0.0-rc.1** | The last beta with no API change since; only fixes after it, as `rc.2`, … | An nf-core/eager release ships pmdshodh; several months of outside use with no correctness bug; milestone 11 posted with a DOI (the 2026-12-03 1.0 criteria) |
| **1.0.0** | The last release candidate, unchanged | 4 weeks without a new release candidate |

- **Outreach** for the outside-user criterion is a user decision: where and what to post.
- **Not planned:** the PMDtools options features.md marks "later" (length and GC filters, `--noCpG`, `--notreverse`, `--perc_identity`, `--basic`, `--terminal`, `--customterminus`, `--platypus`, `--printalignments`). No pipeline or user was found using or asking for them; a request reopens one, in a minor release.

## Open items carried forward
- Real single-stranded library for parity testing: done without UDG treatment (2026-11-17, CHANGELOG.md) and USER-treated (I19359, ENA ERR7195621; compat equals PMDtools in ss and ss `--UDGhalf`, docs/audit-0.3.md §8.1, 2026-11-21).
- PMDtools UDG-half damage *table* rule: found 2026-11-20 (docs/blackbox.md 1.6d); `--pmdtools-compat` now matches it.
- eager 2.5.3 `--CpG` for non-UDG libraries: confirm by a run before reporting (your decision).
- Contact with metaDMG developers (your decision).
- Whether `filter` should regenerate MD/NM tags for CRAM input, as samtools does on decoding (your decision; design.md §11 item 8).
