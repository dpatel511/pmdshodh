# Roadmap — agreed 2026-11-11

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
| 9 | **Broader benchmarks** | [benchmark-plan.md](benchmark-plan.md) on 2 or more machines (one Linux server) and 4 or more libraries: 2 ds, 1 ss, 1 metagenomic BAM with many references; threads, peak memory, BAM against CRAM. No features. **On hold until HPC access (2026-12-03)** | benchmarks.md updated; the README states only measured numbers; whether CRAM streaming becomes an item is decided from the CRAM numbers |
| 10 | **Second real untreated ss library** | Compat parity with PMDtools 0.60, then the damage-curve study's real-read measure with `--pmd-c 0.05`. Library: public, no UDG/USER treatment stated in its paper, ss protocol, at least 1 M mapped reads, another lab than UKY001. Cancel rule: +3 points or more keeps the `--pmd-c` note; under +2 qualifies or withdraws it; estimating C for ss libraries is reopened only at +5 or more, as a user decision. **Done 2026-12-03** ([fit-validation.md](fit-validation.md) §6) on wolf library MCJ066-2 (SC19.MCJ015, UCSC SCR protocol, ENA ERZ7932076): compat equals PMDtools on all 1,438,894 reads; `--pmd-c 0.05` kept 2.4–2.8 points fewer on two nuclear chromosomes (ZKU002.A0102 mtDNA, which misses the read-count and lab criteria: 1.0–1.7 fewer; UKY001: 3.3–3.5 more), so the README note is qualified and C stays unestimated | Parity passes; numbers in fit-validation.md; README ss line updated |
| 11 | **Technical description / benchmark preprint** | Method (clean-room black-box), parity, the default-mode fixes (8), benchmarks (9), the damage-curve study, ss results (10); verified sources only; no new model claims. Venue, authorship and any AI-assistance statement are user decisions; JOSS's policy on prior publication is checked first | Posted with a DOI; README Citation updated. After 8–10 |
| 12 | **Input warnings** | A stderr warning and a summary flag when unmerged paired reads are scored, and when no reads are kept. No change to scores or filtering. First check what pmdshodh already reports and drop what is covered. **Done 2026-12-02:** neither was reported (only the JSON `paired` count); both are now notes in the stderr summary, with no change to the JSON or the exit status | Tests for both warnings; README updated |
| 13 | **Alpha → beta** | Criteria (user decision), proposed: milestone 7 modules merged; at least one outside user or pipeline run reported; 8–10 done; JSON `format_version` frozen with a compatibility policy; no open correctness bug for 4 weeks | Criteria agreed here; status changed when they are met |
| 14 | **Per-reference output, reframed** (was "later: per-reference summaries") | bamdam (De Sanctis et al. 2025) already reports per-taxon PMD score shares, and metaDMG and PyDamage test damage per reference, so per-reference statistics add little. First, a black-box test on one public metagenomic BAM: does bamdam accept PMD scores written by pmdshodh, do they match compat read by read, and what share of bamdam's runtime is PMD annotation? Without reading bamdam's PMD code. Cancel if bamdam rejects external scores or annotation is a small share of its runtime (cutoff: user decision). Only then, per-reference kept counts in the JSON | A tested recipe documented, or the cancellation recorded |
| 15 | **Skip flagged reads** (design.md D2, agreed 2026-11-11, never implemented) | `--skip-flags` with any of `secondary`, `supplementary`, `duplicate`, `qcfail` drops those reads before scoring, with their own skip reason in the summary. The default stays "score every read", as in PMDtools. Metagenomic BAMs carry many secondary alignments, which are now scored once per alignment | Tests per flag; README options table; CHANGELOG |
| 16 | **Library and treatment check** | A stderr note and a JSON flag when the damage pattern contradicts `--library` or `--treatment`: ss libraries show C→T at both ends, ds libraries G→A at the 3′ end, full UDG little C→T outside CpG. It never changes the mode or the scores (the library type is never inferred, design.md). Cutoffs set on the real libraries already used (UKY001, ZKU002, MCJ066-2, I19359, the eager test BAMs). First check what pmdshodh already reports | No note on those libraries in their right mode, and a note on each in a wrong one; tests; README |
| 17 | **Reads kept by threshold** | Reads kept at thresholds 1, 2, 3 and 5 in the stderr summary and the HTML report, to help choose a threshold: the common choice of 3 comes with no guidance, and ss scores are on a different scale from PMDtools'. From the existing score histogram if its bins allow it; otherwise a JSON field, added before the freeze | Counts equal `filter` runs at those thresholds; README |
| 18 | **Aligners without MD tags** | End-to-end runs on BAMs from strobealign, minimap2 and bowtie2 for one public library, scored with `-r` (PMDtools issue #15: an empty damage table from a strobealign BAM). Bugs found are opened as issues, one at a time | Results and commands in docs |
| 19 | **User docs** | A short user guide and a "migrating from PMDtools" page: each PMDtools option and its pmdshodh equivalent, and the ss threshold scale (PMDtools 3 ≈ default 1.6 on two mtDNA libraries). design.md and features.md are marked as dated design records | Both pages linked from the README |

## Release plan (agreed 2026-12-03)

From a review of what users of PMD filtering need: the PMDtools issue tracker, nf-core/eager issues, the SPAAM ancient metagenomics textbook, and newer tools (bamdam, metaDMG, AdDeam, ngsBriggs). It was compared with features.md and design.md; the analysis itself stayed in the discussion.
- **0.4.0:** milestones 15–19, and 14 (the bamdam test) because a pass adds JSON fields. Then `format_version` is frozen with a compatibility policy (a milestone 13 criterion), and 0.4.0 is released.
- **Milestone 9** waits for HPC access.
- **Beta:** milestone 13's criteria. The outside-user criterion needs outreach; where and what to post is a user decision.
- **1.0 (proposed):** the CLI, outputs and JSON stay stable within 1.x, with a deprecation policy; an nf-core/eager release ships pmdshodh; several months of outside use with no correctness bug; milestone 11 posted with a DOI.
- **Not planned:** the PMDtools options features.md marks "later" (length and GC filters, `--noCpG`, `--notreverse`, `--perc_identity`, `--basic`, `--terminal`, `--customterminus`, `--platypus`, `--printalignments`). No pipeline or user was found using or asking for them; a request reopens one.

## Open items carried forward
- Real single-stranded library for parity testing: done without UDG treatment (2026-11-17, CHANGELOG.md) and USER-treated (I19359, ENA ERR7195621; compat equals PMDtools in ss and ss `--UDGhalf`, docs/audit-0.3.md §8.1, 2026-11-21).
- PMDtools UDG-half damage *table* rule: found 2026-11-20 (docs/blackbox.md 1.6d); `--pmdtools-compat` now matches it.
- eager 2.5.3 `--CpG` for non-UDG libraries: confirm by a run before reporting (your decision).
- Contact with metaDMG developers (your decision).
- Whether `filter` should regenerate MD/NM tags for CRAM input, as samtools does on decoding (your decision; design.md §11 item 8).
