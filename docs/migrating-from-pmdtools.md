# Migrating from PMDtools

pmdshodh uses the scoring model of PMDtools 0.60 and accepts PMDtools option names as aliases. This page maps each PMDtools option to its pmdshodh equivalent. For a first run, see the [user guide](user-guide.md). It describes the latest release; changes made since are listed under `[Unreleased]` in the [CHANGELOG](../CHANGELOG.md).

## A typical pipeline

PMDtools reads SAM on stdin and needs MD tags. nf-core/eager 2.5.3, for example, filters with ([features.md](features.md) §2.2):

```bash
samtools calmd in.bam ref.fa | pmdtools --threshold 3 --header | samtools view -Sb - > out.bam
```

pmdshodh reads BAM directly, and takes the reference bases from the FASTA with `-r` instead of MD tags:

```bash
pmdshodh filter -t 3 -@ 8 -r ref.fa in.bam -o out.bam
```

If every mapped read already has an MD tag, `-r` can be left out:

```bash
pmdshodh filter -t 3 -@ 8 in.bam -o out.bam
```

Damage tables, as in eager 2.5.3's damage step (`pmdtools --deamination --range 10 -n 10000` with its defaults):

```bash
pmdshodh damage --range 10 -n 10000 -r ref.fa in.bam -o damage.json
```

Differences to expect:

- Kept reads are written unchanged; from CRAM, missing MD and NM tags are added. A `calmd | pmdtools` pipe rewrites MD and NM in the output ([features.md](features.md) §2.4).
- The output has an `@PG` line, and `--header` is not needed. It is accepted and ignored.
- `filter` keeps reads with a score of at least the threshold (`>=`).
- Results go to a JSON run summary instead of PMDtools' tables (see `damage` and `--summary`).

## Options

Subcommands: `filter` keeps reads, `score` writes per-read scores, `damage` writes the JSON summary only. "All" means `filter`, `score` and `damage`.

| PMDtools | pmdshodh | Notes |
|---|---|---|
| (default model) | `--library ds` | Default. |
| `--ss` | `--library ss` (`--ss` accepted) | Scores are lower than PMDtools' (see below). |
| `--UDGminus` | `--treatment none` (`--UDGminus` accepted) | Default. |
| `--UDGhalf` | `--treatment half` (`--UDGhalf` accepted) | CpG sites plus the terminal base. |
| `--UDGplus`, `--CpG` | `--treatment full` (`--UDGplus`, `--CpG` accepted) | CpG sites only. |
| `--PMDpparam` | `--pmd-p` (alias accepted) | Default 0.3. |
| `--PMDconstant` | `--pmd-c` (alias accepted) | Default 0.01. |
| `--polymorphism_ancient` | `--pi-ancient` (alias accepted) | Default 0.001. |
| `--polymorphism_contamination` | `--pi-contamination` (alias accepted) | Default 0.001. |
| `-m`, `--requiremapq` | `-m`, `--min-mapq` (alias accepted) | All. |
| `-q`, `--requirebaseq` | `-q`, `--min-baseq` (alias accepted) | All. Ignores bases below it. |
| `--noclips` | `--no-clips` (alias accepted) | All. |
| `--noindels` | `--no-indels` (alias accepted) | All. |
| `-t`, `--threshold` | `filter -t`, `--threshold` | Keeps score >= X. |
| `--upperthreshold` | `filter --upper-threshold` (alias accepted) | Keeps score < X. Reads with no informative sites are not kept, unlike PMDtools; `--pmdtools-compat` keeps them. |
| `--header` | not needed | pmdshodh always writes the header. The option is accepted and ignored (it is not shown in `--help`). |
| `--writesamfield` | `filter --tag --tag-name DS` | Writes `DS:Z` with 3 decimals. The default tag is `pm:f` (`--tag` alone). |
| `-p`, `--printDS` | `score` | TSV with `read_name`, `flag`, `pmds`, `n_sites`. It has the read name and flag, which `--printDS` lacks, and no likelihood columns. |
| `-d`, `--deamination` | `damage` | Substitution counts by position in the JSON run summary. |
| `--range` | `--range` | All; default 30. |
| `--first` | in the JSON run summary | First-base C→T rate with its standard error. It crashes in PMDtools 0.60 ([features.md](features.md) §1.4). |
| `--stats` | stderr summary and JSON | Replaced by the run summary ([features.md](features.md) §1.4). |
| `-n`, `--number` | `damage -n`, `--max-reads` (alias accepted) | `damage` only. |
| (none) | `--skip-flags LIST` | New. PMDtools scores every read, and so does pmdshodh unless you ask. |
| `--samtoolspath` | not offered | pmdshodh reads BAM directly. |
| `--dry` | not offered | Out of scope ([features.md](features.md) §1.3). |
| `-r`, `--refseq` | not mapped | Its role was left open in [features.md](features.md) and not tested ([blackbox.md](blackbox.md)). pmdshodh's `-r` is a different option: the indexed reference FASTA that replaces MD tags. |
| `--adjustss`, `--PMDSprim`, `--PMDSprimthreshold` | not offered | Left open in features.md and not tested (blackbox.md). |
| `--Ecoli`, `--EcoliCpG`, `--Leipzigsimple` | not offered | Undocumented and niche (features.md §1.1). |
| `--noCpG`, `--onlyclips`, `--nodeletions`, `--noinsertions`, `--onlydeletions`, `--onlyinsertions`, `--notreverse`, `-c`, `--chromosome`, `--readlength`, `--minlength`, `--maxlength`, `--minGC`, `--maxGC`, `--perc_identity` | not offered | Marked "later" in features.md. Not planned: no pipeline or user was found using or asking for them ([roadmap.md](roadmap.md), Release plan). A request reopens one. For a region, select it with samtools before pmdshodh. |
| `-b`, `--basic`, `--terminal`, `--customterminus` | not offered | Same as the row above. |
| `--platypus`, `--estimate`, `--estimatebase`, `--basecomposition`, `--printalignments`, `--verbose` | not offered | Same as the row above. |
| `-a`, `--adjustbaseq`, `--adjustbaseq_all`, `--maskterminaldeaminations`, `--maskterminalbases`, `--maskss`, `--flagss` | not offered | Out of scope: they change base qualities or bases, and pmdshodh never alters kept reads. features.md names mapDamage rescaling, bamUtil trimBam and pmd-mask for these jobs. |

The PMDtools options listed here are those in the survey in [features.md](features.md) §1 (2026-11-11).

## Default mode or `--pmdtools-compat`

By default, pmdshodh fixes PMDtools' known errors, so a few scores differ. `--pmdtools-compat` reproduces PMDtools 0.60 exactly, including those errors, for comparisons.

- Use the default for new work. The README lists every difference that changes scores ([Differences that change scores](../README.md#differences-that-change-scores)) and those that prevent crashes or data loss ([Differences that prevent crashes or data loss](../README.md#differences-that-prevent-crashes-or-data-loss)).
- Use `--pmdtools-compat` to compare with earlier PMDtools results, or to keep thresholds tuned on PMDtools' single-stranded scores.
- Double-stranded libraries: default and compat kept nearly the same reads in the audit runs, so thresholds carry over. The largest difference was 4.4% fewer reads at threshold 3, on one library with `--treatment half` ([default-vs-compat.md](default-vs-compat.md)).

## Single-stranded threshold scale

PMDtools `--ss` counts every C site twice. pmdshodh by default counts it once, so single-stranded scores are lower. On two mtDNA libraries, a PMDtools threshold of 3 matched about 1.6 in default mode, and 5 matched about 2.8. Default mode separated ancient from modern reads as well as compat did, so this is a change of scale ([default-vs-compat.md](default-vs-compat.md)).

The match comes from two libraries only. Check it on your own data with the counts at thresholds 1, 2, 3 and 5 that every run reports, or use `--pmdtools-compat` to keep PMDtools' scale.
