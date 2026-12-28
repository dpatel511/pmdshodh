# User guide

How to run pmdshodh on a real library. The [README](../README.md) has every option and output; this page gives the order to do things in. It describes the latest release; changes made since are listed under `[Unreleased]` in the [CHANGELOG](../CHANGELOG.md). Coming from PMDtools? See [migrating from PMDtools](migrating-from-pmdtools.md).

## 1. Install

| Method | Command |
|---|---|
| Bioconda | `conda install -c conda-forge -c bioconda pmdshodh` |
| pip | `pip install pmdshodh` |
| crates.io | `cargo install pmdshodh` (Rust 1.91 or newer; builds from source) |

Prebuilt binaries and a source build are in the README ([Installation](../README.md#installation)). Check with `pmdshodh --version`.

## 2. First run

```bash
pmdshodh filter --threshold 3 sample.bam -o sample.pmd3.bam
```

This scores every read, keeps reads with a PMD score of 3 or more, and writes them as BAM. The input header is copied and an `@PG` line is added. Kept reads are not changed. The run ends with a summary on stderr.

Each read needs its reference bases. Either every mapped read has an MD tag, or you pass the reference with `-r` ([section 5](#5-bams-without-md-tags-and-cram)).

To look at the scores before filtering, write them as a table:

```bash
pmdshodh score sample.bam -o sample.scores.tsv
```

The columns are `read_name`, `flag`, `pmds` and `n_sites`.

## 3. Choose `--library` and `--treatment`

Both change the scores, so set them to match how the library was made.

| Option | Values | Default |
|---|---|---|
| `--library` | `ds` (double-stranded), `ss` (single-stranded) | `ds` |
| `--treatment` | `none` (all C/G sites), `half` (CpG sites plus the terminal base), `full` (CpG sites only) | `none` |

```bash
pmdshodh filter --threshold 3 --library ss --treatment half sample.bam -o sample.pmd3.bam
```

- The library type is never inferred from the data. The defaults are `ds` and `none`.
- After every `filter`, `score` and `damage` run, pmdshodh compares the damage pattern with your two choices. If it disagrees, the stderr summary has a note, for example that the 3′ ends show C→T more than G→A, as single-stranded libraries do. The JSON has the same call in `mode_check`.
- The note never changes the mode or the scores. With too few sites, or no clear pattern (modern DNA), there is no call and no note.
- If you get a note, check the library protocol, then rerun with the right options.

## 4. Choose a threshold

The common choice is 3 (README, [Overview](../README.md#overview)). To see what a threshold does before you commit, read the counts that every run reports: how many scored reads `filter -t T` would keep for T = 1, 2, 3 and 5. They are in the stderr summary, in the JSON (`reads.kept_at_threshold`) and in the HTML report. A `score` or `damage` run gives them without writing any alignments:

```bash
pmdshodh damage sample.bam -o sample.damage.json
```

Other points:

- **Double-stranded libraries:** default mode and `--pmdtools-compat` kept nearly the same reads in the audit runs, so published thresholds carry over. The largest difference was 4.4% fewer reads at threshold 3, on one library with `--treatment half` ([default-vs-compat.md](default-vs-compat.md)).
- **Single-stranded libraries:** scores are on a lower scale than PMDtools' (each C site counts once). On two mtDNA libraries, a PMDtools ss threshold of 3 matched about 1.6 in default mode, and 5 matched about 2.8. This is not a general rule: check it on your own data, using the counts above. To keep PMDtools' scale, add `--pmdtools-compat`. Details: [default-vs-compat.md](default-vs-compat.md).
- **Upper bound:** `--upper-threshold X` keeps reads with a score below X. Reads with no informative sites are not kept by it.
- **Other flagged reads:** by default every read is scored, whatever its SAM flags, as in PMDtools. To drop some, use `--skip-flags`, for example `--skip-flags secondary,supplementary,duplicate`. The values are `secondary`, `supplementary`, `duplicate` and `qcfail`.
- **Paired reads:** each mate is scored on its own. The summary notes this.

## 5. BAMs without MD tags, and CRAM

Without `-r`, every mapped read needs an MD tag, or the run stops with exit status 2 and names the read. With `-r`, reference bases come from the FASTA and no MD tag is needed:

```bash
pmdshodh filter --threshold 3 -r ref.fa sample.bam -o sample.pmd3.bam
```

- The FASTA must be indexed with `samtools faidx` (a bgzip FASTA also needs its `.gzi`).
- Any MD tags present are checked against the reference, and stale ones are counted.
- strobealign 0.20.0, minimap2 2.31 (`-ax sr`, without `--MD`) and bowtie2 2.5.5 (MD tags removed) were tested this way ([README](../README.md#reference-bases-md-tags-or--r)).
- Alternatively, add MD tags first: `samtools calmd -b input.bam reference.fa > input.md.bam`.
- **CRAM** input always needs `-r`, with the reference the CRAM was written against. Kept reads get the MD and NM tags that the CRAM leaves out, as with `samtools view`. CRAM is input only; `filter` writes SAM or BAM. To get CRAM, end with samtools: `pmdshodh filter -t 3 -r ref.fa in.cram -o - | samtools view -C -T ref.fa -o out.cram -`. See [Limitations](../README.md#limitations) for a masked reference, and speed.

## 6. Read the stderr summary and the JSON

The stderr summary is for people: input, read counts, skip reasons, reads kept, reads at 1, 2, 3 and 5, first-base C→T rate, files written and time. Notes flag unmerged paired mates, runs that score or keep no reads, and a damage pattern that disagrees with the mode. Use `--quiet` to turn it off. Scripts should read the JSON, not this text.

To write the JSON, use `--summary FILE` with `filter` or `score`, or `damage -o FILE`:

```bash
pmdshodh filter -t 3 --summary sample.json sample.bam -o sample.pmd3.bam
```

The sections of the JSON (`format_version` 5) are listed in the README ([JSON run summary](../README.md#json-run-summary)). Three are worth reading first:

- `reads`: input, scored, kept and removed counts, skipped reads by reason, and `kept_at_threshold`.
- `damage`: base counts by position from each molecule end, and the first-base C→T rate with its standard error. `--range N` sets how many positions (default 30).
- `mode_check`: the damage pattern against `--library` and `--treatment`.

Exit status is 0 on success, 1 on a runtime failure, and 2 for invalid options or input ([Exit status](../README.md#exit-status-and-streams)).

## 7. Make the HTML report

```bash
pmdshodh report sample.json other.json -o report.html
```

`report` reads JSON run summaries, never alignments, so run `damage` (or `filter` or `score` with `--summary`) first. It shows, per sample, the read counts, reads at 1, 2, 3 and 5, damage by position, the score histogram and read lengths. With several summaries it overlays their curves. The file has no JavaScript and needs no network, so it opens offline. See [HTML damage report](../README.md#html-damage-report-report).

## 8. Pipelines

- The JSON run summary is designed for MultiQC (README, [Overview](../README.md#overview)).
- A one-command `pmdshodh filter` replaces a `samtools calmd | pmdtools | samtools view` pipe. The README names nf-core/eager only for its test BAMs and its reference masking.
- An nf-core module and a MultiQC module are proposed in [integration-proposal.md](integration-proposal.md), a dated record. Check the nf-core and MultiQC repositories for their current status; this guide does not claim either is merged.
- In a pipe: `samtools view -h -q 30 in.bam | pmdshodh filter -t 3 - -o - | samtools sort -o out.bam`.
- Use `-@ N` to set threads (default 1). Output is identical for any N.
