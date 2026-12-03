# Damage-curve study: results

The study plan is docs/damage-curve-study.md. This file collects its results with the commands that produced them. Section 5 holds the conclusions and the decisions on what follows: C1–C5 were accepted as recommended on 2026-11-24.

## 1. The tools are checked

The tools live in tests/sim (Python 3, standard library only):
- **simulate.py:** writes damaged and undamaged reads with a truth file.
- **check_tables.py:** checks pmdshodh's damage tables against the simulator's rates.
- **score.py:** the oracle scorers.

The checks were run 2026-11-24 with pmdshodh 0.3.3 (PyPI) under WSL Ubuntu 24.04, Python 3.12.

### 1.1 pmdshodh's damage tables show the simulated rates

For each configuration below, 100,000 reads were simulated on a random 1 Mb contig. pmdshodh's `damage` tables of the file were then compared with the expected rate at every position within the range (30) from both ends:
- ds: 5′ C→T and 3′ G→A;
- ss: C→T at both ends.

The expectation mixes damaged and undamaged reads by their length distributions, counts sites as pmdshodh does under each treatment, and adds sequencing errors from the base qualities.

| Run | Library, treatment | Damage model | Undamaged share | Largest \|z\| over 60 positions |
|---|---|---|---|---|
| base | ds, none | geometric A 0.30, q 0.30, C 0.01 | 0.5 | 2.20 |
| ss | ss, none | geometric | 0.5 | 3.24 |
| half | ds, UDG-half | terminal excess (+0.10 at the terminal base) | 0.5 | 2.42 |
| full | ds, full UDG | geometric | 0.5 | 2.43 |
| obs | ds, none | observed: BER11_L_NOuser's profile | 0.5 | 2.30 |
| sshalf | ss, UDG-half | geometric; undamaged reads longer (mean 70 bp) | 0.8 | 2.45 |
| sshalf2 | ss, UDG-half | terminal excess | 0.2 | 2.12 |

Every position is within 4 standard errors. With 420 positions in all, a largest |z| of 3.24 is what chance gives.

```
py -3 -I tests/sim/simulate.py --out base --seed 1
pmdshodh damage --quiet base.sam -o base.damage.json
py -3 -I tests/sim/check_tables.py base base.damage.json
```
The other runs add `--library`, `--treatment`, `--model`, `--observed`, `--undamaged` and `--undamaged-length-mean` as in the table, with seeds 2 to 7. `damage` gets the same `--library` and `--treatment`.

An eighth run, **mt**, used the human mtDNA reference (rCRS, `--fasta`, with its N at position 3107), ds UDG-half, and `--divergence 0.001`. Its largest |z| was 3.54.

**Split by population.** Pooled rates look the same for "half the reads damaged" and "every read damaged at half the rate". So each file's damaged reads (`_D`) and undamaged reads (`_U`) were also run through `damage` separately, and checked with `--population`:
- Damaged reads match the damaged-only expectation: largest |z| 2.06–3.32 across the eight runs.
- Undamaged reads show sequencing errors (and divergence) only: largest |z| 1.77–3.91.

**CpG density.** The random contig (GC 0.42) has a CpG at 4.4% of positions; the rCRS has 2.6%, and the human nuclear genome about 1%. UDG-half and full runs on the random contig therefore score more CpG sites than real data would. The study's treated runs use the rCRS.

### 1.2 The oracle scorer reproduces pmdshodh's score

score.py with `--curve pmdtools` (P 0.3, C 0.01) was run against `pmdshodh score` with the same `--library` and `--treatment` on all eight files: 800,000 reads.
- Scores: largest difference 0.
- Site counts: no read differs.

The oracle therefore selects the same sites and computes the same terms as pmdshodh. On **base**, whose true curve is PMDtools' default (A = q = 0.3, C = 0.01), `--curve true` gives the same scores as `--curve pmdtools` (largest difference 0). That checks the true-curve path, including the swap of the 5′ and 3′ curves on reverse reads.

### 1.3 The ceiling scorer

`--curve true` alone keeps pmdshodh's null model (0.1% damage, π 0.001), which the simulated undamaged reads do not follow: they carry sequencing errors only (and divergence when it is set). A fitted curve could therefore beat it, so it is not a ceiling.

The ceiling is `--curve true --null exact --length`. This is the exact log-likelihood ratio of the simulator's own model on the sites pmdshodh scores, plus the read-length term.

An exact likelihood ratio s must satisfy E[exp(−s)] = 1 over damaged reads. Measured on each file (100,000 reads, about half of them damaged):

| Run | base | ss | half | full | obs | sshalf | sshalf2 | mt |
|---|---|---|---|---|---|---|---|---|
| Mean exp(−s), damaged reads | 1.007 | 1.009 | 0.997 | 1.004 | 1.000 | 0.974 | 1.001 | 1.000 |

The mirror check, mean exp(s) over undamaged reads, is heavy-tailed: a few undamaged reads with several sequencing errors at C sites carry very large ratios. Its values (0.86–2.14) are too noisy to check against.

Two limits of the ceiling:
- **It ignores divergence**, which the mt run has. Its mean of 1.000 shows the effect is small at 0.001.
- **It covers only the sites pmdshodh scores.** With ss UDG-half, the 3′ terminal C that is not at a CpG is damaged in the simulation but not scored, so it adds nothing.

The oracle in 1.3 had no divergence. In step 3 the exact model gained it: the sample carries the reference base, or with probability `--divergence` another one. Without it, an undamaged read that carries a diverged C/T looks like overwhelming evidence of damage. The ceiling then fell *below* the default on the first base-case run, which exposed the gap.

### 1.4 Open point for the observed-profile runs

Observed profiles come from pooled real libraries, so they already include their undamaged reads. The simulator applies such a profile to damaged reads only, and then adds undamaged reads, which dilutes it twice. Before the observed-profile runs (study step 4), the profile is either rescaled, or the runs are reported as testing its shape only. Decided 2026-11-24: shape only, scaled to a fixed terminal level (section 3).

## 2. Core runs (study step 3, 2026-11-24)

Each case has 400,000 simulated reads with divergence 0.001. The base case is:
- damage: A 0.30, q 0.30, C 0.01, geometric (PMDtools' default curve);
- undamaged share 0.5;
- reads: lognormal lengths, mean 45 bp and sd 15, the same for both populations;
- library: ds, no UDG, on a random contig.

Each other case changes one thing. UDG-half runs use the rCRS (1.1). The base case was run with three seeds.

The scorers (docs/damage-curve-study.md section 5) are:
- **default:** pmdshodh, P 0.3, C 0.01;
- **fitted:** pmdshodh with P = q, where q is fitted to the run's own damage tables by `tests/sim/fit.py`;
- **true curve:** the simulator's curve, with pmdshodh's null model;
- **oracle:** the exact likelihood ratio, the ceiling;
- **+length:** the oracle plus the read-length term.

The measure is the share of damaged reads kept when each scorer removes the same share of undamaged reads as the default does at threshold 3. The default removes 99.82–99.96% of undamaged reads at threshold 3, so this compares the scorers where filtering is actually used.

| Case | Default kept | Fitted | True curve | Oracle | +length | Fitted q |
|---|---|---|---|---|---|---|
| base, seed 11 | 31.1% | +0.0 | 0 | +0.7 | +0.7 | 0.331 |
| base, seed 12 | 30.9% | −0.3 | 0 | +1.2 | +1.2 | 0.328 |
| base, seed 13 | 30.6% | −0.4 | 0 | +0.9 | +0.9 | 0.328 |
| A 0.05 | 7.6% | −0.0 | +1.0 | +1.5 | +1.5 | 0.321 |
| A 0.15 | 17.4% | −0.1 | +0.6 | +1.2 | +1.2 | 0.325 |
| A 0.45 | 42.6% | −0.2 | −0.2 | +0.7 | +0.7 | 0.329 |
| q 0.20 | 36.9% | +0.7 | +0.9 | +2.4 | +2.4 | 0.236 |
| q 0.45 | 24.9% | −0.1 | +0.1 | +0.7 | +0.7 | 0.470 |
| q 0.60 | 20.5% | +0.4 | +0.5 | +0.8 | +0.8 | 0.613 |
| terminal excess +0.10 | 33.9% | −0.1 | +0.1 | +0.7 | +0.7 | 0.367 |
| undamaged 0.2 | 30.7% | +0.0 | 0 | +0.4 | +0.4 | 0.329 |
| undamaged 0.8 | 31.0% | −0.1 | 0 | +1.0 | +1.0 | 0.328 |
| long reads (mean 80 bp) | 31.0% | +0.0 | 0 | +1.8 | +1.8 | 0.302 |
| undamaged reads longer (mean 70 bp) | 30.8% | −0.2 | 0 | +0.4 | **+5.4** | 0.329 |
| ss | 30.2% | −0.2 | 0 | +1.6 | +1.6 | 0.341 |
| ds UDG-half, rCRS | 15.9% | −0.0 | 0 | +0.3 | +0.3 | 0.349 |
| ss UDG-half, rCRS | 9.9% | +0.0 | 0 | +0.7 | +0.7 | 0.348 |

The other columns are percentage points relative to the default. "0" means the true curve is the default curve.

How precise the measure is: across the three base seeds, the default ranges 30.6–31.1% and the oracle's gain 0.7–1.2 points. Differences under about 0.5 points are noise.

What the runs show:
1. **No change to the damage curve is worth making.** The ceiling for any change to the curve or the null model is the oracle. It gains 0.3–2.4 points over the default, at most 2.4 (shallow decay, q 0.2), against the agreed margin of 5 (S3). The true curve under pmdshodh's null gains at most 1.0 point.
2. **Fitting P gains nothing.** The fitted scorer is within ±0.7 points of the default in every case. It also recovers q only roughly (0.236 for 0.20, 0.613 for 0.60, about 0.33 for 0.30): the fit's background soaks up the floor C, as on real data (section 2.1 of the study).
3. **The read limits what any scorer can find, not the model.** At this removal rate even the oracle keeps only 9–43% of damaged reads. Most damaged reads carry too few damaged bases to be told from undamaged ones. The ROC areas of all scorers agree to within 0.01 in every case without a length difference.
4. **Read length is the only lever above the margin, and only when the populations differ in length.** With undamaged reads 25 bp longer on average, the length term adds 5.0 points over the oracle (+5.4 over the default). With equal length distributions it adds nothing. Its value in real data depends on how far endogenous and contaminant lengths differ, which this study does not know.

Commands (pmdshodh 0.3.3; WSL Ubuntu 24.04, Python 3.12):
```
PMDSHODH=pmdshodh tests/sim/run_case.sh base1 --seed 11 --reads 400000 --divergence 0.001
```
The other cases add `--amplitude`, `--decay`, `--model terminal`, `--undamaged`, `--length-mean 80 --length-sd 25`, `--undamaged-length-mean 70 --undamaged-length-sd 25`, `--library ss`, and `--treatment half --fasta rCRS.fa`, with seeds 12–82. `tests/sim/evaluate.py` gives each case's numbers.

## 3. Real damage shapes (study step 4, 2026-11-24)

The damaged reads take their damage from five real libraries' tables, by shape only. Each profile is scaled so the 5′ terminal base has 31% damage, the default curve's value (`--observed-terminal 0.31`). Everything else is as in the base case: 400,000 reads, divergence 0.001, undamaged share 0.5, mean length 45 bp.

The profile is the C→T rate (ds 3′: G→A) minus, at each position, the transition that damage does not cause there (`--observed-background transition`):
- ds: 5′ G→A and 3′ C→T;
- ss: G→A at both ends.

This also removes divergence from the reference. A first attempt subtracted only the transversion rate. It left BER11's interior G→A of about 1.7%, which is divergence from the horse reference, inside the "damage", and inflated BER11's ceiling to +9.2. That attempt is not reported further.

Single-stranded tables pool reads of every length, so a short read's 5′ table also holds damage from its 3′ end. `simulate.py` unmixes them using the library's own length histogram, solving for the per-end curves whose pooled expectation matches the tables. In the interior the two ends cannot be told apart: UKY001's interior damage moves wholly to the 3′ curve. Its total, about 7% C→T throughout the molecule against 0.12% G→A, is what matters for scoring.

| Profile (source) | Scaled shape, 5′ z = 1, 2, 3, 5, 10, 20, 30 | Default kept | Fitted | True curve | Oracle |
|---|---|---|---|---|---|
| BER11_L_NOuser (ds, no UDG) | 0.31, 0.21, 0.17, 0.14, 0.06, 0.04, 0.02 | 30.3% | +1.2 | +3.0 | +4.3 |
| JK2782 (ds, no UDG) | 0.31, 0.16, 0.14, 0.05, 0.05, 0.02, 0.00 | 29.6% | +0.1 | +1.8 | +2.3 |
| I8525 (ds, UDG-half, rCRS) | 0.31, 0.20, 0.08, 0.03, 0.01, 0.00, 0.00 | 14.5% | −0.0 | −0.0 | +0.1 |
| UKY001.B0102 MT (ss, no UDG) | unmixed 5′: 0.31, 0.15, 0.07, 0.06, 0.02, 0, 0; 3′: 0.26 at the end, 0.10 at z = 20–30 | 46.7% | +0.7 | +5.1 | **+6.2** |
| I19359 (ss, USER) | 0.31, then 0 (3′: 0.27, 0.17, then 0) | 14.7% | +0.1 | +0.3 | +0.4 |

The measure and the columns are as in section 2. The UKY001 shape is given in the scaled units (unmixed 0.223 at z = 1, times 0.31/0.223).

**Raising PMDtools' floor C** (`--PMDconstant`, an existing option) with P kept at 0.3:

| Profile | C 0.02 | C 0.035 | C 0.05 | C 0.07 | Oracle |
|---|---|---|---|---|---|
| UKY001 (ss) | +2.0 | +3.2 | +4.3 | +4.2 | +6.2 |
| BER11 (ds) | +1.6 | +1.7 | +1.7 | +0.9 | +4.3 |

What the real shapes show:
1. **Real shapes leave more room than the geometric curve,** because real profiles have long interior tails that PMDtools' C = 0.01 underweights.
2. **For ds libraries, the room stays under the margin.** The ceiling is +0.1 to +4.3 for the three ds profiles and +0.4 for the USER-treated ss one.
3. **One profile clears the margin: UKY001,** untreated single-stranded, at +6.2 (true curve +5.1). Its about 7% interior C→T is the reason. A higher floor alone, `--PMDconstant 0.05`, recovers +4.3 of it. Fitting P recovers +0.7.
4. **Fitting P stays within +1.2 everywhere.**

Caveats:
- Each shape is scaled to one terminal level.
- The ss unmixing is not unique in the interior.
- These are shapes in simulated reads, not real reads. Step 5, the labelled real-read mixture, can check the UKY001 result directly, since it is itself an untreated ss library.

Commands:
```
PMDSHODH=pmdshodh tests/sim/run_case.sh tUKY001 --seed 93 --reads 400000 --divergence 0.001 \
    --model observed --observed UKY001_MT.damage_ss.json --observed-terminal 0.31 \
    --observed-background transition --library ss
pmdshodh score --quiet --library ss --PMDconstant 0.05 uk.sam -o uk.c0.05.tsv
```
Seeds: BER11 91, JK2782 92, UKY001 93, I19359 94, I8525 95 (`--treatment half --fasta rCRS`).

## 4. Real reads with known labels (study step 5, 2026-11-24)

The mixture uses real ancient and real modern reads on the human mtDNA, so the label is each read's origin:
- **Ancient:** UKY001.B0102 MT, an untreated single-stranded library (ENA ERR3991018; 281,906 reads), used as it is.
- **Modern:** NA12878's mtDNA reads from 1000 Genomes phase 3. Only the `MT` region of `NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam` was fetched with `samtools view` (21.5 MB, 336,018 records, md5 `de47c7a8972efd40a74da6ef9ad1fdfd`). Its `MT` contig is the rCRS, the reference UKY001 was aligned to.

`tests/sim/mix_real.py` draws 100,000 reads of each:
- The modern reads with an all-match CIGAR are cut to one window each, with a length drawn from the ancient reads' own lengths.
- The two groups end up alike in length (mean 51.8 and 51.9 bp) and base quality (mean 38.9 and 38.4).
- MD tags are dropped, and pmdshodh takes reference bases from the rCRS (`-r`), in ss mode.

The fitted scorer's P is the decay fitted to UKY001's own damage table (q = 0.203). The measure is as before: ancient reads kept when each scorer removes the same share of modern reads as the default does at threshold 3. That share is 99.86% (seed 101) and 99.87% (seed 102).

| Scorer | Kept, seed 101 | Seed 102 |
|---|---|---|
| default (P 0.3, C 0.01) | 41.7% | 41.8% |
| fitted P = 0.203 | +1.0 | +1.2 |
| `--PMDconstant 0.02` | +1.4 | |
| `--PMDconstant 0.035` | +3.4 | +3.3 |
| `--PMDconstant 0.05` | +3.3 | +3.5 |
| `--PMDconstant 0.07` | +3.6 | +3.6 |
| `--PMDconstant 0.1` | +3.4 | |

The real reads agree with the simulated UKY001 shape (section 3: C 0.05 +4.3, fitted P +0.7). Raising the floor C to 0.035–0.07 keeps about 3.5 points more ancient reads at the same removal of modern reads. The gain is flat across that range. Fitting P keeps about 1 point more.

Caveats:
- The ancient library carries its own unknown share of modern contamination, labelled "ancient" here, so every kept rate understates. The comparisons between scorers stand.
- The modern windows come from anywhere in 101 bp reads, not from molecule ends.
- This is one library and one modern sample.

Commands:
```
samtools view -b -o NA12878.MT.bam https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/data/NA12878/alignment/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam MT
samtools view UKY001.B0102.MT.bam > uky.sam; samtools view NA12878.MT.bam > na.sam
py -3 -I tests/sim/mix_real.py --ancient uky.sam --modern na.sam --contig MT --length 16569 --reads 100000 --seed 101 --out mix
pmdshodh score --quiet --library ss -r rCRS.fa --PMDconstant 0.05 mix.sam -o c0.05.tsv
py -3 -I tests/sim/evaluate.py default=default.tsv c0.05=c0.05.tsv
```

## 5. Conclusions and proposal (study step 6, 2026-11-24)

### 5.1 What the study found

Gains below are percentage points of damaged (ancient) reads kept at the default's removal of undamaged (modern) reads, against the agreed margin of 5 (S3).

| Question | Answer | Evidence |
|---|---|---|
| Does fitting P (the original milestone) help? | **No: about +1 at most** | −0.4 to +0.7 in 17 simulated cases; ≤ +1.2 on real shapes; +1.0 to +1.2 on real reads |
| How much room does any damage curve leave on ds libraries? | **Under the margin** | Ceiling +0.3 to +2.4 (geometric curves), +0.1 to +4.3 (real shapes) |
| Is there room anywhere? | **Untreated ss libraries** | UKY001 shape: ceiling +6.2, true curve +5.1 |
| What captures it? | **The floor C, an existing option** | `--PMDconstant` 0.035–0.07: +4.3 on the simulated shape; +3.3 to +3.6 on real reads |
| What limits filtering? | **The reads themselves** | Even the ceiling keeps 9–43% of damaged reads at this removal rate; most carry too few damaged bases |
| Does read length help? | **Only if the two populations differ in length** | +5.0 over the ceiling with a 25 bp difference; 0 without |

The default score is within 0.3–2.4 points of the best possible on ds libraries with geometric damage, and within 4.3 on the real ds shapes tested. pmdshodh's default stays as it is.

### 5.2 Decisions (accepted as recommended, 2026-11-24)

| # | Decision | Options |
|---|---|---|
| C1 | The fitted-P plan | **Close it: no `--fit`, no `--fit-from`, no summary change.** The study is the milestone's result / implement it anyway as a small opt-in |
| C2 | The floor C for untreated ss libraries | **Document it:** a short note in the docs that untreated single-stranded libraries with high interior C→T may keep 3–4 percentage points more of their ancient reads with `--PMDconstant 0.05`, measured on one library (section 4); no default changes / no docs change until a second library confirms it |
| C3 | Estimating C from the data | **Not now.** For ds libraries the gain is small, and C cannot be separated from the background in the damage tables (study section 2.1). Revisit if a second untreated ss library shows the same gain / write a design note for an ss-only estimate, using G→A as the background |
| C4 | Read length as evidence | **Not now.** Its value depends on how far endogenous and contaminant lengths differ, which varies by sample and is unknown here. It would also be a model change. Revisit with real length data / write a design note now |
| C5 | Milestone 6 status | **Done:** the roadmap row records the result and links here; the README's validation section links here only if C2 adds user-facing guidance / keep the milestone open for C3 or C4 |

### 5.3 What stays in the repository

- **tests/sim:** the simulator, the checks, the scorers, the fit, the evaluation and the real-read mixer. They can be rerun to answer the same questions for new damage shapes or libraries.
- **This file:** every number above, with its commands and seeds.
- **Not committed:** the simulated reads and the downloaded NA12878 slice. Both are rebuilt by the commands above.

## 6. More untreated single-stranded libraries (milestone 10, 2026-12-03)

Section 4 measured `--PMDconstant 0.05` on one library, and decision C2 documented it as a one-library result. Milestone 10 repeats the measure on a second library. The roadmap's criteria for that library are:
- it is public;
- its paper states no UDG/USER treatment;
- it was built with an ss protocol;
- it has at least 1 M mapped reads;
- it comes from another lab than UKY001.

The cancel rule: a gain of 3 points or more keeps the README note; under 2 qualifies or withdraws it. Section 6.1 is the library that meets every criterion. Section 6.2 is a library measured first that misses two of them; it is kept as more data.

### 6.1 Ancient wolf SC19.MCJ015, library MCJ066-2 (meets the criteria)

**Library.** Library MCJ066-2 of SC19.MCJ015, a Pleistocene wolf from the Yukon, from Bergström et al. 2022 (Nature 607:313, doi:10.1038/s41586-022-04824-9).
- **Where it was built:** the UCSC Paleogenomics Lab, with the single-stranded SCR protocol (Kapp, Green and Shapiro 2021, J. Hered. 112:241).
- **Treatment:** the paper names USER enzyme only for other labs' double-stranded libraries. The SCR ligates adapters to the native molecules and, its paper says, must be amplified with a uracil-tolerant polymerase.
- **Data:** ENA PRJEB42199, analysis ERZ7932076. It is one BAM for the sample on CanFam3.1, with the reads of libraries MCJ066-1 and MCJ066-2 (ENA center: the Francis Crick Institute, where it was sequenced).
- **What was read:**
  - `chrM`, `chr33` and `chr34` were fetched over HTTPS with the BAM's index, and the reads of library MCJ066-2 were taken (`samtools view -l`).
  - That gives 1,438,894 reads: 584,412 on chr33, 844,979 on chr34 and 9,503 on chrM.
  - MD tags were recomputed with `samtools calmd` against those three sequences from UCSC canFam3. It changed MD only where the reference has N.

**Damage** (mapping quality ≥ 25, length ≥ 35 bp, one read per strand, start and length; as in section 4):

| Sequence | Reads | 5′ first base | 5′ interior | 3′ first base | 3′ interior | G→A interior |
|---|---|---|---|---|---|---|
| chr33 | 510,196 | 18.7% | 3.9% | 17.8% | 3.9% | 0.20% |
| chr34 | 737,661 | 18.8% | 4.0% | 17.7% | 4.0% | 0.21% |
| chrM | 8,336 | 18.8% | 7.9% | 17.2% | 7.4% | 3.8% |

C→T at both ends and flat G→A are the pattern of an untreated ss library. On chrM, the 3.8% G→A is the wolf mtDNA's difference from the dog reference, not damage. That difference would raise the ancient reads' interior C→T and not the modern dog's, so the mixture uses the nuclear chromosomes instead.

**Parity.** `--pmdtools-compat --library ss` against PMDtools 0.60 `--ss` (pmdshodh at a109c5b), on all 1,438,894 reads:
- Scores (`--printDS`): largest difference 9.2 × 10⁻¹⁴.
- `--threshold 3`: both keep the same 487,360 reads, and the records are identical.

**Mixture.** As in section 4, on one chromosome at a time.
- **Modern reads:** a modern dog, 154H-Dog (host tissue in the CTVT mtDNA study, ENA PRJEB13152, analysis ERZ296117, bwa on CanFam3.1). Its reads on 33 and 34 with mapping quality ≥ 25 were used: 120,073 and 165,242 reads.
- **Divergence check:** the dog's interior C→T is 0.18–0.30% and its G→A 0.20–0.26%. That is about the wolf's interior G→A (0.20–0.21%), so differences from the reference add about the same to both populations.
- **Size:** 100,000 reads of each population per run.

At threshold 3 the default removes 99.74% and 99.77% of the modern reads on chr33, and 99.64% on chr34. Gains are percentage points of ancient reads kept at that removal:

| Scorer | chr33, seed 101 | chr33, seed 102 | chr34, seed 101 | chr34, seed 102 |
|---|---|---|---|---|
| default (P 0.3, C 0.01) | 26.85% | 26.81% | 27.21% | 27.48% |
| `--PMDconstant 0.02` | +0.47 | +0.42 | +0.36 | +0.33 |
| `--PMDconstant 0.035` | −0.87 | −1.10 | −0.89 | −1.11 |
| `--PMDconstant 0.05` | −2.39 | −2.78 | −2.59 | −2.66 |
| `--pmdtools-compat` | +0.01 | −0.33 | −1.77 | −0.36 |

Caveats:
- These are nuclear reads, where UKY001 (section 4) and ZKU002 (6.2) are mtDNA.
- One modern sample, whose paired-end reads are cut to the ancient lengths.
- The library's own modern contamination is unknown and counted as ancient, so kept rates understate; the comparisons between scorers stand.

### 6.2 ZKU002.A0102 mtDNA (misses two criteria; kept as more data)

**Library.** ZKU002.A0102 from Zlatý kůň (ENA PRJEB39040, run ERR5343087): single-stranded and not UDG-treated per its ENA record ("SingleStranded_noUDG"), shotgun, aligned to hg19 with the rCRS as `chrMT` (16,569 bp).
- Only `chrMT` was read. It was fetched over FTP with the run's index: 33,136 records.
- Reads with mapping quality ≥ 25 and length ≥ 35 bp were kept, one per strand, start and length: 26,753 reads, renamed to `MT`.
- Two of the roadmap's criteria are not met. The mtDNA has 26,753 reads, not 1 M. The library comes from the same institutes as UKY001 (ENA center: MPI for Evolutionary Anthropology and MPI for the Science of Human History).
- La Ferrassie 8 (ENA ERR4007890), untreated, was tried first and dropped: 2,284 reads after removing duplicates.

**Damage** (`pmdshodh damage --library ss -r rCRS.fa`; interior = positions 11–25):

| Library | 5′ first base | 5′ interior | 3′ first base | 3′ interior | G→A interior |
|---|---|---|---|---|---|
| UKY001.B0102 MT | 28.0% | 6.6% | 19.5% | 7.8% | 0.12% |
| ZKU002.A0102 MT | 35.6% | 3.7% | 32.1% | 3.7% | 0.13% |

**Parity.** `--pmdtools-compat --library ss` against PMDtools 0.60 `--ss` (pmdshodh at a109c5b), on all 26,753 reads:
- Scores (`--printDS`): largest difference 7.1 × 10⁻¹⁴.
- `--threshold 3`: both keep the same 11,386 reads, and the records are identical.

**Mixture.** As in section 4, with the same NA12878 slice, but with 25,000 reads of each population (the library has 26,753). At threshold 3 the default removes 99.84% (seed 101) and 99.86% (seed 102) of the modern reads:

| Scorer | Seed 101 | Seed 102 |
|---|---|---|
| default (P 0.3, C 0.01) | 34.42% | 34.84% |
| `--PMDconstant 0.02` | +0.85 | +1.21 |
| `--PMDconstant 0.035` | −0.82 | +0.42 |
| `--PMDconstant 0.05` | −1.65 | −1.02 |
| `--pmdtools-compat` | −0.70 | −0.54 |

Caveats: mtDNA only, 25,000 reads per population, and one modern sample, as in section 4.

### 6.3 Result

- **`--PMDconstant 0.05` against the default:**
  - on the wolf library, which meets the criteria: 2.4–2.8 points fewer ancient reads kept;
  - on ZKU002: 1.0–1.7 points fewer;
  - on UKY001: 3.3–3.5 points more.

  Under the cancel rule the README note stays qualified: the setting helped one of three libraries, so the default is kept unless a test on your own data shows a gain.
- **Interior C→T:** it is about 4% in the two libraries where 0.05 lost (3.7% and 3.9–4.0%), and 6.6–7.8% in UKY001, where it gained. This fits a floor C that helps only when the damage far from the ends is near or above it. Three libraries cannot show that this is the cause.
- **Estimating C:** no C helps by 2 points or more on either new library. The best is `--PMDconstant 0.02`: +0.33 to +0.47 on the wolf and +0.85 to +1.21 on ZKU002. Decision C3, estimating C from the data, stays closed: the roadmap reopens it only at +5 or more.
- **Compat:** it separates within 1.8 points of the default at equal removal, as in milestone 8 (docs/default-vs-compat.md).

### 6.4 Commands

Wolf (BAM indexes downloaded first; HTTPS region queries worked here, FTP did not):
```
W=https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ793/ERZ7932076/SC19.MCJ015.bam
D=https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ296/ERZ296117/154H-Dog.bam
samtools view -b -X -o wolf.reg.bam $W SC19.MCJ015.bam.bai chrM chr33 chr34
samtools view -b -X -o dog.reg.bam $D 154H-Dog.bam.bai MT 33 34
# canfam3.sub.fa: chrM, chr33, chr34 from https://api.genome.ucsc.edu/getData/sequence?genome=canFam3;chrom=...
samtools view -b -l MCJ066-2 wolf.reg.bam | samtools calmd -b - canfam3.sub.fa > wolf.bam
samtools view -h wolf.bam | python3 pmdtools.0.60.py --printDS --ss > wolf.pmdtools.ds
pmdshodh score --quiet --library ss --pmdtools-compat wolf.bam -o wolf.compat.tsv
samtools index wolf.bam
samtools view -q 25 wolf.bam chr33 | awk 'length($10)>=35{k=and($2,16)":"$4":"length($10); if(!(k in s)){s[k]=1; print}}' > anc.chr33.sam
samtools view -q 25 -F 0x904 dog.reg.bam 33 > dog.chr33.sam
python3 -I tests/sim/mix_real.py --ancient anc.chr33.sam --modern dog.chr33.sam --contig chr33 --length 31377067 --reads 100000 --seed 101 --out mix
pmdshodh score --quiet --library ss -r chr33.fa --pmd-c 0.05 mix.sam -o mix.c0.05.tsv
python3 -I tests/sim/evaluate.py default=mix.default.tsv c0.05=mix.c0.05.tsv
```

ZKU002 (BAM index downloaded first; HTTPS region queries failed on this server, FTP worked):
```
U=ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR534/ERR5343087/ZKU002.A0102.SG.bam
samtools view -X -b -o zk.chrMT.bam $U ZKU002.A0102.SG.bam.bai chrMT
samtools view -q 25 zk.chrMT.bam | awk 'BEGIN{OFS="\t"} length($10)>=35{k=and($2,16)":"$4":"length($10); if(!(k in s)){s[k]=1; $3="MT"; print}}' > zk.sam
( printf '@SQ\tSN:MT\tLN:16569\n'; cat zk.sam ) | samtools view -b -o zk.MT.bam -
pmdshodh damage --quiet --library ss -r rCRS.fa zk.MT.bam -o zk.damage.json
samtools view -h zk.MT.bam | python3 pmdtools.0.60.py --printDS --ss > zk.pmdtools.ds
pmdshodh score --quiet --library ss --pmdtools-compat zk.MT.bam -o zk.compat.tsv
python3 -I tests/sim/mix_real.py --ancient zk.sam --modern na.sam --contig MT --length 16569 --reads 25000 --seed 101 --out zk_s101
pmdshodh score --quiet --library ss -r rCRS.fa --pmd-c 0.05 zk_s101.sam -o zk_s101.c0.05.tsv
python3 -I tests/sim/evaluate.py default=zk_s101.default.tsv c0.05=zk_s101.c0.05.tsv
```
