# Default mode against `--pmdtools-compat`: reads kept (milestone 8, 2026-12-02)

pmdshodh's default mode corrects the PMDtools behaviours listed in the README ("Differences that change scores"); `--pmdtools-compat` reproduces them. docs/audit-0.3.md §7 shows that every read whose score differs between the modes is explained by one of those corrections. This file measures what the corrections do to the filter: which reads each mode keeps at thresholds 1, 3 and 5, and, for single-stranded libraries, whether default mode separates ancient from modern reads better or worse.

pmdshodh 0.3.4 (release binary), samtools 1.25, WSL Ubuntu 24.04.

## 1. Reads kept by each mode

`docs/benchmarks/audit_default_vs_compat.py` runs the audit's 78 runs: 26 BAMs (the six libraries of audit §7, the three ENA libraries and the many-reference BAM of §8.1, 13 aligner-sweep BAMs, and the three ss libraries again in ds mode), each with UDG none, half and full. For each run its `FLIPS` lines give each mode's kept reads (score ≥ t) and every read whose decision differs, by cause. All 237 audit checks pass.

```
python3 -I docs/benchmarks/audit_default_vs_compat.py <pmdshodh 0.3.4> <workdir>
```

**Double-stranded libraries:** the modes keep nearly the same reads.
- 43 of the 78 runs differ by under 0.5% at every threshold, and 15 of those not at all.
- The CpG wrap correction (UDG-half and full) removes up to 2.4% of compat's kept reads at threshold 1 and about 1% at 3 (aligner sweep, PE).
- The reconstruction correction (CIGARs combining I or S with D) is the largest ds effect, on BER11_L_NOuser with UDG-half: 25,095 against 26,257 reads at threshold 3 (−4.4%), and 592 against 679 at 5 (−12.8%). Untreated, the same library differs by 0.4% at most.
- Unmapped reads that keep a position, which only compat scores, add up to 114 reads (many-reference BAM, threshold 1).

**Single-stranded libraries:** default mode keeps far fewer reads. Almost every difference comes from one correction: compat counts each C site twice (the double-stranded term plus the paper's single-stranded term, SI Eq. S1); default counts it once. The same three libraries scored in ds mode differ by 0.9% at most.

| Library (ss) | Treatment | Threshold 1 | Threshold 3 | Threshold 5 |
|---|---|---|---|---|
| UKY001 1240K | none | 7.91 M / 8.16 M (−3.1%) | 5.33 M / 7.17 M (−25.7%) | 2.89 M / 5.47 M (−47.3%) |
| UKY001 1240K | half | −0.0% | −32.2% | 66,373 / 1,048,446 (−93.7%) |
| UKY001 1240K | full | −0.0% | −67.2% | −91.9% |
| UKY001 MT | none | −3.6% | −27.9% | −50.3% |
| I19359 MT (USER-treated) | none | −3.2% | −10.9% | −87.6% |
| I19359 MT | half | under 0.5% | −5.7% | 112 / 17,336 (−99.4%) |
| I19359 MT | full | under 0.5% | −24.1% | 41 / 3,476 (−98.8%) |

Reads kept are default / compat.

## 2. Single-stranded libraries: separation at equal removal

Lower scores alone do not say whether default mode filters better or worse. The measure of the damage-curve study (docs/fit-validation.md §2) answers that: ancient reads each mode keeps when both remove the same share of modern reads. It is read off the ROC curve, so it does not depend on the score scale. The difference is default minus compat in percentage points; the study's margin for a meaningful difference is 5.

The real mixtures are those of fit-validation.md §4: 100,000 ancient reads (UKY001.B0102 MT, untreated; or I19359 MT, USER-treated) and 100,000 modern NA12878 mtDNA reads, seeds 101 and 102. The simulations are the study's ss cases (seeds 71, 82, 93, 94). The pipeline first reproduced the study's numbers exactly: 41.71% and 41.78% kept on the UKY001 mixtures, and 30.2%, 9.9%, 46.7% and 14.7% on the four simulations.

| Case | Removal matched | Default | Compat | Difference |
|---|---|---|---|---|
| UKY001 mixture, seeds 101 / 102 | default at 3 (99.86%) | 41.71 / 41.78% | 42.27 / 42.78% | −0.56 / −1.00 |
| UKY001 mixture, seeds 101 / 102 | compat at 3 (99.48–99.51%) | 57.14 / 56.60% | 57.82 / 57.69% | −0.68 / −1.09 |
| Simulated UKY001 shape | default at 3 | 46.74% | 47.26% | −0.52 |
| Simulated ss, geometric damage | default at 3 | 30.16% | 28.23% | +1.92 |
| I19359 mixture scored untreated, seeds 101 / 102 | default at 3 | 12.85 / 12.87% | 9.56 / 9.49% | +3.29 / +3.39 |
| I19359 mixture scored untreated, seeds 101 / 102 | compat at 3 | 13.87 / 13.93% | 13.96 / 13.99% | −0.08 / −0.07 |
| I19359 mixture, `--treatment half` and `full` | every defined point | | | within ±0.02 |
| Simulated ss UDG-half | every defined point | | | within ±0.04 |

- **No difference reaches the 5-point margin.** On the untreated UKY001 library compat is ahead by up to 1 point, about the study's noise floor; on UDG-treated scoring the modes are the same.
- **The difference is one of scale.** At threshold 5, default keeps 0–5 of the 100,000 modern reads, so that point cannot be compared.
- **Not a pure test of Eq. S1:** on real reads the CpG wrap and reconstruction corrections also act, on a few reads.

## 3. Matching thresholds

For each mixture, the default threshold (in steps of 0.05) that keeps as many modern reads as compat does:

| Mixture | Compat 3 | Compat 5 |
|---|---|---|
| UKY001, untreated, seeds 101 / 102 | 1.55 / 1.60 | 2.80 / 2.90 |
| I19359, `--treatment half`, seeds 101 / 102 | 1.60 / 1.60 | 2.85 / 2.75 |
| I19359, `--treatment full`, seeds 101 / 102 | 1.55 / 1.60 | 2.75 / 2.65 |

On these two mtDNA libraries, a PMDtools ss threshold of 3 corresponds to about 1.6 in default mode, and 5 to about 2.8. Default at 3 removes about as many modern reads as compat at 5.

## 4. Conclusions

1. **Double-stranded libraries:** default and compat keep nearly the same reads, so thresholds carry over. The exception is a UDG-half library with many reads that combine clips or insertions with deletions, where default keeps a few percent fewer at thresholds 3–5.
2. **Single-stranded libraries:** counting each C site once does not change how well ancient reads are separated from modern ones (within about 1 point), but it roughly halves the scores. A threshold tuned on PMDtools ss scores is much stricter in default mode: use `--pmdtools-compat` to keep PMDtools' scale, or lower the threshold (about 1.6 for PMDtools' 3 on these libraries) and check it on your own data.
3. Both mixtures are mtDNA from two libraries; the matched thresholds are not a general rule.

## 5. Commands

Section 1: as above. Sections 2 and 3, with `PM` the 0.3.4 binary, `SIM=tests/sim` and `rCRS.fa` the mtDNA reference (contig `MT`, 16,569 bp):

```
samtools view UKY001.B0102.MT.bam > uky.sam            # ENA ERR3991018; 281,906 records
samtools view ERR7195621.I19359.MT.bam > i19.sam       # 273,326 records
samtools view NA12878.MT.bam > na.sam                  # fit-validation.md §4; 336,018 records
python3 -I $SIM/mix_real.py --ancient $anc.sam --modern na.sam --contig MT --length 16569 --reads 100000 --seed $seed --out ${anc}_s$seed
$PM score --quiet --library ss --treatment $t -r rCRS.fa                   ${anc}_s$seed.sam -o ${anc}_s$seed.$t.default.tsv
$PM score --quiet --library ss --treatment $t -r rCRS.fa --pmdtools-compat ${anc}_s$seed.sam -o ${anc}_s$seed.$t.compat.tsv
python3 -I $SIM/evaluate.py default=${anc}_s$seed.$t.default.tsv compat=${anc}_s$seed.$t.compat.tsv --reference {default|compat} --threshold {3|5}

python3 -I $SIM/simulate.py --out ss      --seed 71 --reads 400000 --divergence 0.001 --library ss
python3 -I $SIM/simulate.py --out sshalf  --seed 82 --reads 400000 --divergence 0.001 --library ss --treatment half --fasta rCRS.fa
python3 -I $SIM/simulate.py --out tUKY001 --seed 93 --reads 400000 --divergence 0.001 --model observed --observed UKY001_MT.damage_ss.json --observed-terminal 0.31 --observed-background transition --library ss
python3 -I $SIM/simulate.py --out tI19359 --seed 94 --reads 400000 --divergence 0.001 --model observed --observed I19359_ss_USER.d.json --observed-terminal 0.31 --observed-background transition --library ss
# score each simulated SAM in both modes (library and treatment from its params.json, no -r), then evaluate.py as above
```

`anc` is `uky` (treatment `none`) or `i19` (`none`, `half`, `full`); seeds 101 and 102. Section 3 reads the modern (`_U`) reads' scores from the same TSVs: for each compat threshold it counts the modern reads compat keeps, and finds the default threshold, in steps of 0.05 from 0 to 6, whose count is closest.
