# Comparing Needlestack 2 with v1.1

> [!NOTE]
> **Numerical and local benchmarks (`compare.py`, `regression.R`, `stress.R`, `sparse.R`, `simulation.R`) vs multi-cohort biological validation**: The local benchmarks below check alignment counting, regression parity against R (`--legacy-model` / `--p-adjust bh`), sparse-dispersion pathologies, and synthetic power. For the multi-cohort GRCh38 biological validation (`Cohorts 1, 2A, 2B, 3A/3B`, `N = 15..1,000` scaling, BQ/BAQ sweeps, external caller comparisons, and the expanded R2 benchmark suite), see [the biological validation suite](validation/README.md) and [the expanded benchmark design](validation/EXPANDED_BENCHMARK_DESIGN.md).

The default solver reproduced the original calls on the public TP53 example under `--legacy-model`. In simulations, both the default and experimental solvers produced more false positives when sequencing errors varied widely across samples.

| Comparison | Result | What it tells us |
|---|---|---|
| [TP53 exomes](#tp53-cross-check) | Both callers reported the same 11 SNVs in 93 samples. The default detected 42 of 43 carriers in an independent panel at nine covered sites. | Agreement on these sites cannot establish performance on low-frequency somatic variants. |
| [Elapsed time](#timing-and-memory) | On four threads the TP53 run was 34.4× faster with stored BQ tags and 6.2× faster when BAQ had to be calculated. | Both runs used BAQ. Choose the comparison that matches your alignments. |
| [R stress test](#regression-against-r) | All 14,119 threshold decisions agreed, although 125 of 350 fits exceeded the residual tolerance. | A historical score can be reproducible even when the equations are poorly satisfied. |
| [Count simulations](#low-frequency-simulation) | At high dispersion, the experimental agreement rule reduced positives among 1,570,000 negatives from 8,722 to 2,528. It detected 10,018 of 30,000 targets compared with 11,393 by default. | Rejecting discordant fits costs sensitivity. Neither dispersion range represents an estimate of its frequency in real data. |

[Run the comparisons](#run-locally) · [Biological validation & v2.0.0 findings](#biological-validation-and-v200-calibration) · [Interpret QUAL](#what-qual-measures) · [Check sparse backgrounds](#sparse-backgrounds) · [Inspect the profile solver](#profile-solver) · [Compare counting and scoring](#implementation-and-compatibility)

## Biological validation and v2.0.0 calibration

Across 137 pre-release runs on IARC Osiris HPC (`553c3f3` vs historical `v1.1` across `Cohort 1` germline WES `N=50`, `Cohort 2A` matched tumour-normal WES `N=30`, `Cohort 2B` `200×` WGS purity dilutions `N=30`, and `Cohorts 3A/3B` ultra-deep AVENIO cfDNA `N=38` / `N=30` up to `57,425×`), native C++17 Needlestack introduced zero scientific regressions and ran `2.27×–6.37×` faster at 32 threads in `204–1,168 MB` RSS. Empirical follow-up analyses across `N = 15..78` real cfDNA patients, `N = 15..1,000` simulations, BQ/BAQ sweeps, and external callers motivated the seven `v2.0.0` defaults (`--p-adjust none`, `--min-qval 65`, `compat` KKT `max_sigma=10` boundary fix, `--extra-robust` ON with `--extra-min 0`, `SOR 4/10`, `#130` binomial LLR genotype dosage, `4 MiB` cache + 2D `(tile, sample)` counting, and `--legacy-model`):

- **Per-site BH pathologies & `--p-adjust none` (`--min-qval 65`)**: Per-site BH penalizes private singletons as `N * p` (`46.1% -> 38.45%` at `0.25%` VAF across `N = 38..1,000` at `QVAL >= 50`), distorts `Power::score` via Holm insertion, and leaks rank-16+ carriers (`p * N / 16`). Switching to raw `phred(p)` restores cohort-size invariance (`0.25%` VAF singleton sensitivity rises from `55.55%` at `N=38` to `81.10%` at `N=1,000` at matched `5 FP/15 kb`, as `SIG=0.001` floor collapse drops from `30.62%` at `N=15` to `10.42%` at `N=1,000`).
- **BQ/BAQ sweep (`followup_bq_sweep.json`)**: `83.4%` of `Q>=13` non-overlapping `SampleBf` false-positive ALT reads already have `Phred Q >= 30` (median `Q36`, pre-sequencing PCR/template damage). Keeping `BAQ + -Q 25..30` with `--extra-robust` + `SOR <= 4,10` reduces clinical donor background calls by `38%–44%` vs `-B` at matched sensitivity (`0.28–0.31` vs `0.50` calls/donor in `20.6 kb`), while `-B` saves `~3.3×` runtime (`70.1s` vs `232.9s` at `-Q 25`).
- **`#130` Binomial LLR dosage (`followup_stat.json`)**: On `18,586` NYGC 50-donor WES genotypes, replacing the `75%` AF rule with the binomial LLR cuts overall `0/1 -> 1/1` errors from `54 -> 9` (`43 -> 6` at `DP < 20`).
- **External caller forensic comparison (`followup_final_callers.json`)**: Hand-tuned `VarDictJava` (`AO>=8, AF>=0.25%`, both strands) emits `93.97` low-VAF calls/patient across the `94.8 kb` clinical panel (`2.97` in `20.6 kb` `KnownNegatives`, inflating `AO` via mate-overlap double-counting) vs Needlestack's `4.00` (`0.28` in `20.6 kb` with `BAQ + -Q 25 + SOR<=4,10`). Needlestack missed `3` `SampleEp` sites due to dual sparse-count NB self-masking (`SIG = 2.63..4.14`) and rare germline `chr17:43070958` under `--extra-min 0.1` (fixed by `--extra-min 0`).
- **2D `(tile, sample)` + `4 MiB` cache (`followup_perf.json`)**: Cuts `c1_core50` 32-thread runtime from `361.1s` to `85.1s` (`4.25×`) with bit-identical output (cubic spline retained).
- **`v2.0.0` vs `v2.1.0` roadmap split**: Empirical-Bayes dispersion/rate partial pooling (`#202`), leave-donor-out + carrier-mixture likelihood, fragment-quality/`BBQ`/`--model standard|umi|duplex`/single-cell extensions, `M x N` panel-wide FDR calibration, and multi-SNP donor contamination estimation are strictly **`v2.1.0+` roadmap** items.

See [validation/README.md](validation/README.md) for full cohort tables, limitations, and [validation/EXPANDED_BENCHMARK_DESIGN.md](validation/EXPANDED_BENCHMARK_DESIGN.md) for the R2 expansion (`Cohort 3C` UMI vs non-UMI `N=125` and `Cohort 4` `SRP162370` FFPE time-course).

### Verified `v2.0.0` Osiris Re-Validation & Expanded Cohorts (`v2_0_0_validation_summary.json`, `expanded_cohort_results.json`)

- **Staged cohort re-validation (`36` re-validation runs within `62` total Osiris `v2.0.0` runs, alongside `26` new R2 runs: `8` `Cohort 3C` + `18` `Cohort 4`)**:
  - `Cohort 1` (`N = 50` exomes): `-t 1` vs `-t 32` produced 100% bit-identical VCF bodies (`2,421` records on `core2000`, `0` line diffs) and ran `1.55×` faster on `c1_full` (`904.5s -> 584.4s`) and `1.66×` faster on `c1_core50` (`361.4s -> 217.4s`); GIAB `HG001` reached `25.11%` recall (`955/3,804`), `96.66%` precision, and `8.124 FP/Mb` (vs `553c3f3`: `14.51%`, `93.24%`, `9.847 FP/Mb`); NYGC 50-donor `#130` `het_called_hom` errors fell `63%` overall (`54 -> 20`) and `65%` at `DP < 20` (`43 -> 15`, concordance `94.65% -> 98.05%`).
  - `Cohort 2A` (`N = 30` WES): `106/179` (`59.22%`) somatic recall with `0` FPs (`0.00 FP/Mb`, `100.0%` precision) and `0/242` germline leakage (`113/179`, `1` FP under `--legacy-model`).
  - `Cohort 2B` (`200×` WGS dilutions): `--min-dp 30` cut `100%` purity FPs `19×` (`57 -> 3`, `17.62 -> 0.93 FP/Mb`, precision `65.87% -> 97.25%`, recall `80.30%`); `--min-dp 20` recovered `89.39%` (`118/132`) at `1.55 FP/Mb`.
  - `Cohort 3A/3B` & `N = 15..78` scaling: `SampleEp` `20/72` (`bf_fp=9` at `-Q 25` vs `13/72`, `bf_fp=19` under `--legacy-model`), `SampleDf` `61/72` (`-Q 13`) / `59/72` (`-Q 25`) vs `53/72`, and `c3b_raw` `-d 0` vs `-d 50000` emitted identical `508` records / `683` PASS calls; across `N = 15..78` (`-Q 25`), `v2.0.0` (`none`, `Q>=65`) scaled `16 -> 21 -> 20 -> 27 -> 28 / 72` (`22.2% -> 38.9%`) whereas `--legacy-model` (`bh`, `Q>=50`) dropped `17 -> 19 -> 14 -> 13 -> 14 / 72` (`23.6% -> 19.4%`) with higher `bf_fp` (`20..25` vs `6..12`).
- **Expanded `Cohort 3C` (UMI `Deduped` vs `PosDeduped`, `N=78` & `N=125`) and `Cohort 4` (FFPE WES `1h–24h`)**:
  - `Cohort 3C` UMI `Deduped` cut median `ERR` `30–50×` (`0.000221 -> 4.3e-6` at `-Q 13`), raising `SampleEp` recall to `43/72` (`59.72%`, `-Q 13`) / `39/72` (`54.17%`, `-Q 25`), while `-Q 25` cut `SampleBf` FPs `4.3×` (`282 -> 66` at `N=78`) and `4.8×` (`276 -> 58` at `N=125`, `126` BAMs in `~31.6 min`, `1.3 GB` RSS, `32/72` `Ep`, `59/72` `Df`).
  - `Cohort 4` (`SRP162370` FFPE WES): on `24h` FFPE, `v2.0.0` cut FPs `2.6×` (`13 -> 5`, `16.44 -> 6.32 FP/Mb`, `91.94%` precision; `9/13 = 69.2%` of `--legacy-model` FPs were `C>T/G>A` deamination) and `-Q 25` cut FPs `4.3×` (`3`, `3.79 FP/Mb`, `95.00%` precision); `1h/2h/6h` FPs fell `6 -> 2` (`1` at `-Q 25`), `5 -> 2` (`0` at `-Q 25`), `4 -> 0` (`100%` precision), with `0` germline leakage across all 18 FFPE runs.

## What was compared

We ran the native caller and the original samtools, mpileup2readcounts and R pipeline on identical alignments, in the same sample order and over the same target coordinates. The baseline uses the original scripts from [8883a4a](https://github.com/IARCbioinfo/needlestack/tree/8883a4ad65bb231f96f3e6e26095ec1b48be0842), with plotting disabled. Both end-to-end timings include process startup and writing plain VCF. They exclude input generation, indexing, preparing the legacy names file, Nextflow, containers and plot generation. The original Unix pipeline can use several cores concurrently.

[compare.py](compare.py) checks sample names, alleles, counts, genotypes, statuses and scores. When comparing against historical R (`v1.1` / `bin/`), pass `--legacy-model` (or `--p-adjust bh --no-extra-robust --extra-min 0.1 --sb-snv 100 --sb-indel 100 --legacy-gt`) so scoring, exclusion, strand limits, and genotypes match the original pipeline. For QUAL and QVAL it allows an absolute difference of 0.01 Phred on these data. The script checks the [TP53 deletion](#indel-counts) separately because the counts changed. It also checks the inverted strand tests against raw counts. It verifies that `call` omits both `INFO/AF` and the short-lived development field `INFO/NS_QVAL`. The [migration guide](../USAGE.md#comparing-two-analyses) explains which changes may affect your own data.

## Timing and memory

We timed [the development build](https://github.com/IARCbioinfo/needlestack/tree/3962f43) on 12 December 2026. Values are median elapsed seconds over five local runs per configuration on an Apple M5 with 24 GiB RAM, macOS arm64, Apple Clang 21 Release build, HTSlib and samtools 1.25, R 4.5.2. We read local files repeatedly without flushing the filesystem cache. Both paths use BAQ and the native timings include the default residual checks.

| Cohort and BAQ work | Original | Native, 1 thread | Native, 4 threads | Speedup, 1 / 4 threads |
| --- | ---: | ---: | ---: | ---: |
| 93 TP53 samples, original stored BQ tags | 4.5217 | 0.3170 | 0.1314 | 14.3× / 34.4× |
| Same TP53 samples, BQ tags removed | 4.5169 | 2.1740 | 0.7312 | 2.1× / 6.2× |
| 24 synthetic samples, BAQ computed | 8.0966 | 2.8703 | 0.9309 | 2.8× / 8.7× |
| Same synthetic panel, artificial zero BAQ offsets | 5.4173 | 0.1293 | 0.0460 | 41.9× / 117.7× |

**Use the second TP53 row when estimating performance for inputs without stored base alignment qualities.** In the public fixture 321,588 of 323,401 alignment records carry BQ tags. HTSlib can reuse these adjustments. Stripping the tags forces computation on eligible reads and changes the compressed input size. A separate single run with `-E` on the original files gave 2.1893 s and 0.7316 s with one and four native threads. Neither comparison determines whether BAQ is appropriate for another workflow.

The deep panel contains 240,000 single-end 150M reads, 8,000 to 12,000 per sample. Its three engineered SNVs are in one sample. The artificial BQ tags leave base qualities unchanged, isolating the time spent counting without recalculating BAQ. This changes the evidence (450 fits versus 435 with BAQ computed). These small fixtures cannot predict whole-genome, network filesystem or large paired-end performance.

In separate four-thread runs, peak resident sizes from macOS `wait4` were 57.1 and 59.1 MiB for TP53 with and without tags, 8.5 MiB for the synthetic panel with BAQ computed and 7.5 MiB with artificial zero offsets. A separate ten-sample stress test put 40,000 single-end 25M1I25M alignments at one position in one sample with BAQ disabled. Peak memory fell from 20.2 MiB at unlimited depth to 5.1 MiB with `-d 200`. Overlapping mates may require more memory because their qualities must be adjusted before applying the depth cap.

**Compressed I/O.** We annotated a 50,000-site BGZF VCF with 40 samples, writing compressed BCF. Each observation had uniformly sampled integer depth from 1,000 to 3,000 and zero to two ALT reads, so all sites skipped fitting. Across five alternating runs at `-t 8`, median elapsed time was 0.270 s with synchronous I/O and 0.195 s with `--io-threads 2`. The output bytes matched. These measurements predate the change to count only compute and BGZF workers in `-t`. Reserve at least one compute worker in addition to the BGZF workers. HTSlib starts additional queue coordinators. Try this option with `--all-snvs` or VCFs where most alleles fall below the thresholds for fitting. When most sites require a fit, leaving fewer workers for computation can slow the run.

**Regression timing.** The [regression benchmark](regression.R) removes alignment processing. It generates 450 synthetic alleles in 24 samples, with depths from 8,000 to 12,000. The original `glmrob.nb` ran on counts already in memory. Its median over five runs was 7.464 seconds. Native `annotate`, including process startup and reading and writing plain VCF, took 0.074 seconds on one thread and 0.039 seconds on four. The largest printed QVAL difference over 10,800 scores was 0.00041 Phred. No decision changed at 50 Phred in this test.

<details>
<summary>Additional measurements of depth caps, compression and fitting time</summary>

We repeated the comparison on the same Mac with the native code at `3b1a5cd`. Over three runs on the 93 TP53 samples, median times for R and four native workers were 4.392 and 0.131 seconds with stored BQ tags, and 4.390 and 0.716 seconds after removing the tags. The two callers agreed on all 11 called alleles. Across all 65 fitted SNVs the maximum absolute QVAL difference was 0.0005 Phred. The comparator checks the deletion separately. For the inverted site at 17:7579472 it verifies SOR and RVSB for all 93 samples by testing REF against ALT using the original strand counts.

Two additional checks used five measured runs per configuration after warm-up.

- With BAQ computed on a [62 kb interval](../tests/capped.py) and one capped position, the single-thread median at `-d 200` fell from 0.216 seconds at `b0376c3` to 0.117 seconds. Uncapped medians were 0.114 seconds for both.
- Annotating 4,000 fitted sites in 40 samples from BGZF VCF to BGZF VCF with `-t 4 --io-threads 1` took 0.082 seconds, down from 0.099 seconds. Synchronous I/O took 0.054 seconds on the revised build. All configurations gave identical records.

At `80bfc00` on the same Mac, the 62 kb BAQ fixture took 0.1155 seconds with one capped position versus 0.1142 seconds uncapped, a ratio of 1.01 over five measured runs. In the 131,072-base test, two shards split the region immediately after the insertion anchor. Three shards place the insertion and adjacent SNV in one tile. Both layouts reproduced the whole-contig records with and without a depth cap.

For 4,000 fitted sites in 40 samples, four workers annotated plain VCF in 34 ms in `compat` both before and after expanding the profile search. Median `profile` time increased from 44 to 51 ms over three measured runs. Across 3,000 synthetic cohorts with clustered counts, the cached search reproduced the printed scores and warnings of two independent searches. These local timings depend on the input and hardware.

</details>

## Agreement on the observed data

At QVAL 50 the default and R both called 11 TP53 alleles. Four emitted alleles carried a residual warning. Four sample SOR values previously reported as undefined now have finite limits. The benchmark checks these with the original odds expression using tiny positive values in zero cells. At threshold zero, 65 TP53 SNVs matched within 0.0005 Phred. The early comparison counted 13 corrected SOR values. The current comparison checks all 93 samples at the inverted site separately and reports six corrected limits at the other sites. We checked indel counts [separately](#indel-counts).

Both callers found all three engineered SNVs in both synthetic fixtures. The 450 synthetic candidates with artificial zero offsets matched within 0.0004 Phred.

**Parallel checks.** On TP53, one thread, four threads and three ordered shards gathered under one header produced byte-identical native VCFs, including across both BQ conditions. With Nextflow 26.10.8, the three-part TP53 run with `--redo_baq` and a two-part synthetic paired run gave the same records as the respective unsharded runs. Annotation of a 78-record public joint VCF matched direct compressed CLI output byte for byte. The [panel comparison](#tp53-cross-check) describes the four sample calls lost with the experimental profile solver.

### Indel counts

With `--all-fits`, the TP53 deletion at 17:7579643 has 4,012 usable anchor bases. The v1 INFO/DP was 5,167 after adding the 1,155 ALT reads a second time. Counting junctions excludes 71 reads ending at the anchor and six mismatches. The resulting DP is 3,935, with 1,006 forward and 1,774 reverse reference reads, and 299 forward and 856 reverse ALT reads. These counts can be checked directly in the mpileup bases column. The CLI test also covers competing events, reference skips, complex replacements, strand bias and an inverted insertion.

### TP53 cross-check

The public test alignments are exome reads from [1000 Genomes phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase3). We compared the 93 samples with the [NYGC 30× whole-genome dataset](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/) using its April 2022 phased panel. The GRCh37 interval 17:7572815-7579962 and [GRCh38 interval chr17:7669497-7676644](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr17;start=7669496;end=7676644) have identical sequence across all 7,148 bases. The offset of 96,682 applies only to this fixture.

To choose the comparison sites independently of QVAL, we checked all 141 panel SNVs in the interval. Of these, 103 had no ALT carriers among the 93 samples and six had ALT in a majority of samples. We examined the 32 sites with 1 to 46 carriers (288 carrier genotypes). Only nine sites, with 43 carrier genotypes, met the 30× median depth requirement across the cohort. These nine also accounted for every panel match among the 11 SNVs emitted by at least one mode. Two emitted alleles could not be verified against this panel.

| Mode | Positive samples summed over sites | Also ALT in panel | Conflicts in 43 carriers | Low power in 43 carriers | Allele absent from panel |
|---|---:|---:|---:|---:|---:|
| Default, `--solver legacy` or default with `--extra-robust` | 44 | 42 | 0 | 1 | 2 |
| `--solver profile` | 40 | 39 | 3 | 1 | 1 |
| `--solver profile --extra-robust` | 42 | 41 | 0 | 2 | 1 |

At 17:7576712 C>T the profile score for 3 ALT reads at 6× fell from 72.80 to 49.54, removing one site. Neither this allele nor the retained 17:7577120 C>T was present in the panel. At 17:7577427 G>A the three samples with conflicting fits were all heterozygous in the panel. Both equations passed the local tolerance in the default fit at this site. The profile scan also found a different constrained solution. Extra-robust profile fitting recovered two of the three. At 17:7579619 G>T all modes called one heterozygous panel genotype homozygous ALT (8 of 10 reads), illustrating the limits of the 75% genotype cutoff.

For this optional comparison, prepare the scratch directory and public fixture as in [Run locally](#run-locally). Use tabix with HTTPS support or a local copy of the indexed panel. [panel.py](panel.py) checks the GRCh37 sequence digest, sample names and number of records. Pass `--grch38 hg38.fa` to verify the second assembly with an indexed FASTA that uses `chr17`.

```sh
panel=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr17.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
tabix -h "$panel" chr17:7669497-7676644 > "$scratch/chr17.vcf"
python3 -B benchmarks/panel.py "$scratch/data/1000G_CEU_TP53" "$scratch/chr17.vcf"
```

Requiring agreement across fits missed three additional panel carriers in this germline comparison. Independent truth sets are still needed for low-frequency somatic variants, paired calls and difficult indels. [Issue 201](https://github.com/IARCbioinfo/needlestack/issues/201) tracks this work.

## How fitting affects calls

### Regression against R

[stress.R](stress.R) generates 350 cohorts (seed 42) and checks 14,119 sample decisions at 50 Phred. [equations.R](equations.R) independently sums the discrete distribution using R's negative binomial mass and digamma functions.

- **Historical comparison.** `--solver legacy` reproduced every R threshold decision. The maximum absolute QVAL difference was 0.0094 Phred in 333 fits below the iteration limit and 0.9561 in the 17 that reached it.
- **Default.** All 14,119 printed scores matched `legacy`, including 1,942 positives. In three cohorts (92 samples, 18 historical positives) exclusion left only zeros. These carry `ZERO_BACKGROUND` and residual warnings. Overall, 125 of 350 fits exceeded the residual tolerance, including all 17 that reached the iteration cap and 108 that stopped earlier. Recomputing residuals from six-significant-digit VCF parameters gave maximum absolute differences of 0.000013 for slope and 0.000021 for dispersion. Use the flags computed before rounding when judging the 10⁻⁶ cutoff.
- **Profile.** The search found 318 single solutions and 29 pairs. Across all 376 solutions the largest absolute slope step was 0.000012 and the largest normalized dispersion residual was 0.000021 when recomputed from rounded VCF parameters. The maximum absolute QVAL difference from those parameters was 0.0049 Phred.

Of 1,942 positives in the R calculation, 20 fell below 50 under all detected profile solutions, 55 straddled 50 and 18 had no remaining background. The profile rule gained eight positive samples and reported 1,857 positives overall. In total 97 sample decisions were ambiguous, including 42 that R placed below threshold. In case 68, 4 ALT reads at 47× scored 21.38 and 71.67 at the two dispersion limits. With 30, 60, 100 and 200 iterations, R gave 21.49, 69.85, 21.88 and 21.61. The default retains the 30-iteration result with warnings. In a call with scores on either side of the threshold, `call` assigns `FT=ModelConflict`. The stress test itself uses `annotate`, which retains the input genotypes.

### Sparse backgrounds

[sparse.R](sparse.R) and [the CLI test](../tests/cli.py) hold one sample at 5 ALT reads out of 100. All 39 other samples have no ALT reads. One of those samples changes depth while the other 38 remain at 100×.

| Depth of one control | Historical and default QVAL | Profile QVAL at detected solutions |
|---:|---:|---:|
| 99 | 48.57 | 84.64 at the lower bound |
| 100 | 46.20 | 31.80 to 84.65 across the endpoints |
| 101 | 44.08 | 31.81 at the upper bound |

At equal depth, only the count zero has nonzero weight under both Tukey windows. Both equations then reduce to P(Y = 0) = 39/40. For every dispersion σ in [0.001, 10], the mean μ = ((40/39)^σ − 1)/σ satisfies them. The default reports `FLAT_PROFILE` and all three examples carry `SINGLE_SUPPORT`. At 99× and 101× the normalized dispersion score is about +3 × 10⁻⁶ and −3 × 10⁻⁶ respectively across 1,001 logarithmically spaced dispersions. A small change in another sample can select opposite bounds. A single solution can still be poorly determined.

The same [independent calculation](sparse.R) with 7 ALT reads at 500× and one control at 499×, 500× or 501× gives absolute normalized dispersion scores below 6.5 × 10⁻⁷ throughout the grid. All three profiles retain both limits. At 501× the scores span 46.07 to 132.77 Phred and the call is withheld at 50.

The interval can also end partway through the scan. With 8 ALT reads in each of two samples and zero in 58 controls, all at 500×, the interval ends at σ = 1.849 and the scores span 88.80 to 148.88 Phred. Changing one control to 499× or 501× retains both σ = 0.001 and the last qualifying grid point, σ = 1.468. At 501× the search also finds a root at σ = 1.871. The lower score is 94.45 at 499× and 88.51 at 501×, so a threshold between them can still change the call.

The [model tests](../tests/model.cpp) also cover 40 samples at 1,000× with ALT counts of 15 in one sample, 6 in 18, 1 in one and 0 in 20. The filtered mean and median find distinct solutions. For the sample with 15 ALT reads, the scores are 3.20 at dispersion 2.9871 and 234.12 at dispersion 0.001. Both fits are retained.

### Low-frequency simulation

[simulation.R](simulation.R) tests the count model through `annotate`. For each of five seeds the script generates 500 cohorts per combination of depth (100, 500, 5,000 or 50,000) and target allele fraction (0, 0.1%, 1% or 5%). It multiplies each sample depth by an independent uniform draw between 0.6 and 1.4 and rounds the result. The site error rate is log-uniform from 10⁻⁵ to 10⁻². Dispersion is drawn independently on the log scale from 0.001 to 1 (seeds 42001–42005) or 1 to 10 (seeds 43001–43005). The script draws negative binomial errors, caps them at depth and adds a binomial signal to the remaining reads of the first of 40 samples. Targets include all samples assigned a nonzero allele fraction even when the binomial draw is zero.

Each regime has 40,000 sites. The minimum count requirement excluded 11,203 and 9,561 respectively. Every eligible site yielded a fit. The script checks that `compat` and `legacy` return identical printed scores. No extra-robust exclusions are applied. Counts below use 50 Phred. The pure null column is the subset of negatives at sites with no spike. The primary-only row uses the lowest dispersion found, ignoring agreement. The known-parameter row uses the generating parameters and the same minimum count and BH adjustment.

| Dispersion | Rule | Detections / 30,000 targets | Positives / 1,570,000 negatives | Pure null positives / 400,000 |
|---|---|---:|---:|---:|
| 0.001–1 | Default | 15,358 | 25 | 9 |
| | Profile, primary only | 15,146 | 30 | 11 |
| | Profile, agreement | 14,812 | 21 | 5 |
| | Known parameters | 15,926 | 0 | 0 |
| 1–10 | Default | 11,393 | 8,722 | 2,329 |
| | Profile, primary only | 11,751 | 17,135 | 4,788 |
| | Profile, agreement | 10,018 | 2,528 | 769 |
| | Known parameters | 9,374 | 1 | 0 |

At dispersion 0.001–1, agreement lost 554 targets relative to the default and gained eight. Of the 554 losses, 214 had conflicting fits, 295 had primary dispersion 10 and 309 had zero ALT reads across the other 39 samples. These groups can overlap. With the true parameters, 502 of the 554 reached threshold. The two largest net losses occurred at 5% near 100× (905 detections with agreement versus 1,196 by default in 2,500 targets) and 1% near 500× (588 versus 778 in 2,500).

| ALT reads across the other 39 samples, dispersion 0.001–1 | Targets | Default | Profile, primary only | Profile, agreement |
|---|---:|---:|---:|---:|
| 0 | 4,384 | 1,509 | 1,200 | 1,200 |
| 1–4 | 5,159 | 2,155 | 2,230 | 1,955 |
| 5–19 | 4,863 | 2,003 | 2,023 | 1,965 |
| ≥20 | 15,594 | 9,691 | 9,693 | 9,692 |

The first two groups account for 509 of the 546 net losses. With no other ALT reads, using only the primary score recovers none of the losses. The difference between 25 and 21 false positives is too small to establish an improvement. At dispersion 1–10, all fitted rules produce many more positives among negatives than the known-background calculation. The greater number of detections in some modes comes with poorer false-positive control.

These simulations test numerical behaviour and sensitivity to the assumed error distribution. They omit alignment, strand bias, pairing, recurrent events and sample-specific technical artefacts. The chosen dispersion ranges have no assumed prevalence in real data. Independent validation remains necessary.

## Run locally

Start from the repository root with the native binary built. The benchmark requires Git, Python 3.10+, Rscript, samtools and a C++ compiler. The commands below assume a Release build in `build/`. Use a fresh scratch directory for the two public dependencies and generated alignments. The old converter requires C++14.

### Compare alignments and calls

```sh
scratch=$(mktemp -d)
git clone https://github.com/IARCbioinfo/mpileup2readcounts.git "$scratch/counts"
git -C "$scratch/counts" checkout --detach 019f7d8c9039ca14479eb346fbd826b9b467357d
c++ -O3 -std=c++14 "$scratch/counts/mpileup2readcounts.cc" -o "$scratch/converter"

git clone https://github.com/mfoll/NGS_data_test.git "$scratch/data"
git -C "$scratch/data" checkout --detach dc302c0ba5757c0c712dd7f962b85cf2d44b6727
python3 benchmarks/deep.py "$scratch/deep"
python3 benchmarks/deep.py --uncached "$scratch/uncached"
tp53="$scratch/data/1000G_CEU_TP53"
mkdir -p "$scratch/stripped/BAM"
cp "$tp53"/17.fasta.gz* "$scratch/stripped/"
for bam in "$tp53"/BAM/*.bam
do
    stripped="$scratch/stripped/BAM/$(basename "$bam")"
    samtools view -b -x BQ -o "$stripped" "$bam"
    samtools index "$stripped"
done
for data in "$tp53" "$scratch/stripped" "$scratch/deep" "$scratch/uncached"
do
    python3 benchmarks/compare.py "$data" --converter "$scratch/converter" --repeats 5
done
python3 benchmarks/compare.py "$tp53" --converter "$scratch/converter" --redo-baq --repeats 1
python3 benchmarks/compare.py "$scratch/data/1000G_CEU_TP53" \
    --converter "$scratch/converter" --all-fits --repeats 1
python3 benchmarks/compare.py "$scratch/deep" \
    --converter "$scratch/converter" --all-fits --repeats 1
```

[compare.py](compare.py) is scoped to these fixtures. It uses 17:7572815-7579962, the standard 1-based interpretation of the supplied TP53 BED interval. It times the R pipeline and the default native solver, rejects nondeterminism across native runs, compares the default with R and reports changes under the experimental profile solver. TP53 shard checks and the extra profile comparison are untimed. `--redo-baq` passes `-E` to both samtools and the native caller. The baseline uses current samtools options equivalent to the original pileup command. Small floating-point tolerances allow VCF formatting differences.

### Check the model without alignment files

These commands need the built executable and R. They generate their own inputs.

```sh
Rscript --vanilla benchmarks/regression.R build/needlestack
Rscript --vanilla benchmarks/stress.R build/needlestack
Rscript --vanilla benchmarks/sparse.R
Rscript --vanilla benchmarks/simulation.R build/needlestack
Rscript --vanilla benchmarks/simulation.R build/needlestack --high-dispersion
```

### Check depth caps and Nextflow

On an idle machine, run `python3 tests/capped.py build/needlestack` to compare a depth cap at one site with the uncapped run. This test requires samtools.

Run `python3 -B tests/nextflow.py needlestack samtools bcftools` with these tools and Nextflow on PATH to compare directory and manifest inputs with direct calls. The test includes a mixed BAM and CRAM manifest, a region, an unrestricted run and the project entry point with a BED file.

## Statistical details

### What QUAL measures

By default (`--p-adjust none`), `FORMAT/QVAL` is the Phred-scaled upper-tail probability `-10 * log10(p)` under the fitted negative-binomial background for that sample, making sample scores invariant to cohort size `N`.

When `--p-adjust bh` is selected, for a single fitted model, order the sample upper-tail probabilities as $p_{(1)} \le \cdots \le p_{(n)}$. Before Phred capping or filtering, the smallest Benjamini–Hochberg adjusted value across samples is $\min_{1\le i\le n} n p_{(i)}/i$. The largest sample score is therefore the Phred transform of the [Simes statistic](https://pmc.ncbi.nlm.nih.gov/articles/PMC6676337/) for the joint null that all samples follow the fitted background for this allele.

The identity follows from the [BH calculation](../src/model.cpp). Neither `--p-adjust none` nor `--p-adjust bh` gives a formal calibration guarantee across $M$ genomic loci (`M x N` panel-wide FDR calibration is part of the `v2.1.0` roadmap). Samples share an estimated background, and the validity of a Simes test depends on the null p-values and their dependence. The caller caps scores at 1,000, filters individual calls and, in profile mode, takes the minimum score across fits per sample. These operations can change the maximum. At `INV_REF` sites the null concerns reference support. [High-dispersion simulations](#low-frequency-simulation) illustrate why QUAL alone cannot establish the probability of a false call.

The [caller](../src/variants.cpp) keeps QUAL numeric for compatibility with existing ranking and filtering workflows. This differs from the probability specified in [VCF 4.3 §1.6.1](https://samtools.github.io/hts-specs/VCFv4.3.pdf#page=8). See the [filtering examples](../README.md#filtering-by-qual) for PASS, filtered and unfitted records.

### Default compatibility checks

`--solver compat` uses the historical fit described [below](#implementation-and-compatibility), with one KKT boundary correction in `v2.0.0`: when both dispersion endpoint scores ($1/\sigma$ derivative) are strictly negative ($a < 0$ and $b < 0$, indicating $\sigma > 10$ or a non-monotone redescending crossing), `compat` scans 12 log-spaced interior points for a double crossing and otherwise clamps cleanly to `max_sigma = 10` (`DISP_RES=0`), whereas `--solver legacy` preserves the historical `min_sigma = 0.001` fallback. A finite v1 estimate can still be far from solving either discrete equation. After fitting, the CLI evaluates both equations at the unrounded estimate. It emits the signed log-rate update and normalized dispersion residual with a warning above 10⁻⁶ in absolute value. A positive inverse-dispersion score at the lower dispersion bound, or a negative one at the upper bound, satisfies the constraint and contributes zero residual. The [user guide](../USAGE.md#fit-diagnostics) defines the warning flags.

These checks evaluate only the reported solution. They do not search for competing fits or change a finite historical score. A separate calculation detects a flat interval at equal depths. When extra-robust exclusion leaves no nonzero tested counts, `compat` preserves historical scores with `ZERO_BACKGROUND` and `profile` withholds scores. All modes keep the native evidence and paired-call rules.

## Profile solver

The experimental `--solver profile` keeps the negative binomial mean, the Tukey constants (5 for slope and 3 for dispersion), the initial mean after the upper Tukey fence and the dispersion interval [0.001, 10]. The estimator can have several solutions. A numerical solution alone cannot establish that the samples represent a homogeneous background.

At each trial dispersion the solver estimates the log error rate in the direction of the slope score. The slope score divided by the weighted second moment is the regression step. It searches for changes from negative to positive in the dispersion score after fitting that conditional slope. The score differentiates with respect to the inverse dispersion, so a positive value at the lower limit or a negative one at the upper limit supports a constrained solution. Both can occur at one site.

- The scan uses 25 logarithmically spaced dispersions and refines brackets with TOMS 748. An interior rate requires an absolute slope step below 10⁻⁷. At rate 1 the solver also accepts a positive step pointing outside the feasible interval. An interior dispersion requires a normalized residual below 10⁻⁷. The latter divides the score by the sum of absolute contributions from observations and expected values. The slope window must include more than half the observations used for fitting. The algorithm starts from both the filtered mean and the median allele fraction when they differ, with the same starting floor of 0.1 expected counts at mean depth. If the second search brackets the first conditional root, it reuses that grid point. A pair of fits is considered identical only if both rate and dispersion agree to 10⁻⁷ relative tolerance.
- At equal depth with only zero inside the slope window, both equations reduce to matching the observed fraction of zeros. The solver checks both ends of this interval and starts the next bracket at its upper edge. For unequal depths, the solver checks consecutive grid points starting at 0.001. At each point, only zero may lie inside the slope windows, a majority of counts must be zero and the absolute normalized dispersion score must be at most 10⁻⁶. If at least two points qualify, it retains the first and last qualifying points and continues searching above them. This approximates the upper edge to grid resolution. A finite scan can still miss narrow crossings and other slope roots. The score range describes the fits found and has no confidence level.
- For small ranges of counts, the solver uses probability and digamma recurrences. Above 512 counts of support the slope calculation uses truncated moments through order six, derived from the negative binomial mass recurrence. Above 1,024 counts of support the dispersion calculation sums the low counts directly, then uses Gauss–Legendre quadrature and Gregory endpoint corrections for the rest. The [model tests](../tests/model.cpp) include independent R sums for means up to 150,000.
- The lowest-dispersion solution supplies the primary parameters and sample scores, with ties broken by lower error rate. On PASS records, QUAL is the largest lower score among positive calls. For each additional solution, the caller recomputes all sample probabilities, BH scores and hypothetical Holm power scores. A positive call or a powered negative requires agreement across solutions. Read `FORMAT/FT` before using a sample's genotype. `annotate` leaves input genotypes intact.

## Implementation and compatibility

- **Counting.** The caller reads one target window at a time. A contiguous alignment that needs no mate correction increments strand counters directly. HTSlib handles complex CIGARs and paired overlap adjustment. For a mixed window with capped columns, the caller queries from the first to the last capped base and replays only those columns in file order. It skips BAQ for reads covering only saturated targets when no pending mate needs overlap adjustment. The default is unlimited usable depth (`-d 0`). An explicit `-d 50000` keeps the first 50,000 usable bases per sample and site. The legacy pileup iterator limited read admission instead. The reference runs use a limit of 50,000 and none of the timed fixtures reach it. When depth is capped the caller processes batches of 256 to 4,096 reads where possible. Potentially overlapping mates sharing a locus stay together until their mates arrive, so memory can still grow with depth. Count matrices target about 64 MiB per window, with additional storage for alignments, indexes, sparse indels and output batches.
- **Candidate selection.** The caller checks which alternate bases occur in any sample before collecting counts across the cohort. Sparse indels are keyed by anchor and inserted sequence or deletion length. Each read can contribute at most once to the depth of an indel. The historical VCF added indel AO again to INFO/DP. Standard BED coordinates and padded edge contexts also correct legacy boundary behavior.
- **Compatibility and legacy modes.** Both retain the Tukey-filtered initial rate, zero-intercept mean, dispersion range 0.001 to 10, Tukey constants 5 and 3, 30-iteration limit and v1 slope stopping rule. Equal depths share expectations. For small ranges of counts, the implementation uses probability and digamma recurrences. For larger ranges it integrates the original 100-point natural spline analytically. The offset regression is a scalar weighted update. The bracketed dispersion solve uses Boost.Math TOMS 748. A non-bracketing score returns the original lower bound. Differences near iteration limits can arise from root finding, spline integration and floating-point order.
- **Scoring.** The inclusive negative binomial tail uses a regularized incomplete beta function. BH correction is per allele over all samples, including those omitted from the extra-robust fit. Power and Fisher strand statistics are computed only for records eligible for output. Hypothetical Holm scores reuse sorted probabilities and prefix maxima. The lower 1% quantile in R gives a count met or exceeded with at least 99% probability under the assumed alternative. This is consistent with the supplement's intent of a minimum expected count. The CLI retains this definition and uses a log-tail calculation when a probability would underflow. The 72 legacy power scores in the three deep-panel calls were infinite. The new scores are finite. The call threshold and QVAL cap are unchanged.
- **Paired interpretation.** The tumour power model depends on its own matched normal. The old R script switched all tumours when any normal was called. The native code uses the applicable strand limit for the allele type and consistent inclusive thresholds for genotypes and statuses. These choices can change paired classifications and strand-filtered calls. The synthetic integration tests exercise somatic calls, germline confirmation, power across independent pairs and potential cross-sample contamination. The legacy cohort benchmarks are unpaired.
- **Output.** Native VCF 4.3 declares contigs, uses standard missing values, marks passing records and includes model settings. An ineligible all-SNV record gets `FIT=SKIPPED` and missing model scores. Failed models and samples with conflicting fits carry explicit filters. Annotation retains input DP and AD and models the larger of DP and sum(AD) by default. Entirely missing AD contributes zero observations. Partial, negative and overflowing counts are rejected. These changes affect the content of the VCF even when the scores agree.

The two-sided Fisher test locates the opposite hypergeometric tail by binary search and sums both tails by recurrence. It uses the probability tolerance in R's `fisher.test`. The model uses reentrant log-gamma functions. Before multithreaded decoding with BAQ, the caller initializes HTSlib's shared Phred lookup table on the main thread.

The test suite also covers BAM/CRAM equivalence, BAQ against samtools, insertions sharing an anchor, deletion spans, mate overlaps, depth caps, inverted reference, extra-robust fitting, BED unions and shard boundaries, compressed and binary I/O, multiallelic annotation, malformed input and output publication failures. See [tests](../tests/). The model and integration suites passed on macOS arm64 in Release, AddressSanitizer with UndefinedBehaviorSanitizer, and ThreadSanitizer builds. They also passed in the Ubuntu 24.04 arm64 image (GCC 13.3 and HTSlib 1.19). Linux and macOS agreed on printed TP53 QVAL, QUAL, genotypes, filters and flags for all 11 default calls and ten profile calls. Only two numbers differed in the default VCF. At 17:7578210 the slope and dispersion residuals differed by less than 10⁻¹⁰, well below the 10⁻⁶ warning threshold. Profile VCFs were byte-identical.
