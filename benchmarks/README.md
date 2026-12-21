# Comparing Needlestack 2 with v1.1

Use the [public-cohort results](#biological-validation-and-v200-calibration) to see how changes in filtering and scoring affect variant detection. The [local comparisons](#what-was-compared) isolate differences in counting, execution time and numerical fitting. You can [run them](#run-locally) without downloading the larger validation datasets.

There are three comparisons to distinguish. **v1.1** runs the original Nextflow pipeline. **`--legacy-model`** uses v1.1 statistical defaults on v2 counts. **v2 defaults** use the corrected `compat` fit, unadjusted scores at 65 Phred, high-fraction carrier exclusion, stricter strand filters and likelihood-based genotypes.

| Question | Observation |
|---|---|
| [Do the same sites pass?](#tp53-cross-check) | Both v2 configurations called 11 TP53 SNVs in 93 exomes. Among 43 carriers in an independent panel, `--legacy-model` detected 42 and the v2 defaults detected 38. With the new settings, three failed the strand filter and two lacked power. |
| [How much faster is the native caller?](#timing-and-memory) | In the local comparison with the R pipeline, four threads gave a 34.4× speedup with stored BQ tags and 6.2× when BAQ had to be calculated. Both runs used BAQ. |
| [Can I reproduce the R scores?](#regression-against-r) | The historical solver matched all 14,119 R threshold decisions in a stress test. The corrected `compat` fit changed the dispersion estimate in 59 of 350 cohorts, reducing positives from 1,942 to 1,880 under historical scoring. |
| [Should I require agreement across fits?](#low-frequency-simulation) | In high-dispersion simulations `profile` reduced false positives from 5,221 to 2,385 among 1,570,000 negatives, but detected 10,071 of 30,000 targets compared with 10,640 for `compat`. With no background counts it can withhold real variants. |

[Interpreting QUAL](#what-qual-measures) · [Low-frequency v2.1 benchmarks](#low-frequency-snv-validation-and-v21-benchmarks) · [Sparse backgrounds](#sparse-backgrounds) · [Profile solver](#profile-solver) · [How to check a call](../USAGE.md#checking-a-call-with-profile)

## Biological validation and v2.0.0 calibration

We compared the v2 defaults with `--legacy-model` on the same alignments. The sensitivity and false-positive trade-off depended on the assay. The tumour exome and genome intervals were deliberately enriched for known variants. Their precision and false-positive counts per megabase should not be extrapolated to unrestricted scans.

| Dataset | v1.1 settings on v2 counts | v2 defaults | Interpretation |
|---|---|---|---|
| Paired HCC1395 exomes, 28 background donors | 111/174 somatic variants, 1 false positive | 104/174, 0 false positives | The stricter settings missed seven more variants. Neither run classified any of 1,441 known germline variants as somatic. |
| HCC1395 genome, undiluted tumour at 200×, controls at about 30× | 110/130, 57 false positives | 106/130, 3 false positives | Lowering `--min-dp` from 30 to 20 recovered 117/130 with 5 false positives in the 3.234 Mb tested. |
| AVENIO cfDNA, 38 samples, SampleEp (4% Sample A) | 13/72 spike-in variants, 19 negative-control calls | 20/72, 12 negative-control calls | Raising the minimum base quality from 13 to 25 retained 20/72 and reduced negative-control calls to 9. |
| HCC1395 exomes after 24 hours of fixation | 13 false positives | 5 false positives | At `-Q 25` there were 3 false positives. With BAQ disabled there were 9. |

**Genotypes.** Among 39,182 NYGC panel carriers detected under both genotype rules, the number of incorrect genotypes fell from 159 to 119. Errors below 20× fell from 76 to 27. At 20× or above, SNV errors fell from 52 to 40, but homozygous indels called heterozygous rose from 31 to 52. Check the allele fraction when interpreting indels near 75–90% ALT support. The [dosage analysis](validation/README.md#5-same-carrier-genotype-dosage-forensics-45) gives subgroup denominators and uncertainty intervals.

**Sparse backgrounds.** After exclusion of likely carriers, 7,239 eligible NYGC carrier observations had no support for the tested allele in the remaining samples. `compat` detected 6,529 of them. `profile` returned `NO_BACKGROUND` for all 7,239. In paired exomes, `profile` detected 64/174 somatic variants versus 104/174 for `compat`, with no observed false positives in either run. See the [solver comparison](validation/README.md#4-conflicting-fits-abstentions-and-why-compat-remains-default-44) for the distinction between conflicting fits and missing scores.

**Molecular consensus.** In the 78-sample cfDNA comparison, only the 76 background donors had UMI consensus reads. The spike-in and negative control remained position-deduplicated. In this mixed setting, raising `-Q` from 13 to 25 reduced negative-control calls from 281 to 65, with 39/72 spike-in variants detected instead of 43/72. These results do not establish performance when all samples undergo consensus processing.

See [the full validation report](validation/README.md) for assay-specific tables, confidence intervals, comparisons at matched false-positive counts, deviations from the protocol and reproduction commands. The [expanded benchmark design](validation/EXPANDED_BENCHMARK_DESIGN.md) also lists proposed comparisons.

## Low-frequency SNV validation and v2.1 benchmarks

Version 2.1 keeps `--model compat` and `--overlap-mode htslib` as defaults while adding `--overlap-mode discard-discordant` and the opt-in conjugate Poisson-Gamma LODO SNV models (`--model pg-lodo` and `--model pg-lodo-m2`). We evaluated the production v2.1 implementation across two public deep-sequencing benchmarks and a whole-panel throughput test, alongside discrete-null calibration analyses of the underlying cross-fitted Poisson-Gamma research model (`M3d`):

| Benchmark and public accession | Cohort and settings | Production v2.1 findings |
|---|---|---|
| SEQC2 Roche AVENIO cfDNA capture (`PRJNA677999` spike-in `SampleEf` and negative `SampleBf` `ST21` libraries, plus `PRJEB45628` clinical cfDNA controls; `94,801` panel positions, `284,403` SNV hypotheses) | Whole-panel extracted `htslib` and `discard-discordant` pileup counts across four matched `SampleEf` spike-in libraries (`71` truth SNVs + `1` deletion `chr7:55161531 TC>T` per library: `284` SNV opportunities total, `212` `< 0.5%` expected VAF, `152` `< 0.25%` expected VAF) and four `SampleBf` negative libraries (`20,602` bp negative mask per library) scored against `76` position-deduplicated `PRJEB45628` cfDNA controls (`-Q 25`, `--min-ao 3`), plus a 10-interval `needlestack call` mixed SNV+indel run on `86` BAMs | At a matched retrospective budget of `36` negative-control calls across the four `SampleBf` libraries, detections below `0.5%` VAF were `7/212` (`3.3%`) for `compat` (`htslib`), `16/212` (`7.5%`) for `compat` (`discard-discordant`), `13/212` (`6.1%`) for `pg-lodo-m2` (`discard-discordant`) and `33/212` (`15.6%`) for adaptive `pg-lodo` (`discard-discordant`, matching the unbinned exact Gamma MLE oracle at `33/212`). Below `0.25%` VAF, detections were `2/152` (`1.3%`), `2/152` (`1.3%`), `4/152` (`2.6%`) and `7/152` (`4.6%`); across all SNV VAFs they were `60/284` (`21.1%`), `73/284` (`25.7%`), `74/284` (`26.1%`) and `98/284` (`34.5%`). Adaptive multipliers appear valuable on this conventional cfDNA cohort at this retrospective budget, without establishing universal superiority or calibrated clinical sensitivity. In the 10-interval `86`-BAM mixed run (`1,221` PG SNVs and `52` `compat` indels), `chr7:55161531 TC>T` matched the candidate binary's `--model compat` output across all `86` samples. |
| SiMSen-Seq UMI consensus amplicon dilution series (`PRJNA834068`, `817` callable bp across `16` Horizon reference-blend libraries: `4` wild-type controls and `12` spike-in dilutions across `0.01%`, `0.025%` and `0.10%` expected VAF; `31` target SNVs, `372` positive trials, `252/372` physically eligible at `AO >= 2, DP >= 30`) | Consensus family size `>= 3` molecular-count VCFs (`--bg-unit library`, `--max-bg-af 0.05`, `--min-ao 2`, `--min-dp 30`) via `needlestack annotate --all-sites --export-bg-model` (`817` sites) and `needlestack annotate --bg-model` (`160` variant sites) | Both `pg-lodo` (automatically hard-gated to `s = 1` below 10 background units) and `pg-lodo-m2` detected `165/372` all-31 trials (`65.5%` of `252` physically eligible trials; `158/348` on clean-29 excluding `IDH1-R132C` and `IDH2-R172K`) at `<= 4` wild-type negative-control calls (`AF < 5%`), with `0` differing binary BCF float32 `PGQ` words across all `3,168` replayed sample-allele entries, `0/48` prior-only high-AF calls, and `3,048` insufficient-background 3-donor sample-allele cells withheld as `INSUFFICIENT_BG`. On the same `16` consensus libraries, default single-sample `UMIErrorCorrect v0.30.1` emitted `158` total VCF records (all `PASS`), recovering `40/372` truth trials at `8` wild-type false positives (`AF < 5%`; `38` of `252` eligible truth trials had a strictly higher competing allele and `5` had ties in its single-ALT test). |
| Whole-panel scaling and determinism (`284,403` SNV hypotheses across `94,801` positions by `84` cfDNA samples, `139,373` candidate sample-allele cells, `8,936,004` scored evaluations, `16` threads on Linux x86_64) | C++17 whole-panel driver on the extracted `discard-discordant` count matrix (`14` chromosome blocks by `77` exclusion folds), scoring and `--export-bg-model` | Unloaded `16`-thread runs completed adaptive `pg-lodo` training in `8.33 s` and scoring in `0.47 s` (`8.81 s` total at `543 MiB` peak RSS; `2.06 s` train + `0.15 s` score = `2.22 s` at `460 MiB` peak RSS for `pg-lodo-m2`), with `2.76 s` background-model export (`37.0 MB` `.bg.counts.gz`) and `0.35 s` metadata reload, `0` ULP differences across `1`-thread versus `16`-thread, Mode 1 full reload, Mode 2 BGZF slice load and `4`-region sharded scoring, and `0` call flips against exact unbinned per-locus Gamma MLE. |
| Release compatibility and CLI/BCF workflow parity | Direct execution against an independently built released `v2.0.0` executable (`7d402e2`) plus synthetic multi-donor paired/replicate BAM and multiallelic VCF cohorts | `--model compat` matched released `v2.0.0` output across `call` (default `htslib`, `-x` / `--overlap-mode independent`, `--pairs`, indels, `-Q 0`, `--min-qval 0`) and `annotate`. Across synthetic multi-donor BAM and VCF cohorts, live `call`, `--bg-model` reload, `--shard 1..4/4`, `-r`, `annotate --all-sites`, `annotate --bg-model` and `bcftools norm -m -any` split inputs agreed bit-for-bit on binary BCF IEEE-754 float32 `PGQ` values. |

**Research-model discrete-null calibration versus production scoring.** In frozen research-phase evaluations of the cross-fitted Poisson-Gamma model (`M3d`), observed discrete-tail counts exceeded nominal homogeneous Poisson-Gamma expectations (`O/E`) by `3.950` at `Q20` and `15.438` to `250.381` across `Q30` to `Q50` over `1,571,781` `PRJEB110902` UMI cfDNA sample-allele observations (scored against `76` `PRJEB45628` UMI controls), and by `15.425` to `611.728` across `Q30` to `Q50` on conventional `SampleBf` `ST21` (`discard-discordant`) scored against `76` position-deduplicated controls (`60.081` to `2,308.258` in `T>G`). Treat `FORMAT/PGQ` as an unadjusted evidence ranking and calibrate `--min-pgq` on assay-matched negative controls. Independent production prior refits use the symmetric homopolymer context definition and continuous Newton/Brent Gamma MLE, so production `PGQ` values reproduce the validated operating points rather than historical research-script floating-point scores verbatim.

<details>
<summary>Study design, calibration and further measurements</summary>

The original 137 runs compared [553c3f3](https://github.com/IARCbioinfo/needlestack/tree/553c3f3), before calibration, with the historical pipeline. On these inputs the native implementation ran 2.27–6.37× faster at 32 threads (204–1,168 MB peak RSS). The release evaluation comprised 47 runs on previously staged cohorts and 28 additional runs (10 with UMI background donors and 18 with fixed tissue or frozen controls). A further 125 tasks compared solvers and checked the reconstruction of calls from counts. The [provenance audit](validation/README.md) distinguished 105 complete contemporary records, 95 historical records corroborated with binary hashes and 137 historical records with incomplete provenance. All 337 passed the checks available for their respective records.

- [Cohort size](validation/results/). With a single rare carrier, per-site BH adjustment can multiply the smallest tail probability by the sample count. At 0.25% simulated VAF and a fixed score cutoff of 50, sensitivity fell from 46.1% to 38.45% as the cohort grew from 38 to 1,000. With unadjusted scores at a matched burden of five false positives per 15 kb, sensitivity rose from 55.55% to 81.10%. The operating points differ. The proportion of fits at the lower dispersion limit fell from 30.62% at 15 samples to 10.42% at 1,000.
- **Base quality and BAQ.** In the AVENIO analysis, 83.4% of non-overlapping ALT reads supporting false positives in SampleBf already had base quality ≥30 (median 36). With BAQ and a minimum quality of 25–30 we saw 0.28–0.31 calls per donor in 20.6 kb of negative regions at matched sensitivity, compared with 0.50 without BAQ. At `-Q 25`, disabling BAQ reduced runtime from 232.9 to 70.1 s.
- **Comparison with VarDictJava.** With at least eight ALT reads, 0.25% ALT fraction and evidence on both strands, VarDictJava reported 93.97 low-frequency calls per patient over 94.8 kb and 2.97 over the 20.6 kb negative regions. Needlestack with BAQ, `-Q 25` and strand limits 4/10 reported 4.00 and 0.28 respectively. Calls per patient measure workload. They are not a truth-based estimate of precision.
- **Throughput.** On the 50-exome subset (`core2000`), one and 32 threads produced identical VCF bodies (2,421 records). At 32 threads v2 took 192.8 s with 627 MiB peak RSS, compared with 361.4 s before calibration and 363.6 s using `--legacy-model`. The 125- and 126-sample cfDNA runs used 750–795 MiB. Only the single-spike runs measured sensitivity. The combined run measured scaling.
- **Limitations.** The background is fitted independently at each allele. [Issue #202](https://github.com/IARCbioinfo/needlestack/issues/202) discusses borrowing information across sites. The [study design](validation/EXPANDED_BENCHMARK_DESIGN.md) describes the remaining questions and the separate follow-up analyses.

</details>

## What was compared

We ran the native caller and the original samtools, mpileup2readcounts and R pipeline on identical alignments, in the same sample order and over the same target coordinates. The baseline uses the original scripts from [8883a4a](https://github.com/IARCbioinfo/needlestack/tree/8883a4ad65bb231f96f3e6e26095ec1b48be0842), with plotting disabled. Both end-to-end timings include process startup and writing plain VCF. They exclude input generation, indexing, preparing the legacy names file, Nextflow, containers and plot generation. The original Unix pipeline can use several cores concurrently.

[compare.py](compare.py) runs the native caller with `--legacy-model` for comparison with R. It checks sample names, alleles, counts, genotypes, statuses and scores, allowing an absolute difference of 0.01 Phred for QUAL and QVAL on these fixtures. It checks the [TP53 deletion](#indel-counts) separately because junction counting changed, verifies inverted strand tests against raw counts and checks that `call` omits `INFO/AF`. It also checks thread reproducibility separately using v2 settings. See [comparing two analyses](../USAGE.md#comparing-two-analyses).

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

In the original comparison at QVAL 50, the native caller and R both called 11 TP53 alleles. Four emitted alleles carried a residual warning in that development build. Four sample SOR values previously reported as undefined now have finite limits. The benchmark checks these with the original odds expression using tiny positive values in zero cells. At threshold zero, 65 TP53 SNVs matched within 0.0005 Phred. The early comparison counted 13 corrected SOR values. The current comparison checks all 93 samples at the inverted site separately and reports six corrected limits at the other sites. We checked indel counts [separately](#indel-counts).

Both callers found all three engineered SNVs in both synthetic fixtures. The 450 synthetic candidates with artificial zero offsets matched within 0.0004 Phred.

**Parallel checks.** On TP53, one thread, four threads and three ordered shards gathered under one header produced byte-identical native VCFs, including across both BQ conditions. With Nextflow 26.10.8, the three-part TP53 run with `--redo_baq` and a two-part synthetic paired run gave the same records as the respective unsharded runs. Annotation of a 78-record public joint VCF matched direct compressed CLI output byte for byte. The [panel comparison](#tp53-cross-check) shows how the current solver and filter choices affect carrier calls.

### Indel counts

With `--all-fits`, the TP53 deletion at 17:7579643 has 4,012 usable anchor bases. The v1 INFO/DP was 5,167 after adding the 1,155 ALT reads a second time. Counting junctions excludes 71 reads ending at the anchor and six mismatches. The resulting DP is 3,935, with 1,006 forward and 1,774 reverse reference reads, and 299 forward and 856 reverse ALT reads. These counts can be checked directly in the mpileup bases column. The CLI test also covers competing events, reference skips, complex replacements, strand bias and an inverted insertion.

### TP53 cross-check

The public test alignments are exome reads from [1000 Genomes phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase3). We compared the 93 samples with the [NYGC 30× whole-genome dataset](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/) using its April 2022 phased panel. The GRCh37 interval 17:7572815-7579962 and [GRCh38 interval chr17:7669497-7676644](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr17;start=7669496;end=7676644) have identical sequence across all 7,148 bases. The offset of 96,682 applies only to this fixture.

To choose the comparison sites independently of QVAL, we checked all 141 panel SNVs in the interval. Of these, 103 had no ALT carriers among the 93 samples and six had ALT in a majority of samples. We examined the 32 sites with 1 to 46 carriers (288 carrier genotypes). Only nine sites, with 43 carrier genotypes, met the 30× median depth requirement across the cohort. These nine also accounted for every panel match among the 11 SNVs emitted by at least one mode. Two emitted alleles could not be verified against this panel.

| Mode | Positive samples summed over sites | Detected in panel (`43` carriers) | Dosage disagrees | `StrandBias` | `LowPower` | `NoFit` (`NO_BACKGROUND`) | `ModelConflict` | Allele absent from panel |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `--legacy-model` (`v1.1` statistical defaults) | 44 | 42 | 1 | 0 | 1 | 0 | 0 | 2 |
| `v2.0.0` default (`--solver compat`) | 40 | 38 | 0 | 3 | 2 | 0 | 0 | 2 |
| `v2.0.0` `--no-extra-robust` | 37 | 35 | 0 | 1 | 7 | 0 | 0 | 2 |
| `v2.0.0` `--solver profile` | 35 | 33 | 0 | 2 | 2 | 6 | 0 | 2 |
| `v2.0.0` `--solver profile --no-extra-robust` | 37 | 35 | 0 | 1 | 2 | 0 | 5 | 2 |

Relative to `--legacy-model` (`42/43`), the `v2.0.0` default (`38/43`) withholds four panel carriers: three fail the default `SOR <= 4` SNV strand-bias filter on imbalanced exome capture coverage, and one additional low-depth carrier moves into `LowPower` when changing from `BH / QVAL >= 50` to unadjusted `QVAL >= 65` (`2` `LowPower` carriers total). At `17:7579619 G>T` (`8` ALT of `10` reads), `--legacy-model` misclassifies a heterozygous panel carrier as homozygous `1/1` under the 75% cutoff, whereas all four `v2.0.0` modes assign `0/1` (`0` dosage disagreements) under the binomial likelihood ratio ([issue 130](https://github.com/IARCbioinfo/needlestack/issues/130)). Disabling `--extra-robust` under `compat` leaves five more heterozygous carriers in `LowPower` (`35/43`, with two previously strand-filtered carriers at `17:7577427` dropping below `Q65` first).

The two `profile` configurations withhold different carriers for distinct reasons computed directly by [panel.py](panel.py):

- Under default `--solver profile` (`--extra-robust` enabled, `33/43`), all six heterozygous carriers at `17:7577644 C>G` (`NA07000`, `NA11992`, `NA12003`, `NA12286`, `NA12760`, `NA12777`) have `AF > 0.20` and are excluded from background fitting. Because the remaining `87` samples have zero `G` reads, `profile` returns `INFO/FIT=NO_BACKGROUND` and marks all six carriers `FT=NoFit` (including `NA12003`, which otherwise fails `SOR <= 4`, shifting `StrandBias` from `3` to `2`). Meanwhile, excluding the `18` carriers at `17:7577427 G>A` leaves a single background root (`0` `ModelConflict`).
- Under `--solver profile --no-extra-robust` (`35/43`), keeping the six carriers inside the fit at `17:7577644 C>G` yields a `SIG_MIN` fit (`5` detected and `1` `StrandBias`, `0` `NoFit`), whereas keeping all `18` carriers inside the fit at `17:7577427 G>A` produces two admissible solutions (`SIG = 0.001, ERR = 0.000979` and `SIG = 10, ERR = 0.001654`), moving five `10–18×` heterozygotes (`NA11930`, `NA12045`, `NA12748`, `NA12761`, `NA12830`) into `FT=ModelConflict`.

Two emitted alleles (`17:7576712 C>T` and `17:7577120 C>T`) are absent from the WGS panel.

For this optional comparison, prepare the scratch directory and public fixture as in [Run locally](#run-locally). Use tabix with HTTPS support or a local copy of the indexed panel. [panel.py](panel.py) checks the GRCh37 sequence digest, sample names and number of records, and prints the mutually exclusive 43-carrier breakdown above. Pass `--grch38 hg38.fa` to verify the second assembly with an indexed FASTA that uses `chr17`.

```sh
panel=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr17.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
tabix -h "$panel" chr17:7669497-7676644 > "$scratch/chr17.vcf"
python3 -B benchmarks/panel.py "$scratch/data/1000G_CEU_TP53" "$scratch/chr17.vcf"
```

Requiring agreement across profile roots withheld five additional panel carriers relative to `compat` in this 93-exome germline test. See [validation/README.md](validation/README.md) for the multi-cohort germline, paired somatic, dilution, FFPE and ultra-deep cfDNA evaluation ([issue 201](https://github.com/IARCbioinfo/needlestack/issues/201)).

## How fitting affects calls

### Regression against R

[stress.R](stress.R) generates 350 cohorts (seed 42) and checks 14,119 sample decisions at 50 Phred. [equations.R](equations.R) independently sums the discrete distribution using R's negative binomial mass and digamma functions.

- **Historical comparison (`--solver legacy`).** `--solver legacy` reproduced every R threshold decision (`1,942` positives). The maximum absolute QVAL difference was 0.0094 Phred in 333 fits below the iteration limit and 0.9560 in the 17 that reached it.
- **Default solver (`--solver compat`, tested under BH/Q50).** Scores matched `legacy` identically on 291 of 350 cohorts and diverged intentionally on the 59 cohorts where negative-endpoint dispersion scores (`S_{1/sigma} < 0` at both bounds) previously collapsed onto `SIG = 0.001`, yielding `1,880` positives (`1,862` non-empty plus `18` `ZERO_BACKGROUND` across three cohorts of 92 samples). Overall, 121 of 350 fits exceeded the residual tolerance (`16` of `17` at the iteration cap and `105` earlier). Recomputing residuals from six-significant-digit VCF parameters gave maximum absolute differences of 0.000012 for slope and 0.000021 for dispersion, and printed `QVAL` matched independent R `pnbinom` calculations within 0.015 Phred across all 14,119 sample cells. Use the flags computed before rounding when judging the 10^-6 cutoff.
- **Profile.** The search found 318 single solutions and 29 pairs. Across all 376 solutions the largest absolute slope step was 0.000012 and the largest normalized dispersion residual was 0.000021 when recomputed from rounded VCF parameters. The maximum absolute QVAL difference from those parameters was 0.0049 Phred.

Of 1,942 positives in the R calculation, 20 fell below 50 under all detected profile solutions, 55 straddled 50 and 18 had no remaining background. The profile rule gained eight positive samples and reported 1,857 positives overall. In total 97 sample decisions were ambiguous, including 42 that R placed below threshold. In case 68, 4 ALT reads at 47× scored 21.38 and 71.67 at the two dispersion limits. With 30, 60, 100 and 200 iterations, R gave 21.49, 69.85, 21.88 and 21.61. The [CLI regression](../tests/cli.py) reproduces the 30-iteration score under `--legacy-model`. The corrected `compat` solver gives 21.38 with historical scoring and 36.86 with v2 defaults. In a call with scores on either side of the threshold, `call` assigns `FT=ModelConflict`. The stress test itself uses `annotate`, which retains the input genotypes.

### Sparse backgrounds

This section uses **historical BH-adjusted scores** and a threshold of 50. For an example with the current unadjusted scores and threshold of 65, see [checking a call with profile](../USAGE.md#checking-a-call-with-profile).

[sparse.R](sparse.R) and [the CLI test](../tests/cli.py) hold one sample at 5 ALT reads out of 100. All 39 other samples have no ALT reads. One of those samples changes depth while the other 38 remain at 100×.

| Depth of one control | Historical and compat QVAL (BH) | Profile QVAL at detected solutions |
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

Each regime has 40,000 sites. The minimum count requirement excluded 11,203 and 9,561 respectively. Every eligible site yielded a fit, and the script independently verifies residuals (`SLOPE_RES`, `DISP_RES`) and printed `QVAL` against R's `pnbinom` across every fitted site. Pass `--v2-defaults` to switch from the historical `BH / QVAL >= 50 / --no-extra-robust` scoring configuration to the `v2.0.0` defaults (`--p-adjust none / QVAL >= 65 / --extra-robust`). The pure null column is the subset of negatives at sites with no spike. The primary-only row uses the lowest dispersion found, ignoring agreement. The known-parameter row uses the generating parameters and the corresponding adjustment and threshold.

#### Historical scoring (`--p-adjust bh --min-qval 50 --no-extra-robust`)

| Dispersion | Rule | Detections / 30,000 targets | Positives / 1,570,000 negatives | Pure null positives / 400,000 |
|---|---|---:|---:|---:|
| 0.001-1 | `--solver legacy` (historical fallback) | 15,358 | 25 | 9 |
| | `--solver compat` | 14,924 | 25 | 9 |
| | Profile, primary only | 15,146 | 30 | 11 |
| | Profile, agreement | 14,812 | 21 | 5 |
| | Known parameters | 15,926 | 0 | 0 |
| 1-10 | `--solver legacy` (historical fallback) | 11,393 | 8,722 | 2,329 |
| | `--solver compat` | 10,596 | 5,530 | 1,635 |
| | Profile, primary only | 11,751 | 17,135 | 4,788 |
| | Profile, agreement | 10,018 | 2,528 | 769 |
| | Known parameters | 9,374 | 1 | 0 |

#### `v2.0.0` default scoring (`--v2-defaults`: `--p-adjust none --min-qval 65 --extra-robust`)

| Dispersion | Rule | Detections / 30,000 targets | Positives / 1,570,000 negatives | Pure null positives / 400,000 |
|---|---|---:|---:|---:|
| 0.001-1 | `v2.0.0` default (`--solver compat`) | 14,983 | 24 | 11 |
| | Profile, primary only | 15,207 | 28 | 13 |
| | Profile, agreement | 14,868 | 20 | 7 |
| | Known parameters | 15,983 | 0 | 0 |
| 1-10 | `v2.0.0` default (`--solver compat`) | 10,640 | 5,221 | 1,562 |
| | Profile, primary only | 11,785 | 16,239 | 4,553 |
| | Profile, agreement | 10,071 | 2,385 | 731 |
| | Known parameters | 9,439 | 1 | 0 |

At dispersion 0.001-1 under `v2.0.0` defaults, profile agreement lost 138 targets relative to `compat` and gained 23 (`net -115`; under BH/Q50, `compat` vs `profile` lost 134 and gained 22, `net -112`). Of the 138 losses under `v2.0.0` defaults, 85 had conflicting fits, 16 had primary dispersion 10 and 27 had zero ALT reads across the other 39 samples (`120/138` reached Q65 under the true generating parameters).

| ALT reads across the other 39 samples, dispersion 0.001-1 (`--v2-defaults`) | Targets | `v2.0.0` `compat` | Profile, primary only | Profile, agreement |
|---|---:|---:|---:|---:|
| 0 | 4,384 | 1,241 | 1,214 | 1,214 |
| 1-4 | 5,159 | 2,021 | 2,244 | 1,963 |
| 5-19 | 4,863 | 2,003 | 2,031 | 1,974 |
| >=20 | 15,594 | 9,718 | 9,718 | 9,717 |

At dispersion 1-10, avoiding the historical `0.001` dispersion fallback reduces false positives among 1,570,000 negatives from 8,722 (`legacy` BH/Q50) to 5,530 (`compat` BH/Q50) and 5,221 (`v2.0.0` defaults), while `profile` agreement reduces them further to 2,385 at lower sensitivity. All site-wise rules still produce substantially more positives among high-dispersion negatives than the known-parameter oracle (`1`); empirical-Bayes dispersion pooling for the negative-binomial solver remains tracked separately in [issue 202](https://github.com/IARCbioinfo/needlestack/issues/202).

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

[compare.py](compare.py) is scoped to these fixtures. It uses 17:7572815-7579962, the standard 1-based interpretation of the supplied TP53 BED interval. It times the R pipeline and the native caller with `--legacy-model`, checks their agreement and rejects differences between repeated native runs. The Q50 summary labels the reference column `compat`, but the timed command uses `--legacy-model`. The TP53 shard checks, the `profile` comparison with historical score and filter settings, and the v2 thread comparison are untimed. `--redo-baq` passes `-E` to both samtools and the native caller. The baseline uses current samtools options equivalent to the original pileup command. Small floating-point tolerances allow VCF formatting differences.

### Check the model without alignment files

These commands need the built executable and R. They generate their own inputs.

```sh
Rscript --vanilla benchmarks/regression.R build/needlestack
Rscript --vanilla benchmarks/stress.R build/needlestack
Rscript --vanilla benchmarks/sparse.R
Rscript --vanilla benchmarks/simulation.R build/needlestack
Rscript --vanilla benchmarks/simulation.R build/needlestack --high-dispersion
Rscript --vanilla benchmarks/simulation.R build/needlestack --v2-defaults
Rscript --vanilla benchmarks/simulation.R build/needlestack --high-dispersion --v2-defaults
```

### Check depth caps and Nextflow

On an idle machine, run `python3 tests/capped.py build/needlestack` to compare a depth cap at one site with the uncapped run. This test requires samtools.

Run `python3 -B tests/nextflow.py needlestack samtools bcftools` with these tools and Nextflow on PATH to compare directory and manifest inputs with direct calls. The test includes a mixed BAM and CRAM manifest, a region, an unrestricted run and the project entry point with a BED file.

## Statistical details

### What QUAL measures

By default (`--p-adjust none`), `FORMAT/QVAL` reports the Phred-scaled unadjusted probability `-10 * log10(p)` of observing at least that many supporting reads under the fitted negative-binomial background. Increasing cohort size `N` introduces no additional multiple-testing penalty, although scores can still change as the estimated background parameters `(ERR, SIG)` change with the cohort.

When `--p-adjust bh` is selected, for a single fitted model, order the sample upper-tail probabilities as $p_{(1)} \le \cdots \le p_{(n)}$. Before Phred capping or filtering, the smallest Benjamini–Hochberg adjusted value across samples is $\min_{1\le i\le n} n p_{(i)}/i$. The largest sample score is therefore the Phred transform of the [Simes statistic](https://pmc.ncbi.nlm.nih.gov/articles/PMC6676337/) for the joint null that all samples follow the fitted background for this allele.

The identity follows from the [BH calculation](../src/model.cpp). Neither `--p-adjust none` nor `--p-adjust bh` gives a formal calibration guarantee across $M$ genomic loci (panel-wide FDR calibration across loci and samples remains open future work). Samples share an estimated background, and the validity of a Simes test depends on the null p-values and their dependence. The caller caps scores at 1,000, filters individual calls and, in profile mode, takes the minimum score across fits per sample. These operations can change the maximum. At `INV_REF` sites the null concerns reference support. [High-dispersion simulations](#low-frequency-simulation) illustrate why QUAL alone cannot establish the probability of a false call.

The [caller](../src/variants.cpp) keeps QUAL numeric for compatibility with existing ranking and filtering workflows. This differs from the probability specified in [VCF 4.3 §1.6.1](https://samtools.github.io/hts-specs/VCFv4.3.pdf#page=8). See the [filtering examples](../README.md#filtering-by-qual) for PASS, filtered and unfitted records.

### Default compatibility checks

`--solver compat` uses the historical fit described [below](#implementation-and-compatibility), with an upper-boundary dispersion correction in `v2.0.0`: when both dispersion endpoint scores ($1/\sigma$ derivative) are strictly negative ($a < 0$ and $b < 0$, indicating $\sigma > 10$ or a non-monotone redescending crossing), `compat` scans a bounded 24-point interior grid for a negative-to-positive crossing and otherwise clamps to `max_sigma = 10`, whereas `--solver legacy` preserves the historical `min_sigma = 0.001` fallback. Because the 24-point scan is heuristic and conditioned on the current rate step, it does not guarantee detecting every interior root or yielding zero residual on every negative-endpoint cohort. After fitting, the CLI evaluates both equations at the unrounded estimate and emits the signed log-rate update and normalized dispersion residual with a warning above 10^-6 in absolute value. A positive inverse-dispersion score at the lower dispersion bound, or a negative one at the upper bound, satisfies the dispersion constraint and contributes zero dispersion residual. The [user guide](../USAGE.md#fit-diagnostics) defines the warning flags.

These checks evaluate only the reported solution. They do not search for competing fits or change a finite historical score. A separate calculation detects a flat interval at equal depths. When extra-robust exclusion leaves no nonzero tested counts, `compat` preserves historical scores with `ZERO_BACKGROUND` and `profile` withholds scores. All modes keep the native evidence and paired-call rules.

## Profile solver

The experimental `--solver profile` keeps the negative binomial mean, the Tukey constants (5 for slope and 3 for dispersion), the initial mean after the upper Tukey fence and the dispersion interval [0.001, 10]. The estimator can have several solutions. A numerical solution alone cannot establish that the samples represent a homogeneous background.

At each trial dispersion the solver estimates the log error rate in the direction of the slope score. The slope score divided by the weighted second moment is the regression step. It searches for changes from negative to positive in the dispersion score after fitting that conditional slope. The score differentiates with respect to the inverse dispersion, so a positive value at the lower limit or a negative one at the upper limit supports a constrained solution. Both can occur at one site.

- The scan uses 25 logarithmically spaced dispersions and refines brackets with TOMS 748. An interior rate requires an absolute slope step below 10⁻⁷. At rate 1 the solver also accepts a positive step pointing outside the feasible interval. An interior dispersion requires a normalized residual below 10⁻⁷. The latter divides the score by the sum of absolute contributions from observations and expected values. The slope window must include more than half the observations used for fitting. The algorithm starts from both the filtered mean and the median allele fraction when they differ, with the same starting floor of 0.1 expected counts at mean depth. If the second search brackets the first conditional root, it reuses that grid point. A pair of fits is considered identical only if both rate and dispersion agree to 10⁻⁷ relative tolerance.
- At equal depth with only zero inside the slope window, both equations reduce to matching the observed fraction of zeros. The solver checks both ends of this interval and starts the next bracket at its upper edge. For unequal depths, the solver checks consecutive grid points starting at 0.001. At each point, only zero may lie inside the slope windows, a majority of counts must be zero and the absolute normalized dispersion score must be at most 10⁻⁶. If at least two points qualify, it retains the first and last qualifying points and continues searching above them. This approximates the upper edge to grid resolution. A finite scan can still miss narrow crossings and other slope roots. The score range describes the fits found and has no confidence level.
- For small ranges of counts, the solver uses probability and digamma recurrences. Above 512 counts of support the slope calculation uses truncated moments through order six, derived from the negative binomial mass recurrence. Above 1,024 counts of support the dispersion calculation sums the low counts directly, then uses Gauss–Legendre quadrature and Gregory endpoint corrections for the rest. The [model tests](../tests/model.cpp) include independent R sums for means up to 150,000.
- The lowest-dispersion solution supplies the primary parameters and sample scores, with ties broken by lower error rate. On PASS records, QUAL is the largest lower score among positive calls. For each additional solution, the caller recomputes sample and power scores using the selected adjustment. BH and the hypothetical Holm calculation apply only with `--p-adjust bh`. A positive call or a powered negative requires agreement across solutions. Read `FORMAT/FT` before using a sample's genotype. `annotate` leaves input genotypes intact.

## Implementation and compatibility

- **Counting.** The caller reads one target window at a time, splitting windows across multiple `(tile, sample)` workers when descriptors permit while budgeting two descriptors per CRAM handle (stream plus reference) and dividing a `64 MiB` process-wide alignment block-cache budget across active handles (`<= 4 MiB` per handle). A contiguous alignment that needs no mate correction increments strand counters directly. HTSlib handles complex CIGARs and paired overlap adjustment. For a mixed window with capped columns, the caller queries from the first to the last capped base and replays only those columns in file order. It skips BAQ for reads covering only saturated targets when no pending mate needs overlap adjustment. The default is unlimited usable depth (`-d 0`). An explicit `-d 50000` keeps the first 50,000 usable bases per sample and site. The legacy pileup iterator limited read admission instead. The reference runs use a limit of 50,000 and none of the timed fixtures reach it. When depth is capped the caller processes batches of 256 to 4,096 reads where possible. Potentially overlapping mates sharing a locus stay together until their mates arrive, so memory can still grow with depth. Count matrices target about 64 MiB per window, with additional storage for alignments, indexes, sparse indels and output batches.
- **Candidate selection.** The caller checks which alternate bases occur in any sample before collecting counts across the cohort. Sparse indels are keyed by anchor and inserted sequence or deletion length. Each read can contribute at most once to the depth of an indel. The historical VCF added indel AO again to INFO/DP. Standard BED coordinates and padded edge contexts also correct legacy boundary behavior.
- **Compatibility and legacy modes.** Both retain the Tukey-filtered initial rate, zero-intercept mean, dispersion range 0.001 to 10, Tukey constants 5 and 3, 30-iteration limit and v1 slope stopping rule. Equal depths share expectations. For small ranges of counts, the implementation uses probability and digamma recurrences. For larger ranges it integrates the original 100-point natural spline analytically. The offset regression is a scalar weighted update. The bracketed dispersion solve uses Boost.Math TOMS 748. Only `legacy` always returns the lower bound when both endpoint scores have the same nonzero sign. See [the boundary correction](#default-compatibility-checks) for `compat`. Differences near iteration limits can arise from root finding, spline integration and floating-point order.
- **Scoring.** The inclusive negative binomial tail uses a regularized incomplete beta function. Scores are unadjusted by default. Optional BH correction applies per allele over all samples, including those omitted from the extra-robust fit. Power and Fisher strand statistics are computed only for records eligible for output. Hypothetical Holm scores reuse sorted probabilities and prefix maxima. The lower 1% quantile in R gives a count met or exceeded with at least 99% probability under the assumed alternative. This is consistent with the supplement's intent of a minimum expected count. The CLI retains this definition and uses a log-tail calculation when a probability would underflow. The 72 legacy power scores in the three deep-panel calls were infinite. The new scores are finite. The QVAL cap remains 1,000. The default call threshold rose from 50 to 65.
- **Paired interpretation.** The tumour power model depends on its own matched normal. The old R script switched all tumours when any normal was called. The native code uses the applicable strand limit for the allele type and consistent inclusive thresholds for genotypes and statuses. These choices can change paired classifications and strand-filtered calls. The synthetic integration tests exercise somatic calls, germline confirmation, power across independent pairs and potential cross-sample contamination. The legacy cohort benchmarks are unpaired.
- **Output.** Native VCF 4.3 declares contigs, uses standard missing values, marks passing records and includes model settings. An ineligible all-SNV record gets `FIT=SKIPPED` and missing model scores. Failed models and samples with conflicting fits carry explicit filters. Annotation retains input DP and AD and models the larger of DP and sum(AD) by default. Entirely missing AD contributes zero observations. Partial, negative and overflowing counts are rejected. These changes affect the content of the VCF even when the scores agree.

The two-sided Fisher test locates the opposite hypergeometric tail by binary search and sums both tails by recurrence. It uses the probability tolerance in R's `fisher.test`. The model uses reentrant log-gamma functions. Before multithreaded decoding with BAQ, the caller initializes HTSlib's shared Phred lookup table on the main thread.

The test suite also covers BAM/CRAM equivalence, BAQ against samtools, insertions sharing an anchor, deletion spans, mate overlaps, depth caps, inverted reference, extra-robust fitting, BED unions and shard boundaries, compressed and binary I/O, multiallelic annotation, malformed input and output publication failures. See [tests](../tests/). The model and integration suites passed on macOS arm64 in Release, AddressSanitizer with UndefinedBehaviorSanitizer, and ThreadSanitizer builds. They also passed in the Ubuntu 24.04 arm64 image (GCC 13.3 and HTSlib 1.19). Linux and macOS agreed on printed TP53 QVAL, QUAL, genotypes, filters and flags for all 11 default calls and ten profile calls. Only two numbers differed in the default VCF. At 17:7578210 the slope and dispersion residuals differed by less than 10⁻¹⁰, well below the 10⁻⁶ warning threshold. Profile VCFs were byte-identical.
