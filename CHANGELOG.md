# Changelog

## Unreleased

- **Overlapping mates (`needlestack call`).** Added `--overlap-mode htslib|discard-discordant|independent`, keeping `htslib` as the default and preserving `-x` / `--count-overlaps` as aliases for `independent`. `discard-discordant` drops overlapping primary mate observations before base-quality filtering or depth capping when both mates carry aligned A, C, G or T bases and disagree, while preserving `htslib` handling for concordant pairs, deletions, reference skips, ambiguous nucleotide codes (`N` or IUPAC symbols), missing `QNAME` (`*`), indel junctions on concordant anchors and ambiguous templates (counted on `stderr` as `ambiguous overlapping QNAME site-groups`). Conflicting overlap flags are rejected regardless of argument order, `benchmarks/validation/run.py` records overlap mode in cache provenance, and `##needlestackCall` records `overlapMode`. See [overlapping mates](USAGE.md#overlapping-mates) for details and benchmark uncertainty.
- **Poisson-Gamma LODO SNV calling and annotation (`needlestack call` and `needlestack annotate`).** Added opt-in `--model pg-lodo` and `--model pg-lodo-m2` (keeping `--model compat` as the default) with mandatory `--min-pgq`, deterministic block- and donor-excluded 192-context Empirical-Bayes Gamma priors (with symmetric two-sided homopolymer context stratification), donor-aggregated excess-variance sample and substitution-class multiplier shrinkage (`pg-lodo`), biological-donor grouping (`--donor-map`, `--pairs`, `--bg-unit`, `--bg-samples`, `--max-bg-af`, `--min-bg-donors`), `--amplicon-single-end`, `Number=A` VCF/BCF schema (`INFO/MODEL` separate from `INFO/FIT`, cohort reference `INFO/PG_CTX` and `INFO/PG_PRIOR`, `FORMAT/PGQ`, `FORMAT/S_MULT`, `FORMAT/BG_DON`, `FORMAT/BG_DP`, `FORMAT/BG_AO`, `FORMAT/BG_STAT`, `S_EXTRAP` and `InsufficientBg` protection against prior-only calls), exact discrete first-percentile Negative-Binomial detection power (`FORMAT/QVAL_minAF`), donor-aware paired `FORMAT/STATUS` classification, mixed SNV (`PG_LODO*`) and indel (`COMPAT`) workflows, SHA-256-verified `--export-bg-model` / `--bg-model` artifacts (`<PREFIX>.bg.json` and indexed `<PREFIX>.bg.counts.gz`), and `needlestack annotate` support via `--bg-model` or verified multi-donor `--all-sites` inputs. See [Poisson-Gamma LODO SNV calling](USAGE.md#poisson-gamma-lodo-snv-calling).

## v2.0.0 (2026-12-17)

[Changes since v1.1](https://github.com/IARCbioinfo/needlestack/compare/v1.1...v2.0.0) · [Migration guide](USAGE.md#moving-from-v1) · [TP53 example](README.md#try-it-on-tp53) · [Validation results](benchmarks/README.md)

Needlestack now runs as a standalone program. It retains the robust negative binomial model from the original publication. Several changes to read counts, scoring and filters can change which variants you detect.

### Running an analysis

- Use `needlestack call` with indexed BAM or CRAM files and a reference FASTA. Use `needlestack annotate` to score the allele depths in a multi-sample VCF or BCF without changing the original caller's genotypes, QUAL or FILTER.
- Set the number of threads with `-t` and choose a [file or stream](USAGE.md#files-and-streams) with `-o`. Use `--force` to replace a regular file. Both commands support compressed VCF and BCF.
- [Nextflow is optional](USAGE.md#nextflow). The DSL2 workflow accepts `--bams` or `--annotate`. For calling, split the targets across jobs and include all samples in every job. The output is an indexed VCF. The [native container](USAGE.md#containers) includes Needlestack and bcftools.
- Use [plot.R](examples/plot.R) to plot individual variants. The [v1.1 workflow](LEGACY.md) remains available for alignment plots and automatic reports.

### Changes that can affect calls

- **Scores.** The default `QVAL` is now an unadjusted Phred score with a cutoff of 65. Version 1.1 used a per-allele Benjamini–Hochberg adjustment and a cutoff of 50. See [scores and genotypes](USAGE.md#scores-and-genotypes) before reusing a threshold. Neither option controls false discoveries across the whole panel.
- **Background estimation.** Likely carriers can now be [excluded from fitting](USAGE.md#common-alleles) even if just one sample exceeds 20% support. All samples are still scored when a fit is available. The default `compat` solver corrects a [numerical problem](https://github.com/IARCbioinfo/needlestack/issues/199) that could assign minimal variability to highly variable sites. Use `--solver profile` to [check sensitivity to competing fits](USAGE.md#checking-a-call-with-profile).
- **Read counts.** [BED coordinates](https://github.com/IARCbioinfo/needlestack/issues/200) are zero-based and half-open. Contig order may differ between alignment files. Depth is unlimited unless you set `-d`, which caps usable bases after filtering. Overlapping mates count once, including at `-Q 0`. BAQ stays enabled. Use `-E` to recompute or `-B` to disable it.
- **Indels and strand bias.** [Indel counts](https://github.com/IARCbioinfo/needlestack/issues/198) distinguish uninterrupted junctions from competing indels. Ambiguous inserted bases cannot produce an ALT allele. The default strand odds ratio limits are 4 for SNVs and 10 for indels. Strand tests use the tested allele, including REF at inverted sites.
- **Genotypes.** [Binomial likelihoods](https://github.com/IARCbioinfo/needlestack/issues/130) replace the 75% cutoff. This reduced errors overall in the exome comparison but missed more homozygous indels at ALT fractions of 75–90%. Use `--legacy-gt` to compare the old rule on the same calls.
- **[Tumour–normal pairs](https://github.com/IARCbioinfo/needlestack/issues/197).** Each tumour uses its own matched normal to assess power. If the normal fails a filter, the tumour status can be `UNKNOWN`. Several tumours can share one normal without implicating each other in contamination warnings.
- **[VCF annotation](USAGE.md#annotation-depth).** REF support comes from AD[0]. Depth is the larger of DP and summed AD, or the sum alone if DP is missing. A wholly missing AD vector contributes no observations. For unsplit records, `--ad-depth` uses assigned counts alone.

### Updating downstream filters

[Select PASS sites before applying a QUAL threshold](README.md#filtering-by-qual). Only accepted calls contribute to PASS quality. Check sample `FT` for missing genotypes and `INFO/WARN` for unreliable estimates. Replace filters on the old `INFO/AF` with `INFO/NS_CALL_FRAC` if you want the fraction of samples called. `FORMAT/AF` remains AO/DP.

For a comparison with the old statistical defaults use `--legacy-model`. This keeps v2 read counting and pair classification. To reproduce a historical analysis, use the [original workflow](LEGACY.md).

## [v1.1](https://github.com/IARCbioinfo/needlestack/tree/v1.1) (2019-05-21)
[Full Changelog](https://github.com/IARCbioinfo/needlestack/compare/v1.0...v1.1)

**Implemented enhancements:**

- add needlestack logo in log.info [\#182](https://github.com/IARCbioinfo/needlestack/issues/182)
- add INFO field containing allelic frequency [\#174](https://github.com/IARCbioinfo/needlestack/issues/174)
- Add an option to only plot somatic mutations [\#149](https://github.com/IARCbioinfo/needlestack/issues/149)
- Make the main 3 processes pipe-friendly to avoid intermediate outputs [\#147](https://github.com/IARCbioinfo/needlestack/issues/147)
- Re-write pileup2baseindel.pl in C++ [\#146](https://github.com/IARCbioinfo/needlestack/issues/146)
- Flag possible cross-sample contamination of normal DNA in tumor samples [\#138](https://github.com/IARCbioinfo/needlestack/issues/138)
- Put ./. genotype when there is no power to identify a variant [\#137](https://github.com/IARCbioinfo/needlestack/issues/137)
- Implement Tumor-Normal pair somatic variant calling  [\#133](https://github.com/IARCbioinfo/needlestack/issues/133)
- Add alignment plot in the PDF [\#73](https://github.com/IARCbioinfo/needlestack/issues/73)
- Make a script that would run needlestack without nextflow [\#72](https://github.com/IARCbioinfo/needlestack/issues/72)

**Fixed bugs:**

- max\_dp default value in readme is wrong [\#176](https://github.com/IARCbioinfo/needlestack/issues/176)
- --help should exit 0 [\#161](https://github.com/IARCbioinfo/needlestack/issues/161)
- Manage bed specification for both bed and region [\#157](https://github.com/IARCbioinfo/needlestack/issues/157)
- Using  renamed symlinks as input BAM files doesn't work with --use\_file\_name option [\#152](https://github.com/IARCbioinfo/needlestack/issues/152)

**Closed issues:**

- How to identify each sample? [\#166](https://github.com/IARCbioinfo/needlestack/issues/166)
- Github readme != Docker readme [\#159](https://github.com/IARCbioinfo/needlestack/issues/159)

## [v1.0](https://github.com/IARCbioinfo/needlestack/tree/v1.0) (2016-08-03)
[Full Changelog](https://github.com/IARCbioinfo/needlestack/compare/v0.3...v1.0)

**Implemented enhancements:**

- Manage the three possible genotypes in vcf [\#130](https://github.com/IARCbioinfo/needlestack/issues/130)
- The graph showing AF vs log10\(qval\) should show phred-scaled qvalues [\#121](https://github.com/IARCbioinfo/needlestack/issues/121)

**Fixed bugs:**

- Contours seem to be incorrect [\#128](https://github.com/IARCbioinfo/needlestack/issues/128)
- correct file name extraction for sample name [\#126](https://github.com/IARCbioinfo/needlestack/issues/126)
- Let min\_qval be equal to 0 [\#119](https://github.com/IARCbioinfo/needlestack/issues/119)
- plot improved error rate confidence interval  [\#117](https://github.com/IARCbioinfo/needlestack/issues/117)

**Closed issues:**

- QUAL should not be reported as Inf in VCF when q-value=0 [\#125](https://github.com/IARCbioinfo/needlestack/issues/125)
- Add pipeline execution DAG in README [\#123](https://github.com/IARCbioinfo/needlestack/issues/123)

## [v0.3](https://github.com/IARCbioinfo/needlestack/tree/v0.3) (2016-05-03)
[Full Changelog](https://github.com/IARCbioinfo/needlestack/compare/v0.2...v0.3)

**Implemented enhancements:**

- color points by qvalues in regression plot [\#85](https://github.com/IARCbioinfo/needlestack/issues/85)
- Add an option to directly input a region for calling in the command line [\#71](https://github.com/IARCbioinfo/needlestack/issues/71)
- Improve the bed split method [\#47](https://github.com/IARCbioinfo/needlestack/issues/47)
- Change the number of entry in the INFO and FORMAT VCF fields [\#108](https://github.com/IARCbioinfo/needlestack/issues/108)
- Add contour lines for a set of qvalues in the plot [\#100](https://github.com/IARCbioinfo/needlestack/issues/100)
- Add an option to choose output VCF file name \(--out\_vcf?\) [\#81](https://github.com/IARCbioinfo/needlestack/issues/81)
- Change the way we publish new version [\#69](https://github.com/IARCbioinfo/needlestack/issues/69)
- Make the stable docker file more stable [\#68](https://github.com/IARCbioinfo/needlestack/issues/68)
- Add more tests in CircleCI [\#55](https://github.com/IARCbioinfo/needlestack/issues/55)
- Remove unnecessary intermediate outputs [\#51](https://github.com/IARCbioinfo/needlestack/issues/51)
- In the absence of a bed file the pipeline should run on the full reference genome [\#39](https://github.com/IARCbioinfo/needlestack/issues/39)
- Improve R script command line parsing [\#38](https://github.com/IARCbioinfo/needlestack/issues/38)
- Add version numbers in VCF output [\#20](https://github.com/IARCbioinfo/needlestack/issues/20)

**Fixed bugs:**

- VCF files have to be sorted [\#110](https://github.com/IARCbioinfo/needlestack/issues/110)
- Sometimes large number in VCF files are written in scientific notations [\#109](https://github.com/IARCbioinfo/needlestack/issues/109)
- error when coverage is null for every bam file [\#99](https://github.com/IARCbioinfo/needlestack/issues/99)
- Calling doesn't work when a region contains only T in the reference [\#96](https://github.com/IARCbioinfo/needlestack/issues/96)
- Check that BAM folder contains bam files  [\#66](https://github.com/IARCbioinfo/needlestack/issues/66)
- Check if the gzi is present if the ref is gz [\#65](https://github.com/IARCbioinfo/needlestack/issues/65)
- Verify the user inputs are correct [\#42](https://github.com/IARCbioinfo/needlestack/issues/42)

## [v0.2](https://github.com/IARCbioinfo/needlestack/tree/v0.2) (2015-10-19)
[Full Changelog](https://github.com/IARCbioinfo/needlestack/compare/v0.1...v0.2)

**Implemented enhancements:**

- Add logo image [\#62](https://github.com/IARCbioinfo/needlestack/issues/62)
- add --no\_indel option [\#56](https://github.com/IARCbioinfo/needlestack/issues/56)
- Correct english typos in readme, help and log [\#53](https://github.com/IARCbioinfo/needlestack/issues/53)
- The pipeline randomly crashes with java.nio.file.NoSuchFileException: XXX\_empty.pdf [\#49](https://github.com/IARCbioinfo/needlestack/issues/49)
- Add information about the pipeline in the log [\#41](https://github.com/IARCbioinfo/needlestack/issues/41)
- Add program usage when launched with --help [\#40](https://github.com/IARCbioinfo/needlestack/issues/40)
- Change the way chromosome length is calculated [\#34](https://github.com/IARCbioinfo/needlestack/issues/34)
- Option `all\_sites` should rather be called `all\_SNVs` [\#33](https://github.com/IARCbioinfo/needlestack/issues/33)
- Choose a better name for the pipeline and change file names accordingly [\#31](https://github.com/IARCbioinfo/needlestack/issues/31)
- Add contigs in VCF header [\#25](https://github.com/IARCbioinfo/needlestack/issues/25)
- Move to IARC-bioinfo organisation repo [\#22](https://github.com/IARCbioinfo/needlestack/issues/22)
- Add a zoomed regression plot [\#21](https://github.com/IARCbioinfo/needlestack/issues/21)

**Fixed bugs:**

- The pipeline randomly crashes with java.nio.file.NoSuchFileException: XXX\\_empty.pdf [\#49](https://github.com/IARCbioinfo/needlestack/issues/49)
- QVAL is wrongly called GQ for indels [\#36](https://github.com/IARCbioinfo/needlestack/issues/36)
- Dockerfile always adds scripts from master branch [\#27](https://github.com/IARCbioinfo/needlestack/issues/27)
- CircleCI deploy.sh doesn't trigger correctly Docker Hub [\#26](https://github.com/IARCbioinfo/needlestack/issues/26)

## [v0.1](https://github.com/IARCbioinfo/needlestack/tree/v0.1) (2015-09-18)
**Implemented enhancements:**

- Choose strand bias filter to apply [\#15](https://github.com/IARCbioinfo/needlestack/issues/15)

**Fixed bugs:**

- Pipeline crashed when no variant is found [\#14](https://github.com/IARCbioinfo/needlestack/issues/14)
- Cutting bed files with zero length regions was not working properly [\#10](https://github.com/IARCbioinfo/needlestack/issues/10)



\* *The v1.1 and earlier entries were generated by [github_changelog_generator](https://github.com/skywinder/Github-Changelog-Generator)*
