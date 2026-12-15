# Changelog

## Unreleased · Needlestack 2

See [Moving from v1](USAGE.md#moving-from-v1) for the option mapping and an analysis checklist. Existing studies can still use the [v1.1 tag](LEGACY.md).

### Running Needlestack

- `needlestack call` reads indexed BAM or CRAM directly. `needlestack annotate` adds scores to a multi-sample VCF or BCF. Both accept `-t` for threads and `-o` for a relative or absolute output path. Use `--force` to replace a regular file. [Output formats and streams](USAGE.md#files-and-streams) include compressed VCF, binary BCF and stdin for annotation.
- [Nextflow is optional](USAGE.md#nextflow). The project now launches DSL2 with `--bams` or `--annotate`. Calling distributes intervals across tasks, keeps every sample in each task and produces an indexed VCF. [The native image](USAGE.md#containers) contains Needlestack and bcftools. When maintainers publish a stable GitHub release, [GitHub Actions](RELEASING.md#publish-after-approval) publishes the Linux AMD64 image to Docker Hub under the same version tag.
- Generate a PDF for selected calls with [plot.R](examples/plot.R). Alignment plots and automatic per-variant reports remain part of v1.1.

### Changes that can affect results

- [BED](https://github.com/IARCbioinfo/needlestack/issues/200) intervals now use zero-based, half-open coordinates. Depth is unlimited by default. `-d` caps usable bases after filtering. Overlapping mates count once even at base quality zero. BAQ stays enabled, with `-E` to recompute or `-B` to disable it. Per-BAM `@SQ` contig resolution (`sam_hdr_name2tid`) prevents silent data loss on mixed-contig-order BAM cohorts.
- [Indel counts](https://github.com/IARCbioinfo/needlestack/issues/198) distinguish uninterrupted junctions from competing indels. Ambiguous inserted bases cannot produce an ALT allele. Strand filters now use the appropriate SNV or indel limit, detect complete strand separation and test REF at inverted sites. Default `SOR` limits are now `--sb-snv 4` and `--sb-indel 10` (`100` for `RVSB` and `1000` for `FS`; restored to `100`/`1000` under `--legacy-model`).
- [Tumour–normal classification](https://github.com/IARCbioinfo/needlestack/issues/197) uses each tumour's own normal to assess power. Rejected normal evidence can lead to `UNKNOWN`. Multiple tumours can share one normal without implicating each other in a contamination warning.
- [Annotation](USAGE.md#annotation-depth) uses AD[0] for REF support and the larger of DP and summed AD for depth. DP is optional. Completely missing AD contributes zero observations. For unsplit records, `--ad-depth` uses assigned counts alone.
- **Cohort-size-invariant scoring (`--p-adjust none|bh`, `--min-qval 65`)**: `FORMAT/QVAL` and `Power::score` (`QVAL_minAF`) now default to raw per-sample `phred(p)` (`--p-adjust none`) with `--min-qval 65`, avoiding per-site Benjamini–Hochberg cohort-size drift across `N`. Pass `--p-adjust bh` to restore per-site BH + Holm power insertion. `##needlestackModel` records `p_adjust="none"` or `"bh"`.
- **`compat` KKT boundary fix**: In `src/model.cpp`, strictly overdispersed boundary fits (`S_{1/sigma} < 0` at both `min_sigma` and `max_sigma`) scan 12 log-spaced interior points for a double crossing and otherwise clamp cleanly to `max_sigma = 10` (`DISP_RES=0`), eliminating false `SIG = 0.001` collapses; the historical `0.001` fallback is preserved only under `--solver legacy`.
- **Extra-robust defaults ON (`--extra-robust`, `--extra-min 0`, `--no-extra-robust`)**: High-AF carrier exclusion (`AF > 0.20`, `excluded >= 1`, `excluded < 0.5 * n`, `n - excluded > 10`) is now enabled by default, with `--no-extra-robust` available (recommended for `N < 25`).
- **Binomial LLR genotype dosage (`#130`)**: `needlestack call` replaces the 75% AF homozygous heuristic with a binomial log-likelihood comparison between heterozygous (`0.5`) and homozygous (`1 - clamp(ERR, 1e-3, 0.05)`) models; `--legacy-gt` (`call` only) restores the 75% rule.
- **One-flag `--legacy-model`**: Reproduces historical `v1.1` statistical defaults (`--solver legacy`, `--p-adjust bh`, `--min-qval 50`, `--no-extra-robust`, `--extra-min 0.1`, `--legacy-gt`, permissive strand limits) while respecting explicit flag overrides.
- **Bit-identical I/O & 2D threading optimization**: `4 MiB` (`4 << 20`) `hts_set_cache_size` per stream and 2D `(tile, sample)` alignment counting (`src/alignments.cpp`) accelerate multi-sample regional BAM/CRAM reading while preserving the precomputed cubic-spline expectation table and bit-identical VCF output.

### Reading the output

- [Filter sites on PASS before QUAL](README.md#filtering-by-qual). Only accepted calls set PASS quality. Filtered records may retain a diagnostic score. Check sample `FT` for missing genotypes. `INFO/NS_CALL_FRAC` replaces the historical use of `INFO/AF`. `FORMAT/AF` remains AO/DP. Annotation preserves the original caller's fields.
- [Fit diagnostics](USAGE.md#fit-diagnostics) flag unreliable estimates, including `ZERO_BACKGROUND` after exclusion. The default `compat` retains historical fitting with the KKT boundary fix. The experimental `profile` solver withholds calls when solutions disagree. This can reduce sensitivity. See the [comparisons and limitations](benchmarks/README.md) and [biological validation](benchmarks/validation/README.md).
- **Deferred to `v2.1.0` roadmap**: Empirical-Bayes/hierarchical dispersion and rate partial pooling (`#202`), leave-donor-out background + carrier-mixture likelihood, fragment-quality / `BBQ` / `--model standard|umi|duplex` / single-cell extensions, `M x N` panel-wide FDR calibration, and multi-SNP donor contamination estimation are intentionally excluded from `v2.0.0`.

### Validation summary (`v2.0.0` Osiris re-validation & expanded Cohorts 3C / 4)

- **Staged cohort re-validation ([`v2_0_0_validation_summary.json`](benchmarks/validation/results/v2_0_0_validation_summary.json))**:
  - `Cohort 1` (`N = 50` exomes): `-t 1` vs `-t 32` is 100% bit-identical (`2,421` records on `core2000`) and `1.55×` (`c1_full` `904.5s -> 584.4s`) / `1.66×` (`c1_core50` `361.4s -> 217.4s`) faster via `4 MiB` cache + 2D `(tile, sample)` threading. GIAB `HG001` reached `25.11%` recall (`955/3,804`), `96.66%` precision, and `8.124 FP/Mb` (vs `553c3f3`: `14.51%`, `93.24%`, `9.847 FP/Mb`). On `166,770` NYGC 50-donor genotypes, `#130` binomial LLR cut `het_called_hom` errors by `63%` overall (`54 -> 20`) and `65%` at `DP < 20` (`43 -> 15`, concordance `94.65% -> 98.05%`).
  - `Cohort 2A` (`N = 30` WES): `106/179` (`59.22%`) somatic recall, `0` FPs (`0.00 FP/Mb`, `100.0%` precision), `0/242` germline leakage (`113/179`, `1` FP under `--legacy-model`).
  - `Cohort 2B` (`200×` WGS dilutions): `--min-dp 30` cut `100%` purity FPs `19×` (`57 -> 3`, `17.62 -> 0.93 FP/Mb`, `97.25%` precision, `80.30%` recall via KKT `max_sigma=10` + `SOR 4/10` + `--min-qval 65`); `--min-dp 20` recovered `89.39%` (`118/132`) at `1.55 FP/Mb`.
  - `Cohort 3A/3B` & `N=15..78` scaling: `SampleEp` `20/72` (`bf_fp=9` at `-Q 25` vs `13/72`, `bf_fp=19` under `--legacy-model`); `SampleDf` `61/72` (`-Q 13`) / `59/72` (`-Q 25`) vs `53/72`; `c3b_raw` `-d 0` vs `-d 50000` emitted identical `508` records / `683` PASS calls; across `N=15..78` (`-Q 25`), `v2.0.0` (`none`, `Q>=65`) grew from `22.2%` (`16/72` at `N=15`) to `38.9%` (`28/72` at `N=78`; `16 -> 21 -> 20 -> 27 -> 28`, despite a `21->20` dip at `N=38`) while `--legacy-model` (`bh`, `Q>=50`) fell `17 -> 19 -> 14 -> 13 -> 14 / 72` (`23.6% -> 19.4%`) with higher `bf_fp` (`20..25` vs `6..12`).
- **Expanded cohorts ([`expanded_cohort_results.json`](benchmarks/validation/results/expanded_cohort_results.json))**:
  - `Cohort 3C` (`PRJEB45628` UMI `Deduped` vs non-UMI `PosDeduped` at `N=78`, and `N=125` `126`-BAM combined `PRJEB45628 + PRJEB110902`): UMI `Deduped` cut median `ERR` `30–50×` (`0.000221 -> 4.3e-6` at `-Q 13`), raising `SampleEp` recall to `43/72` (`59.72%`, `-Q 13`) / `39/72` (`54.17%`, `-Q 25`), while `-Q 25` cut `SampleBf` FPs `4.3×` (`282 -> 66`) at `N=78` and `4.8×` (`276 -> 58`) at `N=125` (`~31.6 min`, `1.3 GB` RSS, `32/72` `Ep` and `59/72` `Df`).
  - `Cohort 4` (`SRP162370` SEQC2 `HCC1395/HCC1395BL` FFPE WES `1h, 2h, 6h, 24h`): on `24h` FFPE, `v2.0.0` cut FPs `2.6×` (`13 -> 5`, `16.44 -> 6.32 FP/Mb`, precision `81.69% -> 91.94%`) and `-Q 25` cut FPs `4.3×` (`3`, `3.79 FP/Mb`, `95.00%` precision); `1h/2h/6h` FPs fell `6 -> 2` (`1` at `-Q 25`), `5 -> 2` (`0` at `-Q 25`), and `4 -> 0` (`100%` precision), with `0` germline leakage across all 18 FFPE runs.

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
