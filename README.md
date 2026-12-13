# Needlestack

Needlestack estimates a sequencing error model for each candidate allele across a cohort. It calls rare SNVs and simple indels, or scores alleles in an existing multi-sample VCF or BCF. The [paper](https://doi.org/10.1093/nargab/lqaa021) describes the method and its validation.

**Native CLI, 2.0.0-dev.** This development version runs as one C++17 program. It reads indexed BAM and CRAM files through HTSlib, fits the robust negative binomial model in memory and writes VCF or BCF. R, samtools and Nextflow are optional for downstream reports, testing and orchestration. The [original Nextflow and R workflow](LEGACY.md) is still available for existing analyses.

**Development build.** The default keeps historical scores and adds [numerical diagnostics](#fit-diagnostics). The experimental `--solver profile` withheld three [panel-supported TP53 genotypes](benchmarks/README.md#tp53-cross-check). It also detected fewer [simulated low-frequency targets](benchmarks/README.md#low-frequency-simulation). Review the [changes from v1](benchmarks/README.md#implementation-and-compatibility) before switching an established analysis. [Issue 201](https://github.com/IARCbioinfo/needlestack/issues/201) tracks calibration.

## Quick start

Build with a C++17 compiler, CMake 3.18+, pkg-config, HTSlib 1.17+ and Boost headers 1.71+. On Ubuntu 24.04 the packages are `g++ make cmake pkg-config libhts-dev libboost-dev`. With Homebrew, make sure CMake and pkg-config can find `boost` and `htslib`. Installing Python 3.8+, samtools and bcftools before configuring also enables the integration tests.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
(cd build && ctest --output-on-failure)
export PATH="$PWD/build:$PATH"
needlestack --help
```

For a tagged release add `-DNEEDLESTACK_DEV_BUILD=OFF` when configuring CMake to drop the development suffix. For a local installation, use `cmake --install build --prefix "$HOME/.local"`. A multi-stage [container recipe](docker/native.Dockerfile) runs both tests and packages the caller and bcftools. Build it from this directory with `docker build -f docker/native.Dockerfile -t needlestack:dev .`.

[GitHub Actions](.github/workflows/ci.yml) runs the model and CLI tests in Release, with AddressSanitizer and UndefinedBehaviorSanitizer together, and with ThreadSanitizer separately. The Container job builds the image and runs `needlestack --version` inside it. The [comparisons against the R implementation](benchmarks/README.md#run-locally) run separately from CI.

## Usage

Use a homogeneous cohort prepared and sequenced under comparable conditions, ideally at least 20 samples. The model learns systematic errors from this cohort. Differences in sample preparation or sequencing chemistry can look like variants. Common polymorphisms and recurrent tumour hotspots can enter the background.

```sh
# Call a targeted cohort. One aligned sample per file.
needlestack call -f reference.fa -L panel.bed -t 8 -o calls.vcf.gz cohort/*.bam
bcftools index calls.vcf.gz

# Read a path list and stream uncompressed BCF to another Unix tool.
needlestack call -f reference.fa -b samples.txt -r 17:7572815-7579962 -Ou |
    bcftools view -f PASS -i 'QUAL>=80' -Oz -o selected.vcf.gz

# Score all ALT alleles in an existing multi-sample file.
needlestack annotate -t 4 -o scored.bcf cohort.vcf.gz
```

- Supply a FASTA index and, for BGZF FASTA, a `.gzi`. Alignments must be coordinate-sorted and indexed. One file handle per sample stays open. Check the open-file limit for large cohorts. Contig names must follow the SAM/VCF character rules. Target contig names and lengths must agree across files.
- Names come from read group `SM` tags. Use `--use-file-name` for file stems. Names must be unique. A list has one path per line, relative to the working directory. Use `-b -` for a list on stdin. Sample order follows the list, then positional inputs.
- Use one 1-based inclusive `-r contig:start-end`, a whole contig, or a 0-based half-open `-L targets.bed`. The caller unions overlapping BED intervals in FASTA order. Without a target it scans the indexed reference.
- The caller uses all qualifying bases by default (`-d 0`). Use `-d 50000` to keep the first 50,000 usable bases per sample and position. Capped pileups drain in batches of 256 to 4,096 reads when possible. Mates that might overlap stay together until overlap adjustment is complete. Many pairs at one locus can exceed this target. The cap applies after filtering. The summary counts a sample and position as capped only when the caller drops a usable base there. The caller tries to raise its process file limit within the existing hard limit for large cohorts.
- Output defaults to stdout. `-`, `/dev/stdout`, `/dev/fd/1` and `/proc/self/fd/1` use the same stream. Other `/dev/fd/N` and `/proc/self/fd/N` paths duplicate an inherited descriptor and share its offset. A nonempty regular file on such a descriptor requires `--force`. The write starts at the inherited offset and any old bytes beyond the new end are removed after a successful close. Append mode keeps all previous bytes. Never redirect the shell onto an input file because it may truncate it before the caller starts. Existing FIFOs and character devices also stream directly. Named regular files are published only after closing successfully, by hard link or an exclusive rename where supported. If publication fails, the error gives the location of the completed file. `--force` allows atomic replacement of a regular output. Rebuild any external index afterwards. New files receive mode 0666 filtered by the process umask. Symlinks are allowed only for FIFOs and character devices. Select plain VCF, BGZF VCF, BCF or uncompressed BCF with `-Ov`, `-Oz`, `-Ob` or `-Ou`. Diagnostics go to stderr. Exit codes are 0 for success, 2 for usage errors and 1 for processing errors.
- Annotation streams VCF/BCF, including stdin as `-`. It requires integer `FORMAT/AD` in REF, ALT order. Integer `FORMAT/DP` is optional. All solvers use `max(DP, sum(AD))` when DP is present and `sum(AD)` otherwise. This retains competing alleles in the denominator after `bcftools norm -m -any` when DP preserves total locus depth. Reference support remains AD[0]. Use `--ad-depth` only for unsplit records when modelling allele-assigned depth alone. The header records `MAX_DP_AD` or `SUM_AD`.
- A wholly missing AD vector contributes zero observations even with positive DP. Partially missing vectors, negative counts and sums above the signed 32-bit limit are rejected. The summary counts complete AD vectors with sums above and below reported DP. The command rejects collisions with its annotation tags or structured settings (`ID=needlestack` in `##needlestackModel` or `##needlestackAnnotation`). Input DP, AD, genotypes, filters and site qualities are preserved.
- For a regression report, select records from `call` output and pipe plain VCF to the optional base R example. It uses the original plotting code without refitting. Use `--labels` for sample names. The original pipeline retains alignment plots and contour options.

```sh
bcftools view -r 17:7578210-7578210 calls.vcf.gz | Rscript examples/plot.R report.pdf
```

## Moving from the original pipeline

| Original Nextflow option | Native CLI |
| --- | --- |
| `--input_bams`, `--ref`, `--output_vcf` | `call -f ref.fa -o out.vcf.gz cohort/*.bam` or `-b paths.txt` |
| `--input_vcf`, `--output_annotated_vcf` | `annotate -o scored.bcf input.vcf.gz` |
| `--bed` or `--region` | `-L targets.bed` or `-r contig:start-end` |
| `--map_qual`, `--base_qual`, `--max_dp` | `-q`, `-Q`, `-d` |
| `--min_dp`, `--min_ao`, `--min_af`, `--min_qval` | `--min-dp`, `--min-ao`, `--min-af`, `--min-qval` |
| `--tn_pairs`, `--power_min_af`, `--sigma_normal` | `--pairs`, `--power-min-af`, `--sigma-normal` |
| `--all_SNVs`, `--no_indels`, `--extra_robust_gl` | `--all-snvs`, `--no-indels`, `--extra-robust` |
| `--nsplit` | `-t` for one process or `--shard I/N` for separate processes |

Check the [compatibility notes](benchmarks/README.md#implementation-and-compatibility) before substituting the CLI in an established analysis. The old entry point remains `needlestack.nf`.

## Parallel execution

**Keep the full cohort in every task.** Splitting samples changes the fitted error distribution and the multiple-testing correction. Inside one process, `-t` sets the total number of compute and BGZF workers. Workers first decode different samples into bounded windows, then fit different positions. A single writer emits records in reference order. Each worker uses the same sample order regardless of scheduling.

For I/O-bound workloads such as `--all-snvs` or mostly unfitted VCFs, `--io-threads N` assigns N workers to a shared BGZF pool. Set `-t` to at least N + 1. For example, `annotate -t 4 --io-threads 1 -Ob cohort.vcf.gz` leaves three compute workers. HTSlib starts a separate queue coordinator per compressed variant stream, so the OS thread count can exceed `-t`. Synchronous I/O remains the default. BAM and CRAM decoding stays parallel across samples.

For distributed runs, `--shard I/N` selects the I-th of N disjoint slices of the target bases, numbered from 1. Each uses the same inputs and options. Concatenate in numeric shard order with `bcftools concat`. Indels belong to the shard containing their anchor. The split balances target bases, so runtime can still vary with depth.

The [optional Nextflow DSL2 example](examples/nextflow/main.nf) scatters BCF shards and gathers a BGZF VCF with CSI index. Put the native executable and bcftools on the task PATH. Supply `--bams` with a directory containing alignments and indexes or a text manifest with one BAM or CRAM path per line. The wrapper resolves relative paths against the manifest directory, stages adjacent indexes and preserves list order. Use a fresh output directory. Choose `--region contig:start-end` or `--bed`, or omit both for the whole reference.

```sh
nextflow run ./examples/nextflow/main.nf --ref reference.fa --bams cohort \
    --bed panel.bed --parts 8 --threads 4 --outdir results
```

The example writes a manifest inside each task so the shell argument limit does not constrain the cohort. Pass `--pairs pairs.tsv` for paired calls. Use underscores in Nextflow parameter names. Calling accepts `--use_file_name`, `--no_indels`, `--all_snvs`, `--no_baq` or `--redo_baq`, `--min_baseq`, `--min_mapq`, `--max_depth`, `--min_qval`, `--sb_type`, `--sb_snv`, `--sb_indel`, `--power_min_af` and `--sigma_normal`. Both commands accept `--solver`, `--min_dp`, `--min_ao`, `--min_af`, `--extra_robust`, `--extra_af`, `--extra_min` and `--extra_max`.

To annotate an existing cohort, run one threaded task. The result is `annotated.vcf.gz` in input order without an index. `--ad_depth` selects the optional sum-of-AD mode.

```sh
nextflow run ./examples/nextflow/main.nf --annotate cohort.bcf \
    --extra_robust --threads 4 --outdir scores
```

## How to interpret a call

The caller skips alignments with absent sequence (`SEQ=*`). It also excludes unmapped, secondary, QC-failed, duplicate and improperly paired reads. It applies extended BAQ and HTSlib mate-overlap handling by default. The minimum mapping quality is 0 and minimum base quality is 13. By default HTSlib uses valid stored BQ tags. Use `-E` (`--redo-baq`) to ignore them or `-B` to disable BAQ, never both. An already-applied ZQ tag prevents recomputation. Check `BAQ` and `redoBAQ` in the output header. At `-Q 0` overlapping mates still contribute once, unlike mpileup. A genuine zero-quality singleton remains eligible. Use `-x` to count mates independently. Counts include usable A/C/G/T at the anchor. Reference skips and deletion interiors contribute no bases. Insertions and deletions use the anchor quality and original alignment representation. There is no local haplotype assembly or left normalization.

For each allele, the fitted mean is `ERR × depth` (call DP or the annotation depth described above) and variance is `mean + SIG × mean²`. A fit requires median depth at least 30, at least ten samples strictly above 30, and peak alternate count at least 3. Change these gates with `--min-dp`, `--min-ao` and `--min-af`. The gates apply to the cohort, so a lower-depth sample can still have a score.

- `QVAL` is the Phred-scaled Benjamini–Hochberg correction of inclusive upper-tail probabilities **across samples for one allele**, capped at 1,000.
- A record normally requires a sample with QVAL at least 50 passing its strand filter. Choose SOR, RVSB or FS with `--sb-type` and set `--sb-snv` and `--sb-indel`. Default limits are permissive. At `INV_REF` loci, sample and site SOR and RVSB measure the tested REF against the ALT background. Raw `SB` and `SRF,SRR,SAF,SAR` stay in REF, ALT order. SOR uses the unsmoothed odds ratio. Opposite strands with no common support score 99. A missing allele or support confined to the same strand gives −1 (undefined). A finite strand limit below 99 rejects complete separation.
- `INFO/NS_CALL_FRAC` divides the number of positive calls after all filters by `INFO/NS`, the number of samples with depth above zero. It counts ALT outliers normally and REF outliers at `INV_REF` sites, including `0/0` calls. It is missing without a fit or coverage.
- `FORMAT/AF` is the sample's ALT read fraction (AO/DP), including at inverted sites. It is missing at zero depth. `FORMAT/SB` lists forward and reverse REF counts followed by forward and reverse ALT counts. `INFO/DP` sums sample depths.
- When more than half the cohort has ALT fraction above 0.8, the model tests reference support and reports `QVAL_INV` and `WARN=INV_REF`. Annotation uses AD[0] for this test. Earlier versions attributed unassigned reads to REF. `--extra-robust` excludes samples above 0.2 AF when their fraction is strictly between 0.1 and 0.5 and more than ten samples remain. It then scores the full cohort.
- `--all-snvs --min-ao 0 --min-dp 1` requests all three substitutions at each covered canonical base. Sites without a fit have `FILTER=NoFit`, including `FIT=SKIPPED` when an allele fails the cohort gates. Fitted sites without a positive call report `LowQVAL` if no sample reaches threshold, or `StrandBias` and/or `ModelConflict` when those filters reject the evidence.
- `FORMAT/FT` is `PASS` for a positive call or an adequately powered negative. `StrandBias`, `LowPower`, `NoDepth`, `ModelConflict` and `NoFit` give a missing genotype. A significant observation that fails the strand limit retains its score and counts.

### Filtering by QUAL

For `call`, use **FILTER and QUAL together**. FILTER tells you whether any sample passed. QUAL ranks the evidence for the tested allele across samples. The following example retains sites with at least one accepted call scoring 80 or more.

```sh
bcftools view -f PASS -i 'QUAL>=80' calls.vcf.gz
```

| Site result | Value written to QUAL |
|---|---|
| `PASS` | Highest score among positive calls after strand and model filters. With multiple fits, take each sample's lowest score across fits first. |
| Fitted, no positive call | Highest primary score across samples, for diagnosis. A high score can coexist with `StrandBias` or `ModelConflict`. |
| No usable fit, including `FIT=SKIPPED` | Missing (`.`). |

For example, if a strand-biased sample scores 1,000 and the only accepted sample scores 52, the record has `FILTER=PASS` and `QUAL=52`. The command above excludes it. At a site flagged `INV_REF`, QUAL measures evidence for **REF** against an ALT background. Read `FORMAT/QVAL_INV` there and `FORMAT/QVAL` elsewhere.

**Statistical interpretation.** [VCF 4.3 §1.6.1](https://samtools.github.io/hts-specs/VCFv4.3.pdf#page=8) defines QUAL in terms of the probability that the ALT assertion is wrong. Needlestack deliberately uses this column for its historical Phred-scaled evidence score so that existing QUAL filters still work. A QUAL of 80 does **not** imply a probability of 10⁻⁸ that ALT is absent. The [statistical notes](benchmarks/README.md#what-qual-measures) explain the link to the Simes test and the limits of that interpretation. The `##needlestackQUAL` header records the convention.

**Migration.** Use `INFO/NS_CALL_FRAC` for the fraction of covered samples called. The caller omits `INFO/AF`, which VCF reserves for ALT allele frequency. `FORMAT/AF` remains AO/DP. If you used the development build with `INFO/NS_QVAL`, switch that filter to QUAL. These rules apply only to `call`. `annotate` preserves the input caller's QUAL, FILTER, INFO/AF and genotype fields.

### Fit diagnostics

**Use `FILTER=PASS` for sites and inspect each sample's `GT` and `FT`.** Inspect `INFO/WARN` separately. A sample can pass the call threshold even when the background estimate needs review. Both commands record the solver in the `##needlestackModel` header. The Nextflow example accepts the same `--solver` option.

| Mode | Scoring and decisions |
|---|---|
| `--solver compat` (default) | Keep the v1 numerical estimate. Evaluate both discrete equations once at that estimate and report the residuals. Warnings leave QVAL, genotype, power and paired status unchanged. |
| `--solver profile` (experimental) | Search for alternative solutions. Require agreement across the solutions found. This can change which records and genotypes appear. |
| `--solver legacy` (alias `--legacy-model`) | Reproduce v1 fitting for comparison, including the estimate when exclusion leaves only zeros. The native counting, interval, strand and pairing rules still apply. |

Full-cohort ALT count and frequency thresholds apply before inversion or extra-robust exclusion. Different samples can satisfy them. When exclusion leaves only zero tested counts, `compat` uses the historical estimate and flags `ZERO_BACKGROUND`. The experimental `profile` solver reports `FIT=NO_BACKGROUND`. `FIT=UNRESOLVED` means the fitting procedure could not return a usable estimate. The caller retains counts in a `FILTER=NoFit` record with missing scores and genotypes. Annotation always preserves the input GT, QUAL and FILTER.

**Reading the default output.** A scored allele has `FIT=COMPAT`. Flags in `WARN` are separated by `/` within each allele and by commas between ALTs. The run summary counts all candidate fits, including those omitted from the VCF. Warning categories can overlap.

| Flag | Meaning |
|---|---|
| `ITER_LIMIT` | A v1 iteration loop reached its cap. The estimate is provisional. |
| `SLOPE_RESIDUAL` | The absolute log-rate update (`SLOPE_RES`) exceeds 10⁻⁶. |
| `DISPERSION_RESIDUAL` | The absolute normalized inverse-dispersion score (`DISP_RES`) exceeds 10⁻⁶ after accounting for the bounds. |
| `ZERO_BACKGROUND` | After high-AF exclusion the remaining counts are all zero. The historical fit starts at 0.1 divided by mean depth. Its score can be extreme and the data cannot identify dispersion. |
| `SINGLE_SUPPORT` | Exactly one sample retained for fitting has nonzero support for the tested allele, REF for an inverted fit. |
| `FLAT_PROFILE` | At equal depth the equations admit an interval of dispersions. For unequal depths, profile mode also flags an interval starting at the lower bound if only zero has positive slope weight and the normalized dispersion score stays within 10⁻⁶ of zero for at least two consecutive grid points. |

**High dispersion can produce misleading PASS calls.** If the dispersion scores at 0.001 and 10 have the same nonzero sign, `compat` preserves the v1 fallback to 0.001. This can happen when the relevant root lies above 10. Underestimating variability can inflate QVAL and yield both `FILTER=PASS` and `FT=PASS`. Inspect `INFO/WARN` for `DISPERSION_RESIDUAL` and review low-bound fits before interpreting these calls. The flag measures the residual at the returned estimate and cannot diagnose the true dispersion.

The profile solver searches from both the filtered mean and the median when they differ, then combines distinct solutions. A small residual alone cannot demonstrate uniqueness or calibration. For example, inspect the flagged alleles and repeat the **same input** with the experimental solver to compare results.

```sh
bcftools query -i 'INFO/WARN!="."' -f '%CHROM\t%POS\t%REF\t%ALT\t%WARN\t%SLOPE_RES\t%DISP_RES\n' calls.vcf.gz
needlestack call -f reference.fa -L panel.bed -t 8 --solver profile -o profile.bcf cohort/*.bam
```

**Reading profile results.** `FIT` gives the primary solution, `INTERIOR`, `SIG_MIN` (0.001) or `SIG_MAX` (10). The lowest dispersion supplies `ERR`, `SIG` and `QVAL` or `QVAL_INV`. At equal dispersion, the lower rate comes first. `WARN` includes `MULTIPLE_FITS` when the search finds additional solutions. `OTHER_FITS` lists those rate and dispersion pairs. The [bounded search](benchmarks/README.md#profile-solver) may miss solutions.

`QVAL_LO` and `QVAL_HI` report the lowest and highest sample scores across detected solutions when there are several. A positive requires the lowest score to reach threshold. Power also uses the minimum across fits. If scores straddle the threshold the sample receives `FT=ModelConflict` and a missing genotype. Other samples can still be called. With no passing sample, the site filters include `ModelConflict`.

### Indel evidence

For an indel, DP counts informative junctions immediately after a usable, reference-matching anchor. RO counts reads continuing directly across that junction. AO counts a specific simple insertion or deletion followed by an aligned base. The strand tests use these disjoint observations. A different simple indel at the same anchor contributes to DP alone, so RO + AO may be smaller than DP. An inverted indel fit tests RO.

Read ends at the anchor, reference skips, adjacent insertion/deletion replacements, mismatched anchors and ambiguous insertions give no evidence for a simple junction. Quality filtering uses the anchor base. A positive depth cap applies to the usable bases before this junction check. Only the anchor needs to lie inside the target. For a deletion spanning ambiguous FASTA bases, the REF string retains N and uses the first possible base in A, C, G, T order for other IUPAC codes, as required by VCF 4.3. This conversion affects output only. Counts describe the local CIGAR junction and do not require a read to cover an entire reference haplotype.

### Tumour and normal pairs

`--pairs pairs.tsv` accepts a two-column table with a `TUMOR NORMAL` header, one row per pair and `NA` for an absent partner. Each tumour can occur once. Tumours from the same patient may share one normal, supplied once in the cohort. A sample cannot have both roles. List a normal without a tumour only once and only if it has no matched tumour. Power uses the lower 1% count quantile and the original Holm adjustment with one hypothetical observation. The normal model has mean 0.5 × depth and dispersion 0.1. The tumour model defaults to a binomial AF of 0.01 unless its own normal is called, when it tests germline confirmation.

| Tumour | Matched normal | Pair interpretation |
|---|---|---|
| Positive | Positive | `GERMLINE_CONFIRMED` |
| Positive | Powered negative | `SOMATIC` in the tumour |
| Positive | Filtered, underpowered or absent | `UNKNOWN` |
| Powered negative | Positive | `GERMLINE_UNCONFIRMED` |
| Filtered, underpowered or absent | Positive | `GERMLINE_UNCONFIRMABLE` |

Each tumour retains its own result. A shared normal reports the strongest result across pairs, in order of confirmed germline, unconfirmed germline, unconfirmable germline, unknown and missing. With no positive partner, `STATUS` is missing. A separate cohort check replaces a candidate somatic label with `POSSIBLE_CONTAMINATION_FROM_…` when another sample has a germline call, an uncertain positive, conflicting model scores or significant strand-filtered evidence at the same allele. A positive sample omitted from the pairs file also triggers the warning. The suffix excludes negative partners and other tumours paired to the same normal. Within `FORMAT/STATUS`, donor names encode `%` as `%25` and `=` as `%3D`. The sample names in the header stay unchanged. Review their `FT`, strand counts and other shared variants. A single shared allele cannot establish contamination or identify its source.

See the [benchmarks and compatibility notes](benchmarks/README.md) for numerical comparisons, deliberate differences from v1 and remaining validation limits.

## Citation and license

Delhomme TM et al. [Needlestack: an ultra-sensitive variant caller for multi-sample next generation sequencing data](https://doi.org/10.1093/nargab/lqaa021). *NAR Genomics and Bioinformatics* 2(2), lqaa021 (2020). The robust estimator derives from [Aeberhard, Cantoni and Heritier](https://doi.org/10.1111/biom.12212). See [authors](AUTHORS.txt) and the [GPL license](LICENSE.txt).
