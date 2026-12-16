# Needlestack 2 user guide

See the [TP53 example](README.md#try-it-on-tp53) for a first run. `needlestack --help` lists all flags and defaults.

[Moving from v1](#moving-from-v1) · [Read counts](#read-counts) · [Annotation](#annotation-depth) · [Scores](#scores-and-genotypes) · [Pairs](#tumour-and-normal-pairs) · [Warnings](#fit-diagnostics) · [Parallel runs](#parallel-execution) · [Containers](#containers) · [Files and streams](#files-and-streams)

## Moving from v1

The v1.1 Nextflow pipeline ran samtools, a pileup converter and R. Version 2 reads alignments directly with HTSlib. Run the program once for the whole cohort, even for matched pairs. The optional [Nextflow workflow](#nextflow) distributes work by genomic interval.

| v1.1 Nextflow | v2 command line |
|---|---|
| `--input_bams DIR` or a file list, `--ref` | `call -f ref.fa DIR/*.bam` or `call -f ref.fa -b files.txt` |
| `--input_vcf`, `--output_annotated_vcf` | `annotate -o scored.bcf input.vcf.gz` |
| `--output_folder`, `--output_vcf` | `-o results/calls.vcf.gz` accepts a relative or absolute path |
| `--bed`, `--region` | `-L targets.bed` or `-r contig:start-end`. Supplying both is an error. |
| `--use_file_name` | `--use-file-name` |
| `--map_qual`, `--base_qual`, `--max_dp` | `-q`, `-Q`, `-d` |
| `--min_dp`, `--min_ao`, `--min_af` | `--min-dp`, `--min-ao`, `--min-af` |
| `--min_qval`, `--sb_type`, `--sb_snv`, `--sb_indel` | `--min-qval`, `--sb-type`, `--sb-snv`, `--sb-indel` for `call` |
| `--tn_pairs`, `--power_min_af`, `--sigma_normal` | `--pairs`, `--power-min-af`, `--sigma-normal` |
| `--all_SNVs`, `--no_indels` | `--all-snvs`, `--no-indels` |
| `--extra_robust_gl` | `--extra-robust` (now enabled by default in v2; `--no-extra-robust` disables it) |
| `--min_af_extra_rob`, `--min_prop_extra_rob`, `--max_prop_extra_rob` | `--extra-af`, `--extra-min`, `--extra-max`. The v2 defaults are 0.2, 0 and 0.5 (v1.1 defaulted to `--no-extra-robust` and `--extra-min 0.1`, restored by `--legacy-model`). |
| Historical v1.1 statistical defaults | `--legacy-model` sets `--solver legacy`, `--p-adjust bh`, `--min-qval 50`, `--no-extra-robust`, `--extra-min 0.1`, `--legacy-gt` (`call`) and permissive strand limits (`100` for `SOR`/`RVSB`, `1000` for `FS`). Any non-solver flag can override those defaults; `--legacy-model` and `--solver` are mutually exclusive. |
| `--nsplit` | `--shard I/N` in each job, or `--parts N` in Nextflow. Use `-t N` for threads within one job. |
| `--plots`, `--no_labels` | Select records with bcftools and pipe to [plot.R](examples/plot.R). Labels are optional (`--labels`). |
| `--do_alignments`, `--genome_release`, contour settings | The v2 plotting example shows the primary regression only. For the historical reports use [v1.1](LEGACY.md). |

### Comparing two analyses

Keep the samples, reference build, alignments and thresholds fixed. Compare positions and counts before comparing scores.

1. **Target edges.** BED uses zero-based, half-open intervals. A row `17 100 200` is equivalent to `-r 17:101-200`. The v1.1 splitter shifted that request one base upstream. If you adjusted your BED file to compensate, start from the original targets.
2. **Depth.** The default changed from a pileup limit of 50,000 to unlimited depth. With `-d 50000` the new caller caps usable bases *after* filtering. The old iterator limited reads earlier. Indel depth also changed, even at modest coverage.
3. **Calls and pairs.** Revisit strict strand filters, marginally powered normals and tumours sharing a normal. The indel limit now applies to the genotype as well as the site. Evidence rejected by a strand filter cannot establish absence in the normal.
4. **Downstream filters.** Use `FILTER=PASS` with QUAL and inspect sample `FT`. For the fraction of samples called, replace the historical `INFO/AF` with `INFO/NS_CALL_FRAC`. Filtering can change both numerator and QUAL. Sample `FORMAT/AF` remains AO/DP.
5. **Existing VCFs.** The annotator takes REF support from AD[0]. The old subtraction of ALT counts from DP could assign uninformative reads to REF. This matters when REF is the outlier.

The [benchmarks](benchmarks/README.md) compare specific inputs. For full historical reproduction, keep the [original workflow and tool versions](LEGACY.md).

## Read counts

Supply a FASTA index (`.fai`) and, for BGZF FASTA, a `.gzi`. Put the alignment indexes alongside the files. Use the same SAM/VCF contig names and lengths in the reference and the alignments. The caller merges overlapping targets and writes in reference order. For an indel only the anchor needs to lie in the target.

If `SM` is missing or inconsistent, check the read groups before choosing `--use-file-name`. It removes the final extension, so `P01.bam` becomes `P01`. Names must be unique and cannot include whitespace, colons, commas or semicolons. `-b -` reads a list of paths from stdin. Samples from lists precede any positional arguments.

The caller skips reads with absent sequence (`SEQ=*`), unmapped, secondary, QC-failed and duplicate reads, and improperly paired reads. Mapping quality must be at least 0 and base quality at least 13 by default. Overlapping mates count once, even at `-Q 0`, where a zero-quality singleton can also contribute. Use `-x` to count mates independently.

### Alignment and BAQ

Needlestack counts the events represented in the alignment. It does no local haplotype assembly or left normalisation. The original guide recommended [ABRA2](https://github.com/mozack/abra2) for realignment. If you realign, use a consistent procedure across the cohort and check whether any stored quality adjustments refer to earlier alignments.

Base alignment quality (BAQ) reduces the contribution of bases that may be misaligned. HTSlib applies extended BAQ by default, reusing valid `BQ` tags where available. With no stored offsets, it calculates them as needed. **Both runs use BAQ.** To ignore stored BQ tags, use `-E`. Already adjusted qualities marked with `ZQ` prevent recomputation. `-B` disables adjustment and cannot be combined with `-E`. Disabling the calculation does not restore qualities previously modified upstream. The [timings](benchmarks/README.md#timing-and-memory) depend on these tags. [Whether to change BAQ after ABRA2](https://github.com/IARCbioinfo/needlestack/issues/154) remains open.

### Indel evidence

At an SNV, DP counts usable A, C, G or T bases. Reference skips and deletion interiors contribute none. For an indel, inspect the junction **after** a usable reference-matching anchor.

| Observation | Contribution to the tested indel |
|---|---|
| Read continues directly across the junction | DP and RO |
| Exact insertion or deletion followed by an aligned base | DP and AO |
| Another simple indel at the same anchor | DP only |
| Read ends at the anchor, skips the junction, has a mismatched anchor, contains an ambiguous insertion or replaces sequence with adjacent insertion and deletion operations | None |

For example, 70 uninterrupted reads, 20 supporting the tested insertion and 10 supporting a deletion give DP 100, RO 70 and AO 20. The insertion fraction is 20%. In v1.1 a read could contribute to both the reference and alternate strand counts, and the site depth could count ALT twice. See the [TP53 deletion](benchmarks/README.md#indel-counts).

The quality threshold and any depth cap apply at the anchor. An insertion containing `N` or `=` has no unambiguous inserted sequence. The anchor may still count for an SNV. For deletions the VCF REF string keeps N and represents other IUPAC codes by the first possible base in A, C, G, T order. This changes only the printed allele.

## Annotation depth

`annotate` reads one VCF or BCF, including `-` for stdin. Each record with ALT alleles needs integer `FORMAT/AD` counts in REF, ALT order. If present, `FORMAT/DP` must also be integer. Model depth is calculated separately for each sample.

| DP | AD | Depth used | REF support | Explanation |
|---|---|---:|---:|---|
| 200 | `1,194,5` | 200 | 1 | At A>G,T there are five T reads. |
| 200 | `1,5` | 200 | 1 | After splitting off A>T, five reads still represent 2.5% of the depth. |
| 100 | `0,90` | 100 | 0 | The ten unassigned reads provide no REF support. |
| 25 | `12,15` | 27 | 12 | The reported depth is less than the assigned counts. |
| missing | `12,15` | 27 | 12 | Only AD is available. |
| 5 | `.,.` | 0 | 0 | A wholly missing vector supplies no observations. |

If you intend to use only assigned counts on **unsplit** records, choose `--ad-depth`. In the split example above it would change the denominator from 200 to six. No option can recover competing counts lost from both DP and AD.

Partial vectors such as `50,.`, negative counts and sums exceeding signed 32-bit range cause an error. The summary counts complete vectors whose sums differ from reported DP. The header records `MAX_DP_AD` or `SUM_AD`. If a tag or settings header already exists, return to the original input to avoid mixing results from different runs.

## Scores and genotypes

For each candidate, Needlestack fits a robust negative binomial regression across the cohort. At depth DP the fitted mean is `ERR × DP` and the variance is `mean + SIG × mean²`. ERR estimates the background error rate and SIG describes overdispersion.

**Which alleles are tested?** By default, at least one sample must have three ALT reads (`--min-ao 3`). The maximum ALT fraction must meet `--min-af` (default 0). Different samples can satisfy the two criteria. These checks precede inversion or exclusion. The samples retained for fitting must have median depth ≥ 30 and at least ten depths **above** 30 (`--min-dp 30`). An individual at lower depth can still receive a call. A sample below a user-specified `--min-af` can also be called.

**Which samples are positive?** By default (`--p-adjust none`), `QVAL` is the Phred-scaled unadjusted upper-tail probability of observing at least that many supporting reads under the fitted background. Increasing cohort size introduces no additional multiple-testing penalty, although scores still change as the fitted background changes. Passing `--p-adjust bh` restores the historical per-site Benjamini-Hochberg adjustment across all samples for that allele. Scores are capped at 1,000. `##needlestackModel` records `p_adjust="none"` or `p_adjust="bh"`. A positive call requires depth, `QVAL >= 65` by default (`--min-qval 65`; see [operating guidance](#operating-guidance)), and a strand score within the chosen limit. In profile mode all detected fits must support the call.

| Result in `call` | Ordinary site | Inverted site |
|---|---|---|
| Positive, binomial LLR favours heterozygous (`0.5` vs `1 - err`) | `0/1` | `0/1` |
| Positive, binomial LLR favours homozygous (`1 - err` vs `0.5`) | `1/1` | `0/0` |
| Adequately powered negative | `0/0` | `1/1` |
| Insufficient evidence to assign a genotype | `./.` | `./.` |

Genotypes (`0/1` vs `1/1`, or `0/1` vs `0/0` at inverted sites) compare the binomial log-likelihoods of homozygous (`1 - clamp(ERR, 1e-3, 0.05)`) against heterozygous (`0.5`). Compared with the historical 75% cutoff, this rule reduces heterozygous-to-homozygous overcalls on SNVs across depths, while calling more homozygous indels heterozygous when observed allele fractions fall near `0.75` to `0.90` (likely reflecting residual reference-aligned reads near indel junctions). Inspect `FORMAT/AF` alongside `GT` when homozygous indel dosage matters, or pass `--legacy-gt` (`call` only) to restore the 75% allele-fraction cutoff. `FT=PASS` covers both positives and powered negatives. For a missing genotype, `FT` gives the reason (`NoDepth`, `LowPower`, `NoFit`, `StrandBias` or `ModelConflict`). A significant strand-rejected observation retains its score and counts.

### Reading a regression plot

![Two historical examples of read depth versus alternate read count. In each, a single red point lies well above the other samples.](reg_ex.png)

Each dot is one sample. The solid line gives the fitted mean ALT count at that depth. In the example on the right, about 15 supporting reads stand out even at a depth of roughly 60,000 because the other samples have very few ALT reads. The coloured dotted curves in these v1 plots mark score thresholds. The [v2 plot](examples/plot.R) omits those curves. At inverted sites it plots REF support.

### Common alleles

When more than half the cohort has ALT fraction above 0.8, the model tests the rarer REF against ALT. Look for `INV_REF` in `INFO/WARN` and use `QVAL_INV`. The REF and ALT columns stay in their original order. Without extra-robust exclusion, the tested allele must have nonzero support and meet the peak count and fraction thresholds too.

For recurrent high-fraction alleles, `--extra-robust` is enabled by default with `--extra-min 0` (use `--no-extra-robust` to disable it, and pass `--extra-min 0.1` for the historical lower cutoff). By default, any site with at least one sample above `--extra-af` (`0.2`) and fewer than `--extra-max` (`0.5`) of samples above `0.2`, leaving more than ten samples (`n - excluded > 10`), excludes those high-AF samples from background fitting (`EXTRA_ROBUST_GL`). All samples are then scored. Common variants can still escape detection. In small cohorts (`N < 25`), excluding 10%–50% of samples can leave too few controls and hurt sensitivity, so consider `--no-extra-robust`.

### Strand bias

Select `--sb-type SOR` (default), `RVSB` or `FS`. The strand score must be at or below `--sb-snv` or `--sb-indel` as appropriate. Under the default `SOR` metric, v2.0.0 applies `--sb-snv 4` and `--sb-indel 10` (`100` under `--legacy-model`). Defaults for `RVSB` (`100`) and `FS` (`1000`) remain permissive; if you use those metrics and want stricter limits, consider assay-calibrated cutoffs such as `RVSB <= 0.85` or `FS <= 60` (SNV) / `200` (indel).

SOR uses the unsmoothed odds ratio. Opposite strands with no common support score 99. A missing allele or support confined to the same strand gives −1 (undefined). A limit below 99 rejects complete separation. SOR and RVSB test REF at inverted sites, both per sample and across the cohort. `FORMAT/SB` always lists forward and reverse REF counts followed by forward and reverse ALT counts. `INFO/SRF,SRR,SAF,SAR` use the same order.

### Site summaries

| FILTER | QUAL |
|---|---|
| `PASS` | Highest accepted sample score, taking each sample's lowest score across fits first |
| Fitted, no positive call | Highest primary score for diagnosis, including rejected samples |
| `NoFit` | Missing (`.`) |

Use [FILTER and QUAL together](README.md#filtering-by-qual). The `##needlestackQUAL` header explains how the site score differs from the [VCF 4.3 probability definition](https://samtools.github.io/hts-specs/VCFv4.3.pdf#page=8).

By default `call` reports positive sites, unresolved fits, fits without background and sites with conflicting sample scores. `--all-snvs` adds all three substitutions at each covered canonical base. It can reveal `LowQVAL`, `StrandBias`, `ModelConflict` or a combination of the latter two. A skipped model has `FIT=SKIPPED` and `FILTER=NoFit`. Use `--no-indels` as well to restrict output to SNVs.

`INFO/DP` sums sample depths. `INFO/NS` counts samples with positive depth. `INFO/NS_CALL_FRAC` divides positive calls by NS, including REF outliers at inverted sites. It is missing without coverage or a fit. `FORMAT/AF` is always AO/DP, missing at zero depth. The caller omits `INFO/AF`. If you tested a development build with `INFO/NS_QVAL`, use QUAL instead.

## Tumour and normal pairs

Use a two-column `TUMOR NORMAL` table as in the [paired example](README.md#call-variants-from-alignments). Mark an absent partner with `NA`. Each tumour can appear once, and no sample can have both roles. List an unmatched normal only once. If several tumours share one normal, repeat its name in the table and submit its alignment file once.

| Tumour | Matched normal | Pair interpretation |
|---|---|---|
| Positive | Positive | `GERMLINE_CONFIRMED` |
| Positive | Powered negative | `SOMATIC` in the tumour, subject to the cohort check below |
| Positive | Filtered, underpowered or absent | `UNKNOWN` |
| Powered negative | Positive | `GERMLINE_UNCONFIRMED` |
| Filtered, underpowered or absent | Positive | `GERMLINE_UNCONFIRMABLE` |

If neither sample is positive, `STATUS` is missing. Each tumour keeps its own result. For a shared normal the priority is confirmed germline, unconfirmed germline, unconfirmable germline, unknown, then missing.

**Can this sample support a negative call?** `QVAL_minAF` scores a hypothetical observation at the first percentile of the expected count distribution. By default (`--p-adjust none`), `QVAL_minAF` is the unadjusted Phred tail (adding no multiple-testing penalty as cohort size grows, though dependent on the fitted background); under `--p-adjust bh`, it uses the historical Holm insertion rank across cohort samples. A score below `--min-qval` gives `LowPower` for an otherwise negative sample. The [calculation](benchmarks/README.md#implementation-and-compatibility) depends on the sample's role.

- A germline model applies to normals, to a tumour whose own normal is positive and by default to samples outside the pairs table. Its mean is half the depth and its negative binomial dispersion is `--sigma-normal` (0.1).
- Other listed tumours use a binomial model with an allele fraction of 0.01 by default. `--power-min-af` changes that fraction and also selects the binomial model for unlisted samples. Use it when you want to distinguish a negative result from insufficient power at a specified fraction. It does not impose a minimum observed allele fraction on positives.

**Why did a somatic call change to `POSSIBLE_CONTAMINATION_FROM_…`?** Another sample has a germline call, an uncertain or unlisted positive, a model conflict or significant strand-rejected evidence at that allele. The check excludes other tumours paired to the same normal. Inspect the other samples' FT, strand counts and shared variants before drawing conclusions. A shared allele alone cannot establish contamination or identify its source. Within STATUS, `%` and `=` in names appear as `%25` and `%3D`. The sample names in the header do not change.

## Fit diagnostics

Check `INFO/FIT` for the result of fitting and `INFO/WARN` for cautions. Warnings are separated by `/` within an allele and by commas across ALT alleles. They can overlap. The summary on stderr includes candidate fits omitted from the output.

| Solver | When to use it |
|---|---|
| `compat` (default) | Keep the historical iteration, scan a bounded 24-point grid or clamp to `max_sigma = 10` when both dispersion bounds have negative `1/sigma` score, and evaluate both discrete estimating equations. Warnings alone leave scores and decisions unchanged. |
| `profile` (experimental) | Check whether other plausible solutions change a decision. Can cost sensitivity. |
| `legacy` (also `--legacy-model`) | Compare the historical numerical fit without the default residual checks (preserving the historical `0.001` fallback when endpoint dispersion scores share the same sign). Use `--legacy-model` to also restore `--p-adjust bh`, `--min-qval 50`, `--no-extra-robust`, `--extra-min 0.1`, `--legacy-gt` and permissive strand limits (`--legacy-model` cannot be combined with `--solver`). |

`FIT=COMPAT` or `LEGACY` identifies a successful fit in the corresponding mode. `SKIPPED` means that the allele did not meet the fitting criteria. `UNRESOLVED` means no usable estimate was found. `NO_BACKGROUND` means the profile solver could not score the allele after exclusion left only zeros. Failed models retain counts and have missing scores. `annotate` always preserves the input genotypes.

| Warning | Interpretation |
|---|---|
| `ITER_LIMIT` | The historical iteration reached its cap. |
| `SLOPE_RESIDUAL` | The absolute log-rate update (`SLOPE_RES`) exceeds 10⁻⁶. |
| `DISPERSION_RESIDUAL` | The absolute normalised inverse-dispersion score (`DISP_RES`) exceeds 10⁻⁶ after accounting for the bounds. |
| `ZERO_BACKGROUND` | All tested counts left after exclusion are zero. The historical fit starts at 0.1 divided by mean depth. Scores can be extreme. |
| `SINGLE_SUPPORT` | Just one sample retained for fitting has nonzero support for the tested allele. |
| `FLAT_PROFILE` | An interval of dispersions satisfies the equations at equal depth, or nearly satisfies them in the [unequal-depth profile search](benchmarks/README.md#profile-solver). |
| `MULTIPLE_FITS` | The profile solver found more than one solution. Check the score range. |
| `NO_FIT` | No score is available. See `FIT` for the reason. |
| `INV_REF`, `EXTRA_ROBUST_GL` | The tested allele or the samples used to estimate the background changed. See [common alleles](#common-alleles). |

**When SIG is 0.001**, check for `DISPERSION_RESIDUAL`. Under `--solver legacy`, if the dispersion scores at 0.001 and 10 have the same nonzero sign, the historical procedure falls back to 0.001. Under default `--solver compat`, strictly sub-dispersed sites (`S_{1/sigma} > 0` at both bounds) clamp to `0.001`, whereas negative-endpoint sites (`S_{1/sigma} < 0` at both bounds) scan a bounded 24-point interior grid for a negative-to-positive crossing and otherwise clamp to `max_sigma = 10`. Because the interior scan is heuristic and conditional on the current rate step, it does not guarantee finding every admissible root or producing zero residuals. Underestimating variability at `SIG=0.001` on sparse or depth-mismatched cohorts can still inflate `QVAL` even on a `PASS` record; a small residual alone cannot establish uniqueness or calibration.

### Operating guidance

In the tested [biological validation cohorts](benchmarks/validation/README.md), the following adjustments were useful starting points (calibrate thresholds on controls from your own assay):

- **Small targeted panels (`< 100 kb`)**: With `--p-adjust none`, smaller genomic targets face lower multiple-testing burden than exome scans; `--min-qval 45` to `55` recovered additional low-VAF true positives at moderate false-positive cost.
- **Heterogeneous-depth WGS (e.g. `200×` tumour against `30×` controls)**: Matching control sequencing protocol and depth is preferable; when depths differ substantially, `--min-qval 65` to `80` helped suppress `SIG = 0.001` boundary noise.
- **Standard `~30×` WGS**: Informative indel junction depths often sit near `28–30×`, where lowering `--min-dp` from `30` to `15–20` avoided dropping covered indels.
- **Small cohorts (`N < 25`)**: Passing `--no-extra-robust` avoided removing too large a share of background controls.
- **Ultra-deep non-UMI cfDNA (`3,000×–50,000×+`)**: Keeping extended BAQ enabled with `-Q 25` to `30` reduced recurring background calls on the tested AVENIO cohort; `-B` (`--no-baq`) ran ~3.3× faster with more strand-filtered candidates.
- **UMI-collapsed or molecular-consensus cfDNA (`ERR < 10⁻⁵`)**: When deduplication leaves zero alternate reads in nearly all background donors, site-wise dispersion frequently clamps to `SIG = 0.001`, inflating `QVAL` on 3–4 molecule artifacts and cross-batch differences. In our UMI-background experiments (where clinical background donors were UMI-collapsed while the reference spike-in and negative control remained position-deduplicated), `-Q 25` reduced false positives ~4–5× relative to `-Q 13`, though substantial false-positive inflation persisted; process every sample and control with the same consensus pipeline within one batch, and consider stricter `--min-qval` or `--min-ao` thresholds.

To investigate, list the warnings and rerun the **same cohort and targets** with `--solver profile`.

```sh
bcftools query -i 'INFO/WARN!="."' \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/WARN\t%SLOPE_RES\t%DISP_RES\n' results/calls.vcf.gz
needlestack call -f reference.fa -L panel.bed -t 8 --solver profile -o profile.bcf cohort/*.bam
```

In profile mode, `INTERIOR`, `SIG_MIN` (0.001) and `SIG_MAX` (10) identify the primary solution. The fit with lowest dispersion supplies ERR, SIG and QVAL or QVAL_INV. At equal dispersion, the lower rate comes first. `OTHER_FITS` lists additional rate and dispersion pairs.

When there are multiple fits, `QVAL_LO` and `QVAL_HI` span the scores found for that sample. The range has no confidence level. The search may miss solutions. If scores straddle the threshold, `call` reports `FT=ModelConflict` and a missing genotype. Other samples can still be positive. Power also uses the minimum across fits.

## Parallel execution

With `-t 4`, four workers share the work on one machine. For compressed variant input or output, try `-t 4 --io-threads 1` if input or output dominates runtime, for instance with `--all-snvs`. That leaves three workers for computation. The minimum is one compute worker in addition to the BGZF workers. HTSlib also starts a queue coordinator per compressed stream. Synchronous I/O is the default and can be faster on files with many fits.

For separate jobs, `--shard I/N` takes the I-th of N disjoint slices of the target bases, starting at 1. Submit each command to a separate worker with identical inputs and sample order. Wait for all jobs to finish and concatenate in **numeric** order.

```sh
needlestack call -f ref.fa -b files.txt -L panel.bed --shard 1/2 -o part1.bcf
needlestack call -f ref.fa -b files.txt -L panel.bed --shard 2/2 -o part2.bcf
bcftools concat -Oz -o combined.vcf.gz part1.bcf part2.bcf
bcftools index combined.vcf.gz
```

Indels belong to the shard containing their anchor. Shards balance the number of target bases. A high-depth shard can still take longer.

### Large cohorts and cloud jobs

Use a manifest to avoid shell argument limits. Each task needs access to **all** alignments and indexes. The caller keeps at least one file open per sample (and up to two descriptors per CRAM handle for the alignment stream and reference), reducing optional multi-tile handles automatically when `ulimit -n` is tight. Check `ulimit -n` inside the job. The caller tries to raise its soft limit within the existing hard limit.

Needlestack processes windows of the genome. Both the count matrix and the process-wide alignment block-cache pool target about 64 MiB each (up to 4 MiB per handle, disabled automatically above ~500 handles). Memory for open files, indexes, alignments, overlapping mates, indels and output comes on top of that. `-d` limits how many usable bases are counted per sample and position. It cannot impose a fixed memory ceiling because overlapping pairs must stay together until their base qualities have been adjusted.

For thousands of samples, stage the files on storage accessible to the workers and measure peak memory, read traffic and elapsed time on one representative interval with the entire cohort. Multiply by the number of jobs running at once when planning capacity. The [small benchmarks](benchmarks/README.md#timing-and-memory) do not predict the cost of 1,000 or 10,000 samples. No Google Cloud Storage configuration has been validated.

### Nextflow

The v2 [project entry point](nextflow.config) runs [DSL2](examples/nextflow/main.nf). Replace v1 parameter names before running. For example, use `--bams` for `--input_bams` and `--pairs` for `--tn_pairs`. The explicit path `nextflow run ./examples/nextflow/main.nf` also works. Use a new output directory for each run. Without a container, put both `needlestack` and `bcftools` on the task PATH.

```sh
nextflow run . --ref reference.fa --bams cohort --bed panel.bed \
    --parts 8 --threads 4 --outdir nf-results
nextflow run . --annotate cohort.bcf --threads 4 --outdir scores
```

- `--bams` accepts a directory of BAM or CRAM files with their indexes, or an ordered manifest. Relative paths in a Nextflow manifest start at the **manifest directory**. In the CLI, `-b` resolves them against the working directory. Use absolute paths to share a list. The workflow stages adjacent indexes, the reference and any BED and pair files.
- Calling uses four parts and two threads per part by default. Choose `--region` or `--bed`, or omit both. The result is `needlestack.vcf.gz` with a CSI index. Annotation runs as one task and produces `annotated.vcf.gz` in input order without an index.
- Both modes accept `--solver` or `--legacy_model` (mutually exclusive), `--p_adjust`, `--min_dp`, `--min_ao`, `--min_af`, `--extra_robust` (`true`/`false`), `--extra_af`, `--extra_min` and `--extra_max`. Annotation alone accepts `--ad_depth`.
- Calling also accepts `--pairs`, `--use_file_name`, `--no_indels`, `--all_snvs`, `--no_baq` or `--redo_baq`, `--min_baseq`, `--min_mapq`, `--max_depth`, `--min_qval`, `--sb_type`, `--sb_snv`, `--sb_indel`, `--power_min_af`, `--sigma_normal` and `--legacy_gt`.

### Containers

For a published v2 release, use the exact Linux AMD64 image tag listed in the [release notes](https://github.com/IARCbioinfo/needlestack/releases) or pin the digest for reproducibility. The [Docker Hub repository](https://hub.docker.com/r/iarcbioinfo/needlestack/tags) also hosts the original pipeline's dependencies. Its `latest` tag does not track v2.

To try the development version, build the [native image](docker/native.Dockerfile) from the source root. It includes Needlestack and bcftools. R and Nextflow run outside the image. This example assumes all inputs, including the paths in `files.txt`, are accessible relative to the mounted working directory.

```sh
docker build -f docker/native.Dockerfile -t needlestack:local .
docker run --rm needlestack:local needlestack --version
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/data" -w /data \
    needlestack:local needlestack call -f ref.fa -L panel.bed -b files.txt -o calls.bcf
```

For local Nextflow tasks add `-with-docker needlestack:local` after `nextflow run .`. On a cluster each worker must have access to the chosen image. On Linux with [Apptainer](https://apptainer.org/docs/user/latest/docker_and_oci.html) and the image in the local Docker daemon, you can build a SIF directly.

```sh
apptainer build needlestack.sif docker-daemon:needlestack:local
apptainer exec needlestack.sif needlestack --version
```

The old Singularity definition pulls the v1.1 dependencies. The Vagrant box provisions an earlier Nextflow environment. Both are [historical recipes](LEGACY.md).

## Files and streams

Output defaults to plain VCF on stdout. With `-o`, a `.bcf` extension selects BCF and `.gz` or `.bgz` selects BGZF VCF. Override with `-Ov` (VCF), `-Oz` (BGZF VCF), `-Ob` (BCF) or `-Ou` (uncompressed BCF). For example, stream BCF to bcftools without creating an intermediate file.

```sh
needlestack call -f ref.fa -b files.txt -r 17:7572815-7579962 -Ou |
    bcftools view -f PASS -i 'QUAL>=80' -Oz -o selected.vcf.gz
```

Create the parent directory first. Named regular files appear only after a successful close. Use `--force` to replace them atomically, then rebuild external indexes. Never use shell redirection onto an input. The shell can truncate it before Needlestack starts. Diagnostics go to stderr. Exit codes are 0 for success, 2 for usage errors and 1 for processing errors.

Record `needlestack --version`, the command, the reference build and the input list in the run log. The VCF records `##source` and `##needlestackModel`, plus `##needlestackCall` (including `minMAPQ`, `minBQ`, `BAQ` and `redoBAQ`) or `##needlestackAnnotation`. Keep local working paths in the run log because they can identify samples or projects.

<details>
<summary>File descriptors, permissions and failed writes</summary>

`-`, `/dev/stdout`, `/dev/fd/1` and `/proc/self/fd/1` use stdout. Other `/dev/fd/N` and `/proc/self/fd/N` paths duplicate an inherited descriptor and share its offset. A nonempty regular file on such a descriptor requires `--force`. On successful close, bytes beyond the new end are removed unless the descriptor was opened in append mode. The prefix before the starting offset is preserved.

Existing FIFOs and character devices stream directly. Only these targets may be symlinks. Regular outputs use mode 0666 filtered by the process umask. Without `--force`, publication uses a hard link or an exclusive rename where supported. If publication fails, the error gives the location of the completed file.

</details>
