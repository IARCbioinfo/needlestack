# Needlestack 2 user guide

See the [TP53 example](README.md#try-it-on-tp53) for a first run. `needlestack --help` lists all flags and defaults.

[Moving from v1](#moving-from-v1) · [Read counts](#read-counts) · [Annotation](#annotation-depth) · [Scores](#scores-and-genotypes) · [Poisson-Gamma LODO](#poisson-gamma-lodo-snv-calling) · [Pairs](#tumour-and-normal-pairs) · [Warnings](#fit-diagnostics) · [Choosing thresholds](#operating-guidance) · [Parallel runs](#parallel-execution) · [Containers](#containers) · [Files and streams](#files-and-streams)

## Moving from v1

The v1.1 Nextflow pipeline ran samtools, a pileup converter and R. Version 2 reads alignments directly with HTSlib. Run the program once for the whole cohort, even for matched pairs. The optional [Nextflow workflow](#nextflow) distributes work by genomic interval.

| v1.1 Nextflow | v2 command line |
|---|---|
| `--input_bams DIR` or a file list, `--ref` | `call -f ref.fa DIR/*.bam` or `call -f ref.fa -b files.txt` |
| `--input_vcf`, `--output_annotated_vcf` | `annotate -o scored.bcf input.vcf.gz` |
| `--output_folder`, `--output_vcf` | `-o results/calls.vcf.gz` accepts a relative or absolute path |
| `--bed`, `--region` | `-L targets.bed` or `-r contig:start-end`. Supplying both is an error. |
| `--use_file_name` | `--use-file-name` |
| `--map_qual`, `--base_qual`, `--max_dp` | `-q`, `-Q`, `-d` (plus `--overlap-mode` or `-x` on `call` for overlapping mates) |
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

The caller skips reads with absent sequence (`SEQ=*`), unmapped, secondary, QC-failed and duplicate reads, and improperly paired reads. Mapping quality must be at least 0 and base quality at least 13 by default.

### Overlapping mates

`--overlap-mode` controls how `needlestack call` counts proper-pair reads that overlap at a genomic coordinate:

| `--overlap-mode` | Behaviour at an overlapping position |
|---|---|
| `htslib` (default) | HTSlib combines concordant base qualities and, when mates disagree, retains the higher-quality mate at reduced quality while setting the other mate to quality 0. Overlapping mates count at most once, even at `-Q 0`, where a zero-quality singleton can still contribute. |
| `discard-discordant` | Checks overlapping primary mates after BAQ adjustment, before applying `-Q` or `-d`. When a template has two primary alignments with a known `QNAME` (not `*`), opposing `READ1` and `READ2` flags, reciprocal mate coordinates on the same contig and matching `RG` tags (or absent `RG` tags on both mates), and both mates carry aligned A, C, G or T bases that disagree, both observations are dropped. They contribute zero to `DP`, `RO`, `AO` and indel junction counts at that coordinate. Concordant pairs, deletions, reference skips, ambiguous nucleotide codes (`N` or IUPAC ambiguity symbols), missing `QNAME` (`*`), indel junctions on concordant anchors and ambiguous templates (such as supplementary chimeric splits with more than two aligned-base records) keep `htslib` behaviour. The `stderr` summary reports how many `(sample, position, QNAME)` aligned-base overlap groups fell back as `ambiguous overlapping QNAME site-groups`. |
| `independent` | Alias of `-x` and `--count-overlaps`. Disables overlap deduplication and counts each passing mate separately. Contradictory options such as `-x --overlap-mode htslib` fail regardless of order. |

In short-fragment paired-end capture such as cell-free DNA, a sequencing error inside the mate overlap usually affects only one read of the pair. When both mates have high base qualities, `htslib` can retain the discordant alternate base above `-Q 25`. Across four harmonized SEQC2 technical-negative libraries (`SampleBf`, 20,602 bp negative mask per library) scored against 76 conventional position-deduplicated cfDNA controls (`-Q 25`, `--min-ao 3`), `discard-discordant` reduced default `Q65` negative-control calls from 306 to 200 while detections across 212 spike-in SNV opportunities below 0.5% expected allele fraction in four matched `SampleEf` libraries went from 63 to 69. At a matched budget of at most 36 negative-control calls across the four negative libraries, detections below 0.5% allele fraction increased from 7 of 212 (`htslib`) to 16 of 212 (`discard-discordant`), with a paired locus-bootstrap 95% interval of +1 to +17 detections at fixed score cutoffs and -4 to +21 when reselecting the cutoff on resampled negative loci.

These single-panel intervals remain wide at strict false-positive budgets, and `discard-discordant` does not guarantee higher sensitivity on every dataset. Dropping discordant bases lowers effective depth slightly at positions with mate errors, leaves single-end and non-overlapping reads unchanged, and cannot remove errors copied to both strands before sequencing (such as end-repair resynthesis of single-strand DNA damage or first-cycle PCR errors) or substitute for UMI or duplex consensus.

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

**How do I read a sample score?** For each sample the model estimates the probability `p` of seeing at least the observed number of supporting reads from background error alone. By default, `QVAL = −10 log₁₀(p)`, capped at 1,000. Despite the historical field name, v2 reports **unadjusted** scores (`--p-adjust none`). Adding samples can change the fitted background without imposing a separate penalty for cohort size.

With `--p-adjust bh`, Needlestack applies the Benjamini–Hochberg adjustment across samples for each allele. Neither setting controls the false discovery rate across your entire panel. Check `p_adjust` in the `##needlestackModel` header before comparing analyses.

**What counts as a call?** `call` requires positive depth, a score of at least 65 (`--min-qval`) and a strand score within the chosen limit. With `--solver profile` all detected fits must support the call. At [inverted sites](#common-alleles) the tested allele is REF. `annotate` adds scores without changing the existing genotypes or filters.

| Result in `call` | Ordinary site | Inverted site |
|---|---|---|
| Positive, more consistent with a heterozygote | `0/1` | `0/1` |
| Positive, more consistent with a homozygote | `1/1` | `0/0` |
| Adequately powered negative | `0/0` | `1/1` |
| Insufficient evidence to assign a genotype | `./.` | `./.` |

`FT=PASS` covers both positives and powered negatives. For a missing genotype, `FT` gives the reason (`NoDepth`, `LowPower`, `NoFit`, `StrandBias` or `ModelConflict`). A significant observation that fails the strand filter retains its score and counts.

**How reliable is the genotype?** Needlestack compares binomial likelihoods for a tested allele fraction of 0.5 and a fraction of 1 minus the fitted error rate. For this calculation the error rate is bounded to 0.001–0.05. Treat `GT` as a summary of the read counts. In a tumour, a call of `0/1` can represent a low-frequency subclone. Use `FORMAT/AF` for the observed ALT fraction.

In [39,182 carriers detected by both rules](benchmarks/README.md#biological-validation-and-v200-calibration), the number of incorrect genotypes fell from 159 with the historical 75% cutoff to 119. One exception matters for indels. At depth ≥20, the number of homozygous indels called heterozygous rose from 31 to 52. Inspect the junction reads and `FORMAT/AF` when the ALT fraction is 75–90% and the distinction matters. To compare the earlier rule on the same counts, use `--legacy-gt` with `call`.

### Reading a regression plot

![Two historical examples of read depth versus alternate read count. In each, a single red point lies well above the other samples.](reg_ex.png)

Each dot is one sample. The solid line gives the fitted mean ALT count at that depth. In the example on the right, about 15 supporting reads stand out even at a depth of roughly 60,000 because the other samples have very few ALT reads. The coloured dotted curves in these v1 plots mark score thresholds. The [v2 plot](examples/plot.R) omits those curves. At inverted sites it plots REF support.

### Common alleles

When more than half the cohort has ALT fraction above 0.8, the model tests the rarer REF against ALT. Look for `INV_REF` in `INFO/WARN` and use `QVAL_INV`. The REF and ALT columns stay in their original order. Without extra-robust exclusion, the tested allele must have nonzero support and meet the peak count and fraction thresholds too.

By default, Needlestack leaves samples with more than 20% support for the tested allele out of the background fit if they make up less than half the cohort and more than ten samples remain. It then scores all samples, including those left out. `EXTRA_ROBUST_GL` identifies sites where this happened. At an inverted site the fraction used for exclusion is RO/DP, even though `FORMAT/AF` still reports AO/DP.

The options are `--extra-af 0.2`, `--extra-min 0` and `--extra-max 0.5`. The fraction of excluded samples must fall strictly between the last two limits. In a small cohort, compare results with `--no-extra-robust` if the remaining samples have too little coverage. A recurrent hotspot at low allele fraction can still resemble background.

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

`INFO/DP` sums sample depths. `INFO/NS` counts samples with positive depth. `INFO/NS_CALL_FRAC` divides positive calls by NS, including REF outliers at inverted sites. It is missing without coverage or a fit. `FORMAT/AF` is always AO/DP, missing at zero depth. The caller omits `INFO/AF`.

## Poisson-Gamma LODO SNV calling

`--model compat` remains the established default statistical model. For high-depth targeted sequencing and molecular consensus assays aimed at low allele fractions (below 1% or 0.5%), both `needlestack call` and `needlestack annotate` offer two opt-in experimental conjugate Poisson-Gamma leave-one-donor-out (`LODO`) SNV models:

| `--model` | When to select it |
|---|---|
| `compat` (default) | General multi-sample variant calling across exomes, whole genomes, standard targeted cohorts and all indels. Also scores indels automatically inside mixed `pg-lodo*` runs when `--no-indels` is omitted. |
| `pg-lodo` | High-depth targeted capture or UMI consensus panels where many alleles have zero or sparse background errors and at least 10 distinct background donors supply enough expected errors to adjust for library-specific error rates. Falls back automatically to unit multipliers (`s = 1`) when fewer than 10 training donors or fewer than 25 median expected background errors per donor are available. |
| `pg-lodo-m2` | Fixed-multiplier (`s = 1`) Poisson-Gamma LODO comparator. Select it when benchmarking donor-excluded context priors without sample scaling, or when running `needlestack annotate` on an external variant-only VCF whose samples were not part of the frozen `--bg-model` training cohort. |

Both `pg-lodo` and `pg-lodo-m2` require an explicit `--min-pgq FLOAT` cutoff instead of inheriting `--min-qval 65`. In mixed `needlestack call` runs (without `--no-indels`), `--min-pgq` governs PG-scored SNVs while `--min-qval`, `--solver`, `--p-adjust` and `--extra-*` apply exclusively to `compat`-scored indels.

**How `--min-dp`, `--min-ao` and `--min-af` differ from `compat`.** Under `--model compat`, `--min-dp` checks cohort median coverage among retained samples (requiring at least 10 retained samples with depth strictly above `--min-dp`), and `--min-ao` and `--min-af` test the highest-count and highest-fraction samples across the cohort, so another sample with lower coverage or lower allele fraction at that site can still be called if its `QVAL` passes `--min-qval`. Under `--model pg-lodo` and `--model pg-lodo-m2`, those three thresholds apply directly to **each sample** for SNV calling: a positive SNV call requires `DP >= --min-dp`, `AO >= max(1, --min-ao)`, `AO / DP >= --min-af`, `PGQ >= --min-pgq` and an acceptable strand score. Samples with `0 < DP < --min-dp` receive `FT=LowPower` (`GT=./.`), and background units must individually reach `DP >= --min-dp` (after aggregating any replicate libraries per donor) and `AF <= --max-bg-af` to count toward `FORMAT/BG_DON` and `FORMAT/BG_DP`. Live PG training without `--bg-model` also requires at least 500 callable A/C/G/T positions (each covered at `DP >= --min-dp` in at least one background library) across at least 5 populated genomic blocks.

### Assay-matched backgrounds, molecular depth and biological donors

Choose background controls generated with the same DNA extraction, library chemistry, capture or amplicon panel, molecular consensus rules, read filters, aligner and BAQ settings as the tested samples. Mixing UMI-collapsed background donors with position-deduplicated test libraries understates the test library's technical error rate and inflates false positives, whereas noisy controls mask real low-frequency variants.

Distinguish raw sequencing coverage from independent molecular depth. In uncollapsed amplicon or hybrid-capture alignments, `FORMAT/DP` counts passing reads rather than distinct template molecules; duplicate PCR copies of a single damaged template or early polymerase error can cross a statistical threshold, while a rare variant absent from the sampled input molecules cannot be recovered by deeper resequencing. On UMI or duplex consensus alignments (or molecular-count VCFs passed to `annotate`), `DP` and `AO` reflect collapsed molecular families, so `PGQ` and `FORMAT/QVAL_minAF` measure statistical evidence and detection power conditional on the molecules captured in the library.

By default (`--bg-unit donor`), background exclusion and usable-donor counting operate on biological donors rather than alignment files:

- **Why donor identities matter:** Replicate libraries, serial plasma draws, multi-region tumour biopsies and matched normal samples from one person share germline polymorphisms, clonal haematopoiesis and sample-specific artefacts. Excluding only the tested alignment file while leaving another library from the same person in the background can suppress real donor-shared mutations or double-count one person's coverage as independent controls.
- Supply `--donor-map FILE` (`SAMPLE DONOR`, two whitespace-separated columns) whenever multiple alignments originate from the same individual. Samples linked in `--pairs FILE` are merged into one biological donor automatically (including across shared normals and combined `--donor-map` plus `--pairs` runs), and conflicting donor assignments fail at startup. Unlisted samples default to one donor per sample name.
- All libraries belonging to the tested donor are excluded together when fitting hyperparameters and scoring any sample from that donor. Within the remaining background, replicate libraries from a background donor have their usable depths and alternate counts aggregated so each person counts once toward `FORMAT/BG_DON` and multiplier degrees of freedom.
- `--bg-samples FILE` (one sample name per line) restricts hyperparameter training and LODO background exposure to designated control libraries while still scoring every sample in the run.
- **When `--bg-unit library` is justified:** `--bg-unit library` treats each listed control alignment as an independent unit and writes `##needlestackWarning=LIBRARY_BG_UNIT_NO_INTER_DONOR_CALIBRATION` into the VCF header. Reserve this mode strictly for unpaired technical dilution series built from a single reference-material blend or cell-line pool (such as Horizon wild-type replicates in SiMSen-Seq) where distinct biological donors do not exist. `--bg-unit library` cannot be combined with `--donor-map` or `--pairs` in either `call` or `annotate`. Never use `--bg-unit library` to treat replicate patient BAMs as independent donors.

### Informative zero-ALT background versus insufficient background

At each SNV allele, background units with usable depth at least `--min-dp` (default `30`) and alternate fraction at most `--max-bg-af` (default `0.20`; use a tighter limit such as `0.05` on ultra-deep reference-standard UMI panels carrying known endogenous variants below 20%) contribute to `Y_bg` (`FORMAT/BG_AO`) and `U_bg` (multiplier-weighted `FORMAT/BG_DP`):

- **Informative zero-ALT background (`ZERO_BG_ALT`):** Observing `BG_AO = 0` across deep, well-covered controls is strong empirical evidence that the allele's error rate is low. When at least `--min-bg-donors` (default `3`) distinct background units cover the coordinate with total depth `BG_DP >= min_bg_donors * min_dp` and `BG_AO = 0`, the posterior Gamma rate parameter `beta = b_context + U_bg` grows with total background exposure while `alpha = a_context`, and `FORMAT/PGQ` is evaluated directly from the exact conjugate Negative-Binomial upper tail.
- **Insufficient usable background (`InsufficientBg`):** Zero background alternate reads (`BG_AO = 0`) must not be confused with absent or unusable background exposure (`BG_DON < min_bg_donors` or `BG_DP < min_bg_donors * min_dp`), which arises at uncovered targets, in three-donor cohorts after excluding a background donor, or at common polymorphisms where high-AF carrier exclusion removes most controls. Needlestack never issues a prior-only call when empirical background exposure is missing: it sets `FORMAT/PGQ=.`, `FORMAT/QVAL_minAF=0`, `FORMAT/FT=InsufficientBg` and `INSUFFICIENT_BG` in `FORMAT/BG_STAT`. Samples with `DP >= min_dp` and `AF >= max_bg_af` also carry `SUSPECTED_HIGH_AF_CARRIER` (`BG_CARRIERS_EXCLUDED` marks alleles where one or more high-AF background units were excluded).

For 5'-anchored single-end UMI amplicon assays such as SiMSen-Seq where all consensus molecules read from one primer strand, pass `--amplicon-single-end` explicitly on `needlestack call` to disable bidirectional strand-bias rejection (`SOR`, `RVSB` or `FS`).

### Context hierarchy and sparse class-specific multiplier limitations

Each SNV candidate maps to a directed 192-context hierarchy (`6` pyrimidine-collapsed substitution classes by `16` flanking trinucleotides by a symmetric binary homopolymer indicator `HP0` vs `HP1`, where `HP1` marks sites at which either the reference base or the substituted alternate base forms a contiguous A/C/G/T run of length at least `4`). Sparsely populated contexts back off deterministically across `CTX192` (`>= 150` clean alleles and `>= 5` nonzero sites), `TRINUC96` (`>= 100` clean alleles and `>= 5` nonzero sites), `SUBST6` (`>= 25` clean alleles and `>= 3` nonzero sites) and `GLOBAL`; sites flanked by `N`, IUPAC ambiguity codes or contig edges back off directly to `SUBST6` or `GLOBAL`.

Under `--model pg-lodo`, global sample multipliers pool expected error counts across all `12` directed substitution classes, whereas substitution-class deviations rely on single-class counts and enforce a shrinkage floor (`kappa >= 15`), count winsorization above `AO = 4` (`min(AO, mu0 + 4 * sqrt(mu0 + 1))`) and a chi-square excess-variance noise floor (`df + sqrt(2 * df)`). When individual classes carry modest background exposure (roughly `12` expected errors per class across `50` donors), global multipliers recover most of a sample-wide shift (`1.42` for a `1.50x` true multiplier and `2.40` for `2.50x`), while isolated single-class elevations shrink conservatively toward `1` (`1.08` for `1.50x`, `1.61` for `2.50x` and `2.32` for `4.00x`, rising to `1.37`, `2.25` and `3.46` at `60` expected errors per class). This guards against noise-driven score swings on small panels at the cost of partial adjustment when a batch artefact affects only one substitution class on a compact target. When a scored sample's multiplier falls outside the 5th to 95th percentile range of training-donor multipliers for that substitution class, `FORMAT/BG_STAT` appends `S_EXTRAP`.

### Interpreting `PGQ`, diagnostics, discrete power and paired `STATUS`

Because high-AF carrier exclusion, context priors and substitution-class multipliers vary by alternate allele, allele-specific `pg-lodo*` tags use `Number=A`:

- **`INFO/MODEL` versus `INFO/FIT`:** `INFO/MODEL` (`Number=A`) identifies the statistical model per alternate allele (`PG_LODO`, `PG_LODO_M2` or `COMPAT`). `INFO/FIT` remains reserved for robust negative-binomial fit states (`COMPAT`, `INTERIOR`, `SKIPPED`, etc.) and is missing (`.`, or omitted on pure PG records) for PG-scored SNVs.
- **Cohort reference `INFO` tags versus donor-excluded scoring:** `INFO/PG_CTX` and `INFO/PG_PRIOR` (`a|b`) report the cohort-wide `EXTERNAL` fold context tier and Gamma prior on that genomic block for reference. Individual samples belonging to the background cohort are scored with their own donor-excluded (`LODO`) fold priors and multipliers, which can differ slightly from the cohort summary in `INFO/PG_PRIOR`.
- **Per-sample `FORMAT` diagnostics (`Number=A`):** `PGQ` holds the unadjusted Phred upper-tail score (`QVAL` remains `.` on PG alleles and carries the `compat` score on indels), `S_MULT` holds the applied error multiplier (`1` under `pg-lodo-m2` or hard-gated cohorts), `BG_DON`, `BG_DP` and `BG_AO` report the sample's usable LODO background units, depth and alternate count, and `BG_STAT` lists `/`-separated status flags (`OK`, `ZERO_BG_ALT`, `INSUFFICIENT_BG`, `SUSPECTED_HIGH_AF_CARRIER`, `BG_CARRIERS_EXCLUDED`, `S_EXTRAP`). On `PASS` SNV records in `call`, `VCF QUAL` is the highest accepted `PGQ`.
- **Discrete detection power (`FORMAT/QVAL_minAF`, `Number=1` in `call`):** `needlestack call` emits biallelic records and evaluates the exact discrete 1st-percentile alternative count `y_0.01` (`Binomial(DP, af)` when a positive target allele fraction applies, such as tumours at default `0.01` or `--power-min-af`, and heterozygous `Negative-Binomial(mean = 0.5 * DP, dispersion = --sigma-normal)` for matched normals, tumours paired with a positive normal and default unpaired samples, matching `v2.0.0` germline power; at `--sigma-normal 0.1`, `y_0.01` is `4`, `18` and `38` reads at `DP = 32`, `100` and `200`). `needlestack annotate` does not emit `QVAL_minAF`. When a sample fails detection eligibility (`DP < --min-dp`, `y_0.01 < max(1, --min-ao)`, `y_0.01 / DP < --min-af` or `InsufficientBg`), `QVAL_minAF` is `0` and an otherwise negative sample remains `FT=LowPower` (`GT=./.`), including at `--min-pgq 0`. Eligible negative samples with `QVAL_minAF < --min-pgq` also transition to `FT=LowPower` (`GT=./.`).
- **Paired tumour-normal `FORMAT/STATUS` (`Number=1` in `call`):** A tumour positive call receives `SOMATIC` only when its matched normal is an eligible, powered `PASS` negative (`GT=0/0`). If the matched normal is absent (`NA`), `NoDepth`, `LowPower` (including zero-power normals that cannot reach `--min-ao` or `--min-af` at `y_0.01`), `StrandBias` or `InsufficientBg`, `STATUS` is `UNKNOWN` rather than `SOMATIC`. In mixed `--model pg-lodo*` runs, cross-sample contamination flags (`POSSIBLE_CONTAMINATION_FROM_...`) exclude samples sharing the tumour's matched normal or resolved biological donor ID consistently across both PG-scored SNVs and `compat`-scored indels (`--model compat` uses `--pairs` shared-normal links).

### Calibrating `--min-pgq` on assay-matched negative controls

`PGQ` is an unadjusted predictive background-null evidence score under the conjugate Poisson-Gamma model. **Do not interpret `PGQ` as a calibrated posterior probability, a panel-wide FDR, or a universal `10^(-PGQ/10)` false-positive rate.** Sequencing cohorts show heavier tails than a homogeneous Poisson-Gamma null because of unmodelled site-to-site dispersion, cross-batch chemistry shifts and biological mosaicism. In calibration analyses of the underlying cross-fitted Poisson-Gamma research estimator (`M3d`, distinct from direct production validation; see [low-frequency validation](benchmarks/README.md#low-frequency-snv-validation-and-v21-benchmarks)):

- Across `1,571,781` evaluated UMI cfDNA sample-allele observations (`PRJEB110902` plasma scored against `76` `PRJEB45628` UMI controls), observed discrete-tail counts exceeded nominal null expectations (`O/E`) by `3.950` at `Q20` and `15.438` to `250.381` across `Q30` to `Q50` (reflecting both unmasked clonal haematopoiesis or ctDNA variants and residual locus overdispersion).
- Across four conventional paired-end `SampleBf` technical-negative libraries (`ST21`, `--overlap-mode discard-discordant`) scored against `76` position-deduplicated cfDNA controls, `O/E` spanned `15.425` to `611.728` across `Q30` to `Q50` over all substitution classes, and `60.081` to `2,308.258` in the `T>G` substitution class where batch-specific background shifts were strongest.

Select `--min-pgq` empirically using assay-matched technical negative controls (such as healthy donor libraries or reference wild-type replicates processed in the same batch) at your target false-positive budget per megabase or per panel.

### Frozen `--bg-model` workflows and `needlestack annotate`

Needlestack partitions target intervals deterministically into cross-fitting blocks (by contig up to 24 blocks on panels spanning at least 8 contigs and 50 kb, or up to 20 interval blocks on smaller panels; live training without `--bg-model` requires at least 500 callable A/C/G/T positions with background depth `>= --min-dp` across at least 5 populated blocks). `--export-bg-model PREFIX` writes `<PREFIX>.bg.json` (SHA-256-verified priors, donor multipliers, block plan and option metadata) plus `<PREFIX>.bg.counts.gz` (BGZF-compressed, chunk-indexed per-locus background library depths and alternate counts, verified for BGZF EOF integrity, terminal chunk completeness and per-library count consistency).

Reloading `--bg-model PREFIX` verifies that `--model` (`pg-lodo` versus `pg-lodo-m2`), `--min-dp`, `--max-bg-af`, `--bg-unit`, reference contig names and lengths, and target sequence bases match the exported artifact (and on `needlestack call`, that `-q`, `-Q`, `-d`, `-B`, `-E` and `--overlap-mode` match as well). An artifact trained with `--model pg-lodo` cannot be loaded with `--model pg-lodo-m2` or vice versa; export a separate prefix when benchmarking both models. When scoring external samples against `--bg-model`, any unlisted sample whose raw name matches a stored donor identifier must be mapped explicitly in `--donor-map` (including when `--pairs` is supplied):

1. **Export a whole-panel background model during cohort calling:**
   ```sh
   needlestack call -f ref.fa -L panel.bed -t 16 \
       --model pg-lodo --min-pgq 40 --donor-map donors.tsv --bg-samples controls.txt \
       --export-bg-model cohort.bg -Oz -o cohort.vcf.gz -b cohort_bams.txt
   ```
2. **Sharded (`--shard I/N`) or single-region (`-r`) cohort calling:** Both flags require `--bg-model cohort.bg` so every shard reuses whole-panel cross-fitted priors and multipliers while counting live alignments across the cohort (producing bit-identical `PGQ` values across shard and thread counts):
   ```sh
   needlestack call -f ref.fa -L panel.bed --shard 1/4 \
       --model pg-lodo --min-pgq 40 --donor-map donors.tsv --bg-samples controls.txt \
       --bg-model cohort.bg -Ob -o part1.bcf -b cohort_bams.txt
   ```
3. **Score new external BAMs without background BAMs:** Pass `--bg-model cohort.bg` with `-L panel.bed` (required under `pg-lodo` so the external sample's adaptive multipliers can be cross-fitted across the full panel; fixed-multiplier `pg-lodo-m2` against a `pg-lodo-m2` artifact also allows `-r REGION` or subset BEDs):
   ```sh
   needlestack call -f ref.fa -L panel.bed -t 4 \
       --model pg-lodo --min-pgq 40 --bg-model cohort.bg \
       -Oz -o new_samples.vcf.gz new1.bam new2.bam
   ```
4. **Annotate an existing VCF or BCF (`needlestack annotate`):** Variant-only VCFs omit callable zero-ALT positions and cannot estimate unbiased context priors or adaptive multipliers on their own. `needlestack annotate --model pg-lodo*` therefore requires `-f ref.fa`, `--min-pgq FLOAT`, and either a matching `--bg-model PREFIX` or `--all-sites`:
   ```sh
   # Variant-only VCF for samples already in cohort.bg (trained with --model pg-lodo):
   needlestack annotate -f ref.fa --model pg-lodo --min-pgq 40 \
       --bg-model cohort.bg -Oz -o annotated_panel.vcf.gz panel_candidates.vcf.gz

   # Variant-only VCF for external samples with fixed s=1 (using a pg-lodo-m2 artifact):
   needlestack annotate -f ref.fa --model pg-lodo-m2 --min-pgq 40 \
       --bg-model cohort_m2.bg -Oz -o annotated_ext.vcf.gz external_candidates.vcf.gz

   # Verified multi-donor all-sites molecular-count VCF (for example UMI amplicon consensus counts):
   needlestack annotate -f ref.fa --model pg-lodo --min-pgq 35 --all-sites \
       --donor-map donors.tsv --bg-samples controls.txt \
       --export-bg-model amplicon.bg -Ob -o annotated_allsites.bcf allsites.vcf.gz
   ```
   **All-sites input requirements and limitations:**
   - **Ordering and record consistency:** `--all-sites` requires coordinate-sorted records within contiguous contig blocks (VCF header contig order may differ from `-f ref.fa`). Both `--all-sites` and bounded-memory streaming `--bg-model` annotation reconcile per-sample `DP`, `AD` and optional `AO` across normalized, duplicate, padded and `bcftools norm -m -any` split records, rejecting conflicting `DP` or `AO`, truncated or contradictory `AD` versus `AO` vectors, and summed distinct SNV `AO > DP`. When splitting padded multiallelic SNVs that span different coordinates (such as `REF=AA ALT=CA,AG`), run `bcftools norm -m -any` without `-f` so the shared `REF` span is preserved; adding `-f` trims `REF` without updating haplotype `AD[0]`, leaving competing-position SNVs indistinguishable from unassigned non-reference reads. In text VCFs, HTSlib converts individual `FORMAT/AO` integers above `2,147,483,647` to missing (`.`) with a warning (`FORMAT/AD` overflows fail as `incomplete AD`).
   - **Symbolic alleles in `--all-sites` versus frozen variant-only annotation:** `--all-sites` accepts `ALT=.`, zero-support `<*>` or `<NON_REF>`, and `FORMAT/AD`-only records, but rejects positive `<*>` or `<NON_REF>` counts in `AD` or `AO` because unidentified alternate reads cannot train reference backgrounds or adaptive multipliers. Frozen variant-only `--bg-model` annotation (without `--all-sites`) accepts positive symbolic alleles when `AD` and `AO` are consistent, leaving symbolic alleles unscored.
   - **Per-unit and external-sample coverage:** Live `--all-sites` training requires at least 500 background-covered canonical A/C/G/T sites across at least 5 populated genomic blocks, with at least 80% of sites in contiguous canonical target runs of `>= 20 bp` (bridging only FASTA `N` bases). Each active background unit (after aggregating technical replicate libraries) and each active non-background or external sample whose adaptive `pg-lodo` multiplier is estimated (`>= 10` active positive-exposure training background units in its LODO fold, whether live or via `--all-sites --bg-model`) must individually reach `DP >= --min-dp` across at least 50% of the canonical target positions, with at least 80% of observations in `>= 20 bp` contiguous canonical runs. Completely inactive samples (`DP = 0` everywhere) are left unscored and do not count toward the 10-unit adaptive multiplier threshold. On sparse variant-only VCFs for external samples, use `--model pg-lodo-m2` with a `pg-lodo-m2` background model or export a combined cohort model.
   - **Zero-truncation heuristic and shallow-depth limits:** Both cohort-wide and individual `--all-sites` checks compare observed zero-ALT counts against `|U| * exp(-mean(Y_u))` (requiring at least 25% of the heuristic expectation when active). Individual unit and sample checks evaluate clean sample-position cells and clean SNV alleles (each active at heuristic expectation `>= 20`), while the cohort-wide background check also evaluates all-clean positions across background units (active at heuristic expectation `>= 15`). Because empirical clean-observation means replace true Poisson-mixture rates, these rules act as practical zero-truncation heuristics rather than guaranteed lower bounds on observed zero counts; no zero-count requirement applies below the corresponding activation threshold (`20` for clean cells and SNV alleles; `15` for cohort-wide all-clean positions) at extreme sequencing depth. `--all-sites` targets deep panels: at shallow depth near `--min-dp` across large cohorts (for example 76 donors at `40x` with a `0.1%` per-read error rate, versus `>= 100x`), single-read errors exceed the `2%` clean-cell cutoff often enough that fewer than half of positions remain clean across all donors. No VCF check can detect completely omitted target intervals without an independent BED, so prefer exporting `--bg-model` from full-target BAMs whenever alignments are available. Upstream `QUAL`, `FILTER`, `INFO/AF`, `GT`, `DP`, `AD` and custom annotations remain untouched, and indels in the same VCF receive `INFO/MODEL=COMPAT` and `FORMAT/QVAL`.

## Tumour and normal pairs

Use a two-column `TUMOR NORMAL` table as in the [paired example](README.md#call-variants-from-alignments). Mark an absent partner with `NA`. Each tumour can appear once, and no sample can have both roles. List an unmatched normal only once. If several tumours share one normal, repeat its name in the table and submit its alignment file once.

| Tumour | Matched normal | Pair interpretation |
|---|---|---|
| Positive | Positive | `GERMLINE_CONFIRMED` |
| Positive | Powered negative | `SOMATIC` in the tumour, subject to the cohort check below |
| Positive | Filtered, underpowered or absent | `UNKNOWN` |
| Powered negative | Positive | `GERMLINE_UNCONFIRMED` |
| Filtered, underpowered or absent | Positive | `GERMLINE_UNCONFIRMABLE` |

Changing `--min-qval` changes the decision in both members of a pair. Raising it can increase the number of somatic calls if evidence in a normal falls below the threshold while that normal still has enough power. Check both partners before interpreting a change.

If neither sample is positive, `STATUS` is missing. Each tumour keeps its own result. For a shared normal the priority is confirmed germline, unconfirmed germline, unconfirmable germline, unknown, then missing.

**Can this sample support a negative call?** `QVAL_minAF` is the score a sample would receive for a low but plausible read count if the variant were present. Needlestack uses the first percentile of the expected count distribution. If this score falls below `--min-qval`, an otherwise negative sample gets `LowPower`. The default score is unadjusted. With `--p-adjust bh`, the [historical power calculation](benchmarks/README.md#implementation-and-compatibility) uses a Holm adjustment. The expected count depends on the sample's role.

- A germline model applies to normals, to a tumour whose own normal is positive and by default to samples outside the pairs table. Its mean is half the depth and its negative binomial dispersion is `--sigma-normal` (0.1).
- Other listed tumours use a binomial model with an allele fraction of 0.01 by default. `--power-min-af` changes that fraction and also selects the binomial model for unlisted samples. Use it when you want to distinguish a negative result from insufficient power at a specified fraction. It does not impose a minimum observed allele fraction on positives.

**Why did a somatic call change to `POSSIBLE_CONTAMINATION_FROM_…`?** Another sample has a germline call, an uncertain or unlisted positive, a model conflict or significant strand-rejected evidence at that allele. Under `--model compat`, the check excludes other tumours paired to the same normal; under `--model pg-lodo*`, it also excludes any sample assigned to the same biological donor across both SNVs and indels. Inspect the other samples' FT, strand counts and shared variants before drawing conclusions. A shared allele alone cannot establish contamination or identify its source. Within STATUS, `%` and `=` in names appear as `%25` and `%3D`. The sample names in the header do not change.

## Fit diagnostics

Use `INFO/FIT` to see whether Needlestack could estimate a background. Look at `INFO/WARN` even if the site passed. Multiple warnings for one allele are separated by `/` and different ALT alleles by commas. The summary on stderr also includes candidates omitted from the output.

| Solver | When to use it |
|---|---|
| `compat` (default) | Routine analysis. Estimates the error rate and dispersion in turn, reports one fit and flags numerical problems. Warnings alone do not reject a call. |
| `profile` (experimental) | Check whether a call depends on the choice of fit. It searches for other solutions and can withhold real variants. |
| `legacy` | Compare the original numerical fit. Use `--legacy-model` instead to restore all v1.1 statistical defaults together. |

`FIT=COMPAT` or `LEGACY` identifies a fit under the corresponding solver. A missing score can have several causes.

| FIT | What to check |
|---|---|
| `SKIPPED` | The allele failed a [count, fraction or depth requirement](#scores-and-genotypes) before fitting. Check the samples retained after exclusion. |
| `NO_BACKGROUND` | After excluding likely carriers, no reads supported the tested allele in the remaining samples. `profile` withheld the score. |
| `UNRESOLVED` | The solver could not find a usable estimate. Examine counts, depth and consistency across samples. |

None of these outcomes establishes that the variant is absent. Emitted records retain the counts. `annotate` preserves the input genotypes.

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

A small `SIG` implies little variation beyond sampling noise. If `SIG=0.001`, the lower limit, check the controls for differences in depth or library preparation. Underestimating variability can produce an extreme score. A small numerical residual cannot establish that the estimate is unique. The [fitting details](benchmarks/README.md#default-compatibility-checks) describe how v2 handles the dispersion limits.

### Checking a call with profile

Keep the cohort, read filters and targets fixed. For example, rerun the [TP53 example](README.md#try-it-on-tp53) and compare the same sample at the same position.

```sh
d=example-data/1000G_CEU_TP53
needlestack call -t 4 -f "$d/17.fasta.gz" -L "$d/TP53_all.bed" \
    --solver profile -o results/profile.bcf "$d"/BAM/*.bam
for file in results/tp53.vcf.gz results/profile.bcf
do
    bcftools query -t 17:7577644-7577644 -s NA07000 \
        -f '%POS\t%FILTER\t%INFO/FIT\t%INFO/WARN[\t%GT\t%FT\t%AO\t%DP\t%QVAL]\n' "$file"
done
```

Both runs count 27 G reads among 56 in NA07000. Six samples carry most of the evidence for G. Once they are excluded, the remaining 87 have no G reads. `compat` reports `0/1` with `ZERO_BACKGROUND` and QVAL about 591. `profile` reports `NO_BACKGROUND`, `FT=NoFit` and `GT=./.`. Requiring a positive result from both solvers would remove this [panel-supported variant](benchmarks/README.md#tp53-cross-check).

A different outcome, `FT=ModelConflict`, means the solver found several fits that give different decisions. With very few errors, the same data can be consistent with occasional isolated errors or with rarer bursts of errors. `profile` estimates the error rate at a range of dispersions and checks which combinations satisfy the model.

- `QVAL` (or `QVAL_INV`), `ERR` and `SIG` describe the fit with the lowest dispersion, then the lower error rate in a tie. `FIT` gives its location (`INTERIOR`, `SIG_MIN` at 0.001, or `SIG_MAX` at 10). `OTHER_FITS` lists additional rate and dispersion pairs.
- `QVAL_LO` and `QVAL_HI` span the scores across the fits found. This range is **not a confidence interval**. The search can miss solutions.
- If the scores straddle the threshold, `call` leaves the genotype missing. Other samples at the site can still pass. A powered negative also requires enough power under every fit.

For example, in a synthetic cohort of 40 samples at 500× with 39 showing no ALT reads, seven ALT reads in the remaining sample scored 141 with `compat`. The `profile` scores ranged from 62 to 149, crossing the default threshold of 65. With eight ALT reads the range was 69 to 174 and both solvers called the variant.

### Operating guidance

Start with the defaults and check a representative set of positive and negative controls. The following settings are starting points from the [validation cohorts](benchmarks/validation/README.md). **`-Q` filters individual bases. `--min-qval` filters the evidence for a sample call.**

| Data | What to try | What to check |
|---|---|---|
| Targeted panel under 100 kb | Compare `--min-qval 45` to `55` with the default 65 | A lower cutoff recovered additional low-frequency variants and also admitted false positives. |
| Whole genomes at about 30× | Try `--min-dp 15` or `20` | Informative indel depth often fell just below 30. Check the number of loci that now qualify for fitting. |
| Deep tumour with much shallower controls | Match protocol and depth where possible. Compare `--min-qval 65` to `80` | With a 200× tumour and 30× controls, check high scores at `SIG=0.001`. |
| Fewer than 25 samples | Compare with `--no-extra-robust` | Check how many covered controls remain after excluding likely carriers. |
| Deep cfDNA without molecular consensus | Keep BAQ enabled, compare `-Q 25` and `-Q 30` with the default 13, and consider `--overlap-mode discard-discordant` on paired-end reads | On the AVENIO panel, higher `-Q` reduced calls recurring across donors and `discard-discordant` removed single-mate overlap disagreements in short fragments (see [overlapping mates](#overlapping-mates)). Disabling BAQ reduced runtime but increased strand-filtered candidates. |
| UMI consensus reads | Process samples and controls consistently. Check `-Q 25` and review calls supported by only three or four molecules. | Sparse background errors can inflate scores. Consider increasing `--min-ao` or `--min-qval` if negative controls show excess calls. |

In the UMI comparison, only the background donors underwent consensus processing. The spike-in and negative control remained position-deduplicated. Raising `-Q` from 13 to 25 reduced negative-control calls about four- to fivefold in those runs. A cohort in which every sample undergoes consensus processing may behave differently.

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
- The bundled Nextflow workflow runs `--model compat`. Because sharded `--model pg-lodo*` calling requires a whole-panel `--bg-model` exported beforehand (`--export-bg-model`), run PG cohort training first as a single multi-threaded `needlestack call` job before distributing `--shard I/N --bg-model PREFIX` tasks across cluster nodes.

### Containers

For a published v2 release, check the [release notes](https://github.com/IARCbioinfo/needlestack/releases) for the Linux AMD64 image. Use the matching version tag (`iarcbioinfo/needlestack:v2.1.0` once published for v2.1.0, or `iarcbioinfo/needlestack:v2.0.0` for v2.0.0) or pin the digest for reproducibility. The [Docker Hub repository](https://hub.docker.com/r/iarcbioinfo/needlestack/tags) also hosts the original pipeline's dependencies. Its `latest` tag does not track v2.

To build locally, use the [native image](docker/native.Dockerfile) from the source root. It includes Needlestack and bcftools. R and Nextflow run outside the image. This example assumes all inputs, including the paths in `files.txt`, are accessible relative to the mounted working directory.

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

Record `needlestack --version`, the command, the reference build and the input list in the run log. The VCF records `##source` and `##needlestackModel`, plus `##needlestackCall` (including `minMAPQ`, `minBQ`, `BAQ`, `redoBAQ`, `dedupOverlap` and `overlapMode`) or `##needlestackAnnotation`. Keep local working paths in the run log because they can identify samples or projects.

<details>
<summary>File descriptors, permissions and failed writes</summary>

`-`, `/dev/stdout`, `/dev/fd/1` and `/proc/self/fd/1` use stdout. Other `/dev/fd/N` and `/proc/self/fd/N` paths duplicate an inherited descriptor and share its offset. A nonempty regular file on such a descriptor requires `--force`. On successful close, bytes beyond the new end are removed unless the descriptor was opened in append mode. The prefix before the starting offset is preserved.

Existing FIFOs and character devices stream directly. Only these targets may be symlinks. Regular outputs use mode 0666 filtered by the process umask. Without `--force`, publication uses a hard link or an exclusive rename where supported. If publication fails, the error gives the location of the completed file.

</details>
