# Reproducing the native caller comparison

These tests compare the native **calling path** with the original samtools → mpileup2readcounts → R path. Both process the same alignment files in the same order with the same target coordinates. The baseline uses the original scripts from [8883a4a](https://github.com/IARCbioinfo/needlestack/tree/8883a4ad65bb231f96f3e6e26095ec1b48be0842), with plotting disabled. Both end-to-end timings include process startup and writing plain VCF. They exclude input generation, indexing, preparing the legacy names file, Nextflow, containers and plot generation. The original Unix pipeline can use several cores concurrently.

## Profile solver

The default solver keeps the negative binomial mean, the Tukey constants (5 for slope and 3 for dispersion), the initial mean after the upper Tukey fence and the dispersion interval [0.001, 10]. The estimator can have several solutions. A numerical solution alone cannot establish that the samples represent a homogeneous background.

For each trial dispersion, solve for the log error rate in the direction of the slope score. The slope score divided by the weighted second moment is the regression step. Search for changes from negative to positive in the dispersion score after fitting that conditional slope. The score differentiates with respect to the inverse dispersion, so a positive value at the lower limit or a negative one at the upper limit supports a constrained solution. Both can occur at one site.

- The scan uses 25 logarithmically spaced dispersions and refines brackets with TOMS 748. The absolute slope step and normalized interior dispersion residual must be below 10⁻⁷. The latter divides the score by the sum of absolute contributions from observations and expected values. The slope window must include more than half the observations used for fitting. When the initial search fails, retry from the median allele fraction with the same starting floor of 0.1 expected counts at mean depth.
- At equal depth with only zero inside the slope window, both equations reduce to matching the observed fraction of zeros. The solver checks the two ends of this interval of solutions. More generally, a finite scan can miss narrow crossings and different conditional slope roots. The score range describes the solutions found. It is not a confidence interval.
- Short supports use probability and digamma recurrences. Above 512 counts of support the slope calculation uses truncated moments through order six, derived from the negative binomial mass recurrence. Above 1,024 counts of support the dispersion calculation sums the low counts directly, then uses Gauss–Legendre quadrature and Gregory endpoint corrections for the rest. The [model tests](../tests/model.cpp) include independent R sums for means up to 150,000.
- The lowest-dispersion solution supplies the primary parameters and scores. For each additional solution, the caller recomputes all sample probabilities, BH scores and hypothetical Holm power scores. A positive call or a powered negative requires agreement across solutions. Read `FORMAT/FT` before using a sample's genotype. `annotate` leaves input genotypes intact.

### Regression against R

Run [stress.R](stress.R) from the repository root. It tests the old stopping rule with `--legacy-model` and independently checks the new fits by [summing the discrete distribution in R](equations.R). Seed 42 generates 350 cohorts and 14,119 sample scores. At a cutoff of 50 Phred the legacy comparison reproduced every R threshold decision. The model hit its original iteration limit 17 times. The maximum absolute QVAL difference from R was 0.0094 Phred in the 333 unflagged fits and 0.9561 Phred in the 17 flagged fits. The default produced 319 single solutions, 28 pairs of solutions and three cases where extra-robust exclusion left only zeros. Across the 375 retained solutions, the largest absolute slope step was 0.000012 and the largest normalized dispersion residual was 0.000021 when recomputed from rounded VCF parameters. The maximum absolute QVAL difference from those parameters was 0.0049 Phred.

Of 1,942 positives in the original R calculation, 20 fell below 50 in all retained solutions, 55 straddled 50 and 18 had no remaining background. The default gained eight positive samples and reported 1,857 positives overall. In total 88 sample decisions were ambiguous, including 33 that R placed below threshold. In case 68, 4 ALT reads at 47× scored 21.38 and 71.67 at the two dispersion limits. Changing the original iteration cap from 30 to 60, 100 and 200 gave 21.49, 69.85, 21.88 and 21.61. The native caller assigns `FT=ModelConflict` to this sample.

These simulations deliberately include high fractions of outliers, depth variation, zero coverage and extreme dispersion. They test numerical behaviour and disagreement with the original code. They do not measure clinical accuracy.

### Low-frequency simulation

[simulation.R](simulation.R) tests the count model through `annotate`. For each of five seeds (42001–42005), generate 500 cohorts per combination of depth (100, 500, 5,000 or 50,000) and target allele fraction (0, 0.1%, 1% or 5%). Within each 40-sample cohort, multiply the depth by an independent uniform draw between 0.6 and 1.4 and round. Draw one error rate and one dispersion per site, log-uniformly from 10⁻⁵ to 10⁻² and 10⁻³ to 1 respectively. Draw negative binomial errors, cap at depth and add a binomial signal to the remaining reads of the first sample. The target count includes samples assigned nonzero allele fractions even when the binomial draw is zero.

Of 40,000 sites, 11,203 did not meet the minimum count criterion. All 28,797 eligible sites yielded a fit. The table counts sample–allele pairs at 50 Phred across all sites. The last row uses the generating parameters for the same inclusive tail, count criterion and BH correction. This reference is only available in simulation.

| Scoring rule | Detected / 30,000 targets | Positive / 1,570,000 negatives |
|---|---:|---:|
| `--legacy-model` | 15,358 | 25 |
| Default, agreement across fits | 14,812 | 21 |
| Primary fitted score alone | 15,146 | 30 |
| Known background parameters | 15,926 | 0 |

The default lost 554 detections relative to the legacy solver and gained eight. Of the 554 losses, 214 had conflicting fits, 295 had primary dispersion 10 and 309 had zero ALT reads across the other 39 samples. These groups can overlap. With the true background parameters, 502 of the 554 reached threshold. The two largest net losses were at 5% near 100× (905 versus 1,196 detections in 2,500 targets) and 1% near 500× (588 versus 778 in 2,500).

Counting only the primary score would recover 334 target detections and add nine positives among the negatives relative to the default. The difference of four false positives between the legacy and default solvers is too small to establish an improvement. The simulation tests one signal per site under the assumed error family. It omits alignment, strand bias, pairing, recurrent events and sample-specific technical artefacts. Sparse backgrounds need independent calibration before release.

### TP53 cross-check

The public test alignments are exome reads from [1000 Genomes phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase3). We compared the 93 samples with the [NYGC 30× whole-genome dataset](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/) using its April 2022 phased panel. The GRCh37 interval 17:7572815-7579962 and [GRCh38 interval chr17:7669497-7676644](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr17;start=7669496;end=7676644) have identical sequence across all 7,148 bases. The offset of 96,682 applies only to this fixture.

To choose the comparison sites independently of QVAL, we checked all 141 panel SNVs in the interval. Of these, 103 had no ALT carriers among the 93 samples and six had ALT in a majority of samples. We focused on the 32 sites with 1 to 46 carriers (288 carrier genotypes). Only nine sites, with 43 carrier genotypes, met the 30× median depth requirement across the cohort. These nine also accounted for every panel match among the 11 SNVs emitted by at least one mode. Two emitted alleles could not be verified against this panel.

| Mode | Positive samples summed over sites | Also ALT in panel | Conflicts in 43 carriers | Low power in 43 carriers | Allele absent from panel |
|---|---:|---:|---:|---:|---:|
| `--legacy-model` | 44 | 42 | 0 | 1 | 2 |
| Default | 40 | 39 | 3 | 1 | 1 |
| `--extra-robust` | 42 | 41 | 0 | 2 | 1 |

At 17:7576712 C>T the score for 3 ALT reads at 6× fell from 72.80 to 49.54, removing one site. Neither this allele nor the retained 17:7577120 C>T was present in the panel. At 17:7577427 G>A the three samples with conflicting fits were all heterozygous in the panel. Extra-robust fitting recovered two of the three. At 17:7579619 G>T all three modes called one heterozygous panel genotype homozygous ALT (8 of 10 reads), illustrating the limits of the 75% genotype cutoff.

For this optional comparison, prepare the scratch directory and public fixture as in [Run locally](#run-locally). Use tabix with HTTPS support or a local copy of the indexed panel. [panel.py](panel.py) checks the GRCh37 sequence digest, sample names and number of records. Pass `--grch38 hg38.fa` to verify the second assembly with an indexed FASTA that uses `chr17`.

```sh
panel=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr17.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
tabix -h "$panel" chr17:7669497-7676644 > "$scratch/chr17.vcf"
python3 -B benchmarks/panel.py "$scratch/data/1000G_CEU_TP53" "$scratch/chr17.vcf"
```

This small germline comparison identifies a sensitivity cost of rejecting discordant fits. Independent truth sets are still needed for low-frequency somatic variants, paired calls and difficult indels. [Issue 201](https://github.com/IARCbioinfo/needlestack/issues/201) tracks this work.

## Measurements at 2ad749b

Median elapsed seconds over five local runs per configuration on an Apple M5 with 24 GiB RAM, macOS arm64, Apple Clang 21 Release build, HTSlib and samtools 1.25, R 4.5.2. Inputs were local and repeatedly read, with no attempt to flush the filesystem cache. Native timings use the default profile solver. Earlier [measurements of the initial port](https://github.com/IARCbioinfo/needlestack/blob/4a87174/benchmarks/README.md#baseline-measurements-at-8b11b8c) used the historical solver.

| Cohort | Original | Native, 1 thread | Native, 4 threads | Speedup, 1 / 4 threads |
| --- | ---: | ---: | ---: | ---: |
| 93 public TP53 samples, 7,148 bases | 4.4235 | 0.2925 | 0.0999 | 15.1× / 44.3× |
| 24 synthetic samples, 150 bases, BAQ computed | 7.7671 | 3.0064 | 0.9574 | 2.6× / 8.1× |
| 24 synthetic samples, 150 bases, artificial zero BAQ offsets | 5.4488 | 0.2738 | 0.0838 | 19.9× / 65.0× |

The deep panel contains 240,000 single-end 150M reads, 8,000 to 12,000 per sample. Its three engineered SNVs are in one sample. BAQ stays enabled in all three comparisons. The public BAMs include stored BQ tags. The first synthetic case computes base alignment quality from reads and reference. The second uses artificial BQ tags that leave every base quality unchanged. This isolates the fast counting path but changes the evidence (450 fits versus 435 with BAQ computed). Neither timing determines whether BAQ is appropriate for a particular workflow.

In separate four-thread runs, macOS `/usr/bin/time -l` reported maximum resident sizes of 56.8 MiB for TP53, 8.3 MiB for computed BAQ and 7.3 MiB for artificial zero offsets. These are small, warm-cache tests, and the synthetic input strongly favors contiguous counting. A whole exome, whole genome, network filesystem or large paired-end cohort can have a very different cost and memory profile.

**Regression timing.** The [regression benchmark](regression.R) removes alignment processing. It generates 450 synthetic alleles in 24 samples, with depths from 8,000 to 12,000. The original `glmrob.nb` ran on counts already in memory. Its median over five runs was 7.210 seconds. Native `annotate`, including process startup and reading and writing plain VCF, took 0.213 seconds on one thread and 0.076 seconds on four. The largest printed QVAL difference over 10,800 scores was 0.00041 Phred. No decision changed at 50 Phred in this test.

**Call differences.** At QVAL 50 the default solver called ten TP53 alleles versus 11 in the original R analysis. The [panel comparison](#tp53-cross-check) details the four affected genotypes. Both paths called all three engineered SNVs in both synthetic fixtures. On the TP53 fixture, `--legacy-model` matched all 11 original calls. Lowering the threshold to zero also matched the 65 fitted TP53 SNVs within 0.0005 Phred and the 450 synthetic candidates with artificial zero offsets within 0.0005 Phred. The indel counts were checked separately below. Native one- and four-thread VCFs were byte identical. With Nextflow 26.10.8, the TP53 target split into three tasks and the synthetic reference split into four tasks produced the same records as the respective unsharded runs.

**Indel check.** The TP53 deletion at 17:7579643 has 4,012 usable anchor bases. The v1 INFO/DP was 5,167 after adding the 1,155 ALT reads a second time. Counting junctions excludes 71 reads ending at the anchor and six mismatches. The resulting DP is 3,935, with 1,006 forward and 1,774 reverse reference reads, and 299 forward and 856 reverse ALT reads. These counts can be checked directly in the mpileup bases column. The CLI test also covers competing events, reference skips, complex replacements, strand bias and an inverted insertion.

## Run locally

Start from the repository root with the native binary built. The benchmark requires Python 3.10+, Rscript and samtools. Use a fresh scratch directory for the two public dependencies and generated alignments. The old converter requires C++14.

```sh
scratch=$(mktemp -d)
git clone https://github.com/IARCbioinfo/mpileup2readcounts.git "$scratch/counts"
git -C "$scratch/counts" checkout --detach 019f7d8c9039ca14479eb346fbd826b9b467357d
c++ -O3 -std=c++14 "$scratch/counts/mpileup2readcounts.cc" -o "$scratch/converter"

git clone https://github.com/mfoll/NGS_data_test.git "$scratch/data"
git -C "$scratch/data" checkout --detach dc302c0ba5757c0c712dd7f962b85cf2d44b6727
python3 benchmarks/deep.py "$scratch/deep"
python3 benchmarks/deep.py --uncached "$scratch/uncached"
for data in "$scratch/data/1000G_CEU_TP53" "$scratch/deep" "$scratch/uncached"
do
    python3 benchmarks/compare.py "$data" --converter "$scratch/converter" --repeats 5
done
python3 benchmarks/compare.py "$scratch/data/1000G_CEU_TP53" \
    --converter "$scratch/converter" --all-fits --repeats 1
python3 benchmarks/compare.py "$scratch/deep" \
    --converter "$scratch/converter" --all-fits --repeats 1
Rscript --vanilla benchmarks/regression.R build/needlestack
Rscript --vanilla benchmarks/stress.R build/needlestack
Rscript --vanilla benchmarks/simulation.R build/needlestack
```

[compare.py](compare.py) is scoped to these fixtures. It uses 17:7572815-7579962, the standard 1-based interpretation of the supplied TP53 BED interval. It times the R pipeline and the default native solver, rejects nondeterminism across native runs, compares the legacy solver with R and reports changes under the default solver. The extra numerical comparison is untimed. The reference baseline uses contemporary samtools flag equivalents for the legacy pileup command. Small floating-point tolerances allow VCF formatting differences.

## Implementation and compatibility

- **Counting.** A sample is decoded once per target window. A contiguous alignment that needs no mate correction increments strand counters directly. HTSlib handles complex CIGARs and paired overlap adjustment. If both paths contribute to a capped window, it is replayed through HTSlib to preserve input order. The default is unlimited usable depth (`-d 0`). An explicit `-d 50000` keeps the first 50,000 usable bases per sample and site. The legacy pileup iterator limited read admission instead. The reference runs use a limit of 50,000 and neither timed fixture reaches it. Active pileup memory can still grow with depth. Count matrices target about 64 MiB per window, with additional storage for alignments, indexes, sparse indels and output batches.
- **Candidate selection.** A byte mask across samples identifies possible alternate bases before constructing cohort vectors. Sparse indels are keyed by anchor and inserted sequence or deletion length. The combined depth counts an indel anchor only once. The historical VCF added indel AO again to INFO/DP. Standard BED coordinates and padded edge contexts also correct legacy boundary behavior.
- **Legacy comparison only.** `--legacy-model` retains the Tukey-filtered initial rate, zero-intercept mean, dispersion range 0.001 to 10, Tukey constants 5 and 3, 30-iteration limit and v1 slope stopping rule. Equal depths share expectations. Short supports use probability and digamma recurrences. Wider supports retain the 100-point natural spline and integrate its pieces analytically. The offset regression is a scalar weighted update. The bracketed dispersion solve uses Boost.Math TOMS 748. A non-bracketing score returns the original lower bound. Differences near iteration limits can arise from root finding, spline integration and floating-point order.
- **Scoring.** The inclusive negative binomial tail uses a regularized incomplete beta function. BH correction is per allele over all samples, including those omitted from the extra-robust fit. Power and Fisher strand statistics are computed only for records eligible for output. Hypothetical Holm scores reuse sorted probabilities and prefix maxima. The lower 1% quantile in R gives a count met or exceeded with at least 99% probability under the assumed alternative. This is consistent with the supplement's intent of a minimum expected count. The CLI retains this definition and uses a log-tail calculation when a probability would underflow. The 72 legacy power scores in the three deep-panel calls were infinite. The new scores are finite. The call threshold and QVAL cap are unchanged.
- **Paired interpretation.** The tumour power model depends on its own matched normal. The old R script switched all tumours when any normal was called. The native code uses the applicable strand limit for the allele type and consistent inclusive thresholds for genotypes and statuses. These choices can change paired classifications and strand-filtered calls. The synthetic integration tests exercise somatic calls, germline confirmation, power across independent pairs and potential cross-sample contamination. The legacy cohort benchmarks are unpaired.
- **Output.** Native VCF 4.3 declares contigs, uses standard missing values, marks passing records and includes model settings. An ineligible all-SNV record gets `FIT=SKIPPED` and missing model scores. Failed models and samples with conflicting fits carry explicit filters. The original annotation workflow accepted some inconsistent AD/DP combinations. The native version reports them as errors. No byte-for-byte match to a legacy VCF is expected.

The two-sided Fisher test locates the opposite hypergeometric tail by binary search and sums both tails by recurrence. It uses the probability tolerance in R's `fisher.test`. The model uses reentrant log-gamma functions. Before multithreaded decoding with BAQ, the caller initializes HTSlib's shared Phred lookup table on the main thread.

The test suite also covers BAM/CRAM equivalence, BAQ against samtools, insertions sharing an anchor, deletion spans, mate overlaps, depth caps, inverted reference, extra-robust fitting, BED unions and shard boundaries, compressed and binary I/O, multiallelic annotation, malformed input and output publication failures. See [tests](../tests/). The model and integration suites passed on macOS arm64 and in the Ubuntu 24.04 arm64 image (GCC 13.3 and HTSlib 1.19). Linux and macOS agreed on the printed TP53 scores, sample genotypes and filters for the ten default calls. Both reproduced the 11 calls with the legacy solver.
