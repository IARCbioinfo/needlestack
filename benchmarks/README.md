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

Run [stress.R](stress.R) from the repository root. It tests the old stopping rule with `--legacy-model` and independently checks the new fits by [summing the discrete distribution in R](equations.R). Seed 42 generates 350 cohorts and 14,119 sample scores. At a cutoff of 50 Phred the legacy comparison reproduced every R threshold decision. The model hit its original iteration limit 17 times. The default produced 319 single solutions, 28 pairs of solutions and three cases where extra-robust exclusion left only zeros. Across the 375 retained solutions, the largest absolute slope step was 0.000012 and the largest normalized dispersion residual was 0.000021 when recomputed from rounded VCF parameters. The maximum absolute QVAL difference from those parameters was 0.0049 Phred.

Of 1,942 positives in the original R calculation, 20 fell below 50 in all retained solutions, 55 straddled 50 and 18 had no remaining background. The default gained eight positive samples and reported 1,857 positives overall. In total 88 sample decisions were ambiguous, including 33 that R placed below threshold. In case 68, 4 ALT reads at 47× scored 21.38 and 71.67 at the two dispersion limits. Changing the original iteration cap from 30 to 60, 100 and 200 gave 21.49, 69.85, 21.88 and 21.61. The native caller assigns `FT=ModelConflict` to this sample.

These simulations deliberately include high fractions of outliers, depth variation, zero coverage and extreme dispersion. They test numerical behaviour and disagreement with the original code. They do not measure clinical accuracy.

## Baseline measurements at 8b11b8c

Median elapsed seconds over five local runs per configuration on an Apple M5 with 24 GiB RAM, macOS arm64, Apple Clang 21 Release build, HTSlib and samtools 1.25, R 4.5.2. Inputs were local and repeatedly read, with no attempt to flush the filesystem cache.

| Cohort | Original | Native, 1 thread | Native, 4 threads | Speedup, 1 / 4 threads |
| --- | ---: | ---: | ---: | ---: |
| 93 public TP53 samples, 7,148 bases | 4.7179 | 0.2824 | 0.1154 | 16.7× / 40.9× |
| 24 synthetic samples, 150 bases, fresh BAQ | 8.0515 | 2.8431 | 0.9507 | 2.8× / 8.5× |
| 24 synthetic samples, 150 bases, cached BAQ | 5.7295 | 0.1078 | 0.0423 | 53.1× / 135.5× |

The deep panel contains 240,000 single-end 150M reads, 8,000 to 12,000 per sample. Its three engineered SNVs are in one sample. The fresh case computes base alignment quality (BAQ) from the reads and reference. The cached case uses a no-adjustment BQ tag. The public BAMs include stored BQ tags. With no cached tags, computing BAQ takes most of the time. Disabling it changes the evidence.

In separate four-thread runs, macOS `/usr/bin/time -l` reported maximum resident sizes of 49.6 MiB for TP53, 8.3 MiB for the fresh panel and 7.2 MiB for the cached panel. These are small, warm-cache tests, and the synthetic input strongly favors contiguous counting. A whole exome, whole genome, network filesystem or large paired-end cohort can have a very different cost and memory profile.

**Regression timing.** The [regression benchmark](regression.R) removes alignment processing. It generates 450 synthetic alleles in 24 samples, with depths from 8,000 to 12,000. The original `glmrob.nb` ran on counts already in memory. Its median over five runs was 7.647 seconds. Native `annotate`, including process startup and reading and writing plain VCF, took 0.070 seconds on one thread and 0.042 seconds on four. The largest printed QVAL difference over 10,800 scores was 0.00041 Phred. No decision changed at 50 Phred.

**Agreement.** At QVAL 50 both paths called the same 11 TP53 alleles and three synthetic alleles. Across those calls, sample order, GT, DP, RO, AO, SB and STATUS agreed. The maximum absolute QVAL difference in the printed files was 0.0005 Phred. Setting the threshold to zero also matched all 66 TP53 candidates (65 SNVs and a deletion) and 450 synthetic candidates on the cached panel. The native one- and four-thread VCF files were byte identical. The target split into three Nextflow tasks and the synthetic reference split into four tasks produced the same records as the respective unsharded runs.

**Numerical stress test.** The [R comparison](stress.R) generates 350 cohorts of 16 to 65 samples. It varies coverage, overdispersion, high-fraction outliers, zero depth and extra-robust mode. It calls the native annotation command and compares each sample with `glmrob.nb`. None of the 14,119 decisions at 50 Phred changed. For the 333 fits without an iteration warning, the largest printed QVAL difference was 0.0094 Phred. For the 17 flagged fits it was 0.9561 Phred (rounded up). On TP53, the flagged G>T at 17:7579259 scored 3.83 in both callers. Treat `ITER_LIMIT` and scores close to a decision threshold as review points. Sensitivity, specificity and clinical suitability require independent validation.

**Indel check after the baseline.** The TP53 deletion at 17:7579643 has 4,012 usable anchor bases. The v1 INFO/DP was 5,167 after adding the 1,155 ALT reads a second time. Counting junctions excludes 71 reads ending at the anchor and six mismatches. The resulting DP is 3,935, with 1,006 forward and 1,774 reverse reference reads, and 299 forward and 856 reverse ALT reads. These counts can be checked directly in the mpileup bases column. The CLI test also covers competing events, reference skips, complex replacements, strand bias and an inverted insertion.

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
```

[compare.py](compare.py) is scoped to these fixtures. It uses 17:7572815-7579962, the standard 1-based interpretation of the supplied TP53 BED interval. It times the R pipeline and the default native solver, rejects nondeterminism across native runs, compares the legacy solver with R and reports changes under the default solver. The extra numerical comparison is untimed. The reference baseline uses contemporary samtools flag equivalents for the legacy pileup command. Small floating-point tolerances allow VCF formatting differences.

## Implementation and compatibility

- **Counting.** A sample is decoded once per target window. A contiguous alignment that needs no mate correction increments strand counters directly. HTSlib handles complex CIGARs and paired overlap adjustment. If both paths contribute to a capped window, it is replayed through HTSlib to preserve input order. The default is unlimited usable depth (`-d 0`). An explicit `-d 50000` keeps the first 50,000 usable bases per sample and site. The legacy pileup iterator limited read admission instead. The timings above used the previous native default of 50,000. Neither fixture reaches it. Active pileup memory can still grow with depth. Count matrices target about 64 MiB per window, with additional storage for alignments, indexes, sparse indels and output batches.
- **Candidate selection.** A byte mask across samples identifies possible alternate bases before constructing cohort vectors. Sparse indels are keyed by anchor and inserted sequence or deletion length. The combined depth counts an indel anchor only once. The historical VCF added indel AO again to INFO/DP. Standard BED coordinates and padded edge contexts also correct legacy boundary behavior.
- **Legacy comparison only.** `--legacy-model` retains the Tukey-filtered initial rate, zero-intercept mean, dispersion range 0.001 to 10, Tukey constants 5 and 3, 30-iteration limit and v1 slope stopping rule. Equal depths share expectations. Short supports use probability and digamma recurrences. Wider supports retain the 100-point natural spline and integrate its pieces analytically. The offset regression is a scalar weighted update. The bracketed dispersion solve uses Boost.Math TOMS 748. A non-bracketing score returns the original lower bound. Differences near iteration limits can arise from root finding, spline integration and floating-point order.
- **Scoring.** The inclusive negative binomial tail uses a regularized incomplete beta function. BH correction is per allele over all samples, including those omitted from the extra-robust fit. Power and Fisher strand statistics are computed only for records eligible for output. Hypothetical Holm scores reuse sorted probabilities and prefix maxima. The supplement names a 99th centile, but the released code uses the lower 1% quantile. The CLI follows the executable definition and uses a log-tail calculation when a probability would underflow. The 72 legacy power scores in the three deep-panel calls were infinite. The new scores are finite. The call threshold and QVAL cap are unchanged.
- **Paired interpretation.** The tumour power model depends on its own matched normal. The old R script switched all tumours when any normal was called. The native code uses the applicable strand limit for the allele type and consistent inclusive thresholds for genotypes and statuses. These choices can change paired classifications and strand-filtered calls. The synthetic integration tests exercise somatic calls, germline confirmation, power across independent pairs and potential cross-sample contamination. The legacy cohort benchmarks are unpaired.
- **Output.** Native VCF 4.3 declares contigs, uses standard missing values, marks passing records and includes model settings. An ineligible all-SNV record gets `FIT=SKIPPED` and missing model scores. Failed models and samples with conflicting fits carry explicit filters. The original annotation workflow accepted some inconsistent AD/DP combinations. The native version reports them as errors. No byte-for-byte match to a legacy VCF is expected.

The two-sided Fisher test locates the opposite hypergeometric tail by binary search and sums both tails by recurrence. It uses the probability tolerance in R's `fisher.test`. The model uses reentrant log-gamma functions. Before multithreaded decoding with BAQ, the caller initializes HTSlib's shared Phred lookup table on the main thread.

The test suite also covers BAM/CRAM equivalence, BAQ against samtools, insertions sharing an anchor, deletion spans, mate overlaps, depth caps, inverted reference, extra-robust fitting, BED unions and shard boundaries, compressed and binary I/O, multiallelic annotation, malformed input and output publication failures. See [tests](../tests/). The model and integration suites passed on macOS arm64 and in the Ubuntu 24.04 arm64 image (GCC 13.3 and HTSlib 1.19). The initial Linux image reproduced the 11 TP53 calls with the original solver.
