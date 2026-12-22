<p align="center">
  <img src="assets/needlestack-logo.png" alt="Needlestack" width="60%"><img src="assets/needles.jpg" alt="A pile of sewing needles" width="11%">
</p>

# Needlestack 2

Needlestack detects rare SNVs and short indels by comparing samples sequenced with the same assay. We developed it to detect somatic mutations in deeply sequenced cell-free DNA. You can also use it with exome or whole-genome data and classify variants in tumour–normal pairs.

> [!NOTE]
> **Reproducing a published analysis?** The original Nextflow pipeline is still available. The [2020 paper](https://doi.org/10.1093/nargab/lqaa021) specifies [v1.0](https://github.com/IARCbioinfo/needlestack/tree/v1.0) in the supplementary methods for somatic calling. The later [v1.1 release](https://github.com/IARCbioinfo/needlestack/tree/v1.1) is also available. Version 2 keeps the robust negative binomial model but changes read counting, scoring and filtering. See [Moving from v1](#moving-from-v1) before comparing results.

For each candidate allele, Needlestack [estimates the background error rate and its variability](USAGE.md#scores-and-genotypes) across the cohort. It then asks how often sequencing errors alone would produce at least as many supporting reads as you observed in each sample, given its depth.

| Starting material | Command | Result |
|---|---|---|
| One indexed BAM or CRAM per sample and a reference FASTA | `needlestack call` | SNVs and simple indels, with genotypes, filters and optional tumour–normal classifications |
| A multi-sample VCF or BCF with allele depths | `needlestack annotate` | The original records with a score for each sample and ALT allele where a model could be fitted |

[Quick start](#quick-start) · [TP53 example](#try-it-on-tp53) · [User guide](USAGE.md) · [Nextflow](#parallel-execution) · [Releases](https://github.com/IARCbioinfo/needlestack/releases)

## Choosing a cohort

Aim for **at least 20–25 samples** prepared, sequenced and aligned in the same way. A tumour and its matched normal alone provide too little information about sequencing errors. Include them in a larger series, even if you only need results for that pair.

By default, the samples used to estimate the background must have a median depth of at least 30 reads, with at least ten samples above 30. A sample with lower coverage can still receive a call. For whole genomes sequenced at about 30×, see [how to choose a depth threshold](USAGE.md#operating-guidance).

Differences between batches can look like rare variants. Conversely, a recurrent mutation can resemble background error. Needlestack can [exclude likely carriers from the fit](USAGE.md#common-alleles) while still scoring them. With fewer than 25 samples, check how many controls remain.

## Quick start

To build from source, use a C++17 compiler, CMake 3.18 or later, pkg-config, HTSlib ≥ 1.17 and Boost headers ≥ 1.71. On Ubuntu 24.04 the packages are `g++ make cmake pkg-config libhts-dev libboost-dev`. On macOS, install the command line tools and the Homebrew packages `cmake pkg-config boost htslib`.

Start in the root of this checkout or unpack a **v2** source archive from [GitHub Releases](https://github.com/IARCbioinfo/needlestack/releases). Use a fresh build directory when changing versions.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
export PATH="$PWD/build:$PATH"
needlestack --version
needlestack --help
```

For v2.1.0, check that the version line starts with `needlestack 2.1.0` (or `-dev` on a development branch). To install the executable, run `cmake --install build --prefix "$HOME/.local"` and add `$HOME/.local/bin` to your PATH. Alternatively, [run Needlestack in a container](USAGE.md#containers). Calling and annotation run without R, samtools or Nextflow.

### Try it on TP53

This example uses 93 public exome samples from the [1000 Genomes Project](https://github.com/mfoll/NGS_data_test/tree/dc302c0ba5757c0c712dd7f962b85cf2d44b6727/1000G_CEU_TP53). Install bcftools for the indexing and filtering steps. Start in a directory where `example-data` and the output files do not already exist.

```sh
git clone --depth 1 https://github.com/mfoll/NGS_data_test.git example-data
d=example-data/1000G_CEU_TP53
mkdir -p results
needlestack call -t 4 -f "$d/17.fasta.gz" -L "$d/TP53_all.bed" \
    -o results/tp53.vcf.gz "$d"/BAM/*.bam
bcftools index results/tp53.vcf.gz
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%FILTER\t%INFO/WARN\n' results/tp53.vcf.gz
```

With the default settings you should see **11 PASS records**. The summary on stderr reports 7,148 positions and 65 fits. To see which samples carry the T>C substitution at position 7,578,210, run

```sh
bcftools query -r 17:7578210-7578210 -i 'GT="alt"' \
    -f '[%SAMPLE\t%GT\t%FT\t%DP\t%AO\t%AF\t%QVAL\n]' results/tp53.vcf.gz
```

You should see three samples. In NA07357, 18 of 41 reads support C. NA12413 has the highest sample score (`QVAL`), which sets the site `QUAL` to 339.

| Sample | GT | FT | Depth | C reads | C fraction | QVAL (rounded) |
|---|---|---|---:|---:|---:|---:|
| NA07357 | 0/1 | PASS | 41 | 18 | 44% | 167 |
| NA12413 | 0/1 | PASS | 207 | 94 | 45% | 339 |
| NA12763 | 0/1 | PASS | 35 | 19 | 54% | 187 |

To plot this substitution, pipe the record to the [plotting script](examples/plot.R) from the source checkout. This step requires base R.

```sh
bcftools view -r 17:7578210-7578210 results/tp53.vcf.gz |
    Rscript examples/plot.R results/tp53.pdf
```

<p align="center">
  <img src="assets/tp53.png" width="540" alt="TP53 at 17:7578210. Three samples have 18, 19 and 94 reads supporting C, well above the counts predicted by the error model.">
</p>

Each point represents one sample. The three red points stand out above the fitted background. The sample at the upper right is `NA12413`, with 94 C reads out of 207. Add `--labels` before the PDF filename to show sample names. See [how to read the plot](USAGE.md#reading-a-regression-plot).

## Usage

### Call variants from alignments

Use coordinate-sorted, indexed alignments and the indexed FASTA used for alignment. The contig names and lengths must match. Needlestack counts the events in the alignments without local haplotype assembly. On paired-end libraries with overlapping mates, HTSlib deduplicates the overlap by default; add `--overlap-mode discard-discordant` to drop positions where overlapping primary mates disagree on an aligned base. See [read filtering, overlapping mates and BAQ](USAGE.md#read-counts).

By default, each file supplies one unique sample name from the read group `SM` tag. Use `--use-file-name` to take the name from the filename instead.

```sh
mkdir -p results
needlestack call -f reference.fa -L panel.bed -t 8 -o results/calls.vcf.gz cohort/*.bam
bcftools index results/calls.vcf.gz
```

Use `-b samples.txt` for a list of paths, one per line. A relative path in this list starts in the **working directory**. Choose either a BED file (`-L`) or a region (`-r 17:7572815-7579962`). Omitting both scans the entire reference.

To classify tumour–normal pairs, add `--pairs pairs.tsv`. Use the same names as in the alignments. Include a shared normal only once among the input files, even if it appears in several rows.

```text
TUMOR        NORMAL
P01_PRIMARY  P01_BLOOD
P01_RELAPSE  P01_BLOOD
P02_PRIMARY  NA
```

A tumour call can be `SOMATIC` if the matched normal is negative and has enough power to detect a germline variant. If the normal is missing, underpowered or fails a filter, the tumour status is `UNKNOWN`. See [paired results and contamination warnings](USAGE.md#tumour-and-normal-pairs).

### Low-frequency SNV calling (`--model pg-lodo`)

For deep targeted capture and UMI consensus panels where many positions have zero or sparse background errors, `needlestack call` and `needlestack annotate` provide an opt-in experimental conjugate Poisson-Gamma leave-one-donor-out (`LODO`) SNV model while keeping `--model compat` and `--overlap-mode htslib` as the established defaults:

```sh
needlestack call -f reference.fa -L panel.bed \
    --model pg-lodo --min-pgq 40 --donor-map donors.tsv \
    --export-bg-model results/panel.bg \
    -t 8 -o results/pg_calls.vcf.gz cohort/*.bam
```

`pg-lodo` cross-fits 192-context Gamma error priors and donor-aware sample error multipliers across genomic blocks (`pg-lodo-m2` fixes multipliers at `1`), while scoring indels in the same run with the `compat` negative-binomial model unless `--no-indels` is set. SNV scores are written to `FORMAT/PGQ` (`INFO/MODEL=PG_LODO` or `PG_LODO_M2`) separately from `FORMAT/QVAL` (`INFO/MODEL=COMPAT`). Alleles with fewer than `--min-bg-donors` (`3` by default) usable background donors after high-AF carrier exclusion are withheld as `InsufficientBg` rather than called from the prior alone. `PGQ` is an unadjusted predictive background-null evidence score rather than a calibrated false-positive probability or FDR, so calibrate `--min-pgq` on assay-matched negative controls. Multi-shard (`--shard I/N`), single-region (`-r`) and variant-only `needlestack annotate` runs require a pre-fitted `--bg-model` artifact with matching model and pileup options. See [Poisson-Gamma LODO SNV calling](USAGE.md#poisson-gamma-lodo-snv-calling) for eligibility rules, donor safeguards and frozen-model workflows.

### Annotate an existing VCF or BCF

```sh
needlestack annotate -t 4 -o scored.bcf cohort.vcf.gz
bcftools query -f '%CHROM\t%POS\t%ALT\t%INFO/FIT[\t%SAMPLE\t%QVAL\t%QVAL_INV]\n' scored.bcf
```

The query prints each sample’s name, QVAL and QVAL_INV. The input must contain integer `FORMAT/AD` counts in REF, ALT order. `FORMAT/DP` is optional. The model uses the larger of DP and the sum of AD, so depth from competing alleles is retained if you split a multiallelic site and keep DP. [See the worked example](USAGE.md#annotation-depth).

`annotate` adds scores in ALT order. The original caller's QUAL, FILTER, INFO/AF, genotypes and read counts stay unchanged. To select by Needlestack evidence, use the new sample scores. The QUAL filter below applies to **`call` output only**.

### Filtering by QUAL

```sh
bcftools view -f PASS -i 'QUAL>=80' results/tp53.vcf.gz
```

This retains eight of the 11 TP53 records. **Filter on PASS and QUAL together.** On a PASS site, the strongest accepted call sets QUAL. A filtered site can retain a high score for diagnosis. QUAL ranks the evidence for a call. It does not give the probability that the allele is absent.

For each sample, check `GT` and `FT`. Even on a PASS site, some samples may have no usable genotype. `FT=PASS` can also describe a well-supported negative result.

- `QVAL` scores excess ALT reads on a Phred scale. The default threshold is 65. At [inverted sites](USAGE.md#common-alleles) (`INV_REF`), check `QVAL_INV` for excess **REF** reads.
- `FORMAT/AF` is the sample's ALT read fraction. `INFO/NS_CALL_FRAC` is the fraction of covered samples called for the tested allele. Neither estimates population allele frequency.

See [scores and genotypes](USAGE.md#scores-and-genotypes) for the calculation and [the benchmarks](benchmarks/README.md#what-qual-measures) for the limits of this interpretation.

### Fit diagnostics

Check `INFO/FIT` and `INFO/WARN` on calls you plan to follow up. For example, the TP53 call at `17:7577644` passes with a high score but carries `ZERO_BACKGROUND`. After excluding six likely carriers, the other 87 samples had no G reads. The data tell us little about how often errors at this position occur in clusters.

Use the default `compat` solver for routine calling. To see how sensitive a call is to the estimated background, repeat the analysis on the same cohort with `--solver profile`. This can leave genuine variants uncalled. The [worked example](USAGE.md#checking-a-call-with-profile) shows how to distinguish a disagreement between fits from a lack of background evidence.

## Parallel execution

**Split the genome, keep the cohort together.** Splitting samples changes the estimated background (and any per-site multiple-testing adjustment). For one machine, use `-t`. Separate jobs can each process a different `--shard I/N`.

With Nextflow and both `needlestack` and `bcftools` on the task PATH, run the [DSL2 workflow](examples/nextflow/main.nf) from the v2 checkout. Use a fresh output directory.

```sh
nextflow run . --ref reference.fa --bams cohort --bed panel.bed \
    --parts 8 --threads 4 --outdir nf-results
```

This writes `nf-results/needlestack.vcf.gz` and its CSI index using the default `compat` model (`--model pg-lodo*` requires a pre-exported `--bg-model` before sharding across intervals). [Running on a cluster](USAGE.md#parallel-execution) covers manifests, output order, memory and file limits.

## Moving from v1

| In the Nextflow v1.1 workflow | In v2 |
|---|---|
| `--input_bams cohort --ref reference.fa` | `needlestack call -f reference.fa cohort/*.bam` or use `-b samples.txt` |
| `--output_folder results --output_vcf calls.vcf` | `-o results/calls.vcf`. Create the parent directory first. |
| `--input_vcf` and `--output_annotated_vcf` | `needlestack annotate -o scored.bcf input.vcf.gz` |
| `--bed` or `--region` | `-L` or `-r`. Choose one. |
| `--tn_pairs` and `--nsplit` | `--pairs` and either `-t` or `--shard I/N` |
| Automatic PDF reports | Select records and run `examples/plot.R` separately. |

Before comparing results from the two versions, check three things.

- **Scores and filters.** Version 2 uses unadjusted sample scores with a threshold of 65. Version 1.1 used a per-allele Benjamini–Hochberg adjustment and a threshold of 50. Version 2 also excludes likely carriers when estimating errors and applies stricter strand filters.
- **Coordinates and depth.** BED `17 100 200` selects positions 101 through 200 in v2. The v1.1 splitter selected 100 through 199. The old 50,000-read cap is gone. Indel depth counts informative junctions.
- **Genotypes and pairs.** Version 2 uses read-count likelihoods to distinguish heterozygous and homozygous calls. An underpowered or filtered normal can leave a tumour call `UNKNOWN`. For the fraction of samples called, replace the old `INFO/AF` with `INFO/NS_CALL_FRAC`.

Use `--legacy-model` to compare v1.1 statistical settings on the same v2 counts. `--solver legacy` alone changes only the numerical fit. For historical read counts and workflow behaviour, use the [original pipeline](LEGACY.md).

See the [migration guide](USAGE.md#moving-from-v1), [changelog](CHANGELOG.md) and [comparisons on public sequencing data](benchmarks/README.md#biological-validation-and-v200-calibration).

## Citation and support

Delhomme TM et al. [Needlestack: an ultra-sensitive variant caller for multi-sample next generation sequencing data](https://doi.org/10.1093/nargab/lqaa021). *NAR Genomics and Bioinformatics* 2(2), lqaa021 (2020). The robust estimator derives from [Aeberhard, Cantoni and Heritier](https://doi.org/10.1111/biom.12212).

Studies using the original caller include analyses of [circulating tumour DNA in small-cell lung cancer](https://doi.org/10.1016/j.ebiom.2016.06.032), [KRAS mutations in plasma from a pancreatic cancer case-control study](https://doi.org/10.18632/oncotarget.12386) and [urinary TERT promoter mutations in urothelial cancer](https://doi.org/10.1016/j.ebiom.2019.05.004).

The original work received support from the US National Cancer Institute (R21CA175979) and the French Institut national du cancer (TABAC 17-022). See [contributors](AUTHORS.txt) and the [GPL license](LICENSE.txt).

For help, [open an issue](https://github.com/IARCbioinfo/needlestack/issues) with `needlestack --version`, the command, the error message and a minimal example without patient identifiers. Maintainers can follow the [release checklist](RELEASING.md).
