# Needlestack

> [!NOTE]
> **The original Nextflow pipeline described in the [2020 paper](https://doi.org/10.1093/nargab/lqaa021) is still available.** The Supplementary Methods specify [v1.0](https://github.com/IARCbioinfo/needlestack/tree/v1.0) for somatic variant calling. For the later [v1.1 release](https://github.com/IARCbioinfo/needlestack/tree/v1.1), see the [reproduction guide](LEGACY.md).
>
> This README covers **Needlestack 2**, a rewrite still under [validation](benchmarks/README.md). See [Moving from v1](#moving-from-v1) for changes that can affect your results.

Needlestack looks for rare variants in a group of samples sequenced under similar conditions. At each position it estimates how often a particular base change occurs as a sequencing error. A sample with an unusually high number of supporting reads for its depth is a candidate carrier. With matched normals, Needlestack can also classify calls as somatic or germline.

| Starting material | Command | Result |
|---|---|---|
| One indexed BAM or CRAM per sample and a reference FASTA | `needlestack call` | SNVs and simple indels, with genotypes, filters and optional tumour–normal classifications |
| A multi-sample VCF or BCF with allele depths | `needlestack annotate` | The original records with a score for each sample and ALT allele where a model could be fitted |

## Choosing a cohort

We recommend at least **20 samples** from the same assay. Both commands require at least ten. A tumour and its matched normal alone are too few to estimate the background. Include them in a larger series processed together.

Differences in library preparation, alignment or sequencing chemistry can look like variants. Conversely, a variant present in many samples, such as a recurrent tumour hotspot, may look like background. [Common alleles](USAGE.md#common-alleles) need particular care.

## Quick start

To build from source, use a C++17 compiler, CMake 3.18 or later, pkg-config, HTSlib ≥ 1.17 and Boost headers ≥ 1.71. On Ubuntu 24.04 the packages are `g++ make cmake pkg-config libhts-dev libboost-dev`. On macOS, install the command line tools and the Homebrew packages `cmake pkg-config boost htslib`.

Get the v2 development branch.

```sh
git clone --branch codex/native-cli https://github.com/IARCbioinfo/needlestack.git
cd needlestack
```

Build from the repository root.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 4
export PATH="$PWD/build:$PATH"
needlestack --version
```

For a local installation, run `cmake --install build --prefix "$HOME/.local"` and add `$HOME/.local/bin` to your PATH. You can also [build a container](USAGE.md#containers). Neither command requires R, samtools or Nextflow.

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

With the linked dataset and default settings, expect 11 PASS records across 7,148 bases. At `17:7578210`, inspect the samples carrying the T>C substitution.

```sh
bcftools query -r 17:7578210-7578210 -i 'GT="alt"' \
    -f '[%SAMPLE\t%GT\t%FT\t%DP\t%AO\t%AF\t%QVAL\n]' results/tp53.vcf.gz
```

For example, sample `NA07357` has 18 C reads out of 41 (44%), a heterozygous genotype and a QVAL of about 138. Another sample at the same site scores 274, which sets the site QUAL. Other samples at a PASS site can have missing genotypes. Check each sample's `GT` and `FT`.

To see the fitted error rate and individual samples, pipe a selection of records to the [plotting script](examples/plot.R) from the source checkout. This step requires base R. See [how to read the plot](USAGE.md#reading-a-regression-plot).

```sh
bcftools view -r 17:7578210-7578210 results/tp53.vcf.gz |
    Rscript examples/plot.R --labels results/tp53.pdf
```

## Usage

### Call variants from alignments

Use coordinate-sorted, indexed alignments and the indexed FASTA used for alignment. The contig names and lengths must match. By default, each file supplies one unique sample name from the read group `SM` tag. Use `--use-file-name` to take the name from the filename instead.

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

This retains nine of the 11 TP53 records. Use **FILTER and QUAL together**. On PASS sites, QUAL is the highest score among accepted calls. A rejected sample scoring 1,000 cannot raise a passing call from 52 to 1,000. A filtered record can still have a high diagnostic score.

- `QVAL` measures evidence for an excess of ALT reads after correcting for the number of samples tested for that allele. The default threshold is 50 on the Phred scale. [At inverted sites](USAGE.md#common-alleles), check `QVAL_INV` for excess **REF** reads.
- `FORMAT/AF` is the sample's ALT read fraction. `INFO/NS_CALL_FRAC` is the fraction of covered samples called for the tested allele. Neither estimates population allele frequency.
- QUAL ranks evidence. Interpreting a score of 80 as a probability of 10⁻⁸ that ALT is absent would overstate what the model can tell you. See [what QUAL measures](benchmarks/README.md#what-qual-measures).

### Fit diagnostics

Check `INFO/FIT` and `INFO/WARN` even on PASS sites. The default `--solver compat` keeps the v1 numerical estimates and reports when the fit looks unreliable. In particular, if `SIG=0.001` and `WARN` contains `DISPERSION_RESIDUAL`, the model may underestimate variability and give a high score to sequencing noise.

Use `--solver profile` for a sensitivity analysis. It can withhold real variants when alternative fits disagree. In the [TP53 comparison](benchmarks/README.md#tp53-cross-check), it detected 39 of 43 panel-supported carriers, compared with 42 for the default. See the [warning and filter reference](USAGE.md#fit-diagnostics) before interpreting differences.

## Parallel execution

**Split the genome, keep the cohort together.** Splitting samples changes both the estimated background and the multiple-testing correction. For one machine, use `-t`. Separate jobs can each process a different `--shard I/N`.

With Nextflow and both `needlestack` and `bcftools` on the task PATH, run the [DSL2 workflow](examples/nextflow/main.nf) from the v2 checkout. Use a fresh output directory.

```sh
nextflow run . --ref reference.fa --bams cohort --bed panel.bed \
    --parts 8 --threads 4 --outdir nf-results
```

This writes `nf-results/needlestack.vcf.gz` and its CSI index. [Running on a cluster](USAGE.md#parallel-execution) covers manifests, output order, memory and file limits.

## Moving from v1

| In the Nextflow v1.1 workflow | In v2 |
|---|---|
| `--input_bams cohort --ref reference.fa` | `needlestack call -f reference.fa cohort/*.bam` or use `-b samples.txt` |
| `--output_folder results --output_vcf calls.vcf` | `-o results/calls.vcf`. Create the parent directory first. |
| `--input_vcf` and `--output_annotated_vcf` | `needlestack annotate -o scored.bcf input.vcf.gz` |
| `--bed` or `--region` | `-L` or `-r`. Choose one. |
| `--tn_pairs` and `--nsplit` | `--pairs` and either `-t` or `--shard I/N` |
| Automatic PDF reports | Select records and run `examples/plot.R` separately. |

**Before comparing call counts**, check BED endpoints, high-depth samples, indel depths, paired classifications and filters. For example, BED `17 100 200` selects positions 101 through 200 in v2. The v1.1 BED splitter requested 100 through 199. The old 50,000-read cap is gone, and indel depth now counts informative junctions. Replace filters on the old `INFO/AF` with `INFO/NS_CALL_FRAC` if you meant the fraction of samples called.

See the [full option mapping and result changes](USAGE.md#moving-from-v1), [changelog](CHANGELOG.md) and [v1.1 reproduction notes](LEGACY.md). `--solver legacy` selects the old fitting routine within v2. It cannot reproduce the v1.1 pipeline on its own.

## Citation and support

Delhomme TM et al. [Needlestack: an ultra-sensitive variant caller for multi-sample next generation sequencing data](https://doi.org/10.1093/nargab/lqaa021). *NAR Genomics and Bioinformatics* 2(2), lqaa021 (2020). The robust estimator derives from [Aeberhard, Cantoni and Heritier](https://doi.org/10.1111/biom.12212).

The original work received support from the US National Cancer Institute (R21CA175979) and the French Institut national du cancer. See [contributors](AUTHORS.txt) and the [GPL license](LICENSE.txt).

For help, [open an issue](https://github.com/IARCbioinfo/needlestack/issues) with `needlestack --version`, the command, the error message and a minimal example without patient identifiers. Maintainers can follow the [release checklist](RELEASING.md).
