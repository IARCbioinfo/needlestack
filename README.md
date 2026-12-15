<p align="center">
  <img src="assets/needlestack-logo.png" alt="Needlestack" width="60%"><img src="assets/needles.jpg" alt="A pile of sewing needles" width="11%">
</p>

# Multi-sample variant calling

> [!NOTE]
> **The original Nextflow pipeline described in the [2020 paper](https://doi.org/10.1093/nargab/lqaa021) remains available.** The Supplementary Methods specify [v1.0](https://github.com/IARCbioinfo/needlestack/tree/v1.0) for somatic variant calling. The subsequent [v1.1 release](https://github.com/IARCbioinfo/needlestack/tree/v1.1) is also available.
>
> **Needlestack 2** is a complete rewrite of the original implementation. It retains the published statistical model by default and introduces several corrections that can affect individual calls. See [Moving from v1](#moving-from-v1) and the [benchmark results](benchmarks/README.md).

Needlestack detects rare variants in samples sequenced under similar conditions. We originally developed it to detect somatic mutations in deeply sequenced cell-free DNA. It also works with exome and whole-genome data. With matched normals, Needlestack can classify calls as somatic or germline.

For each candidate allele at each position, Needlestack fits a [robust negative binomial regression](USAGE.md#scores-and-genotypes) across samples. The model estimates how many reads would support the allele through sequencing error alone at a given depth. For each sample it computes the upper-tail probability under that fitted background and reports `QVAL = phred(p)` (or per-site Benjamini–Hochberg adjusted scores with `--p-adjust bh`).

| Starting material | Command | Result |
|---|---|---|
| One indexed BAM or CRAM per sample and a reference FASTA | `needlestack call` | SNVs and simple indels, with genotypes, filters and optional tumour–normal classifications |
| A multi-sample VCF or BCF with allele depths | `needlestack annotate` | The original records with a score for each sample and ALT allele where a model could be fitted |

[Quick start](#quick-start) · [TP53 example](#try-it-on-tp53) · [User guide](USAGE.md) · [Nextflow](#parallel-execution) · [Releases](https://github.com/IARCbioinfo/needlestack/releases)

## Choosing a cohort

We recommend at least **20–25 samples** from the same assay. By default, fitting an allele requires a median depth of at least 30 reads and at least ten samples with more than 30 reads each (`--min-dp 30`, use `--min-dp 15` to `20` for ~30× WGS). A tumour and its matched normal alone are too few to estimate the background. Include them in a larger series processed together.

Differences in library preparation, alignment or sequencing chemistry can look like variants. Conversely, a variant present in many samples, such as a recurrent tumour hotspot, may look like background. [Common alleles](USAGE.md#common-alleles) are excluded from background fitting by default (`--extra-robust` with `--extra-min 0`); for small cohorts (`N < 25`), consider `--no-extra-robust` to protect sensitivity. For ultra-deep cfDNA, keep extended BAQ enabled and consider `-Q 25` to `30` (or `-B` for ~3.3× faster runtime with more strand-filtered noise). See [operating guidance](USAGE.md#operating-guidance).

## Quick start

To build from source, use a C++17 compiler, CMake 3.18 or later, pkg-config, HTSlib ≥ 1.17 and Boost headers ≥ 1.71. On Ubuntu 24.04 the packages are `g++ make cmake pkg-config libhts-dev libboost-dev`. On macOS, install the command line tools and the Homebrew packages `cmake pkg-config boost htslib`.

For the development version, clone the v2 branch. For a published v2 release, replace `codex/native-cli` with the corresponding Git tag.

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
needlestack --help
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

With `--legacy-model` (reproducing the historical v1.1 statistical defaults at `--min-qval 50 --p-adjust bh`), Needlestack fits 66 alleles across 7,148 bases and reports 11 PASS records (with default v2.0.0 settings: `--min-qval 65`, `--p-adjust none`, `--extra-robust`, and `SOR` limits `4`/`10`, raw per-sample `QVAL` and stricter strand filtering apply). Four carry [fit warnings](#fit-diagnostics). Under `--legacy-model`, querying `17:7578210` shows three called samples:

```sh
bcftools query -r 17:7578210-7578210 -i 'GT="alt"' \
    -f '[%SAMPLE\t%GT\t%FT\t%DP\t%AO\t%AF\t%QVAL\n]' results/tp53.vcf.gz
```

Needlestack calls the C allele in those three samples (`NA07357` has 18 of 41 reads, 44%, genotype `0/1`, `QVAL` 138 under `--p-adjust bh`; `NA12413` sets site `QUAL` 274). A PASS site can still have missing genotypes, so check each sample's `GT` and `FT`.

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

Use coordinate-sorted, indexed alignments and the indexed FASTA used for alignment. The contig names and lengths must match. Needlestack counts the events in the alignments without local haplotype assembly. See [read filtering, realignment and BAQ](USAGE.md#read-counts).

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

- `QVAL` measures evidence for an excess of ALT reads via the Phred-scaled upper-tail probability under the fitted background (`--p-adjust none`, default, cohort-size-invariant across `N`), or after per-site Benjamini–Hochberg correction (`--p-adjust bh`). The default calling threshold is `--min-qval 65` (consider `45–55` for small targeted panels and `60–80` for heterogeneous-depth WGS). [At inverted sites](USAGE.md#common-alleles), check `QVAL_INV` for excess **REF** reads.
- `FORMAT/AF` is the sample's ALT read fraction. `INFO/NS_CALL_FRAC` is the fraction of covered samples called for the tested allele. Neither estimates population allele frequency.
- Genotypes (`0/1` vs `1/1`, or `0/1` vs `0/0` at inverted sites) use a binomial log-likelihood comparison between heterozygous (`0.5`) and homozygous (`1 - clamp(ERR, 1e-3, 0.05)`) models (`--legacy-gt` restores the 75% allele-fraction cutoff).
- QUAL ranks evidence. Interpreting a score of 80 as a probability of 10⁻⁸ that ALT is absent would overstate what the model can tell you. See [what QUAL measures](benchmarks/README.md#what-qual-measures).

### Fit diagnostics

Check `INFO/FIT` and `INFO/WARN` even on PASS sites. The default `--solver compat` keeps the v1 numerical estimates, clamps strictly overdispersed boundary fits (`S_{1/sigma} < 0` at both `0.001` and `10`) cleanly to `max_sigma = 10` (`DISP_RES=0`), and reports when the fit looks unreliable. In particular, if `SIG=0.001` and `WARN` contains `DISPERSION_RESIDUAL`, the model may underestimate variability and give a high score to sequencing noise.

Use the experimental `--solver profile` for a sensitivity analysis. It can withhold real variants when alternative fits disagree. In the [TP53 comparison](benchmarks/README.md#tp53-cross-check) (`v1.1` / pre-`v2.0.0` baseline at `QVAL >= 50`), it detected 39 of 43 panel-supported carriers, compared with 42 for `compat` (and 41 with `--solver profile --extra-robust`). See the [warning and filter reference](USAGE.md#fit-diagnostics) and [biological validation summary](benchmarks/validation/README.md) before interpreting differences.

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

**Before comparing call counts**, check BED endpoints, high-depth samples, indel depths, paired classifications, scoring defaults (`--p-adjust none`, `--min-qval 65`, `--extra-robust`, `SOR` `4`/`10`, binomial LLR genotype dosage) and filters. For example, BED `17 100 200` selects positions 101 through 200 in v2. The v1.1 BED splitter requested 100 through 199. The old 50,000-read cap is gone, and indel depth now counts informative junctions. Replace filters on the old `INFO/AF` with `INFO/NS_CALL_FRAC` if you meant the fraction of samples called.

See the [full option mapping and result changes](USAGE.md#moving-from-v1), [changelog](CHANGELOG.md) and [v1.1 reproduction notes](LEGACY.md). Use `--legacy-model` for one-flag reproduction of the v1.1 statistical defaults (`--solver legacy`, `--p-adjust bh`, `--min-qval 50`, `--no-extra-robust`, `--extra-min 0.1`, `--legacy-gt`, permissive strand limits); `--solver legacy` alone changes only the fitting routine.

## Citation and support

Delhomme TM et al. [Needlestack: an ultra-sensitive variant caller for multi-sample next generation sequencing data](https://doi.org/10.1093/nargab/lqaa021). *NAR Genomics and Bioinformatics* 2(2), lqaa021 (2020). The robust estimator derives from [Aeberhard, Cantoni and Heritier](https://doi.org/10.1111/biom.12212).

Studies using the original caller include analyses of [circulating tumour DNA in small-cell lung cancer](https://doi.org/10.1016/j.ebiom.2016.06.032), [KRAS mutations in plasma from a pancreatic cancer case-control study](https://doi.org/10.18632/oncotarget.12386) and [urinary TERT promoter mutations in urothelial cancer](https://doi.org/10.1016/j.ebiom.2019.05.004).

The original work received support from the US National Cancer Institute (R21CA175979) and the French Institut national du cancer (TABAC 17-022). See [contributors](AUTHORS.txt) and the [GPL license](LICENSE.txt).

For help, [open an issue](https://github.com/IARCbioinfo/needlestack/issues) with `needlestack --version`, the command, the error message and a minimal example without patient identifiers. Maintainers can follow the [release checklist](RELEASING.md).
