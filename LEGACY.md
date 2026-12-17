# Reproducing Needlestack v1.1

For a new analysis, start with the [v2 example](README.md#try-it-on-tp53). To compare old and new results, read the [migration guide](USAGE.md#moving-from-v1), particularly the changes to BED coordinates, indel counts, depth limits and pair classification.

## Where to find the original workflow

Use the [v1.1 tag](https://github.com/IARCbioinfo/needlestack/tree/v1.1) for the historical Nextflow configuration, scripts and [complete original README](https://github.com/IARCbioinfo/needlestack/blob/v1.1/README.md). It includes the original regression and alignment plots, Bioconductor dependencies, option tables, contributor credits and references. The peer-reviewed [paper and supplement](https://doi.org/10.1093/nargab/lqaa021) supersede the preprint linked there.

The old `needlestack.nf` uses DSL1. Use a compatible Nextflow installation, such as 22.10.x, and the same tool versions as the original analysis. Launch the **tagged project** so that the script and its configuration come from the same revision. The v2 checkout runs DSL2 by default.

```sh
nextflow run IARCbioinfo/needlestack -r v1.1 -with-docker \
    --ref reference.fa --input_bams cohort --bed panel.bed \
    --output_folder results --output_vcf calls.vcf
```

This historical command depends on the availability of the v1.1 image and compatible software. Pass a filename alone to `--output_vcf` and put the directory in `--output_folder`. Check the original region list if a call near a BED boundary differs. In the [v1.1 source](https://github.com/IARCbioinfo/needlestack/blob/v1.1/needlestack.nf#L47-L49), `max_prop_extra_rob` defaults to 0.5.

### Running v1.1 on modern Linux (`R 4.x`, newer `samtools`)

Unmodified `v1.1` hits two upstream incompatibilities on modern Linux distributions:

1. `bin/bed_cut.r` (line 22) calls `pipe('cat /dev/stdin')`, which receives `/dev/null` under `R 4.x` `R_popen` when stdin is redirected and aborts before splitting intervals. Replacing `pipe('cat /dev/stdin')` with `file('stdin')` restores identical BED splitting.
2. `needlestack.nf` (line 498) passes `--max-idepth 1000000` to `samtools mpileup`. Modern `samtools` releases removed that long option (`samtools 1.21` entered a non-terminating option-parsing loop in our Linux test, whereas `samtools 1.25` rejects `--max-idepth` immediately). Removing `--max-idepth 1000000` while retaining `-d ${params.max_DP}` leaves read counts unchanged.

## What remains in this checkout

The [R scripts](bin/) still support the [comparisons](benchmarks/README.md#run-locally) and the [regression plot](examples/plot.R). The old workflow and shell launcher retain their original options.

To compare results using the same v2 counts, choose the option that matches your question.

| What do you want to compare? | Option |
|---|---|
| All v1.1 statistical defaults | `--legacy-model` restores the historical fit, per-allele BH adjustment, threshold of 50, no carrier exclusion, `--extra-min 0.1`, the 75% genotype cutoff and permissive strand limits (100 for SOR or RVSB, 1,000 for FS). |
| Only the fitting routine | `--solver legacy` keeps v2 scoring, filtering and genotype settings. |
| Only the genotype rule | `--legacy-gt` restores the 75% cutoff in `call`. |

Explicit non-solver options override `--legacy-model` regardless of argument order. You cannot combine it with `--solver`. All three options retain v2 BED coordinates, indel junction counts, contig lookup and pair classification. Use the tagged workflow if any of these differences matter for reproduction.

The [archived build files](legacy/) preserve the earlier [Nextflow configuration](legacy/nextflow.config), [Docker recipes](legacy/docker/), [alternative Dockerfile](legacy/bin/Dockerfile), [Singularity definition](legacy/Singularity) and [Vagrantfile](legacy/Vagrantfile). These files refer to old operating systems, external installers and v1 dependencies. They are historical records. Use the [native image](USAGE.md#containers) for v2.
