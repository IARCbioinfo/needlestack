# Multi-Cohort Biological Validation (`v1.1` vs `v2.0.0`)

This directory contains the reproducible multi-sample biological validation suite comparing historical Needlestack `v1.1` (Nextflow DSL1 + `samtools mpileup` + `mpileup2readcounts` + R `glmrob.nb`) against native C++17 Needlestack `v2.0.0` (`codex/native-cli`) across public human sequencing cohorts (`N >= 30` distinct human donors per run).

The initial four-cohort protocol (`137` completed runs at pre-release commit `553c3f3`, plus empirical follow-up sweeps across `N = 15..1,000`) locked cohort definitions, truth sets, and callable intervals in [`manifests/PREDEFINED_PROTOCOL.md`](manifests/PREDEFINED_PROTOCOL.md) (SHA-256 [`manifests/PREDEFINED_PROTOCOL.sha256`](manifests/PREDEFINED_PROTOCOL.sha256): `987935c1ae6e72a1f1bf5972a05916861062120fa464f3174b1fb0ddfd6da2a5`). For the expanded R2 benchmark suite addressing indels/MNVs, matched-protocol controls, FFPE damage (`Cohort 4`), and UMI vs non-UMI `N >= 125` scaling (`Cohort 3C`), see [`EXPANDED_BENCHMARK_DESIGN.md`](EXPANDED_BENCHMARK_DESIGN.md).

## Directory Layout

- `manifests/PREDEFINED_PROTOCOL.md` and `manifests/PREDEFINED_PROTOCOL.sha256`: Pre-registered cohort design, truth criteria, and relative SHA-256 checksum (`sha256sum -c` portable).
- `manifests/cohort1_50_1000g.tsv`: 50 unrelated 1000 Genomes EUR donors (`NA12878` / `HG001` plus 49 unrelated EUR background samples) with verified Phase 3 GRCh38 exome CRAMs and NYGC 30x WGS CRAMs.
- `manifests/prjeb45628_all.tsv` and `manifests/prjeb110902_deduped.tsv`: Plasma cfDNA donors sequenced on the Roche AVENIO ctDNA Expanded panel (`PRJEB45628` `PosDeduped`/`Deduped`, plus `47` `PRJEB110902` `Deduped` donors for `Cohort 3C`).
- `manifests/cohort3_seqc2_samples.tsv` and `manifests/cohort3_sampleb_germline_hg38.tsv`: Pinned `PRJNA677999` SRA accessions (`SRR13209642`, `SRR13209596`, `SRR13209610`), nominal (`0.04` for `Ep`, `0.20` for `Df`) and empirical (`0.0500` for `Ep`, `0.2346` for `Df`) Sample A dilution ratios, and the fixed `29` `SampleB` germline alleles excluded from somatic spike-in recall (`leaving 72 somatic spike-in truth variants`).
- `manifests/cohort3_avenio_shared_hg38.bed`: 285 shared GRCh38 capture intervals (`94,801 bp`) intersecting `PRJEB45628` coverage and the FDA/SEQC2 `LBx_ROC_hg38.bed` panel.
- `manifests/cohort4_ffpe_srp162370.tsv`: 8 `SRP162370` SEQC2 `HCC1395 / HCC1395BL` FFPE WES BAMs across `1h, 2h, 6h, 24h` formalin fixation.
- `stage.py` (Python 3.10+): Downloads public truth sets, regionally slices GRCh38 exome/WGS/FFPE alignments, and stages SEQC2 liquid-biopsy BAMs (`--suite release` or `--suite baseline`).
- `run.py` (Python 3.10+): Normalizes truth VCFs (`bcftools norm -f <GRCh38> -m -any`) and executes either `--suite release` (`75` `v2.0.0` re-validation and R2 tasks in `runs_v2_0_0/`) or `--suite baseline` (`137` pre-release `553c3f3` vs `v1.1` tasks in `runs/`). Every `metrics.json` records executable SHA-256, command line, and input manifest digest (`provenance_key`) and invalidates cached outputs automatically if any input or binary changes.
- `evaluate.py` (Python 3.10+): Computes exact representation-normalized (`bcftools norm` + left/right trim preserving `pos >= 1` and full reference span inside callable BED) sensitivity, precision, `FP/Mb`, 100-kb block-bootstrap 95% CIs, separate 1-to-1 diagnostic counts of nearby (`<= 5 bp`) unmatched indels, two-directional genotype dosage errors (`het_called_hom` and `hom_called_het`), fixed-denominator germline leakage, and diagnostic warning enrichments.
- `plot.py` (Python 3.10+): Generates standalone vector figures (`results/fig1_*.svg` through `results/fig4_*.svg`) from `results/validation_summary.json`.
- `EXPANDED_BENCHMARK_DESIGN.md`: Specification for the expanded R2 benchmark suite (`Cohort 3C` UMI vs non-UMI `N=78`, `N=124` single-spike, and `N=125` scaling; `Cohort 4` `SRP162370` FFPE time-course; and `v2.1.0` testbed extensions).
- `results/`: Compact TSV summary tables, `validation_summary.json` (preserving the `553c3f3` vs `v1.1` baseline), `v2_0_0_validation_summary.json` (`v2.0.0` Osiris re-validation), `expanded_cohort_results.json` (`Cohort 3C` & `Cohort 4`), and vector SVG figures. Raw BAMs and multi-sample VCFs are intentionally excluded from version control.

## Public Datasets and Provenance

All alignments and truth sets use GRCh38 (`Homo_sapiens_assembly38.fasta` / `GRCh38_full_analysis_set_plus_decoy_hla.fa`). No BAMs are duplicated to simulate cohort size, and technical replicates are excluded from background regression fits.

| Cohort | Design (`N` Distinct Donors) | Callable Evaluation Space | Truth Set and Provenance |
|---|---|---|---|
| **Cohort 1** (Germline SNVs & indels) | `N = 50` unrelated 1000G EUR exomes (`NA12878` + 49 EUR donors; Phase 3 GRCh38 BWA-MEM exome CRAMs; sub-cohorts `N = 15, 30, 50`) | `13,931` exons `±50 bp` (`4,314,578 bp`); `4,062,099 bp` inside GIAB `HG001` v4.2.1 high-confidence BED | 1. **GIAB NIST v4.2.1 `HG001`** (`3,555` SNVs + `244` full-span indels = `3,799` variants in release; `249` anchor-inside indels = `3,804` in baseline).<br>2. **1000G NYGC 30x WGS** (`PRJEB31736`, high-confidence genotypes across all `50` donors; `166,586` full-span true carrier genotypes). |
| **Cohort 2A** (Matched WES somatic & pairing stress tests) | `N = 30` WES BAMs: SEQC2 `HCC1395` (`SRR7890883`, `T1`) + `HCC1395BL` (`SRR7890878`, `N1`) + `28` unrelated 1000G EUR exomes (`T2 = SRR7890882` added in shared-normal test; `15x` subsampled `N1` in low-power test) | `core2000` exons intersected with SEQC2 v1.2.1 HC BED (`790,715 bp`) | **FDA/SEQC2 `HCC1395/HCC1395BL` v1.2.1** consensus somatic truth (`151` sSNVs + `23` full-span sINDELs = `174` in release; `28` anchor-inside = `179` in baseline) and orthogonal `HCC1395BL` germline truth (`1,441` fixed sites confirmed across `N1` + `N2` at `QUAL >= 100`, `DP >= 25`; baseline previously counted `242` emitted sites). |
| **Cohort 2B** (200x WGS somatic purity dilutions `0%` to `100%`) | `N = 30` WGS BAMs per dilution: SEQC2 `SPP` `200x` mixture (`0%, 5%, 10%, 20%, 50%, 100%` tumour in `HCC1395BL`: `SRR7890942`, `SRR7890934`, `SRR7890930`, `SRR7890909`, `SRR7890913`, `SRR7890938`) + independent `HCC1395BL` normal (`SRR7890851`) + `28` unrelated NYGC 30x WGS donors | `55` merged regions (`3,234,335 bp`) spanning targeted and control WGS windows intersected with SEQC2 HC BED | **FDA/SEQC2 v1.2.1** somatic truth (`90` sSNVs + `40` full-span difficult sINDELs = `130` variants in release; `42` anchor-inside = `132` in baseline); `0%` mixture (`SPP_GT_0-1` pure `HCC1395BL`) evaluates baseline somatic false-positive burden. |
| **Cohort 3A** (Ultra-deep cfDNA liquid biopsy, `~3,000x-8,000x`) | `N = 38` (and scaling `N = 15..78`) position-deduplicated Roche AVENIO ctDNA BAMs per run: `36` independent clinical plasma cfDNA donors (`PRJEB45628`) + FDA/SEQC2 negative control `SampleBf` (`0%`, `SRR13209642`) + one SEQC2 spike-in (`SampleEp` `SRR13209596`, `4%` Sample A nominal / `0.0500x` empirical VAF ratio, `0.1%-0.5%` VAF; or `SampleDf` `SRR13209610`, `20%` Sample A nominal / `0.2346x` empirical VAF ratio, `0.4%-2.5%` VAF) | `285` shared AVENIO capture intervals (`94,801 bp`); `CTR_hg38` (`72` non-`SampleB` somatic spike-in truth variants after excluding the `29` pinned `SampleB` germline sites); `KnownNegatives_hg38` (`20,602 bp` verified wild-type in `SampleB`) | **FDA/SEQC2 Liquid Biopsy (`PRJNA677999`, Deveson et al., *Nat. Biotechnol.* 2021)** `KnownPositives_hg38.vcf.gz` (`101` alleles in `CTR_hg38 n shared_bed`, minus `29` verified `SampleB` germline variants in `cohort3_sampleb_germline_hg38.tsv` = `72` somatic spike-in alleles) and `KnownNegatives_hg38.bed.gz` in `SampleBf`. |
| **Cohort 3B** (Extreme-depth raw cfDNA, `>30,000x-57,425x`) | `N = 30` pre-deduplication `PRJEB45628` AVENIO BAMs across `80` deep exons (`29,989 bp`, peak single-sample usable depth `57,425x`) | `80` AVENIO intervals (`29,989 bp`) | Concordance and runtime between historical `v1.1` (`--max_DP 50000`), `v2 --max-depth 50000`, and uncapped `v2 --max-depth 0`. |
| **Cohort 3C** (Matched UMI `Deduped` vs `PosDeduped` & `N = 124/125` scaling) | `N = 78` matched `PRJEB45628` `Deduped` (UMI) vs `PosDeduped` donors (`76` clinical + `SampleBf` + `Ep` or `Df`), `N = 124` single-spike UMI runs (`+ 47` `PRJEB110902` `Deduped`), and `126`-BAM (`N = 125`) combined `Ep+Df` scaling run | Same `285` shared AVENIO intervals (`94,801 bp`), `72` somatic spike-in variants, and `20,602 bp` `KnownNegatives_hg38` | Same FDA/SEQC2 `PRJNA677999` truth set; `N = 124` single-spike runs measure true singleton recall while the `126`-BAM `Ep+Df` run measures large-cohort scaling. |
| **Cohort 4** (`SRP162370` FFPE WES time-course `1h, 2h, 6h, 24h`) | `N = 30` WES BAMs per run: SEQC2 `HCC1395` FFPE tumour (`1h, 2h, 6h, 24h` formalin fixation) paired with matched FFPE or fresh-frozen `HCC1395BL` normal + `28` unpaired 1000G EUR exomes | Same `core2000` SEQC2 HC BED (`790,715 bp`) as `Cohort 2A` | Same FDA/SEQC2 `HCC1395/HCC1395BL` v1.2.1 somatic (`179`) and independent `HCC1395BL` germline (`242`) truth sets across fixation times. |

## Protocol Deviations and Evaluation Qualifications

`manifests/PREDEFINED_PROTOCOL.md` is preserved unchanged as locked before baseline execution (`sha256sum -c PREDEFINED_PROTOCOL.sha256`). Four concrete implementation details and scope qualifications govern interpretation of the baseline (`validation_summary.json`) and release (`v2_0_0_validation_summary.json`, `expanded_cohort_results.json`) metrics:

| Area | Pre-registered protocol (`PREDEFINED_PROTOCOL.md`) | Executed implementation and release fix |
|---|---|---|
| **Cohort 2B WGS intervals** | ~`2.5 Mb` stratified design (`somatic-harboring` plus `mutation-free` windows) | `stage.py` merges adjacent/overlapping targeted and control windows before intersecting with SEQC2 v1.2.1 HC BED, yielding `55` merged intervals (`3,234,335 bp`, `90` sSNVs + `42` sINDELs) plus the full `0%` pure-normal control run (`SPP_GT_0-1`). |
| **Cohorts 2A & 4 WES enrichment** | `core2000` exons intersected with SEQC2 HC BED (`790,715 bp`) | `core2000` enriches for `HCC1395` somatic-mutation-bearing exons to bound recall CIs (`179` truth variants). Precision (`TP / (TP + FP)`) reflects that enriched prior and does not generalize to unselected whole-exome scans; compare specificity via `FP/Mb` and `0%` normal controls. |
| **Unrelated control pairing (`Cohorts 2A, 2B, 4`)** | `1` biological T-N pair plus `28` unrelated background donors | Historical `v1.1` required a complete pairs table, so `--suite baseline` grouped the `28` unrelated controls into `14` artificial pairs (`validation_summary.json`). Because pairing unrelated donors suppresses `POSSIBLE_CONTAMINATION_FROM_*` flags when a single background donor shares a tumour allele, `--suite release` leaves all `28` background controls unpaired (`c2a_std_v200_artpairs` isolates the pairing effect explicitly). |
| **Cohort 3A/3C `72` vs `73` truth count & `N=124` vs `126`-BAM** | Non-`SampleB` `KnownPositives` in `CTR_hg38 n shared_bed`; single spike-in per model fit | Among `101` `KnownPositives` in `CTR_hg38 n shared_bed`, `29` are `SampleB` germline variants (`AF = 46.5%-100%` in `SampleBf`). `chr13:32338918:A>G` (`99.96%` ALT across all `38` `Cohort 3A` samples) had `< 3` REF reads at `N=38` (skipped by `q0`, leaving `101 - 28 = 73` in baseline) vs a `0/1` carrier at `N=78` (`101 - 29 = 72`). Pinning all `29` `SampleB` germline sites in `cohort3_sampleb_germline_hg38.tsv` fixes the somatic truth denominator at `72`. In `Cohort 3C`, separate `N = 124` single-spike (`Ep` or `Df`) runs evaluate singleton sensitivity, while the `126`-BAM `Ep+Df` run is reported strictly as a scaling benchmark. |
| **Indel matching & germline leakage denominators** | Exact normalized `(chrom, pos, ref, alt)` primary endpoint; fixed independent germline truth set | `--suite release` uses strict exact normalized allele matching (preserving `pos == 1` anchor bases and requiring full `[pos0, pos0 + len(ref))` span inside the evaluation BED) for all primary metrics and VAF strata, reporting 1-to-1 `<= 5 bp` nearby unmatched indels strictly separately (`0` across all release runs), and evaluates germline leakage over the complete fixed `1,441`-site `HCC1395BL` truth VCF including unemitted sites (`NA` in `Cohort 2B` where no orthogonal WGS germline truth VCF is staged). |

## Software Versions and Historical `v1.1` Compatibility Shims

Validation runs were executed on IARC Osiris HPC (`Ubuntu 24.04.3 LTS`, `x86_64`, `GCC 13.3.0`) with the following toolchain:

- **Needlestack v2.0.0 candidate**: branch `codex/native-cli`, commit `553c3f38402c869aa1cdc9ccb9a7ab0f5fa1576b` (compiled with `-O3 -DNDEBUG`, linked against `HTSlib 1.21`).
- **Needlestack v1.1**: git tag `v1.1` (`9d8d7b888b7d7d959680cb46c2d0a911d3d696fe`), `Nextflow 22.10.8` (`NXF_VER=22.10.8`, DSL1), `mpileup2readcounts` commit `019f7d8`, `R 4.6.0`, `samtools 1.21`.
- **Alignment and normalization tools**: `samtools 1.21`, `bcftools 1.21`, `bedtools 2.31.1`, `bwa 0.7.18-r1243-dirty`.

Unmodified `v1.1` hits two upstream incompatibilities on our Linux validation host (`R 4.6` and `samtools 1.21`):

1. `bin/bed_cut.r` (line 22) opens `pipe('cat /dev/stdin')`, which reads empty input under `R 4.x` `R_popen` when standard input is redirected (`stdin -> /dev/null`). Replacing `pipe('cat /dev/stdin')` with `file('stdin')` in the isolated `v1.1` test copy restores identical BED splitting.
2. `needlestack.nf` (line 498) passes `--max-idepth 1000000` to `samtools mpileup`. Modern `samtools` releases removed that long option (`samtools 1.21` entered a non-terminating option-parsing loop at 100% CPU in our Linux test, whereas `samtools 1.25` rejects `--max-idepth` immediately). Removing `--max-idepth 1000000` from the isolated `v1.1` workflow copy leaves `-d ${params.max_DP}` intact and changes zero read counts.

Because `v1.1` (`bin/bed_cut.r`) treats BED coordinates as 1-based closed `[start, end]` rather than standard 0-based half-open `[start, end)` (`#199`), every cohort includes both an out-of-the-box `v1_default` run (passing the standard BED unmodified) and a coordinate-matched `v1_matched` run (`start + 1` in the `v1.1` BED input so both callers query identical 1-based genomic spans).

## Reproduction Commands

Requires **Python 3.10+**, `samtools`, `bcftools`, and `bedtools` (`bwa`, `Nextflow 22.10.x`, `R`, and compiled `mpileup2readcounts` are also needed when staging from raw FASTQs or running `--suite baseline` against `v1.1`).

```bash
# 0. Verify locked protocol checksum and run offline end-to-end mini-fixture self-tests
(cd benchmarks/validation/manifests && sha256sum -c PREDEFINED_PROTOCOL.sha256)
python3 -B benchmarks/validation/stage.py --self-test
python3 -B benchmarks/validation/run.py --self-test
python3 -B benchmarks/validation/evaluate.py --self-test

# 1. Stage public GRCh38 truth sets and regionally sliced BAMs into <WORK_DIR>
python3 -B benchmarks/validation/stage.py \
  --suite release \
  --work-dir "/scratch/$USER/needlestack_val" \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --threads 16

# 2A. Execute the 75-task v2.0.0 release validation + R2 (Cohorts 3C & 4) suite
python3 -B benchmarks/validation/run.py \
  --suite release \
  --stage 1 \
  --work-dir "/scratch/$USER/needlestack_val" \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack ./build/needlestack \
  --threads 32

# 3A. Recompute v2_0_0_validation_summary.json and expanded_cohort_results.json
python3 -B benchmarks/validation/evaluate.py \
  --suite release \
  --work-dir "/scratch/$USER/needlestack_val" \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack ./build/needlestack \
  --out-dir benchmarks/validation/results

# 2B/3B. (Optional) Reproduce the 137-task historical 553c3f3 vs v1.1 baseline suite
python3 -B benchmarks/validation/run.py \
  --suite baseline \
  --work-dir "/scratch/$USER/needlestack_val" \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack /path/to/needlestack-553c3f3 \
  --v1-dir /path/to/needlestack-v1.1 \
  --converter /path/to/mpileup2readcounts \
  --threads 32
python3 -B benchmarks/validation/evaluate.py \
  --suite baseline \
  --work-dir "/scratch/$USER/needlestack_val" \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --out-dir /tmp/baseline_results
```

To regenerate the TSV summary tables and SVG figures offline from the committed `results/validation_summary.json` without re-downloading BAMs:

```bash
python3 benchmarks/validation/evaluate.py \
  --from-json benchmarks/validation/results/validation_summary.json \
  --out-dir benchmarks/validation/results
python3 benchmarks/validation/plot.py \
  --summary benchmarks/validation/results/validation_summary.json \
  --out-dir benchmarks/validation/results
```

## Summary of Key Results (`553c3f3` Pre-`v2.0.0` Baseline vs `v1.1`)

Full numerical outputs for the pre-change `553c3f3` vs `v1.1` baseline (`--p-adjust bh`, `--min-qval 50`, `--no-extra-robust` default, `SOR 100`) are stored in [`results/validation_summary.json`](results/validation_summary.json), [`results/summary_cohort1_germline.tsv`](results/summary_cohort1_germline.tsv), [`results/summary_cohort2_somatic.tsv`](results/summary_cohort2_somatic.tsv), [`results/summary_cohort3_cfdna.tsv`](results/summary_cohort3_cfdna.tsv), and [`results/summary_runtime.tsv`](results/summary_runtime.tsv), with figures in [`results/fig1_germline_stratified.svg`](results/fig1_germline_stratified.svg), [`results/fig2_somatic_and_dilutions.svg`](results/fig2_somatic_and_dilutions.svg), [`results/fig3_cfdna_ultradeep_and_warnings.svg`](results/fig3_cfdna_ultradeep_and_warnings.svg), and [`results/fig4_runtime_and_memory.svg`](results/fig4_runtime_and_memory.svg).

| Benchmark Arm | `v1.1` Matched | `v2.0` `--solver compat` | `v2.0` `--solver profile` | `v2.0` `compat --extra-robust` | 32-Thread Speedup (`v2 compat` vs `v1.1`) |
|---|---|---|---|---|---|
| **Cohort 1 GIAB `HG001`** (`3,555` SNV / `249` indel, `4.06 Mb`) | `14.99%` SNV, `6.83%` indel (`9.85 FP/Mb`, `100%` dosage) | `15.02%` SNV, `7.23%` indel (`9.85 FP/Mb`, `100%` dosage) | `10.24%` SNV, `6.02%` indel (`5.42 FP/Mb`, `100%` dosage) | `27.43%` SNV, `12.45%` indel (`10.59 FP/Mb`, `99.8%` dosage) | **`4.01x`** (`904.5s` vs `3,626.0s`, `365 MB` RSS) |
| **Cohort 1 NYGC 50-Donor Singletons** (`n = 3,505` carriers) | `52.84%` recall (`99.68%` dosage) | `52.87%` recall (`99.68%` dosage) | `52.10%` recall (`99.67%` dosage) | `52.95%` recall (`99.68%` dosage) | Same run as above |
| **Cohort 2A Matched WES** (`179` somatic, `242` germline, `0.79 Mb`) | `63.13%` (`113/179`), `1` FP (`1.26/Mb`), `0` GL leak, `237` `#197` flips | `63.13%` (`113/179`), `1` FP (`1.26/Mb`), `0` GL leak, `12` high-ERR `0/0` | `58.10%` (`104/179`), `1` FP (`1.26/Mb`), `0` GL leak | `63.13%` (`113/179`), `1` FP (`1.26/Mb`), `0` GL leak | **`2.27x`** (`277.5s` vs `630.6s`, `213 MB` RSS) |
| **Cohort 2B `200x` WGS Dilutions** (`5% / 20% / 100%` purity, `132` somatic) | `18.18% / 65.15% / 83.33%` (`17.6 / 13.3 / 17.6 FP/Mb`) | `18.94% / 65.15% / 83.33%` (`17.0 / 13.0 / 17.6 FP/Mb`) | `17.42% / 65.91% / 72.73%` (`12.7 / 9.6 / 10.8 FP/Mb`) | n/a (somatic pair) | **`2.58x`** (`253.4s` vs `655.0s`, `211 MB` RSS) |
| **Cohort 3A cfDNA `Sample Ep`** (`0.1%–0.5%` VAF, `73` truth) | `17.81%` (`13/73`), `19` `Bf` FP | `17.81%` (`13/73`), `19` `Bf` FP | `17.81%` (`13/73`), `19` `Bf` FP (`-26%` donor bg) | `30.14%` (`22/73`), `19` `Bf` FP | **`5.75x`** (`334.6s` vs `1,923.9s`, `204 MB` RSS) |
| **Cohort 3A cfDNA `Sample Df`** (`0.4%–2.5%` VAF, `73` truth) | `2.74%` (`2/73`, raw mixed `@SQ` silent drop); `72.60%` (`53/73`, harm. `@SQ`) | `72.60%` (`53/73`), `19` `Bf` FP (raw & harm. `@SQ` identical) | `72.60%` (`53/73`), `19` `Bf` FP (`-22%` donor bg) | `83.56%` (`61/73`), `19` `Bf` FP | **`6.37x`** (`320.3s` vs `2,040.4s`, `211 MB` RSS) |
| **Cohort 3B Raw cfDNA** (`>50,000x`, `30` donors) | `1,275` sites, `1,608` calls (`max DP = 46,558`) | `1,271` sites, `1,605` calls (`max DP = 57,425` at `-d 0`; `50,000` at `-d 50000`) | n/a | n/a | **`2.64x`** (`528.8s` uncapped `-d 0` vs `1,398.2s` capped `v1.1`) |

## Known Limitations & Empirical Follow-up Findings Driving `v2.0.0`

1. **Known cohort limitations**:
   - `Cohort 3A` covers `94,801 bp` (`20,602 bp` `KnownNegatives` in `SampleBf`), containing only `1` rare somatic indel (`51` rare SNVs + `1` indel among `52` non-polymorphic spike-ins) and `1` synthetic dilution background (`SampleEfIS` / `Extended_Indels` has `0` variants in `cohort3_avenio_shared_hg38.bed`).
   - `Cohorts 2A` and `2B` evaluate a single cell line (`HCC1395`), and `Cohort 2B` mixes `200×` tumour/dilution WGS against `30×` NYGC controls (`94.7%`, `54/57`, of `100%` purity FPs occurred at `SIG = 0.001`).
   - Real cohort sizes were `N = 30..50` (later expanded to `N = 78` `PosDeduped` cfDNA donors). See [`EXPANDED_BENCHMARK_DESIGN.md`](EXPANDED_BENCHMARK_DESIGN.md) for `Cohorts 3C` and `4`.
2. **BQ/BAQ/MAPQ sweep (`Cohort 3A`, `N = 38`)**: `83.4%` of `Q >= 13` non-overlapping `SampleBf` FP reads already have `Phred Q >= 30` (median `Q36`). With `--extra-robust` + KKT fix + `SOR <= 4,10`, `BAQ + -Q 25..33` matches hand-tuned `VarDictJava`'s `Rare52` recall (`23–24/52 = 44.2%–46.2%` at `Bf FP <= 19`) and cuts clinical donor low-VAF background calls in `KnownNegatives` by `38%–44%` vs `-B` (`0.28–0.31` vs `0.50` calls/donor at `QVAL >= 50`), while `-B` saves `~3.3×` runtime (`70.1s` vs `232.9s` at `-Q 25`).
3. **Cohort-size scaling (`N = 15..1,000`) & per-site BH pathologies**:
   - At `N = 15`, `--extra-robust` hurts recall (`14.75% -> 12.86%` on GIAB `core2000`; drops `Poly21` to `5.2–5.8/21` on cfDNA) because removing `10%–50%` of samples leaves too few controls (`--no-extra-robust` recommended for `N < 25`).
   - Across `N = 15..1,000` simulated `4,000×` cfDNA (`Q13`-like noise), `SIG = 0.001` floor collapse drops from `30.62%` (`N=15`) to `10.42%` (`N=1,000`), and `0.25%` VAF singleton sensitivity at matched `5 FP/15 kb` rises from `55.55%` (`N=38`) to `81.10%` (`N=1,000`) (`44.6% -> 51.2%` at constant per-sample `p`, vs `46.1% -> 38.45%` under fixed `QVAL >= 50` with per-site BH).
   - Three per-site BH pathologies (singleton `N * p` penalty across `N`, `Power::score` Holm rank distortion, and rank-16 SNP leakage `p * N / 16`) motivated switching `v2.0.0` to `--p-adjust none` (`--min-qval 65`, with `45..55` observations on the tested targeted panels and `60..80` on heterogeneous WGS).
4. **External caller forensic comparison (`Cohort 3A`, `N = 38`)**: Hand-tuned `VarDictJava` (`AO>=8, AF>=0.25%`, both strands) achieved `60.27%` (`44/73`) on `SampleEp` and `95.89%` (`70/73`) on `SampleDf` at `19` `Bf` FPs (`922.2 FP/Mb`; default `AF>=0.1%, AO>=3` gave `1,029` FPs = `49,946.6 FP/Mb`) but emitted `93.97` low-VAF calls/patient across the `94.8 kb` clinical panel (`2.97` in `20.6 kb` `KnownNegatives`, inflating `AO` via mate-overlap double-counting) vs Needlestack's `4.00` (`0.28` in `20.6 kb` with `BAQ + -Q 25 + SOR<=4,10`). Needlestack missed `3` `SampleEp` sites due to dual sparse-count NB self-masking (`SIG = 2.63..4.14`) plus rare germline `chr17:43070958` under `--extra-min 0.1` (resolved by `--extra-min 0`).
5. **`#130` Binomial LLR dosage & 2D + `4 MiB` cache**: Binomial LLR reduced `het_to_hom` errors on `18,586` NYGC 50-donor WES genotypes from `54 -> 9` (`43 -> 6` at `DP < 20`), and `4 MiB` `hts_set_cache_size` + 2D `(tile, sample)` counting cut `c1_core50` 32-thread runtime from `361.1s` to `85.1s` (`4.25×`) with bit-identical output.
6. **`v2.0.0` vs `v2.1.0` scope**: Empirical-Bayes dispersion/rate partial pooling (`#202`), leave-donor-out + carrier-mixture likelihood, fragment-quality/`BBQ`/`--model standard|umi|duplex`/single-cell extensions, `M x N` panel-wide FDR calibration, and multi-SNP donor contamination estimation remain strictly on the **`v2.1.0+`** roadmap.

## `v2.0.0` Osiris Re-Validation (`v2_0_0_validation_summary.json`)

All `75` `--suite release` tasks (`45` staged-cohort re-validation tasks across `Cohorts 1, 2A, 2B, 3A/3B, N=78` plus `30` R2 tasks across `Cohort 3C` and `Cohort 4`) were executed on IARC Osiris HPC with provenance-keyed cache validation (`binary_sha256`, exact command, manifest SHA-256), unpaired background donors in somatic cohorts, exact normalized allele matching, full reference-span BED checks, and fixed germline truth denominators:

| Cohort / Endpoint | `--legacy-model` / `--legacy-gt` Baseline | `v2.0.0` Defaults | Notes & Speedup / RSS |
|---|---|---|---|
| **Cohort 1 GIAB `HG001`** (`3,555` SNVs / `244` full-span indels = `3,799`, `4.06 Mb`) | `core2000` `--legacy-model`: `15.32%` (`446/2,911`: `15.73%` SNV, `8.99%` indel), `6` FPs (`6.81/Mb`, `98.67%` prec) | **`25.14%`** (`955/3,799`: `26.10%` SNV, `11.07%` indel), **`8.12 FP/Mb`** (`33` FPs), **`96.66%` prec**; `core2000`: **`25.90%`** (`754/2,911`), `2` FPs (`2.27/Mb`, `99.74%` prec) | `-t 1` vs `-t 32` 100% bit-identical (`2,421` records, `0` diffs); `c1_core50` `192.8s` vs `363.6s` (`1.88x`, `627 MiB` RSS); `c1_full` `598.1s` (`660 MiB` RSS). |
| **Cohort 1 NYGC Same-Carrier Dosage (`#130`)** (`39,182` shared detected carriers) | `--legacy-gt` (`75%` AF rule on same `v2.0.0` calls): **`97` `het_called_hom`**, **`62` `hom_called_het`** (`99.594%` conc; `DP < 20`: `69` `het->hom`, `7` `hom->het`, `94.46%` conc) | Binomial LLR: **`20` `het_called_hom` (`-79.4%`)**, **`99` `hom_called_het`** (`59` indel, `40` SNV; `99.696%` conc; `DP < 20`: **`15` `het->hom`, `12` `hom->het`, `98.03%` conc**) | Net dosage errors fall `25.2%` overall (`159 -> 119`) and `64.5%` at `DP < 20` (`76 -> 27`) on the exact same accepted carriers. |
| **Cohort 2A Matched WES** (`174` full-span somatic: `151` SNV + `23` indel; `1,441` fixed germline; `0.79 Mb`, `28` unpaired controls) | `63.79%` (`111/174`: `97` SNV, `14` indel), `1` FP (`1.26/Mb`), `99.11%` prec, `0/1,441` GL leak (`--legacy-model`) | **`59.77%`** (`104/174`: `90` SNV, `14` exact indel, `0` nearby), **`0` FPs (`0.00/Mb`)**, **`100.0%` prec**, **`0/1,441` GL leak** (`artpairs`: `104/174`, `0` FPs) | `133.5s` (`v2.0.0`) vs `251.1s` (`--legacy-model`, `1.88x`), `563 MiB` RSS. |
| **Cohort 2B `200x` WGS `100%` Purity** (`130` full-span somatic: `90` SNV + `40` indel, `3.234 Mb`, `28` unpaired controls) | `84.62%` (`110/130`), **`57` FPs (`17.62/Mb`)**, `65.87%` prec, GL leak `NA` (`--legacy-model`) | `--min-dp 30`: **`81.54%`** (`106/130`), **`3` FPs (`0.93/Mb`, `-19x`)**, **`97.25%` prec**; `--min-dp 20`: **`90.00%`** (`117/130`: `83` SNV, `34` indel), `5` FPs (`1.55/Mb`, `95.90%` prec), GL leak `NA` | Upper-bound dispersion fix shifts `median_sig` from `0.001` (`7,137/7,925` floor in `--legacy-model`) to `10.0` (`8,286/9,081` at `>= 9.9`, `478` floor at `--min-dp 30`, `425 MiB` RSS). |
| **Cohort 3A cfDNA (`N=38`, `72` somatic truth, `29` `SampleB` GL excluded)** | `--legacy-model`: `Ep` `13/72` (`18.06%`), `Df` `53/72` (`73.61%`), `19` `Bf` FPs (`922.2/Mb`), `4.81` bg/donor | `Ep` (`0.04` nom / `0.050x` emp): **`20/72` (`27.78%`)**, `bf_fp=12` (`-Q 13`) / **`9` (`436.9/Mb`, `-Q 25`)**, `2.47` bg/donor; `Df` (`0.20` nom / `0.235x` emp): **`61/72` (`84.72%`, `-Q 13`)** / **`59/72` (`81.94%`, `-Q 25`, `bf_fp=10`)** | `Ep` `258.4s` (`-Q 13`) / `269.9s` (`-Q 25`, `320 MiB` RSS); `c3b_raw` `-d 0` (`390.2s`) vs `-d 50000` (`411.2s`) both emitted `508` records (`683` PASS calls, `12` capped-DP line diffs). |
| **Cohort 3A `N=15..78` `annotate` Scaling (`-Q 25`, `72` truth)** | `--legacy-model` (`bh`, `Q>=50`): `17 -> 19 -> 14 -> 13 -> 14 / 72` (`23.6% -> 19.4%`), `bf_fp = 20..25` | `v2.0.0` (`none`, `Q>=65`): **`16 -> 21 -> 20 -> 27 -> 28 / 72` (`22.2% -> 38.9%`)**, `bf_fp = 6..12` | Sensitivity rises from `22.2%` (`N=15`) to `38.9%` (`N=78`) without BH's `N * p` singleton suppression (`PosDeduped` `Df` reaches `69/72 = 95.8%` at `N=78`). |

## Expanded Cohorts 3C & 4 (`expanded_cohort_results.json`)

1. **Cohort 3C: Matched UMI `Deduped` vs non-UMI `PosDeduped` (`N = 78`), Single-Spike `N = 124`, and `126`-BAM (`N = 125`) Scaling**:
   - On the exact same `76` `PRJEB45628` donors (`+ SampleBf + Ep` or `Df`, `N = 78`), UMI `Deduped` cut median `ERR` **`30-50x`** (`0.000221 -> 4.3e-6` at `-Q 13`), lifting `SampleEp` recall from `28/72` (`38.89%`, `PosDeduped`) to **`43/72` (`59.72%`)** at `-Q 13` and **`39/72` (`54.17%`)** at `-Q 25` (`SampleDf`: `65/72` and `64/72`). Because `median_sig` collapses to `0.001` (`3,561/5,570` sites at `-Q 13`) on ultra-low `~4.5e-6` error floors, `-Q 25` reduced `SampleBf` FPs **`4.3x`** (`281 -> 65` on `Ep`; `269 -> 59` on `Df`), though `65` FPs in `20.6 kb` (`3,155 FP/Mb`) still reflects `SIG = 0.001` floor collapse (`#202`).
   - In **separate single-spike `N = 124` UMI runs** (`76 PRJEB45628 Deduped + 47 PRJEB110902 Deduped + SampleBf + SampleEp` or `+ SampleDf`, avoiding `Ep+Df` doubleton sharing), `SampleEp` achieved **`36/72` (`50.00%`, `bf_fp = 296`)** at `-Q 13` and **`33/72` (`45.83%`, `bf_fp = 61`, `-4.85x` FPs)** at `-Q 25`, while `SampleDf` achieved **`60/72` (`83.33%`)** at both `-Q 13` (`bf_fp = 285`) and `-Q 25` (`bf_fp = 60`, `-4.75x` FPs) in `29.1-35.6 min` and **`759-795 MiB` RSS**. Cross-study batch differences remained evident (`PRJEB45628` `20.9-21.7` vs `PRJEB110902` `48.8-54.1` low-VAF calls/donor). The `126`-BAM (`N = 125`) combined `Ep+Df` scaling run completed in `32.1-34.1 min` and **`750-754 MiB` RSS**.
2. **Cohort 4: `SRP162370` SEQC2 `HCC1395 / HCC1395BL` FFPE WES (`1h, 2h, 6h, 24h` Fixation, `N = 30`, Unpaired Controls)**:
   - On `24h` formalin-fixed T+N WES (`174` full-span somatic truth, `1,441` fixed germline truth), `--legacy-model` emitted `13` FPs (`16.44 FP/Mb`, `81.16%` precision, `56/174` TP; `9/13 = 69.2%` `C>T`/`G>A` deamination). `v2.0.0` defaults (`BAQ + -Q 13 + SOR 4/10`) cut FPs **`2.6x`** (`5` FPs, `6.32 FP/Mb`, `91.80%` precision, `56/174` TP), and `v2.0.0 -Q 25` cut FPs **`4.3x`** (`3` FPs, `3.79 FP/Mb`, `94.92%` precision, `56/174` TP; `-B` no-BAQ emitted `9` FPs = `11.38 FP/Mb` at `57/174` TP, `vaf_strata` sum `= 57`).
   - At `1h`, `2h`, and `6h` fixation, FPs fell from `6 -> 2` (`1` at `-Q 25`, `105/174` default TP), `5 -> 2` (`0` at `-Q 25`, `73/174` TP), and `4 -> 0` (`100.0%` precision at both `-Q 13` and `-Q 25`, `100/174` and `96/174` TP), with **`0 / 1,441` germline variants leaked as `SOMATIC`** across all FFPE runs (`541-578 MiB` RSS).
