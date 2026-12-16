# Multi-Cohort Biological Validation (`v1.1` vs `v2.0.0`)

This directory contains the reproducible multi-sample biological validation suite comparing historical Needlestack `v1.1` (Nextflow DSL1 + `samtools mpileup` + `mpileup2readcounts` + R `glmrob.nb`) against native C++17 Needlestack `v2.0.0` (`codex/native-cli`) across public human sequencing cohorts (`N >= 30` distinct human donors per primary run).

The initial four-cohort protocol (`137` completed runs at pre-calibration commit `553c3f3`, plus empirical calibration sweeps across `N = 15..1,000`) locked cohort definitions, truth sets, and callable intervals in [`manifests/PREDEFINED_PROTOCOL.md`](manifests/PREDEFINED_PROTOCOL.md) (SHA-256 [`manifests/PREDEFINED_PROTOCOL.sha256`](manifests/PREDEFINED_PROTOCOL.sha256): `987935c1ae6e72a1f1bf5972a05916861062120fa464f3174b1fb0ddfd6da2a5`). For the expanded benchmark design covering indels and MNVs, matched-protocol controls, FFPE damage (`Cohort 4`), and UMI-background vs position-deduplicated cfDNA scaling (`Cohort 3C`), see [`EXPANDED_BENCHMARK_DESIGN.md`](EXPANDED_BENCHMARK_DESIGN.md).

## Directory Layout

- `manifests/PREDEFINED_PROTOCOL.md` and `manifests/PREDEFINED_PROTOCOL.sha256`: Pre-registered cohort design, truth criteria, and relative SHA-256 checksum (`sha256sum -c` portable).
- `manifests/cohort1_50_1000g.tsv`: 50 unrelated 1000 Genomes EUR donors (`NA12878` / `HG001` plus 49 unrelated EUR background samples) with verified Phase 3 GRCh38 exome CRAMs and NYGC 30x WGS CRAMs.
- `manifests/prjeb45628_all.tsv` and `manifests/prjeb110902_deduped.tsv`: Plasma cfDNA donors sequenced on the Roche AVENIO ctDNA Expanded panel (`PRJEB45628` `PosDeduped`/`Deduped`, plus `47` `PRJEB110902` `Deduped` donors for `Cohort 3C`).
- `manifests/cohort3_seqc2_samples.tsv` and `manifests/cohort3_sampleb_germline_hg38.tsv`: Pinned `PRJNA677999` SRA accessions (`SRR13209642`, `SRR13209596`, `SRR13209610`), nominal (`0.04` for `Ep`, `0.20` for `Df`) and empirical (`0.0500` for `Ep`, `0.2346` for `Df`) Sample A dilution ratios, and the fixed `29` `SampleB` germline alleles excluded from somatic spike-in recall (`leaving 72 somatic spike-in truth variants`).
- `manifests/cohort3_avenio_shared_hg38.bed`: 285 shared GRCh38 capture intervals (`94,801 bp`) intersecting `PRJEB45628` coverage and the FDA/SEQC2 `LBx_ROC_hg38.bed` panel.
- `manifests/cohort4_ffpe_srp162370.tsv`: 8 `SRP162370` SEQC2 `HCC1395 / HCC1395BL` FFPE WES BAMs across `1h, 2h, 6h, 24h` formalin fixation.
- `stage.py` (Python 3.10+): Downloads public truth sets, regionally slices GRCh38 exome/WGS/FFPE alignments, stages SEQC2 liquid-biopsy BAMs with escaped `@RG\tID:...\tSM:...` headers for `BWA 0.7.18` (`--suite {release,baseline,issue201}`), and maintains stat-cached file digests (`provenance_digests.json`, including the full reference FASTA SHA-256 so flanking outside-BED edits invalidate cached tasks).
- `run.py` (Python 3.10+): Prepares normalized truth VCFs (`bcftools norm -f <GRCh38> -m -any`) and derived targets automatically when absent, probes native binary CLI capabilities so historical `553c3f3` runs without `v2.0.0`-only flags, safely harmonizes mixed-`@SQ` BAM headers (`build_union_sq_header` + full SAM remap when contig ordering differs), and executes `--suite release` (`75` `v2.0.0` tasks in `runs_v2_0_0/`), `--suite baseline` (`137` pre-calibration `553c3f3` vs `v1.1` tasks in `runs/`), or `--suite issue201` (`35` Stage-1 BAM tasks + `90` Stage-2 union-count `annotate` tasks in `runs_issue201/`). Schema-3 provenance covers binary/`v1.1` digests, path-normalized effective options and thread counts, full reference FASTA SHA-256, ordered `@RG SM:` sample IDs, alignment/BED/pairing/counts-input digests, and per-record sample-column VCF integrity (`--reconcile-existing` audits completed runs across four explicit provenance tiers without fabricating missing historical fields).
- `evaluate.py` (Python 3.10+): Verifies suite completeness, cross-suite artifact dependencies (`CROSS_SUITE_DEPS`), and provenance before publishing summaries, sanitizes host paths in task metadata, and computes exact representation-normalized (`bcftools norm` + left/right trim preserving `pos >= 1` and full reference span inside callable BED) sensitivity, precision, `FP/Mb`, 2,000-replicate 100-kb locus-cluster bootstrap and Wilson 95% CIs, symmetric homopolymer and non-homopolymer indel TP/FP precision, separate 1-to-1 nearby (`<= 5 bp`) unmatched indel counts, sample-verified `observed_vaf_strata` alongside independent SEQC2 `expected_truth_vaf_strata` (`NA` when unmeasured), two-directional genotype dosage errors (`het_called_hom` and `hom_called_het`), fixed-denominator germline leakage, and diagnostic warning enrichments.
- `issue201.py` (Python 3.10+): Reconstructs full `needlestack call` genotypes, filters, multi-root `Power::score` (`INFO/OTHER_FITS`), and paired `STATUS` / contamination decisions from `union(q0_extra, q0_noextra) + annotate` outputs (`0` record-presence differences across all `15` direct `call` comparisons and `2,278,530` sample-allele cells), evaluates genuine historical `v1.1` `--min_qval 0` sweeps (`4` cohorts), the 6-way solver matrix, common-denominator stratifications, power-exact matched empirical false-positive sweeps, mutually exclusive truth-allele abstention partitions, `Cohort 4` `24h` FFPE threshold status transitions, and `compat` vs `profile` conflict forensics (`results/issue201_validation_summary.json` and `results/fig5_issue201_matched_fp_and_abstentions.svg`).
- `plot.py` (Python 3.10+): Generates standalone vector figures (`results/fig1_*.svg` through `results/fig4_*.svg`) from `results/validation_summary.json`.
- `EXPANDED_BENCHMARK_DESIGN.md`: Specification for `Cohort 3C`, `Cohort 4`, and `v2.1.0` benchmark extensions.
- `results/`: Compact TSV summary tables, `validation_summary.json` (preserving the `553c3f3` vs `v1.1` baseline execution), `v2_0_0_validation_summary.json` (`v2.0.0` Osiris re-validation), `expanded_cohort_results.json` (`Cohort 3C` & `Cohort 4`), `issue201_validation_summary.json` (`#201` solver, stratification, matched-FP, abstention, and dosage analyses), and vector SVG figures (`fig1` through `fig5`). Raw BAMs, multi-sample VCFs, and private cluster paths are excluded from version control.

## Public Datasets and Provenance

All alignments and truth sets use GRCh38 (`Homo_sapiens_assembly38.fasta` / `GRCh38_full_analysis_set_plus_decoy_hla.fa`). No BAMs are duplicated to simulate cohort size, and technical replicates are excluded from background regression fits.

| Cohort | Design (`N` Distinct Inputs) | Callable Evaluation Space | Truth Set and Provenance |
|---|---|---|---|
| **Cohort 1** (Germline SNVs & indels) | `N = 50` unrelated 1000G EUR exomes (`NA12878` + 49 EUR donors; Phase 3 GRCh38 BWA-MEM exome CRAMs; sub-cohorts `N = 15, 30, 50`) | `13,931` exons `±50 bp` (`4,314,578 bp`); `4,062,099 bp` inside GIAB `HG001` v4.2.1 high-confidence BED | 1. **GIAB NIST v4.2.1 `HG001`** (`3,555` SNVs + `244` full-span indels = `3,799` variants in release; `249` anchor-inside indels = `3,804` in baseline).<br>2. **1000G NYGC 30x WGS** (`PRJEB31736`, high-confidence genotypes across all `50` donors; `166,586` full-span true carrier genotypes). |
| **Cohort 2A** (Matched WES somatic & pairing stress tests) | `N = 30` WES BAMs: SEQC2 `HCC1395` (`SRR7890883`, `T1`) + `HCC1395BL` (`SRR7890878`, `N1`) + `28` unrelated 1000G EUR exomes (`T2 = SRR7890882` added in shared-normal test; `15x` subsampled `N1` in low-power test) | `core2000` exons intersected with SEQC2 v1.2.1 HC BED (`790,715 bp`) | **FDA/SEQC2 `HCC1395/HCC1395BL` v1.2.1** consensus somatic truth (`151` sSNVs + `23` full-span sINDELs = `174` in release; `28` anchor-inside = `179` in baseline) and orthogonal `HCC1395BL` germline truth (`1,441` fixed sites confirmed across `N1` + `N2` at `QUAL >= 100`, `DP >= 25`; baseline previously counted `242` emitted sites). |
| **Cohort 2B** (200x WGS somatic purity dilutions `0%` to `100%`) | `N = 30` WGS BAMs per dilution: SEQC2 `SPP` `200x` mixture (`0%, 5%, 10%, 20%, 50%, 100%` tumour in `HCC1395BL`: `SRR7890942`, `SRR7890934`, `SRR7890930`, `SRR7890909`, `SRR7890913`, `SRR7890938`) + independent `HCC1395BL` normal (`SRR7890851`) + `28` unrelated NYGC 30x WGS donors | `55` merged regions (`3,234,335 bp`) spanning targeted and control WGS windows intersected with SEQC2 HC BED | **FDA/SEQC2 v1.2.1** somatic truth (`90` sSNVs + `40` full-span difficult sINDELs = `130` variants in release; `42` anchor-inside = `132` in baseline); `0%` mixture (`SPP_GT_0-1` pure `HCC1395BL`) evaluates baseline somatic false-positive burden. |
| **Cohort 3A** (Ultra-deep cfDNA liquid biopsy, `~3,000x-8,000x`) | `N = 38` (and scaling `N = 15..78`) position-deduplicated Roche AVENIO ctDNA BAMs per run: `36` independent clinical plasma cfDNA donors (`PRJEB45628`) + FDA/SEQC2 negative control `SampleBf` (`0%`, `SRR13209642`) + one SEQC2 spike-in (`SampleEp` `SRR13209596`, `4%` Sample A nominal / `0.0500x` empirical VAF ratio, `0.1%-0.5%` VAF; or `SampleDf` `SRR13209610`, `20%` Sample A nominal / `0.2346x` empirical VAF ratio, `0.4%-2.5%` VAF) | `285` shared AVENIO capture intervals (`94,801 bp`); `CTR_hg38` (`72` non-`SampleB` somatic spike-in truth variants after excluding the `29` pinned `SampleB` germline sites); `KnownNegatives_hg38` (`20,602 bp` verified wild-type in `SampleB`) | **FDA/SEQC2 Liquid Biopsy (`PRJNA677999`, Deveson et al., *Nat. Biotechnol.* 2021)** `KnownPositives_hg38.vcf.gz` (`101` alleles in `CTR_hg38 n shared_bed`, minus `29` verified `SampleB` germline variants in `cohort3_sampleb_germline_hg38.tsv` = `72` somatic spike-in alleles) and `KnownNegatives_hg38.bed.gz` in `SampleBf`. |
| **Cohort 3B** (Extreme-depth raw cfDNA, `>30,000x-57,425x`) | `N = 30` pre-deduplication `PRJEB45628` AVENIO BAMs across `80` deep exons (`29,989 bp`, peak single-sample usable depth `57,425x`) | `80` AVENIO intervals (`29,989 bp`) | Concordance and runtime between historical `v1.1` (`--max_DP 50000`), `v2 --max-depth 50000`, and uncapped `v2 --max-depth 0`. |
| **Cohort 3C** (UMI-background `Deduped` vs `PosDeduped` & `125`/`126`-BAM scaling) | `78`-BAM matched runs (`76` `PRJEB45628` clinical backgrounds processed as UMI `Deduped` vs `PosDeduped`, plus position-deduplicated `SampleBf` and `SampleEp` or `SampleDf`), `125`-BAM single-spike UMI-background runs (`123` clinical UMI backgrounds [`76 PRJEB45628 + 47 PRJEB110902`] + `SampleBf` + `1` spike-in), and `126`-BAM combined `Ep+Df` scaling run | Same `285` shared AVENIO intervals (`94,801 bp`), `72` somatic spike-in variants, and `20,602 bp` `KnownNegatives_hg38` | Same FDA/SEQC2 `PRJNA677999` truth set; `125`-BAM single-spike runs measure singleton recall while the `126`-BAM `Ep+Df` run measures large-cohort throughput and memory. Because `SampleEp`/`SampleDf` and `SampleBf` remain position-deduplicated, `Cohort 3C` isolates how UMI-collapsed clinical backgrounds reshape `ERR`/`SIG`. |
| **Cohort 4** (`SRP162370` FFPE WES time-course `1h, 2h, 6h, 24h`) | `N = 30` WES BAMs per run: SEQC2 `HCC1395` FFPE tumour (`1h, 2h, 6h, 24h` formalin fixation) paired with matched FFPE or fresh-frozen `HCC1395BL` normal + `28` unpaired 1000G EUR exomes | Same `core2000` SEQC2 HC BED (`790,715 bp`) as `Cohort 2A` | Same FDA/SEQC2 `HCC1395/HCC1395BL` v1.2.1 full-span somatic (`174`) and fixed `HCC1395BL` germline (`1,441`) truth sets across fixation times, with sample-specific targeted count VCFs for observed VAF stratification. |

## Protocol Deviations and Evaluation Qualifications

`manifests/PREDEFINED_PROTOCOL.md` is preserved unchanged as locked before baseline execution (`sha256sum -c PREDEFINED_PROTOCOL.sha256`). Five concrete implementation details and scope qualifications govern interpretation of the baseline (`validation_summary.json`), release (`v2_0_0_validation_summary.json`, `expanded_cohort_results.json`), and `#201` (`issue201_validation_summary.json`) metrics:

| Area | Pre-registered protocol (`PREDEFINED_PROTOCOL.md`) | Executed implementation and release evaluation |
|---|---|---|
| **Cohort 2B WGS intervals** | ~`2.5 Mb` stratified design (`somatic-harboring` plus `mutation-free` windows) | `stage.py` merges adjacent/overlapping targeted and control windows before intersecting with SEQC2 v1.2.1 HC BED, yielding `55` merged intervals (`3,234,335 bp`, `90` sSNVs + `40` full-span sINDELs) plus the full `0%` pure-normal control run (`SPP_GT_0-1`). |
| **Cohorts 2A & 4 WES enrichment** | `core2000` exons intersected with SEQC2 HC BED (`790,715 bp`) | `core2000` enriches for `HCC1395` somatic-mutation-bearing exons to bound recall CIs (`174` full-span truth variants). Precision (`TP / (TP + FP)`) reflects that enriched prior and does not generalize to unselected whole-exome scans; compare specificity via `FP/Mb` and `0%` normal controls. |
| **Unrelated control pairing (`Cohorts 2A, 2B, 4`)** | `1` biological T-N pair plus `28` unrelated background donors | Historical `v1.1` required a complete pairs table, so `--suite baseline` grouped the `28` unrelated controls into `14` artificial pairs (`validation_summary.json`). Because pairing unrelated donors suppresses `POSSIBLE_CONTAMINATION_FROM_*` flags when a single background donor shares a tumour allele, `--suite release` and `--suite issue201` leave all `28` background controls unpaired (`c2a_std_v200_artpairs` isolates the pairing effect explicitly). |
| **Cohort 3A/3C `72` vs `73` truth count & `125` vs `126` BAMs** | Non-`SampleB` `KnownPositives` in `CTR_hg38 n shared_bed`; single spike-in per model fit | Among `101` `KnownPositives` in `CTR_hg38 n shared_bed`, `29` are `SampleB` germline variants (`AF = 46.5%-100%` in `SampleBf`). `chr13:32338918:A>G` (`99.96%` ALT across all `38` `Cohort 3A` samples) had `< 3` REF reads at `N=38` (skipped by `q0`, leaving `101 - 28 = 73` in baseline) vs a `0/1` carrier at `N=78` (`101 - 29 = 72`). Pinning all `29` `SampleB` germline sites in `cohort3_sampleb_germline_hg38.tsv` fixes the somatic truth denominator at `72`. In `Cohort 3C`, separate `125`-BAM single-spike (`Ep` or `Df`) runs evaluate singleton sensitivity, while the `126`-BAM `Ep+Df` run is reported strictly as a scaling benchmark. |
| **Indel matching, VAF strata, germline denominators & uncertainty** | Exact normalized `(chrom, pos, ref, alt)` primary endpoint; fixed independent germline truth set; matched empirical FP curves including `v1.1`; 2,000-replicate cluster bootstrap | Release and `#201` evaluations use exact normalized allele matching (preserving `pos == 1` anchor bases, requiring full `[pos0, pos0 + len(ref))` span inside the evaluation BED, and counting homopolymer indel TPs and FPs symmetrically), report 1-to-1 `<= 5 bp` nearby unmatched indels separately (`0` across all release runs), stratify somatic recall by both SEQC2 expected truth VAF and sample-verified observed read fraction (`NA` when unmeasured), evaluate germline leakage over the fixed `1,441`-site `HCC1395BL` truth VCF (`NA` in `Cohort 2B`), compute 2,000-replicate 100-kb locus-cluster bootstrap 95% CIs for primary recalls and paired solver differences, and evaluate exploratory matched-FP sweeps on both common `FP <= target` ceilings and exact `FP == target` grid points (including genuine historical `v1.1` `--min_qval 0` sweeps on the four cohorts with archived `v1.1` `q0` VCFs: `Cohort 1 core2000`, `Cohort 2A WES`, and `Cohort 3A Ep/Df -Q 13`). |

## Software Versions and Historical `v1.1` Compatibility Shims

Validation runs were executed on IARC Osiris HPC (`Ubuntu 24.04.3 LTS`, `x86_64`, `GCC 13.3.0`) with the following toolchain:

- **Needlestack `v2.0.0` release implementation** (`--suite release` and `--suite issue201`): branch `codex/native-cli`, commit `11f199385d41b873cc7ce527288e5d0252077ace` (compiled with `-O3 -DNDEBUG`, linked against `HTSlib 1.21`; zero `src/` changes since `11f1993`).
- **Needlestack pre-calibration baseline** (`--suite baseline`): branch `codex/native-cli`, commit `553c3f38402c869aa1cdc9ccb9a7ab0f5fa1576b` (retaining historical `BH / Q50 / --no-extra-robust / SOR 100 / 75% GT` defaults before `v2.0.0` calibration).
- **Needlestack `v1.1`**: git tag `v1.1` (`9d8d7b888b7d7d959680cb46c2d0a911d3d696fe`), `Nextflow 22.10.8` (`NXF_VER=22.10.8`, DSL1), `mpileup2readcounts` commit `019f7d8`, `R 4.6.0`, `samtools 1.21`.
- **Alignment and normalization tools**: `samtools 1.21`, `bcftools 1.21`, `bedtools 2.31.1`, `bwa 0.7.18-r1243-dirty`.

Unmodified `v1.1` hits two upstream incompatibilities on modern Linux (`R 4.6` and `samtools 1.21`):

1. `bin/bed_cut.r` (line 22) opens `pipe('cat /dev/stdin')`, which reads empty input under `R 4.x` `R_popen` when standard input is redirected (`stdin -> /dev/null`). Replacing `pipe('cat /dev/stdin')` with `file('stdin')` in the isolated `v1.1` test copy restores identical BED splitting.
2. `needlestack.nf` (line 498) passes `--max-idepth 1000000` to `samtools mpileup`. Modern `samtools` releases removed that long option (`samtools 1.21` entered a non-terminating option-parsing loop at 100% CPU in our Linux test, whereas `samtools 1.25` rejects `--max-idepth` immediately). Removing `--max-idepth 1000000` from the isolated `v1.1` workflow copy leaves `-d ${params.max_DP}` intact and changes zero read counts.

Because `v1.1` (`bin/bed_cut.r`) treats BED coordinates as 1-based closed `[start, end]` rather than standard 0-based half-open `[start, end)` ([issue 200](https://github.com/IARCbioinfo/needlestack/issues/200)), every baseline cohort includes both an out-of-the-box `v1_default` run (passing the standard BED unmodified) and a coordinate-matched `v1_matched` run (`start + 1` in the `v1.1` BED input so both callers query identical 1-based genomic spans). When harmonizing mixed-`@SQ` BAM headers (such as `SEQC2_SampleDf_ultralowVAF.bam` with `3,366` numerical-order `hs38DH` contigs against `LIBIO_*.bam` with `455` lexicographical-order contigs), `run.py` builds an order-preserving union `@SQ` header and performs a full SAM text round-trip whenever contig order differs, preventing `tid` reassignment across chromosomes.

## Reproduction Commands

Requires **Python 3.10+**, `samtools`, `bcftools`, and `bedtools` (`bwa`, `Nextflow 22.10.x`, `R`, and compiled `mpileup2readcounts` are also needed when staging from raw FASTQs or executing `--suite baseline` against `v1.1`).

```bash
# 0. Verify locked protocol checksum and run offline end-to-end mini-fixture self-tests
(cd benchmarks/validation/manifests && sha256sum -c PREDEFINED_PROTOCOL.sha256)
python3 -B benchmarks/validation/stage.py --self-test
python3 -B benchmarks/validation/run.py --self-test
python3 -B benchmarks/validation/issue201.py --self-test
python3 -B benchmarks/validation/evaluate.py --self-test

# 1. Stage public GRCh38 truth sets and regionally sliced BAMs into <WORK_DIR>
python3 -B benchmarks/validation/stage.py \
  --suite release \
  --work-dir /path/to/needlestack_val \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --threads 16

# 2A. Execute the 75-task v2.0.0 release suite (auto-prepares derived targets/truth if missing)
python3 -B benchmarks/validation/run.py \
  --suite release \
  --stage 1 \
  --work-dir /path/to/needlestack_val \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack ./build/needlestack \
  --threads 32

# 2B. Execute the 125-task #201 solver, count-parity and stratification suite (35 BAM + 90 union-count annotate tasks)
python3 -B benchmarks/validation/run.py \
  --suite issue201 \
  --stage 1 \
  --work-dir /path/to/needlestack_val \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack ./build/needlestack \
  --threads 32
python3 -B benchmarks/validation/run.py \
  --suite issue201 \
  --stage 2 \
  --work-dir /path/to/needlestack_val \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack ./build/needlestack \
  --threads 32

# 3A. Recompute v2_0_0_validation_summary.json, expanded_cohort_results.json,
#     issue201_validation_summary.json, and fig5_issue201_matched_fp_and_abstentions.svg
python3 -B benchmarks/validation/evaluate.py \
  --suite release \
  --work-dir /path/to/needlestack_val \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack ./build/needlestack \
  --threads 32 \
  --out-dir benchmarks/validation/results
python3 -B benchmarks/validation/evaluate.py \
  --suite issue201 \
  --work-dir /path/to/needlestack_val \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack ./build/needlestack \
  --threads 32 \
  --out-dir benchmarks/validation/results
```

Reproducing the **137-task historical `553c3f3` vs `v1.1` baseline** separates historical execution from corrected re-evaluation:

```bash
# (i) Re-execute the 137 historical tasks using the actual 553c3f3 binary and v1.1 Nextflow checkout
#     (run.py probes 553c3f3 --help and omits v2.0.0-only CLI flags automatically; thread counts
#     match the archived 137-task execution manifest)
python3 -B benchmarks/validation/stage.py \
  --suite baseline \
  --work-dir /path/to/needlestack_val \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --threads 16
python3 -B benchmarks/validation/run.py \
  --suite baseline \
  --stage 1 \
  --work-dir /path/to/needlestack_val \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack /path/to/needlestack-553c3f3 \
  --v1-dir /path/to/needlestack-v1.1 \
  --converter /path/to/mpileup2readcounts \
  --threads 32
python3 -B benchmarks/validation/run.py \
  --suite baseline \
  --stage 2 \
  --work-dir /path/to/needlestack_val \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack /path/to/needlestack-553c3f3 \
  --v1-dir /path/to/needlestack-v1.1 \
  --converter /path/to/mpileup2readcounts \
  --threads 32

# (ii) Apply the corrected v2.0.0 evaluation rules (full-span exact allele matching, symmetric
#      homopolymer indel FP counting, fixed 1,441-site germline denominator, 72-site cfDNA truth)
#      to historical runs/ outputs without overwriting results/validation_summary.json
python3 -B benchmarks/validation/evaluate.py \
  --suite baseline \
  --work-dir /path/to/needlestack_val \
  --reference /path/to/Homo_sapiens_assembly38.fasta \
  --needlestack ./build/needlestack \
  --baseline-needlestack /path/to/needlestack-553c3f3 \
  --v1-dir /path/to/needlestack-v1.1 \
  --converter /path/to/mpileup2readcounts \
  --threads 32 \
  --out-dir /tmp/baseline_corrected_eval
```

To audit completed runs non-destructively against current specifications (checking binary identity, recorded options, embedded VCF `##needlestackModel`/`##needlestackCall`/`##filter` headers, ordered `#CHROM` sample columns on every record, and full-reference/input SHA-256 digests or modification timestamps without fabricating missing historical fields), run `run.py --reconcile-existing` before `evaluate.py`. To regenerate the baseline TSV tables and `fig1` through `fig4` offline from the committed `results/validation_summary.json` without BAMs:

```bash
python3 benchmarks/validation/evaluate.py \
  --from-json benchmarks/validation/results/validation_summary.json \
  --out-dir benchmarks/validation/results
python3 benchmarks/validation/plot.py \
  --summary benchmarks/validation/results/validation_summary.json \
  --out-dir benchmarks/validation/results
```

## Summary of Historical Baseline (`553c3f3` vs `v1.1`)

Full numerical outputs for the pre-calibration `553c3f3` vs `v1.1` baseline (`--p-adjust bh`, `--min-qval 50`, `--no-extra-robust` default, `SOR 100`) are archived in [`results/validation_summary.json`](results/validation_summary.json), [`results/summary_cohort1_germline.tsv`](results/summary_cohort1_germline.tsv), [`results/summary_cohort2_somatic.tsv`](results/summary_cohort2_somatic.tsv), [`results/summary_cohort3_cfdna.tsv`](results/summary_cohort3_cfdna.tsv), and [`results/summary_runtime.tsv`](results/summary_runtime.tsv), with figures in [`results/fig1_germline_stratified.svg`](results/fig1_germline_stratified.svg), [`results/fig2_somatic_and_dilutions.svg`](results/fig2_somatic_and_dilutions.svg), [`results/fig3_cfdna_ultradeep_and_warnings.svg`](results/fig3_cfdna_ultradeep_and_warnings.svg), and [`results/fig4_runtime_and_memory.svg`](results/fig4_runtime_and_memory.svg). Re-evaluating those 137 archived VCFs under the stricter release evaluation rules (`evaluate.py --suite baseline`) preserves exact `v1.1` vs `553c3f3` parity (`Cohort 1` GIAB `550/3,799` vs `552/3,799`, `40` FPs each; `Cohort 2A` `111/174` somatic TPs, `1` FP, `0/1,441` germline leakage each; `Cohort 3A` `SampleEp` `13/72`, `19` `SampleBf` FPs each; `SampleDf` harmonized `v1.1` and `553c3f3` `53/72`, `19` `SampleBf` FPs each vs `2/72` in raw unharmonized `v1.1`).

| Benchmark Arm (Archived Baseline Rules) | `v1.1` Matched | `553c3f3` `--solver compat` | `553c3f3` `--solver profile` | `553c3f3` `compat --extra-robust` | 32-Thread Speedup (`compat` vs `v1.1`) |
|---|---|---|---|---|---|
| **Cohort 1 GIAB `HG001`** (`3,555` SNV / `249` indel, `4.06 Mb`) | `14.99%` SNV, `6.83%` indel (`9.85 FP/Mb`, `100%` dosage) | `15.02%` SNV, `7.23%` indel (`9.85 FP/Mb`, `100%` dosage) | `10.24%` SNV, `6.02%` indel (`5.42 FP/Mb`, `100%` dosage) | `27.43%` SNV, `12.45%` indel (`10.59 FP/Mb`, `99.8%` dosage) | **`4.01x`** (`904.5s` vs `3,626.0s`, `365 MB` RSS) |
| **Cohort 1 NYGC 50-Donor Singletons** (`n = 3,505` carriers) | `52.84%` recall (`99.68%` dosage) | `52.87%` recall (`99.68%` dosage) | `52.10%` recall (`99.67%` dosage) | `52.95%` recall (`99.68%` dosage) | Same run as above |
| **Cohort 2A Matched WES** (`179` somatic, `242` emitted GL, `0.79 Mb`) | `63.13%` (`113/179`), `1` FP (`1.26/Mb`), `0` GL leak, `237` paired-power flips | `63.13%` (`113/179`), `1` FP (`1.26/Mb`), `0` GL leak, `12` high-ERR `0/0` | `58.10%` (`104/179`), `1` FP (`1.26/Mb`), `0` GL leak | `63.13%` (`113/179`), `1` FP (`1.26/Mb`), `0` GL leak | **`2.27x`** (`277.5s` vs `630.6s`, `213 MB` RSS) |
| **Cohort 2B `200x` WGS Dilutions** (`5% / 20% / 100%` purity, `132` somatic) | `18.18% / 65.15% / 83.33%` (`17.6 / 13.3 / 17.6 FP/Mb`) | `18.94% / 65.15% / 83.33%` (`17.0 / 13.0 / 17.6 FP/Mb`) | `17.42% / 65.91% / 72.73%` (`12.7 / 9.6 / 10.8 FP/Mb`) | n/a (somatic pair) | **`2.58x`** (`253.4s` vs `655.0s`, `211 MB` RSS) |
| **Cohort 3A cfDNA `Sample Ep`** (`0.1%–0.5%` VAF, `73` truth) | `17.81%` (`13/73`), `19` `Bf` FP | `17.81%` (`13/73`), `19` `Bf` FP | `17.81%` (`13/73`), `19` `Bf` FP (`-26%` donor bg) | `30.14%` (`22/73`), `19` `Bf` FP | **`5.75x`** (`334.6s` vs `1,923.9s`, `204 MB` RSS) |
| **Cohort 3A cfDNA `Sample Df`** (`0.4%–2.5%` VAF, `73` truth) | `2.74%` (`2/73`, raw mixed `@SQ` silent drop); `72.60%` (`53/73`, harm. `@SQ`) | `72.60%` (`53/73`), `19` `Bf` FP (raw & harm. `@SQ` identical) | `72.60%` (`53/73`), `19` `Bf` FP (`-22%` donor bg) | `83.56%` (`61/73`), `19` `Bf` FP | **`6.37x`** (`320.3s` vs `2,040.4s`, `211 MB` RSS) |
| **Cohort 3B Raw cfDNA** (`>50,000x`, `30` donors) | `1,275` sites, `1,608` calls (`max DP = 46,558`) | `1,271` sites, `1,605` calls (`max DP = 57,425` at `-d 0`; `50,000` at `-d 50000`) | n/a | n/a | **`2.64x`** (`528.8s` uncapped `-d 0` vs `1,398.2s` capped `v1.1`) |

## Known Limitations and Empirical Calibration Driving `v2.0.0`

1. **Cohort design boundaries**:
   - `Cohort 3A` covers `94,801 bp` (`20,602 bp` `KnownNegatives` in `SampleBf`), containing `51` rare SNVs and only `1` rare somatic indel among `52` non-polymorphic spike-ins (`72` total somatic spike-ins) against `1` synthetic reference control (`SampleBf`). `PRJNA677999` `Extended_Indels` (`SampleEfIS`) has `0` variants inside `cohort3_avenio_shared_hg38.bed`.
   - `Cohorts 2A`, `2B`, and `4` evaluate a single tumour cell line (`HCC1395`), and `Cohort 2B` pairs `200x` tumour/dilution WGS against `30x` NYGC controls (`94.7%`, `54/57`, of `100%` purity baseline FPs occurred at `SIG = 0.001`).
   - Primary cohorts span `N = 30..126` BAMs. See [`EXPANDED_BENCHMARK_DESIGN.md`](EXPANDED_BENCHMARK_DESIGN.md) for wider `v2.1.0` cohort targets.
2. **BQ/BAQ/MAPQ sweep (`Cohort 3A`, `N = 38`)**: `83.4%` of `Q >= 13` non-overlapping `SampleBf` FP reads already carry `Phred Q >= 30` (median `Q36`). With `--extra-robust`, upper-boundary dispersion clamping, and `SOR <= 4,10`, `BAQ + -Q 25..33` matches hand-tuned `VarDictJava` `Rare52` recall (`23–24/52 = 44.2%–46.2%` at `Bf FP <= 19`) and cuts clinical donor low-VAF background calls in `KnownNegatives` by `38%–44%` relative to `-B` (`0.28–0.31` vs `0.50` calls/donor at `QVAL >= 50`), while `-B` saves `~3.3x` runtime (`70.1s` vs `232.9s` at `-Q 25`).
3. **Cohort-size scaling (`N = 15..1,000`) and per-site BH pathologies**:
   - At `N = 15`, `--extra-robust` reduces recall (`14.75% -> 12.86%` on GIAB `core2000`; `Poly21` drops to `5.2–5.8/21` on cfDNA) because excluding `10%–50%` of samples leaves too few background controls (`--no-extra-robust` is recommended for `N < 25`).
   - Across `N = 15..1,000` simulated `4,000x` cfDNA (`Q13`-like noise), `SIG = 0.001` floor collapse drops from `30.62%` (`N=15`) to `10.42%` (`N=1,000`), and `0.25%` VAF singleton sensitivity at matched `5 FP/15 kb` rises from `55.55%` (`N=38`) to `81.10%` (`N=1,000`) (`44.6% -> 51.2%` at constant per-sample `p`, vs `46.1% -> 38.45%` under fixed `QVAL >= 50` with per-site BH).
   - Three per-site BH effects (singleton `N * p` penalty across `N`, `Power::score` Holm rank inflation, and rank-16 SNP leakage `p * N / 16`) motivated switching `v2.0.0` to `--p-adjust none` (`--min-qval 65`, with `45..55` observed useful on small targeted panels and `65..80` on heterogeneous WGS).
4. **External caller forensic comparison (`Cohort 3A`, `N = 38`)**: Hand-tuned `VarDictJava` (`AO>=8, AF>=0.25%`, both strands) achieved `44/73` on `SampleEp` and `70/73` on `SampleDf` at `19` `Bf` FPs (`922.2 FP/Mb`; default `AF>=0.1%, AO>=3` gave `1,029` FPs = `49,946.6 FP/Mb`) while emitting `93.97` low-VAF calls/patient across the `94.8 kb` clinical panel (`2.97` in `20.6 kb` `KnownNegatives`, inflating `AO` via mate-overlap double-counting) vs Needlestack's `4.00` (`0.28` in `20.6 kb` with `BAQ + -Q 25 + SOR<=4,10`). Needlestack missed three `SampleEp` sites because two low-count background donors inflated site-wise NB dispersion (`SIG = 2.63..4.14`), plus rare germline `chr17:43070958` under `--extra-min 0.1` (resolved by `--extra-min 0`).
5. **Binomial LLR dosage and bounded `64 MiB` cache + 2D tiling**: Comparing `v2.0.0` against `--legacy-gt` across all `39,182` shared NYGC 50-donor WES carriers cut `het_called_hom` errors by `79.4%` (`97 -> 20`, total dosage errors `159 -> 119`), while the `64 MiB` process-wide HTSlib block-cache budget (`<= 4 MiB` per handle, CRAM 2-fd budgeting) and 2D `(tile, sample)` counting cut `c1_core50` 32-thread runtime from `363.6s` (`--legacy-model`) to `192.8s` (`1.88x`) in `627 MiB` RSS (`750-795 MiB` RSS at `125-126` cfDNA BAMs) with bit-identical `-t 1` vs `-t 32` output.
6. **`v2.0.0` vs `v2.1.0` boundary**: Empirical-Bayes dispersion/rate partial pooling ([issue 202](https://github.com/IARCbioinfo/needlestack/issues/202)), leave-donor-out carrier-mixture likelihoods, fragment-quality/`BBQ`/`--model standard|umi|duplex`/single-cell extensions, `M x N` panel-wide FDR calibration, and multi-SNP donor contamination estimation remain reserved for **`v2.1.0+`**.

## `v2.0.0` Osiris Re-Validation (`v2_0_0_validation_summary.json`)

Across all `337` campaign tasks audited by `run.py --reconcile-existing` (`137` baseline + `75` release + `125` `#201`), `0` tasks failed option, header, sample-order, or timestamp checks: `105 / 125` `--suite issue201` tasks (`15` `--no-extra-robust --min-qval 0` BAM tasks + `90` union-count `annotate` tasks) carry full Schema-3 contemporaneous provenance (`VERIFIED_CONTEMPORANEOUS`, including full reference FASTA SHA-256); `75 / 75` `--suite release` tasks and `20 / 125` reused Stage-1 `--suite issue201` BAM tasks are `HISTORICALLY_CORROBORATED_WITH_BINARY_HASH` (verified `binary_sha256`, `command`, embedded VCF headers, ordered `#CHROM` samples, and input `mtime <= vcf_mtime`; lacking contemporaneous input SHA-256s in the `75` schema-1 release tasks and contemporaneous full-FASTA SHA-256 in the `20` schema-2 `#201` BAM tasks); and `137 / 137` `--suite baseline` tasks (`34` `v1.1` + `103` `553c3f3`) are `HISTORICALLY_CORROBORATED_INCOMPLETE_PROVENANCE` (corroborated by embedded VCF headers, ordered `#CHROM` sample lists, record counts, and input `mtime <= vcf_mtime`, while preserving missing `binary_sha256`/`command`/input digests as missing):

| Cohort / Endpoint | `--legacy-model` / `--legacy-gt` Baseline | `v2.0.0` Defaults | Notes & Speedup / RSS |
|---|---|---|---|
| **Cohort 1 GIAB `HG001`** (`3,555` SNVs / `244` full-span indels = `3,799`, `4.06 Mb`) | `core2000` `--legacy-model`: `15.32%` (`446/2,911`: `15.73%` SNV, `8.99%` indel), `6` FPs (`6.81/Mb`, `98.67%` prec) | **`25.14%`** (`955/3,799`: `26.10%` SNV, `11.07%` indel), **`8.12 FP/Mb`** (`33` FPs), **`96.66%` prec**; `core2000`: **`25.90%`** (`754/2,911`), `2` FPs (`2.27/Mb`, `99.74%` prec) | `-t 1` vs `-t 32` 100% bit-identical (`2,421` records, `0` diffs); `c1_core50` `192.8s` vs `363.6s` (`1.88x`, `627 MiB` RSS); `c1_full` `598.1s` (`660 MiB` RSS). |
| **Cohort 1 NYGC Same-Carrier Dosage** (`39,182` shared detected carriers) | `--legacy-gt` (`75%` AF rule on same `v2.0.0` calls): **`97` `het_called_hom`**, **`62` `hom_called_het`** (`99.594%` conc; `DP < 20`: `69` `het->hom`, `7` `hom->het`, `94.46%` conc) | Binomial LLR: **`20` `het_called_hom` (`-79.4%`)**, **`99` `hom_called_het`** (`59` indel, `40` SNV; `99.696%` conc; `DP < 20`: **`15` `het->hom`, `12` `hom->het`, `98.03%` conc**) | Net dosage errors fall `25.2%` overall (`159 -> 119`) and `64.5%` at `DP < 20` (`76 -> 27`); see subgroup analysis below for `DP >= 20` SNVs vs indels. |
| **Cohort 2A Matched WES** (`174` full-span somatic: `151` SNV + `23` indel; `1,441` fixed germline; `0.79 Mb`, `28` unpaired controls) | `63.79%` (`111/174`: `97` SNV, `14` indel), `1` FP (`1.26/Mb`), `99.11%` prec, `0/1,441` GL leak (`--legacy-model`) | **`59.77%`** (`104/174`: `90` SNV, `14` exact indel, `0` nearby), **`0` FPs (`0.00/Mb`)**, **`100.0%` prec**, **`0/1,441` GL leak** (`artpairs`: `104/174`, `0` FPs; shared-normal `T2`: `109/174`, `1` FP) | `133.5s` (`v2.0.0`) vs `251.1s` (`--legacy-model`, `1.88x`), `563 MiB` RSS; `T2` observed VAF strata: `87/125` at `>=15%`, `16/30` at `6-15%`, `5/13` at `3-6%`, `1/4` at `1.5-3%`, `0/2` at `<1.5%` or `AO=0`. |
| **Cohort 2B `200x` WGS `100%` Purity** (`130` full-span somatic: `90` SNV + `40` indel, `3.234 Mb`, `28` unpaired controls) | `84.62%` (`110/130`), **`57` FPs (`17.62/Mb`)**, `65.87%` prec (homopolymer indel prec **`75.0%` [`6 TP, 2 FP`]**), GL leak `NA` | `--min-dp 30`: **`81.54%`** (`106/130`), **`3` FPs (`0.93/Mb`, `-19x`)**, **`97.25%` prec** (homopolymer indel **`100.0%` [`5/5`]**); `--min-dp 20`: **`90.00%`** (`117/130`: `83` SNV, `34` indel, homopolymer **`100.0%` [`6/6`]**), `5` FPs (`1.55/Mb`, `95.90%` prec), GL leak `NA` | Upper-bound dispersion fix shifts `median_sig` from `0.001` (`7,137/7,925` floor in `--legacy-model`) to `10.0` (`8,286/9,081` at `>= 9.9`, `478` floor at `--min-dp 30`, `425 MiB` RSS). |
| **Cohort 3A cfDNA (`N=38`, `72` somatic truth, `29` `SampleB` GL excluded)** | `--legacy-model`: `Ep` `13/72` (`18.06%`), `Df` `53/72` (`73.61%`), `19` `Bf` FPs (`922.2/Mb`), `4.81` bg/donor | `Ep` (`0.04` nom / `0.050x` emp): **`20/72` (`27.78%`)**, `bf_fp=12` (`-Q 13`) / **`9` (`436.9/Mb`, `-Q 25`)**, `2.47` bg/donor; `Df` (`0.20` nom / `0.235x` emp): **`61/72` (`84.72%`, `-Q 13`)** / **`59/72` (`81.94%`, `-Q 25`, `bf_fp=10`)** | `Ep` `258.4s` (`-Q 13`) / `269.9s` (`-Q 25`, `320 MiB` RSS); `c3b_raw` `-d 0` (`390.2s`) vs `-d 50000` (`411.2s`) both emitted `508` records (`683` PASS calls, `12` capped-DP line diffs). |
| **Cohort 3A `N=15..78` `annotate` Scaling (`-Q 25`, `72` truth)** | `--legacy-model` (`bh`, `Q>=50`): `17 -> 19 -> 14 -> 13 -> 14 / 72` (`23.6% -> 19.4%`), `bf_fp = 20..25` | `v2.0.0` (`none`, `Q>=65`): **`16 -> 21 -> 20 -> 27 -> 28 / 72` (`22.2% -> 38.9%`)**, `bf_fp = 6..12` | Sensitivity rises from `22.2%` (`N=15`) to `38.9%` (`N=78`) without BH's `N * p` singleton suppression (`PosDeduped` `Df` reaches `69/72 = 95.8%` at `N=78`). |

## Expanded Cohorts 3C and 4 (`expanded_cohort_results.json`)

1. **Cohort 3C: UMI-Background (`Deduped`) vs Position-Deduplicated (`PosDeduped`) Backgrounds (`78` BAMs), Single-Spike `125`-BAM Runs, and `126`-BAM Combined Scaling**:
   - In the matched `78`-BAM comparison (`76` `PRJEB45628` clinical background donors processed as UMI `Deduped` vs `PosDeduped`, plus position-deduplicated `SampleBf` and `SampleEp` or `SampleDf`), UMI-collapsing the clinical backgrounds cut median fitted `ERR` **`30-50x`** (`0.000221 -> 4.3e-6` at `-Q 13`), lifting `SampleEp` recall from `28/72` (`38.89%`, `PosDeduped`) to **`43/72` (`59.72%`)** at `-Q 13` and **`39/72` (`54.17%`)** at `-Q 25` (`SampleDf`: `65/72` and `64/72`). Because `SampleEp`/`SampleDf` and `SampleBf` themselves remained position-deduplicated while `median_sig` collapsed to `0.001` (`3,561/5,570` sites at `-Q 13`) on the ultra-clean `~4.3e-6` background, `SampleBf` FPs rose sharply before `-Q 25` cut them **`4.3x`** (`281 -> 65` on `Ep`; `269 -> 59` on `Df`, still `3,155 FP/Mb` in `20.6 kb`). This experiment therefore isolates background-dispersion floor collapse ([issue 202](https://github.com/IARCbioinfo/needlestack/issues/202)) rather than measuring molecular consensus applied equally to all samples.
   - In **separate single-spike `125`-BAM UMI-background runs** (`123` clinical UMI backgrounds [`76 PRJEB45628 Deduped + 47 PRJEB110902 Deduped`] + `SampleBf` + `SampleEp` or `SampleDf`, avoiding `Ep+Df` doubleton sharing), `SampleEp` achieved **`36/72` (`50.00%`, `bf_fp = 296`)** at `-Q 13` and **`33/72` (`45.83%`, `bf_fp = 61`, `-4.85x` FPs)** at `-Q 25`, while `SampleDf` achieved **`60/72` (`83.33%`)** at both `-Q 13` (`bf_fp = 285`) and `-Q 25` (`bf_fp = 60`, `-4.75x` FPs) in `29.1-35.6 min` and **`759-795 MiB` RSS**. Cross-study batch differences remained pronounced (`PRJEB45628` `20.9-21.7` vs `PRJEB110902` `48.8-54.1` low-VAF calls/donor). The **`126`-BAM combined `Ep+Df` scaling run** (`123` clinical UMI backgrounds + `SampleBf` + `SampleEp` + `SampleDf`) completed in `32.1-34.1 min` and **`750-754 MiB` RSS**.
2. **Cohort 4: `SRP162370` SEQC2 `HCC1395 / HCC1395BL` FFPE WES (`1h, 2h, 6h, 24h` Fixation, `N = 30`, Unpaired Controls)**:
   - On `24h` formalin-fixed T+N WES (`174` full-span somatic truth, `1,441` fixed germline truth), `--legacy-model` emitted `13` FPs (`16.44 FP/Mb`, `81.16%` precision, `56/174` TP; `9/13 = 69.2%` `C>T`/`G>A` deamination). `v2.0.0` defaults (`BAQ + -Q 13 + SOR 4/10`) cut FPs **`2.6x`** (`5` FPs, `6.32 FP/Mb`, `91.80%` precision, `56/174` TP), and `v2.0.0 -Q 25` cut FPs **`4.3x`** (`3` FPs, `3.79 FP/Mb`, `94.92%` precision, `56/174` TP; `-B` no-BAQ emitted `9` FPs = `11.38 FP/Mb` at `57/174` TP).
   - At `1h`, `2h`, and `6h` fixation, FPs fell from `6 -> 2` (`1` at `-Q 25`, `105/174` default TP), `5 -> 2` (`0` at `-Q 25`, `73/174` TP), and `4 -> 0` (`100.0%` precision at both `-Q 13` and `-Q 25`, `100/174` and `96/174` TP), with **`0 / 1,441` germline variants leaked as `SOMATIC`** across all `18` FFPE runs (`541-578 MiB` RSS).
   - Unbiased sample-specific targeted count VCFs (`i201_truth_counts_c2a_c4_{default,q25,nobaq}`, verified `120/120` count-identical to `c2a_std_v200_q0` on `HCC1395_WES_T1`) populate full observed VAF strata across every FFPE run (`1h` default `105/174` TP: `96/130` at `>=15%`, `7/9` at `6-15%`, `2/4` at `3-6%`, `0/1` at `1.5-3%`, `0/14` at `<1.5%`, `0/16` `AO=0`; `24h` default `56/174` TP: `49/128` at `>=15%`, `6/9` at `6-15%`, `1/3` at `3-6%`, `0/34` below `3%` or uncovered) alongside SEQC2 `expected_truth_vaf_strata`.

## Solver, Stratification, Matched-Specificity and Dosage Validation (`#201`)

![Sensitivity vs Empirical False-Positive Burden and Abstention Causes](results/fig5_issue201_matched_fp_and_abstentions.svg)

Complete outputs from the 125-task `--suite issue201` campaign (`35` Stage-1 BAM tasks + `90` Stage-2 union-count `annotate` tasks) are recorded in [`results/issue201_validation_summary.json`](results/issue201_validation_summary.json).

### 1. Direct `call` vs Union `q0 + annotate` Reconstruction Parity and 6-Way Solver Matrix

Under `--extra-robust`, candidate records at `--min-qval 0` exclude `AF > 0.20` carriers before checking `count(DP > min_dp) >= 10` and `median(DP) >= min_dp`, omitting `1.1%–1.4%` of borderline-coverage polymorphic sites (`141` records across four non-extra-robust comparisons: `70` on `c1_full`, `21` and `25` on `c2a_std`, `25` on `c4_24h`). Taking the per-cohort candidate union `union(q0_extra, q0_noextra)` reduced `record_presence_diff` from `141` to **`0` across all `15` direct `needlestack call` vs reconstructed pairs** (`2,278,530 / 2,278,530` shared == union sample-allele cells). Positive sample decisions (`2,278,530 / 2,278,530 = 100.000%`), paired `STATUS` (`2,278,530 / 2,278,530 = 100.000%`), and primary TP/FP endpoints (`0` TP or FP differences across all `15` pairs) matched identically, and `GT`/`FT` matched on `2,278,529 / 2,278,530` cells (`99.99996%`, differing only at `chr19:49895896:C>G` in `NA07056` where six-digit VCF rounding of `ERR`/`SIG` moved `QVAL_minAF` across `65.000`). On `c1_full` GIAB `HG001`, union candidate reconstruction brought `compat --no-extra-robust` to `393/3,799` (matching direct `393`), `profile --no-extra-robust` to `374/3,799`, `c4_24h` `--legacy-model` to `56/174` (matching direct `56`), and native `--legacy-model` to `552/3,799` (`40` FP, matching pre-calibration native `553c3f3` identically; the remaining `2`-call difference vs historical `v1.1` `550/3,799`, `40` FP reflects native junction-based indel counting and mate-overlap handling rather than candidate omission).

| Cohort / Endpoint | `v2.0.0` Default (`compat`) | `compat` `--no-extra-robust` | `--solver profile` (default) | `profile` `--no-extra-robust` | `--solver legacy` (`v2` settings) | `--legacy-model` (`BH / Q50 / SOR 100`) |
|---|---|---|---|---|---|---|
| **Cohort 1 GIAB `HG001`** (`3,799` truth, `4.06 Mb`) | `955/3,799` (`25.14%`, `95%` cluster CI `22.1–28.4%`), `33` FP (`8.12/Mb`) | `393/3,799` (`10.35%`), `18` FP (`4.43/Mb`) | `801/3,799` (`21.08%`), `31` FP (`7.63/Mb`) | `374/3,799` (`9.84%`), `19` FP (`4.68/Mb`) | `987/3,799` (`25.98%`), `38` FP (`9.36/Mb`) | `552/3,799` (`14.53%`, historical `v1.1`: `550`), `40` FP (`9.85/Mb`) |
| **Cohort 1 NYGC 50-Donor Carriers** (`166,586` true) | `39,208` (`23.54%`, `95%` cluster CI `21.7–25.7%`), `99.70%` dos, `0` conf | `17,007` (`10.21%`), `99.84%` dos | `32,302` (`19.39%`), `3,420` conf, `7,239` `NO_BG` | `16,363` (`9.82%`), `15,496` conf | `41,382` (`24.84%`), `99.69%` dos | `22,867` (`13.73%`, historical `v1.1`: `22,762`), `99.67%` dos |
| **Cohort 2A Matched WES** (`174` somatic, `0.79 Mb`) | `104/174` (`59.77%`, `95%` cluster CI `52.4–67.4%`), `0` FP, `0/1,441` GL | `99/174` (`56.90%`), `0` FP | **`64/174` (`36.78%`)**, `0` FP (`44` `NO_BG`) | `99/174` (`56.90%`), `0` FP | `107/174` (`61.49%`), `0` FP | `111/174` (`63.79%`, historical `v1.1`: `111`), `1` FP (`1.26/Mb`), `0/1,441` GL |
| **Cohort 2A Shared Normal `T1 / T2`** (`174` each) | `102` (`0` FP) / `109` (`1` FP) | `95` (`0` FP) / `100` (`1` FP) | `65` (`0` FP) / `71` (`1` FP) | `95` (`0` FP) / `101` (`1` FP) | `106` (`0` FP) / `113` (`2` FP) | `110` (`3` FP) / `116` (`14` FP = `17.7/Mb`) |
| **Cohort 2A `15x` Low-Power Normal** (`174` somatic) | `5/174` (`0` FP; `102` `UNKNOWN`) | `1/174` (`0` FP; `105` `UNKNOWN`) | `1/174` (`2` FP; `63` `UNKNOWN`, `44` `NO_BG`) | `1/174` (`2` FP; `104` `UNKNOWN`) | `6/174` (`2` FP; `101` `UNKNOWN`) | `1/174` (`2` FP; `112` `UNKNOWN`) |
| **Cohort 2B `200x` WGS `0%` Pure Normal** (`3.23 Mb`, `--min-dp 20`) | **`9` FP** (`2.78/Mb`) | `9` FP (`2.78/Mb`) | `11` FP (`3.40/Mb`) | `11` FP (`3.40/Mb`) | `14` FP (`4.33/Mb`) | **`84` FP** (`25.97/Mb`, historical `v1.1`: `63` at `--min-dp 30`) |
| **Cohort 2B `200x` WGS `20%` Purity** (`130` somatic, `--min-dp 20`) | **`94/130` (`72.31%`, `95%` cluster CI `62.7–80.8%`), `8` FP** (`2.47/Mb`) | `94/130` (`72.31%`), `8` FP | `92/130` (`70.77%`), `10` FP (`3.09/Mb`) | `92/130` (`70.77%`), `10` FP | `91/130` (`70.00%`), `14` FP (`1` contam) | `91/130` (`70.00%`), **`60` FP** (`18.55/Mb`) |
| **Cohort 2B `200x` WGS `100%` Purity** (`130` somatic, `--min-dp 20`) | **`117/130` (`90.00%`, `95%` cluster CI `82.7–95.7%`), `5` FP** (`1.55/Mb`) | `117/130` (`90.00%`), `5` FP | **`28/130` (`21.54%`)**, `6` FP (`82` `NO_BG`) | `105/130` (`80.77%`), `6` FP | `120/130` (`92.31%`), `15` FP (`4.64/Mb`) | `119/130` (`91.54%`), **`83` FP** (`25.66/Mb`; `--min-dp 30`: `110/130`, `57` FP) |
| **Cohort 3A cfDNA `SampleEp` `-Q 25`** (`N=38`, `72` truth) | **`20/72` (`27.78%`, `95%` cluster CI `18.0–39.7%`), `9` `Bf` FP** | `13/72` (`18.06%`), `9` `Bf` FP | `20/72` (`27.78%`), `8` `Bf` FP | `13/72` (`18.06%`), `8` `Bf` FP | `21/72` (`29.17%`), `11` `Bf` FP | `14/72` (`19.44%`), `21` `Bf` FP (`-Q 13`: `13/72`, `19` FP in both `--legacy-model` and `v1.1`) |
| **Cohort 3 `PosDeduped` `SampleEp` `-Q 25`** (`N=78`, `72` truth) | **`28/72` (`38.89%`, `95%` cluster CI `25.0–51.7%`), `12` `Bf` FP** | `13/72` (`18.06%`), `12` `Bf` FP | `28/72` (`38.89%`), `11` `Bf` FP | `13/72` (`18.06%`), `11` `Bf` FP | `28/72` (`38.89%`), `13` `Bf` FP | `14/72` (`19.44%`), `22` `Bf` FP |
| **Cohort 3C UMI-Bg `SampleEp` `-Q 25`** (`N=78`, `72` truth) | **`39/72` (`54.17%`, `95%` cluster CI `41.0–64.8%`), `65` `Bf` FP** | `26/72` (`36.11%`), `65` `Bf` FP | `38/72` (`52.78%`), **`50` `Bf` FP** | `23/72` (`31.94%`), `50` `Bf` FP | `49/72` (`68.06%`), **`177` `Bf` FP** | `35/72` (`48.61%`), **`223` `Bf` FP** |
| **Cohort 4 `24h` FFPE WES** (`174` somatic, `0.79 Mb`) | **`56/174` (`32.18%`, `95%` cluster CI `25.6–39.1%`), `5` FP** (`6.32/Mb`) | `60/174` (`34.48%`), `5` FP | `46/174` (`26.44%`), `5` FP | `54/174` (`31.03%`), `5` FP | `51/174` (`29.31%`), `7` FP (`8.85/Mb`) | `56/174` (`32.18%`), **`13` FP** (`16.44/Mb`) |

### 2. Common-Denominator Stratifications (`4.2`)

Conditioning on fixed truth denominators and common site covariates computed across the complete cohort (`compat` `SIG`, native `--extra-robust` eligibility `1 <= exc < 0.5 * n` with `n - exc > 10` preserving positive-depth `DP <= min_dp` background support, and `INV_REF` orientation) isolates where each solver gains or loses calls, while keeping sample-level sensitivity, negative-control FPs (`SampleBf` in cfDNA, tumour FPs in paired WES/WGS), and background-donor call burden strictly separate (`null` where undefined):

- **Per-sample depth (`Cohort 1` NYGC `166,586` carriers, including `74,658` candidate-skipped at `q0`, `2,108` skipped by the `compat` coverage gate, and `1,884` at `DP = 0`, of which `857` emitted `DP = 0` records carry `FT=NoDepth` and `9,660` carry `FT=LowPower` under `compat`)**: Recall under `compat` vs `profile` vs `--legacy-model` rises from **`19.95%` (`1,381/6,923`) vs `14.36%` (`994`) vs `12.70%` (`879`) at `DP 1–19`** (`25.62%` [`1,165/4,548`] vs `18.56%` [`844`] vs `17.50%` [`796`] on `DP < 20` heterozygotes; `10.95%` [`498/4,548`] in `compat --no-extra-robust`) to `35.77%` (`2,911/8,139`) at `DP 20–29`, `42.95%` (`8,404/19,569`) at `DP 30–49`, `47.22%` (`15,077/31,932`) at `DP 50–99`, and `48.70%` (`11,435/23,481`) at `DP >= 100`.
- **Cohort carrier recurrence (`Cohort 1`, `N = 50`)**: For singletons (`AC = 1`, `3,501` carriers), `compat` (`50.56%`, `1,770`) and `--no-extra-robust` (`50.41%`, `1,765`) closely track `--legacy-model` (`52.90%`, `1,852`), whereas `profile` drops to **`35.08%` (`1,228/3,501`)** because single-carrier `AF > 0.20` exclusions leave `ZERO_BACKGROUND` -> `NO_BACKGROUND`. At `15–24` carriers (`30%–48%` prevalence, `24,247` carriers), `--extra-robust` lifts recall from **`0.11%` (`28/24,247` without exclusion; `7.15%` [`1,734`] in `--legacy-model`) to `49.24%` (`11,940/24,247` in `compat`) and `42.99%` (`10,424` in `profile`)**. Above `--extra-max 0.5` (`>= 25` carriers, `114,447` carriers including `INV_REF` sites), `compat` detects `11.15%` (`12,756`, including `349/40,863` non-inverted carriers above `extra_max`).
- **Dispersion regime and fitted-background support**:
  - On `Cohort 1` NYGC carriers stratified by actual fitted-background support after native exclusion (`fitted_bg_support`), `compat` and `profile` agree closely on interior-dispersion sites (`0.001 < SIG < 9.9`: `11,775/54,134 = 21.75%` vs `11,767/54,134 = 21.74%`, panel non-carrier FPs `68` vs `57`) and on single-support (`8,119/9,972 = 81.42%` vs `8,099 = 81.22%`, `0` panel FPs) or `2–3`-support backgrounds (`13,930/18,227 = 76.42%` vs `13,940 = 76.48%`, `1` FP each; `>= 4`-support: `10,630/55,682 = 19.09%`, `107` FPs vs `10,263 = 18.43%`, `94` FPs). Disagreement concentrates in **`0_zero_background`** (**`6,529/8,047 = 81.14%`** in `compat` vs **`0/8,047 = 0.00%`** in `profile`, `0` panel FPs in either mode).
  - On `Cohort 2B` `20%` WGS (`130` somatic truth), `89/92` (`96.74%`) `SIG = 0.001` sites and `5/16` (`31.25%`) interior sites are detected by `compat`, whereas `0/13` `SIG >= 9.9` sites reach `Q65` at `20%` purity (`12/26 = 46.15%` on `Cohort 3C` UMI `Ep` and `67/70 = 95.71%` in `--legacy-model` / `61/70 = 87.14%` in `compat` on clonal `Cohort 2A` WES).
- **Variant class and unthresholded paired-normal power**:
  - On `Cohort 2B` `20%` WGS (`--min-dp 20`), `compat` detects `66/90` (`73.33%`) SNVs, `6/9` (`66.67%`) homopolymer indels, and `22/31` (`70.97%`) non-homopolymer indels (`100%` purity `DP30` homopolymer indel precision is `100.0%` [`5 TP, 0 FP`] in `compat` vs `75.0%` [`6 TP, 2 FP`] in `--legacy-model`, matching primary and secondary tables identically).
  - Conditioning on unthresholded paired-normal power (`compat` raw `QVAL_minAF >= 65` vs `< 65`): `compat` detects `104/110` (`94.55%`) powered-normal truth sites on `Cohort 2A` (`0/10` when normal `QVAL_minAF < 65`, vs `107/110` and `4/10` in `--legacy-model` where BH Holm rank inflation allowed marginal normals through) and `56/101` (`55.45%`) on `Cohort 4` `24h` FFPE (`0/10` underpowered, vs `53/101` and `2/10` in `--legacy-model`).

### 3. Exploratory Sensitivity at Matched Empirical False-Positive Burden (`4.3`)

Recomputing full calling, power, paired-normal power, and cross-sample contamination decisions across the discrete exploratory `QVAL = 10..150` grid (`results/fig5_issue201_matched_fp_and_abstentions.svg`, top row; `matched_fp_operating_points` reports both common `FP <= target` ceilings and exact `FP == target` grid points without interpolation, and reproduces every primary default-threshold TP/FP point identically) yields:

| Benchmark Cohort (`Callable FP Space`) | Target Empirical FP Ceiling | `v2.0.0` Default (`compat`) | `--solver profile` (default) | `--solver legacy` (`v2` settings) | `--legacy-model` / Historical `v1.1` (`BH / SOR 100`) |
|---|---|---|---|---|---|
| **Cohort 1 `core2000` GIAB `HG001`** (`0.881 Mb`, `2,911` truth) | `<= 2` FPs (`<= 2.27/Mb`)<br>`<= 5` FPs (`<= 5.68/Mb`) | **`754/2,911` (`25.9%`)** at `Q65` (`2` FP)<br>**`769/2,911` (`26.4%`)** at `Q50` (`4` FP) | `656/2,911` (`22.5%`) at `Q50` (`2` FP)<br>`656/2,911` (`22.5%`) at `Q50` (`2` FP) | Unachievable (`min 4` FP)<br>`784/2,911` (`26.9%`) at `Q55` (`5` FP) | Unachievable (`min 3` FP in both)<br>`442/2,911` (`15.2%`) at `Q55` (`5` FP; **`v1.1`: `439/2,911`, `5` FP**) |
| **Cohort 3A cfDNA `SampleEp` `-Q 13`** (`20.6 kb` `SampleBf`) | `<= 10` FPs (`<= 485/Mb`)<br>`<= 20` FPs (`<= 971/Mb`) | **`17/72` (`23.6%`)** at `Q80` (`7` FP)<br>**`31/72` (`43.1%`)** at `Q40` (`18` FP) | `17/72` (`23.6%`) at `Q80` (`7` FP)<br>`31/72` (`43.1%`) at `Q40` (`18` FP) | `17/72` (`23.6%`) at `Q80` (`7` FP)<br>`31/72` (`43.1%`) at `Q40` (`19` FP) | `10/72` (`13.9%`) at `Q60` (`9` FP; **`v1.1`: `10/72`, `9` FP**)<br>`13/72` (`18.1%`) at `Q50` (`19` FP; **`v1.1`: `13/72`, `19` FP**) |
| **Cohort 3A cfDNA `SampleEp` `-Q 25`** (`20.6 kb` `SampleBf`) | `<= 5` FPs (`<= 243/Mb`)<br>`<= 10` FPs (`<= 485/Mb`) | **`11/72` (`15.3%`)** at `Q120` (`5` FP)<br>**`21/72` (`29.2%`)** at `Q60` (`9` FP) | `11/72` (`15.3%`) at `Q120` (`4` FP)<br>`21/72` (`29.2%`) at `Q55` (`10` FP) | `10/72` (`13.9%`) at `Q150` (`4` FP)<br>`16/72` (`22.2%`) at `Q90` (`9` FP) | Unachievable (`min 6` FP at `Q150`)<br>`6/72` (`8.3%`) at `Q100` (`10` FP) |
| **Cohort 3C UMI-Bg `SampleEp` `-Q 25`** (`N=78`, `20.6 kb`) | `<= 10` FPs (`<= 485/Mb`)<br>`<= 20` FPs (`<= 971/Mb`) | `25/72` (`34.7%`) at `Q120` (`8` FP)<br>`35/72` (`48.6%`) at `Q90` (`17` FP) | **`28/72` (`38.9%`)** at `Q100` (`8` FP)<br>`35/72` (`48.6%`) at `Q80` (`19` FP) | Unachievable (`min 12` FP)<br>**`38/72` (`52.8%`)** at `Q120` (`17` FP) | Unachievable (`min 25` FP at `Q150`)<br>Unachievable (`min 25` FP) |
| **Cohort 2B `20%` WGS Dilution** (`3.234 Mb`, `--min-dp 20`) | `<= 1` FP<br>`<= 5` FPs (`<= 1.55/Mb`) | Unachievable (`min 2` FP)<br>**`83/130` (`63.8%`)** at `Q90` (`3` FP) | Unachievable (`min 2` FP)<br>`70/130` (`53.8%`) at `Q90` (`4` FP) | Unachievable (`min 2` FP)<br>`72/130` (`55.4%`) at `Q90` (`5` FP) | Unachievable (`min 2` FP)<br>`52/130` (`40.0%`) at `Q120` (`5` FP) |
| **Cohort 4 `24h` FFPE WES** (`0.791 Mb`) | `<= 5` FPs (`<= 6.32/Mb`)<br>`<= 10` FPs (`<= 12.65/Mb`) | **`67/174` (`38.5%`)** at `Q150` (`2` FP; `56` at `Q65`, `5` FP)<br>`67/174` at `Q150` (`2` FP) | `66/174` (`37.9%`) at `Q150` (`2` FP; `46` at `Q65`, `5` FP)<br>`66/174` at `Q150` (`2` FP) | `77/174` (`44.3%`) at `Q150` (`4` FP)<br>`77/174` at `Q150` (`4` FP) | Unachievable (`min 7` FP at `Q150`)<br>`78/174` (`44.8%`) at `Q120` (`9` FP) |
| **Cohort 2A Fresh-Frozen WES** (`0.791 Mb`) | `0` FPs<br>`<= 1` FP (`<= 1.26/Mb`) | `104/174` (`59.8%`) at `Q65` (`0` FP)<br>`108/174` (`62.1%`) at `Q50` (`1` FP) | `64/174` (`36.8%`) at `Q65` (`0` FP)<br>`67/174` (`38.5%`) at `Q50` (`1` FP) | `107/174` (`61.5%`) at `Q65` (`0` FP)<br>`110/174` (`63.2%`) at `Q50` (`1` FP) | `106/174` (`60.9%`) at `Q65` (`0` FP; **`v1.1`: `107/174`, `0` FP**)<br>**`111/174` (`63.8%`)** at `Q50` (`1` FP; **`v1.1`: `111/174`, `1` FP**) |

- **Verified per-variant transitions in non-monotone paired FFPE calling (`Cohort 4`, Panel C, `ffpe_24h_threshold_transitions`)**: Raising `--min-qval` from `10 -> 65 -> 150` increases `compat` `24h` FFPE somatic recall (`13 -> 56 -> 67 / 174`) while reducing FPs (`14 -> 5 -> 2`):
  - From `Q10 -> Q65` (`13 -> 56`, net `+43`): `12` calls remain `SOMATIC` (`1` drops below threshold), `+25` move from `GERMLINE_CONFIRMED -> SOMATIC` (clearing `10 <= QVAL < 65` FFPE damage or trace reads in the matched `24h` FFPE normal), `+17` move from `UNKNOWN` (normal `StrandBias`) `-> SOMATIC` (once normal `QVAL < 65`, strand-skewed normal reads no longer block a powered negative `0/0`), and only `+2` move from `POSSIBLE_CONTAMINATION_FROM_* -> SOMATIC`.
  - From `Q65 -> Q150` (`56 -> 67`, net `+11`): `36` calls remain `SOMATIC` while `20` `Q65` calls are lost (`11` tumours with `65 <= QVAL < 150` and `9` pairs where normal `QVAL_minAF` falls between `65` and `150`), outweighed by `+28` transitions from `GERMLINE_CONFIRMED -> SOMATIC` (`5–14` ALT reads in `HCC1395BL_FFPE_24h_N` scoring `65 <= QVAL < 150` with normal power `QVAL_minAF >= 328`) and `+3` from normal-`StrandBias` `UNKNOWN -> SOMATIC` (`0` from `POSSIBLE_CONTAMINATION_FROM_*`). Post-filtering a single-threshold VCF by `QVAL` cannot reproduce paired status transitions.
- **Honest limitations and tradeoffs**: On clean fresh-frozen WES (`Cohort 2A`), default `SOR <= 4` trades three strand-skewed somatic SNVs (`108/174` vs `111/174` at `1` FP) for `2.6x–4.3x` lower FFPE false positives in `Cohort 4`. On `Cohort 1` full-exome GIAB `HG001`, `--extra-robust` raises the minimum `Q10..150` FP floor from `12` (`--no-extra-robust` at `Q90`, `374/3,799` TP) to `25` (`compat` at `Q150`, `761/3,799` TP) while more than doubling germline recall (`955` vs `393` at `Q65`). Unachievable low-FP targets (`<= 1` FP on `Cohort 2B`, `<= 2` FPs on `Cohort 3A` `compat`, `< 25` FPs on full-exome `Cohort 1` `compat`) are reported explicitly without interpolation.

### 4. Conflicting Fits, Abstentions, and Why `compat` Remains Default (`4.4`)

Partitioning every truth observation into mutually exclusive outcomes (`results/fig5_issue201_matched_fp_and_abstentions.svg`, bottom row) establishes why `--solver compat` remains the production default and `--solver profile` remains an opt-in sensitivity check:

- **`NO_BACKGROUND` abstention after `--extra-robust` exclusion**: Whenever all carriers exceed `AF > 0.20` and the retained controls contain zero alternate reads, `compat` emits `WARN=ZERO_BACKGROUND` and retains historical scoring, whereas `profile` abstains with `FIT=NO_BACKGROUND` (`FT=NoFit`). That rule alone removes **`6,529` true NYGC germline carriers** (`39,208 -> 32,302`, `95%` cluster-bootstrap recall diff `+4.15%` [`+3.69%` to `+4.63%`], saving `13` panel non-carrier FPs), **`41 / 174` clonal `Cohort 2A` somatic WES variants** (`104 -> 64`, `95%` cluster-bootstrap diff `+22.99%` [`+16.67%` to `+29.67%`], saving `0` FPs), and **`82 / 130` clonal `Cohort 2B` `100%` WGS somatic variants** (`117 -> 28`, `95%` cluster-bootstrap diff `+68.46%` [`+59.68%` to `+77.05%`], adding `1` FP). Disabling `--extra-robust` (`profile --no-extra-robust`) avoids `NO_BACKGROUND` on clonal pairs (`99/174` on `Cohort 2A`, `105/130` on `Cohort 2B` `100%`) at the cost of collapsing recurrent germline and cfDNA spike-in detection (`39,208 -> 16,363` on NYGC with `15,496` `ModelConflict` carriers; `28/72 -> 13/72` on `Cohort 3` `N=78` cfDNA).
- **Multi-root `ModelConflict` and secondary-root `LowPower`**: On non-zero sparse backgrounds, `profile` identifies genuine multi-root ambiguity (`chr7:82151607:AG>A` in `Cohort 2B` `5%` at `8/236` reads: `SIG = 0.001` vs `1.421`; `chr10:43119646:C>T` in `Cohort 3A` `SampleDf` at `15/2,813` reads: `SIG = 0.001` vs `0.568` vs `2.507`; `chr1:111981621:C>T` and `chr3:48584903:A>T` in `Cohort 4` `24h` FFPE where secondary `SIG = 4.16..10` roots drop FFPE normal power below `Q65`, turning `4` `SOMATIC` calls into `UNKNOWN`). Only in `Cohort 3C` UMI-background cfDNA (`65 -> 50` `SampleBf` FPs, `39 -> 38 / 72` TP) does `profile` materially improve specificity at minimal sensitivity cost, confirming its value as a diagnostic sensitivity analysis rather than a default replacement.

### 5. Same-Carrier Genotype Dosage Forensics (`4.5`)

Comparing `v2.0.0` binomial LLR (`0.5` vs `1 - clamp(ERR, 1e-3, 0.05)`) against `--legacy-gt` (`75%` allele-fraction cutoff) on the **exact same `39,182` detected NYGC 50-donor WES carriers** explains both the overall improvement (`95%` locus-cluster bootstrap net error change `-40` [`-62` to `-18`]) and the `DP >= 20` subgroup shift:

| Carrier Subgroup (`Cohort 1` NYGC) | Shared True Carriers (`Het / Hom`) | Historical `75%` Rule (`het->hom / hom->het`, Total) | `v2.0.0` Binomial LLR (`het->hom / hom->het`, Total) | Net Error Change & Concordance (`95%` Cluster Bootstrap) |
|---|---:|---:|---:|---|
| **All shared carriers** | `39,182` (`28,655 / 10,527`) | `97 / 62` (`159`) | **`20 / 99` (`119`)** | **`-40` (`-25.2%`, `[-62, -18]`)**, `99.594% -> 99.696%` |
| **Low depth (`DP < 20`)** | `1,372` (`1,156 / 216`) | `69 / 7` (`76`) | **`15 / 12` (`27`)** | **`-49` (`-64.5%`, `[-62, -35]`)**, `94.461% -> 98.032%` |
| **Depth `DP >= 20` (all variants)** | `37,810` (`27,499 / 10,311`) | `28 / 55` (`83`) | `5 / 87` (`92`) | `+9` (`+10.8%`, `[-8, +26]`), `99.780% -> 99.757%` |
| **`DP >= 20` SNVs (all)** | `36,719` (`26,556 / 10,163`) | `28 / 24` (`52`) | **`5 / 35` (`40`)** | **`-12` (`-23.1%`, `[-26, +1]`)**, `99.858% -> 99.891%` |
| **`DP >= 20` SNVs outside MHC `chr6`** | `30,274` (`21,686 / 8,588`) | `14 / 16` (`30`) | **`0 / 22` (`22`)** | **`-8` (`-26.7%`)**, `99.901% -> 99.927%` (`0` `het->hom`) |
| **`DP >= 20` SNVs inside MHC `chr6`** | `6,445` (`4,870 / 1,575`) | `14 / 8` (`22`) | **`5 / 13` (`18`)** | **`-4` (`-18.2%`)**, `99.659% -> 99.721%` |
| **`DP >= 20` Indels** | `1,091` (`943 / 148`) | `0 / 31` (`31`) | `0 / 52` (`52`) | **`+21`** (`+67.7%`, `[+9, +34]`), `97.159% -> 95.234%` |

At `DP >= 20`, binomial LLR **reduces SNV dosage errors by `23.1%` (`52 -> 40`)** and eliminates non-MHC `het_called_hom` overcalls (`14 -> 0` across `21,686` heterozygotes). The `+9` net difference at `DP >= 20` comes exclusively from **`+21` homozygous indels (`31 -> 52` among `148` homozygous indel carriers)** whose observed exome `FORMAT/AF` falls between `0.7577` and `0.8977` (`21/21` within `0.75 <= AF < 0.90`, e.g. `chr6:31138723:TC>T` at `264/309 = 85.4%` and `chr6:31139946:AC>A` at `79/88 = 89.8%`), below the `~0.90` binomial LLR crossover at `ERR ~ 10^-3`. This pattern is consistent with the hypothesis that short reads or capture fragments terminating near indel junctions retain residual reference-aligned reads (`10%–25%` apparent `RO`). [USAGE.md](../../USAGE.md#scores-and-genotypes) advises inspecting `FORMAT/AF` alongside `GT` or passing `--legacy-gt` when short-read homozygous indel dosage is critical.
