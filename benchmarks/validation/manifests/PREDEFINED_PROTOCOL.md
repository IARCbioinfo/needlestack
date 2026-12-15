# Predefined Scientific Validation Protocol for Needlestack v2.0.0

Locked prior to executing any variant-calling comparisons on evaluation cohorts.
Repository commit under test: `553c3f38402c869aa1cdc9ccb9a7ab0f5fa1576b` (`codex/native-cli`).
Historical comparator: git tag `v1.1` (`9d8d7b888b7d7d959680cb46c2d0a911d3d696fe`) executed via Nextflow DSL1 (`22.10.8`), `samtools mpileup`, `mpileup2readcounts` (`019f7d8`), and `bin/needlestack.r`.
Shared human reference genome: `GRCh38` (`/data/references/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta`).

## 1. Cohort Design Principles

1. Every cohort run contains at least `N >= 29` genuinely distinct human donors sequenced with a comparable protocol and aligned with BWA-MEM to `GRCh38`.
2. Zero BAM duplication is permitted. Technical replicates or multiple dilutions of the same biological tumour/reference mixture are never combined into the same background fit (except in the dedicated shared-normal test explicitly designed to test two tumour biopsies sharing one matched normal, `#197`).
3. Callable evaluation intervals and truth sets are established exclusively from external benchmark definitions (`GIAB NIST v4.2.1`, `NYGC 30x 1000G phased WGS panel`, `SEQC2 HCC1395 v1.2.1`, and `SEQC2 Oncopanel/Liquid Biopsy CTR + KnownPositives + KnownNegatives`) intersected with target capture/panel intervals prior to calling.
4. Variants outside high-confidence callable truth regions are excluded from sensitivity/FP denominators and reported separately as unverified/outside-truth calls rather than assumed false.

## 2. Evaluation Cohorts

### Cohort 1: Multi-Sample Germline SNVs, Difficult Indels, Low-Depth Genotypes, Dosage (`#130`), and `INV_REF`
- **Samples (`N = 50` unrelated donors):** `NA12878` (`GIAB HG001`) plus `49` unrelated 1000 Genomes donors (`1000genomes.exome.GRCh38DH`, Illumina paired-end exome capture, BWA-MEM `GRCh38DH`).
- **Target panel:** Coding exons `+/- 50 bp` intronic splice flanks across an expanded panel of cancer and medically actionable autosomal genes (`~3.0-3.5 Mb`, `cohort1_expanded_exome_hg38.bed`), capturing both coding variants and near-splice homopolymer/repeat indels while providing thousands of BED interval boundaries to test `#200`.
- **Independent truth standards:**
  1. **GIAB NIST v4.2.1 (`HG001` / `NA12878`):** Evaluated strictly within `cohort1_expanded_exome_hg38.bed n HG001_GRCh38_1_22_v4.2.1_benchmark.bed`. Every `HG001` PASS positive genotype outside GIAB v4.2.1 truth within this high-confidence BED is a confirmed false positive (`FP/Mb`).
  2. **NYGC 30x High-Coverage WGS Phased Panel (`20220422_3202_phased_SNV_INDEL_SV`):** Independent 30x PCR-free WGS genotypes across all `50` donors, stratified by variant class (`SNV`, `INS`, `DEL`), site depth (`<20x`, `20-29x`, `30-49x`, `50-99x`, `>=100x`), and cohort allele count (`1/50` singleton, `2-4/50` low-recurrent, `5-24/50` polymorphic, `25-49/50` major allele / `INV_REF`).
- **Sub-experiments:** Cohort-size sensitivity subsampling (`N = 15`, `N = 30`, `N = 50` distinct donors always retaining `NA12878`).

### Cohort 2: Matched Tumour-Normal Somatic Calling and Low-VAF Somatic Dilution Series (`--pairs`)
- **Cohort 2A (Matched WES Exome, `N = 30` distinct donors):**
  - `WES_IL_T_1` (`HCC1395` breast cancer) paired with `WES_IL_N_1` (`HCC1395BL` matched normal) from `SEQC2 Somatic_Mutation_WG`, embedded with `28` unrelated 1000 Genomes Illumina exome background donors across `chr1, chr3, chr7, chr11, chr17` coding exons (`13.41 Mb` target; `12.97 Mb` inside `High-Confidence_Regions_v1.2.bed`, containing `180` high-confidence somatic SNVs and `8` somatic indels plus `>6,000` `HCC1395BL` germline variants).
  - **Paired-mode stress sub-experiments on Cohort 2A:**
    1. Standard 1-tumour / 1-normal (`WES_IL_T_1` vs `WES_IL_N_1`).
    2. Shared matched normal (`WES_IL_T_1` + `WES_IL_T_2` both paired to `WES_IL_N_1`, `#197`) plus an unpaired positive carrier to test contamination warnings (`POSSIBLE_CONTAMINATION_FROM_*`).
    3. Underpowered matched normal (`WES_IL_N_1` randomly subsampled to `~15x` mean depth) to measure false somatic leakage of true germline variants vs `GERMLINE_UNCONFIRMED` / `UNKNOWN` abstention.
- **Cohort 2B (200x WGS Purity Titration Series `0%` to `100%` and Difficult Somatic Indels, `N = 30` distinct donors per dilution run):**
  - `SEQC2 SPP 200X` BWA-MEM alignments (`SPP_GT_0-1` `0%` pure normal negative control, `SPP_GT_1-19` `5%` tumour purity [expected VAF `~1-3%`], `SPP_GT_1-9` `10%` purity [VAF `~2-6%`], `SPP_GT_1-4` `20%` purity, `SPP_GT_1-1` `50%` purity, `SPP_GT_1-0` `100%` purity), each paired individually with an independent `HCC1395BL` normal BAM (`WGS_IL_N_1`) alongside `28` unrelated 1000 Genomes `30x` PCR-free Illumina NovaSeq WGS donors (`1000genomes.high_coverage.GRCh38DH`).
  - **Target panel:** Deterministic, caller-blinded `2.5 Mb` WGS benchmark panel (`cohort2b_wgs_tiles_hg38.bed`) constructed prior to calling from `High-Confidence_Regions_v1.2.bed` intervals on `chr1-chr22` enriched for balanced SNV and somatic indel truth representation plus mutation-free negative-control tiles.

### Cohort 3: Ultra-Deep Targeted cfDNA Liquid Biopsy (`2,000x-60,000x+`)
- **Cohort 3A (`PosDeduped` Ultra-Deep cfDNA, `N = 36` distinct donors per run, median depth `~2,000x`):**
  - `35` distinct human plasma cfDNA donors from `PRJEB45628` (`16` benign-lung-disease negative controls + `19` early-stage lung cfDNA samples, Roche AVENIO ctDNA kit, Illumina NextSeq 550) combined with FDA/SEQC2 Liquid Biopsy (`PRJNA677999`) Roche AVENIO ctDNA reference controls (`SRR13209642` `SampleBf_ROC2` `0%` negative control, and in separate single-mixture evaluation runs: `SRR13209596` `SampleEp_ROC2` `0.4-2.5%` VAF mixture and `SRR13209610` `SampleDf_ROC2` `0.1-0.5%` VAF mixture).
  - **Callable target BED:** `cohort3_avenio_shared_hg38.bed` (`285` shared Roche AVENIO intervals, `94,801 bp`), evaluated for sensitivity against `KnownPositives_hg19ToHg38.vcf.gz` (`101` truth variants in `shared n CTR_hg38`) and for specificity/FP rate in `SampleBf_ROC2` within `shared n KnownNegatives_hg38.bed` (plus call burden in the `16` benign human plasma controls).
- **Cohort 3B (`Sorted` Raw Pre-Dedup Ultra-Deep cfDNA, `N = 30` distinct `PRJEB45628` donors, depths `20,000x-100,000x+`):**
  - Directly evaluates historical `v1.1` (`samtools mpileup -d 50000` pre-filter read cap) vs `v2` (`-d 0` unlimited default and `-d 50000` post-filter cap) in ultra-deep targeted cfDNA sequencing.

## 3. Caller Configurations and Evidence-vs-Fitting Decomposition

1. **Primary end-to-end comparison (documented defaults):**
   - `v1.1_default`: `needlestack.nf` (`v1.1`) with `--bed <target.bed>` (exposing historical `#200` 1-bp BED shift, `-d 50000`, junction overlap `#198`, `--sb-snv` on indels, paired normal power bug `#197`, etc.).
   - `v2_compat_default`: `needlestack call` (`553c3f3`) with `-L <target.bed>` (`--solver compat`, `-d 0`).
2. **Controlled matched-interval comparisons (matching exact 1-based genomic coordinates by passing `+1`-shifted BED to `v1.1`):**
   - `v1.1_matched`
   - `v2_compat` (default `--solver compat`)
   - `v2_legacy` (`--solver legacy`)
   - `v2_profile` (`--solver profile`)
   - `v2_compat_extra` (`--solver compat --extra-robust`)
   - `v2_profile_extra` (`--solver profile --extra-robust`)
3. **Read-evidence vs statistical-fitting isolation:**
   - Run `needlestack annotate` (`compat`, `legacy`, `profile`) on count-only VCFs exported from both `v1.1` (`mpileup2readcounts`) and `v2` (`--min-qval 0`) to partition every discrepancy into: (i) BED interval boundary, (ii) alignment/BAQ/indel junction counting, (iii) NB regression solver, or (iv) strand/power/paired classification.

## 4. Predefined Metrics, Normalization, and Release Decision Criteria

- **Indel representation matching:** Left-align and normalize both truth and query VCFs against `Homo_sapiens_assembly38.fasta` using `bcftools norm -f <ref> -m -any`. Report exact normalized `(CHROM, POS, REF, ALT)` matches primarily, plus `+/- 5 bp` same-type indel locus equivalence for complex multiallelic/homopolymer representations (explicitly inspected and tabulated).
- **Carrier vs dosage evaluation (`#130`):** Evaluate carrier recall/precision (`GT` contains ALT; or for `INV_REF`, `GT` differs from cohort major allele as appropriate to reference genotype) separately from diploid dosage concordance (`0/1` vs `1/1` among detected true carriers).
- **Abstentions vs false calls:** Tabulate `LowPower`, `ModelConflict`, `StrandBias`, and `NoFit` / unemitted sites separately from `PASS` `0/0` negatives and `PASS` false positives.
- **Matched false-positive burden comparison:** Sweep `--min-qval` (`0` / `10` to `150`) to compare sensitivity of `v1.1`, `v2 compat`, `v2 legacy`, and `v2 profile` at identical empirical FP counts / FP/Mb.
- **Uncertainty quantification:** Report `95%` Wilson score intervals for proportions and cluster-bootstrap `95%` confidence intervals resampling genomic loci/genes (`B = 2,000` replicates) to account for within-locus correlation across samples.
- **Predefined release criterion:** No unexplained material regression in sensitivity, precision/FP burden, genotype dosage, or somatic classification in `v2 (--solver compat)` relative to `v1.1`, and empirical confirmation that deliberate fixes (`#197`, `#198`, `#199`, `#200`, strand limits, power underflow) behave as intended on real human sequencing data. Any newly discovered silent scientific defect in `v2` triggers `REQUEST CHANGES BEFORE RELEASE`; inherited methodological limitations of the 2020 negative-binomial estimator (`SIG=0.001` boundary fallback, 75% dosage heuristic, common-variant overdispersion) are quantified and evaluated for whether they allow `APPROVE WITH DOCUMENTED LIMITATIONS` or preclude release.
