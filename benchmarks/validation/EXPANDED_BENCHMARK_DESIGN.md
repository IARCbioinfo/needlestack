# Expanded Needlestack Benchmark Suite Design (R2)

This document specifies the expanded multi-sample benchmark suite designed to close the six empirical gaps identified during the pre-release validation of Needlestack `v2.0.0` (`553c3f3` vs `v1.1`).

## 1. Gaps in the Initial Four-Cohort Suite (`Cohorts 1, 2A, 2B, 3A/3B`)

While the initial 137-run suite established zero regressions against `v1.1` across `N = 30..50` donors, the empirical follow-up (`N = 78` cfDNA, BQ/BAQ sweeps, `N = 15..1,000` scaling, and external caller comparisons) exposed six structural restrictions:

1. **Sparse low-VAF indel, MNV, and homopolymer coverage in deep targeted panels**:
   - `Cohort 3A` covers `94,801 bp` (`285` shared Roche AVENIO targets) and only `20,602 bp` of verified wild-type `KnownNegatives_hg38` (`SampleBf`), containing **`51` rare SNVs and only `1` rare somatic indel** (`52` non-polymorphic spike-ins; `73` total non-`SampleB` spike-ins) against `1` synthetic cell-line background (`SampleBf`).
   - Intersecting the FDA/SEQC2 `PRJNA677999` `Extended_Indels` (`SampleEfIS`) spike-in set with `cohort3_avenio_shared_hg38.bed` yields **`0` variants**, because those extended indels target wider panels (`IDT xGen` / `Illumina TST170` / `BCR`). Multi-nucleotide variants (MNVs) and homopolymer indels `< 2%` VAF remain largely untested in targeted cfDNA.
2. **Single biological truth background in somatic cohorts (`Cohorts 2A & 2B`)**:
   - Both somatic cohorts rely solely on the `HCC1395 / HCC1395BL` breast cancer cell line (`SEQC2 v1.2.1`), and `Cohort 3A` relies on a single commercial cfDNA mixture (`SampleA–E`). Independent truth sets and real multi-patient recurrent cancer hotspot cohorts are needed to test `--extra-robust` and future carrier-mixture models (`v2.1.0`) on genuine recurrent drivers vs recurrent technical artifacts.
3. **Cross-protocol batch dispersion (`Cohort 2B`)**:
   - `Cohort 2B` pairs `200×` `SEQC2 SPP` WGS mixtures with `30×` `NYGC` 1000 Genomes WGS controls. That `~6.7×` depth/protocol mismatch caused `94.7%` (`54/57`) of `100%` purity false positives at `QVAL >= 50` via `SIG = 0.001` clamping. Matched-protocol controls are required to separate intrinsic caller specificity from cross-protocol batch artifacts.
4. **No FFPE or chemically damaged DNA cohort**:
   - Formalin-fixed paraffin-embedded (FFPE) DNA introduces cytosine deamination (`C>T` / `G>A`), strand-specific lesions, and lowered local base qualities. Neither `Cohort 1–3` nor `v1.1` tested Needlestack's default `SOR <= 4/10` and `BAQ + -Q` settings on real FFPE time-course sequencing.
5. **No matched UMI / duplex vs position-deduped library comparison**:
   - `Cohort 3A` used `PosDeduped` AVENIO BAMs only, leaving unanswered how UMI consensus (`Deduped` BAMs, `IDT xGen`/`TST170` UMIs, or `SMaHT NanoSeq` / `DupCaller` duplex molecules) shifts Needlestack's background `ERR`/`SIG`, `SIG = 0.001` floor collapse, and ultra-low-VAF specificity.
6. **Limited real cohort sizes (`N = 30..78`)**:
   - Empirical-Bayes partial pooling (`#202`), `--extra-robust` stability, and cohort-size invariance of `--p-adjust none` vs `--p-adjust bh` need real targeted cohorts at `N >= 100..500` rather than simulations alone.

---

## 2. Expanded Benchmark Architecture

| Gap Addressed | Cohort / Resource | Design & Sample Composition | Primary Endpoints & Controls |
|---|---|---|---|
| **1. Difficult low-VAF indels, MNVs & homopolymers** | **`PRJNA677999` Wider Panels (`IDT xGen`, `TST170`) + `SMaHT COLO829BLT50` + Synthetic/GIAB Homopolymers** | Evaluate `PRJNA677999` `Extended_Indels` (`SampleEfIS`) on `IDT xGen` / `TST170` targets where spike-in indels actually lie; pair `SMaHT COLO829BLT50` (`2%` tumour DNA mixture, `~1%` clonal VAF) SNV + indel reference sets and `negative_control_nonvariant_sites`; include GIAB `HG001`/`HG008` and SEQC2 homopolymer indels + phased MNVs. | Left-aligned normalized indel recall (`1%–10%` VAF), MNV representation handling (noting count-based SNV decomposition vs haplotype callers), and homopolymer `FP/Mb`. |
| **2. Multiple independent truth sets & recurrent hotspots** | **`SMaHT COLO829` + Multi-Donor `GIAB` (`HG001–HG007`) + Clinical Hotspot Panels** | Add `COLO829/COLO829BL` alongside `HCC1395/HCC1395BL`; construct controlled mixtures/clinical cohorts carrying genuine recurrent hotspots (`3%–15%` prevalence) alongside prevalence-matched recurrent artifacts (`3%–15%`). | Hotspot vs artifact separation under `--extra-robust` (`--extra-min 0`, `--extra-max 0.5`) and future `v2.1.0` carrier-mixture models; ensure zero BAM duplication across mixtures. |
| **3. Matched-protocol controls** | **Matched-Depth `30×` WGS & Matched-Protocol WES Arms** | Downsample `SEQC2 SPP` `200×` mixtures to `30×` to match `NYGC` `30×` 1000G WGS controls (plus `SEQC2` `HCC1395` FFPE vs fresh-frozen WES within the same `SRP162370` capture protocol). | Quantifies reduction in `SIG = 0.001` boundary clamping and `FP/Mb` when depth and library prep match background controls. |
| **4. FFPE / damaged DNA (`Cohort 4`)** | **`SRP162370` SEQC2 `HCC1395 / HCC1395BL` FFPE WES Time-Course** *(Executed in M3b)* | `HCC1395` & `HCC1395BL` WES after **`1h, 2h, 6h, 24h` formalin fixation** paired against matched FFPE or fresh-frozen `HCC1395BL` (`WES_IL_N_1`) within a `N = 30` WES cohort (`1000G` + `SEQC2` controls). | `C>T`/`G>A` damage `FP/Mb` across fixation hours (`24h` FPs cut `13 -> 5` default, `3` at `-Q 25`; `0` germline leakage across all 18 runs); somatic recall vs `--legacy-model`; `SOR <= 4/10` and `BAQ` vs `-B` impact. |
| **5. UMI / duplex vs non-UMI matched libraries (`Cohort 3C` + Duplex)** | **`Cohort 3C` (`PRJEB45628` `Deduped` vs `PosDeduped`, `N = 76` matched donors) + `PRJNA677999` + `SMaHT NanoSeq` / `DupCaller`** *(Cohort 3C Executed in M3b)* | Compare matched `Deduped` (UMI-collapsed) vs `PosDeduped` BAMs on the exact same `76` clinical cfDNA donors (`cohort3_avenio_shared_hg38.bed`); extend to `PRJNA677999` `IDT xGen` UMI vs `AVENIO`, `SMaHT` `NanoSeq-Hpy`/`MBN`, and `DupCaller` (`PRJNA1262723`, `SRR33558055–8060`). | Background `ERR` drops `30–50×` (`0.000221 -> 4.3e-6`), `SampleEp` recall reaches `43/72` (`59.7%`), and `-Q 25` cuts `SampleBf` FPs `4.3×` (`282 -> 66`) on the `SIG = 0.001` floor; simplex/duplex `AO = 1` extensions reserved for `v2.1.0`. |
| **6. Larger `N = 100..500` real targeted cohorts (`Cohort 3C` Scaling)** | **`Cohort 3C` (`N = 125` unique donors) & Roadmap to `N = 200..500`** *(N=125 Executed in M3b)* | Combine `76` `PRJEB45628 Deduped` + `47` `PRJEB110902 Deduped` + SEQC2 controls (`126` BAMs); roadmap adds public `PRJNA1260986` / larger clinical targeted panels (`N = 200..500`) and controlled `Targeted NanoSeq` (`EGAD00001015618`, subject to access approval). | `N = 125` runs in `~31.6 min` (`1.3 GB` RSS); `-Q 25` cuts `SampleBf` FPs `4.8×` (`276 -> 58`) while retaining `32/72` `Ep` and `59/72` `Df`; evaluates `--p-adjust none` vs `bh`, `--extra-robust`, and `SIG = 0.001` floor collapse (`#202`). |

---

## 3. Execution & Normalization Principles

1. **Strict no-duplication & protocol matching**: Never duplicate BAMs or include multiple dilutions of the same donor in one background fit. Keep `Cohort 3C` (`Deduped` vs `PosDeduped`) separated by deduplication mode in model fits.
2. **Pre-registered callable regions & `bcftools norm`**: Normalize all truth and query VCFs with `bcftools norm -f Homo_sapiens_assembly38.fasta -m -any`, stratify SNVs vs indels vs MNVs, and report 100-kb block-bootstrap or locus-level Wilson `95%` confidence intervals alongside abstention counts (`LowPower`, `StrandBias`, `ModelConflict`, `NoFit`).
3. **Baseline preservation**: Store `v2.0.0` re-validation and `Cohort 3C`/`Cohort 4` results in separate versioned JSON/TSV outputs under `benchmarks/validation/results/` while preserving the `553c3f3` vs `v1.1` baseline `validation_summary.json` for direct regression tracking.
4. **Separation of `v2.0.0` vs `v2.1.0` hypotheses**: Use `Cohorts 3C` and `4` to verify `v2.0.0` (`--p-adjust none`, `--min-qval 65`, KKT fix, `--extra-robust`, `SOR 4/10`, `#130` dosage, 2D + `4 MiB` cache) now, and as the held-out testbed for `v2.1.0` (`#202` empirical-Bayes partial pooling, leave-donor-out carrier-mixture likelihood, fragment/`BBQ`/`--model standard|umi|duplex` extensions, `M x N` FDR calibration, and multi-SNP contamination estimation).
