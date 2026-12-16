#!/usr/bin/env python3
"""Stage public GRCh38 human sequencing cohorts and benchmark truth sets (Python 3.10+)."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MANIFESTS = HERE / "manifests"
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
CHR_ORDER = {f"chr{i}": i for i in range(1, 23)}

TRUTH_URLS = {
    "giab_hg001/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
    "giab_hg001/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi",
    "giab_hg001/HG001_GRCh38_1_22_v4.2.1_benchmark.bed": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.bed",
    "seqc2_hcc1395/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz",
    "seqc2_hcc1395/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz.tbi": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/v1.2.1/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz.tbi",
    "seqc2_hcc1395/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/v1.2.1/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz",
    "seqc2_hcc1395/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz.tbi": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/v1.2.1/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz.tbi",
    "seqc2_hcc1395/High-Confidence_Regions_v1.2.bed": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/release/v1.2/High-Confidence_Regions_v1.2.bed",
    "seqc2_lbx/CTR_hg38.bed.gz": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/technical/working_group/Oncopanel/Truth_Region_VCF/CTR_hg38.bed.gz",
    "seqc2_lbx/KnownPositives_hg19ToHg38.vcf.gz": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/technical/working_group/Oncopanel/Truth_Region_VCF/KnownPositives_hg19ToHg38.vcf.gz",
    "seqc2_lbx/KnownNegatives_hg38.bed.gz": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/technical/working_group/Oncopanel/Truth_Region_VCF/KnownNegatives_hg38.bed.gz",
}
UCSC_REFFLAT_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refFlat.txt.gz"
LIVE_HASH_MAX_BYTES = 2 * 1024 * 1024
DIGEST_CACHE_SCHEMA = 2


def sha256_file(path: Path) -> str:
    with path.open("rb") as fh:
        if hasattr(hashlib, "file_digest"):
            return hashlib.file_digest(fh, "sha256").hexdigest()
        h = hashlib.sha256()
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


class DigestCache:
    """Persistent SHA-256 and BAM @RG cache keyed by resolved path and (dev, ino, size, mtime_ns, ctime_ns)."""

    _SIG_KEYS = ("dev", "ino", "size", "mtime_ns", "ctime_ns")

    def __init__(self, cache_path: Path | None = None, trust_persisted: bool = True):
        self.cache_path = cache_path
        self.trust_persisted = trust_persisted
        self.entries: dict[str, dict] = {}
        self._mem_sha: dict[tuple, str] = {}
        self._mem_samples: dict[tuple, list[str]] = {}
        self.dirty = False
        if trust_persisted and cache_path and cache_path.exists():
            try:
                data = json.loads(cache_path.read_text())
                if (
                    isinstance(data, dict)
                    and data.get("schema") == DIGEST_CACHE_SCHEMA
                    and isinstance(data.get("files"), dict)
                ):
                    for k, v in data["files"].items():
                        if isinstance(v, dict) and all(
                            isinstance(v.get(sk), int) and not isinstance(v.get(sk), bool)
                            for sk in self._SIG_KEYS
                        ):
                            self.entries[k] = v
            except json.JSONDecodeError:
                self.entries = {}

    def _stat_sig(self, st) -> dict:
        return {
            "dev": st.st_dev,
            "ino": st.st_ino,
            "size": st.st_size,
            "mtime_ns": st.st_mtime_ns,
            "ctime_ns": st.st_ctime_ns,
        }

    def _sig_matches(self, cur: dict | None, sig: dict) -> bool:
        return isinstance(cur, dict) and all(
            isinstance(cur.get(k), int) and not isinstance(cur.get(k), bool) and cur.get(k) == v
            for k, v in sig.items()
        )

    def digest(self, path: Path) -> str:
        resolved = path.resolve()
        if not resolved.exists():
            return "missing"
        st = resolved.stat()
        mkey = (str(resolved), st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
        if st.st_size >= (1 << 20) and mkey in self._mem_sha:
            return self._mem_sha[mkey]
        if st.st_size <= LIVE_HASH_MAX_BYTES:
            val = sha256_file(resolved)
            if st.st_size >= (1 << 20):
                self._mem_sha[mkey] = val
            return val
        key = str(resolved)
        sig = self._stat_sig(st)
        cur = self.entries.get(key)
        if self.trust_persisted and self._sig_matches(cur, sig) and cur.get("sha256"):
            self._mem_sha[mkey] = cur["sha256"]
            return cur["sha256"]
        val = sha256_file(resolved)
        prev_rg = cur.get("rg_samples") if (self.trust_persisted and self._sig_matches(cur, sig)) else None
        self.entries[key] = {**sig, "sha256": val, "rg_samples": prev_rg}
        self._mem_sha[mkey] = val
        self.dirty = True
        return val

    def bam_samples(self, bam_path: Path) -> list[str]:
        resolved = bam_path.resolve()
        if not resolved.exists():
            return [bam_path.stem]
        st = resolved.stat()
        small_sha = sha256_file(resolved) if st.st_size <= LIVE_HASH_MAX_BYTES else None
        mkey = (str(resolved), st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns, small_sha)
        if mkey in self._mem_samples:
            return self._mem_samples[mkey]
        key = str(resolved)
        sig = self._stat_sig(st)
        cur = self.entries.get(key)
        if (
            self.trust_persisted
            and self._sig_matches(cur, sig)
            and isinstance(cur.get("rg_samples"), list)
            and (small_sha is None or cur.get("sha256") in (None, small_sha))
        ):
            self._mem_samples[mkey] = cur["rg_samples"]
            return cur["rg_samples"]
        samples: list[str] = []
        sam_bin = shutil.which("samtools")
        if sam_bin:
            p = subprocess.run([sam_bin, "view", "-H", str(resolved)], capture_output=True, text=True)
            if p.returncode == 0:
                seen = set()
                for ln in p.stdout.splitlines():
                    if ln.startswith("@RG\t"):
                        for tok in ln.split("\t")[1:]:
                            if tok.startswith("SM:"):
                                sm = tok[3:]
                                if sm not in seen:
                                    seen.add(sm)
                                    samples.append(sm)
        if not samples:
            samples = [bam_path.stem]
        self._mem_samples[mkey] = samples
        prev_sha = (
            small_sha
            if small_sha is not None
            else (cur.get("sha256") if (self.trust_persisted and self._sig_matches(cur, sig)) else None)
        )
        self.entries[key] = {**sig, "sha256": prev_sha, "rg_samples": samples}
        self.dirty = True
        return samples

    def record(self, path: Path, sha256_hex: str | None = None):
        resolved = path.resolve()
        if not resolved.exists():
            return
        st = resolved.stat()
        if st.st_size <= LIVE_HASH_MAX_BYTES:
            return
        sig = self._stat_sig(st)
        cur = self.entries.get(str(resolved))
        prev_rg = cur.get("rg_samples") if (self.trust_persisted and self._sig_matches(cur, sig)) else None
        self.entries[str(resolved)] = {**sig, "sha256": sha256_hex or sha256_file(resolved), "rg_samples": prev_rg}
        self.dirty = True

    def save(self):
        if not self.trust_persisted or not self.cache_path or not self.dirty:
            return
        self.cache_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.cache_path.with_name(f"{self.cache_path.name}.{os.getpid()}.tmp")
        tmp.write_text(json.dumps({"schema": DIGEST_CACHE_SCHEMA, "files": self.entries}, indent=2, sort_keys=True))
        tmp.replace(self.cache_path)
        self.dirty = False


def reference_fasta_sha256(ref_fasta: Path, cache: DigestCache | None = None) -> str:
    """Return full-content SHA-256 of the reference FASTA (live-hashed for <=2 MiB, stat-cached for staged genomes)."""
    resolved = ref_fasta.resolve()
    if not resolved.exists():
        return "missing"
    return cache.digest(resolved) if cache is not None else sha256_file(resolved)


def format_bwa_read_group(sample: str) -> str:
    """Return an escaped @RG string suitable for BWA 0.7.x `bwa mem -R`."""
    return f"@RG\\tID:{sample}\\tSM:{sample}"


def run_retry(cmd: list[str], retries: int = 3):
    for attempt in range(1, retries + 1):
        res = subprocess.run(cmd)
        if res.returncode == 0:
            return
        print(f"[WARN] attempt {attempt}/{retries} failed (rc={res.returncode}): {cmd}", flush=True)
        time.sleep(4 * attempt)
    raise RuntimeError(f"Command failed after {retries} retries: {cmd}")


def run_pipe(stages: list[list[str]], stdout_path: Path | None = None):
    """Execute a multi-stage subprocess pipeline without shell=True (safe for spaces in paths)."""
    procs = []
    out_fh = stdout_path.open("wb") if stdout_path else None
    try:
        prev_out = None
        for idx, cmd in enumerate(stages):
            is_last = idx == len(stages) - 1
            p = subprocess.Popen(
                cmd,
                stdin=prev_out,
                stdout=(out_fh if (is_last and out_fh) else (None if is_last else subprocess.PIPE)),
            )
            if prev_out is not None:
                prev_out.close()
            prev_out = p.stdout
            procs.append((cmd, p))
        failed = []
        for cmd, p in procs:
            rc = p.wait()
            if rc != 0:
                failed.append((cmd, rc))
        if failed:
            raise RuntimeError(f"Pipeline stage(s) failed: {failed}")
    finally:
        if out_fh:
            out_fh.close()


def merge_gap(ivs, gap: int = 0):
    ivs = sorted(set(ivs), key=lambda x: (CHR_ORDER.get(x[0], 999), x[0], x[1], x[2]))
    merged = []
    for c, s, e in ivs:
        if merged and merged[-1][0] == c and s <= merged[-1][2] + gap:
            merged[-1] = (c, merged[-1][1], max(merged[-1][2], e))
        else:
            merged.append((c, s, e))
    return merged


def intersect_and_merge_bed(bed_a: Path, bed_b: Path, out_bed: Path):
    raw = subprocess.check_output(["bedtools", "intersect", "-a", str(bed_a), "-b", str(bed_b)], text=True)
    ivs = []
    for line in raw.splitlines():
        if line and not line.startswith("#"):
            p = line.split("\t")
            if p[0] in CHR_ORDER:
                ivs.append((p[0], int(p[1]), int(p[2])))
    merged = merge_gap(ivs, 0)
    out_bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in merged))
    return merged


def fetch_truth_and_annotations(truth_dir: Path, refflat_arg: Path | None) -> Path:
    for rel, url in TRUTH_URLS.items():
        dst = truth_dir / rel
        if not dst.exists() or dst.stat().st_size == 0:
            dst.parent.mkdir(parents=True, exist_ok=True)
            run_retry(["curl", "-fsSL", "--retry", "3", "-o", str(dst), url])
    kp = truth_dir / "seqc2_lbx/KnownPositives_hg19ToHg38.vcf.gz"
    if not Path(str(kp) + ".tbi").exists():
        subprocess.run(["bcftools", "index", "-ft", str(kp)], check=True)
    if refflat_arg and refflat_arg.exists():
        return refflat_arg
    rf_dst = truth_dir / "refFlat_hg38.txt.gz"
    if not rf_dst.exists() or rf_dst.stat().st_size == 0:
        run_retry(["curl", "-fsSL", "--retry", "3", "-o", str(rf_dst), UCSC_REFFLAT_URL])
    return rf_dst


def build_staging_catalog(pub: Path, ex_chrs: list[str], include_expanded: bool = True) -> list[tuple[str, str, str, str]]:
    donors_50 = list(csv.DictReader((MANIFESTS / "cohort1_50_1000g.tsv").open(), delimiter="\t"))
    items = []
    for row in donors_50:
        sm = row["sample"]
        items.append(("slice_cram_exome", sm, row["exome_cram_url"], str(pub / f"c1_exome_bams/{sm}.bam")))
    for row in donors_50[1:29]:
        sm = row["sample"]
        parts = row["wgs_cram_url"].split("/")
        s3_url = f"https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data/{parts[-2]}/{parts[-1]}"
        items.append(("slice_cram_wgs", sm, s3_url, str(pub / f"c2b_wgs_bams/{sm}.bam")))
    for sm, fn in [
        ("HCC1395_WES_T1", "WES_IL_T_1.bwa.dedup.bam"),
        ("HCC1395_WES_T2", "WES_IL_T_2.bwa.dedup.bam"),
        ("HCC1395BL_WES_N1", "WES_IL_N_1.bwa.dedup.bam"),
        ("HCC1395BL_WES_N2", "WES_IL_N_2.bwa.dedup.bam"),
    ]:
        items.append(("slice_bam_exome", sm, f"https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WES/{fn}", str(pub / f"c2a_wes_bams/{sm}.bam")))
    items.append(("slice_bam_wgs", "HCC1395BL_WGS_N1", "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/WGS/WGS_IL_N_1.bwa.dedup.bam", str(pub / "c2b_wgs_bams/HCC1395BL_WGS_N1.bam")))
    for sm, fn in [
        ("HCC1395_SPP_0pct", "SPP_GT_0-1_mergeTwo.RG.bwa.bam"),
        ("HCC1395_SPP_5pct", "SPP_GT_1-19_mergeTwo.RG.bwa.bam"),
        ("HCC1395_SPP_10pct", "SPP_GT_1-9_mergeTwo.RG.bwa.bam"),
        ("HCC1395_SPP_20pct", "SPP_GT_1-4_mergeTwo.RG.bwa.bam"),
        ("HCC1395_SPP_50pct", "SPP_GT_1-1_mergeTwo.RG.bwa.bam"),
        ("HCC1395_SPP_100pct", "SPP_GT_1-0_mergeTwo.RG.bwa.bam"),
    ]:
        items.append(("slice_bam_wgs", sm, f"https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/data/SPP/200X/{fn}", str(pub / f"c2b_wgs_bams/{sm}.bam")))

    rows_45628 = list(csv.DictReader((MANIFESTS / "prjeb45628_all.tsv").open(), delimiter="\t"))
    pos_rows = sorted([r for r in rows_45628 if "PosDeduped-" in r["submitted_ftp"]], key=lambda r: int(r["sample_alias"].split("_")[0]))
    dedup_rows = sorted([r for r in rows_45628 if "/Deduped-" in r["submitted_ftp"]], key=lambda r: int(r["sample_alias"].split("_")[0]))
    sort_rows = sorted([r for r in rows_45628 if "Sorted-" in r["submitted_ftp"]], key=lambda r: int(r["sample_alias"].split("_")[0]))

    pos_limit = len(pos_rows) if include_expanded else 36
    for r in pos_rows[:pos_limit]:
        sm = f"LIBIO_{r['sample_alias']}"
        items.append(("fetch_bam_avenio", sm, "http://" + r["submitted_ftp"].split(";")[0], str(pub / f"c3a_cfdna_posdedup_bams/{sm}.bam")))

    seqc2_lbx = list(csv.DictReader((MANIFESTS / "cohort3_seqc2_samples.tsv").open(), delimiter="\t"))
    for row in seqc2_lbx:
        sm, u = row["sample"], row["source_url"]
        kind = "align_avenio_fastq" if ";" in u else "fetch_bam_avenio"
        items.append((kind, sm, u, str(pub / f"c3a_cfdna_posdedup_bams/{sm}.bam")))

    for r in sort_rows[:30]:
        sm = f"LIBIO_RAW_{r['sample_alias']}"
        items.append(("fetch_bam_avenio", sm, "http://" + r["submitted_ftp"].split(";")[0], str(pub / f"c3b_cfdna_sorted_bams/{sm}.bam")))

    if include_expanded:
        for r in dedup_rows:
            sm = f"LIBIO_{r['sample_alias']}"
            items.append(("fetch_bam_avenio_pad200", sm, "http://" + r["submitted_ftp"].split(";")[0], str(pub / f"c3c_prjeb45628_deduped_bams/{sm}.bam")))
        for r in csv.DictReader((MANIFESTS / "prjeb110902_deduped.tsv").open(), delimiter="\t"):
            sm = r["sample"]
            items.append(("fetch_bam_avenio_pad200", sm, r["url"], str(pub / f"c3c_prjeb110902_deduped_bams/{sm}.bam")))
        for r in csv.DictReader((MANIFESTS / "cohort4_ffpe_srp162370.tsv").open(), delimiter="\t"):
            sm = r["sample"]
            items.append(("slice_bam_exome", sm, r["url"], str(pub / f"c4_ffpe_wes_bams/{sm}.bam")))

    for c in sorted(ex_chrs, key=lambda x: CHR_ORDER[x]):
        u = f"https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.{c}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
        items.append(("slice_nygc_vcf", c, u, str(pub / f"nygc_30x_panel/nygc_{c}.vcf.gz")))
    return items


def prepare_targets_and_manifest(work_dir: Path, refflat: Path, num_batches: int, include_expanded: bool = True):
    truth = work_dir / "public_data/truth"
    pub = work_dir / "public_data"
    targets = work_dir / "targets"
    targets.mkdir(parents=True, exist_ok=True)
    for sub in [
        "c1_exome_bams",
        "c2a_wes_bams",
        "c2b_wgs_bams",
        "c3a_cfdna_posdedup_bams",
        "c3b_cfdna_sorted_bams",
        "c3c_prjeb45628_deduped_bams",
        "c3c_prjeb110902_deduped_bams",
        "c4_ffpe_wes_bams",
        "nygc_30x_panel",
    ]:
        (pub / sub).mkdir(parents=True, exist_ok=True)

    c3_bed = targets / "cohort3_avenio_shared_hg38.bed"
    shutil.copy2(MANIFESTS / "cohort3_avenio_shared_hg38.bed", c3_bed)
    c3_ivs = [(l.split("\t")[0], int(l.split("\t")[1]), int(l.split("\t")[2])) for l in c3_bed.read_text().splitlines() if l]
    c3_pad = merge_gap([(c, max(0, s - 200), e + 200) for c, s, e in c3_ivs], 0)
    (targets / "cohort3_avenio_shared_pad200_hg38.bed").write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in c3_pad))

    all_exons = []
    with gzip.open(refflat, "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 11 or p[2] not in AUTOSOMES:
                continue
            cds_s, cds_e = int(p[6]), int(p[7])
            if cds_s >= cds_e:
                continue
            for s_str, e_str in zip(p[9].rstrip(",").split(","), p[10].rstrip(",").split(",")):
                cs, ce = max(int(s_str), cds_s), min(int(e_str), cds_e)
                if ce > cs:
                    all_exons.append((p[2], max(0, cs - 50), ce + 50))

    all_ex_merged = merge_gap(all_exons, 0)
    bins = {}
    for c, s, e in all_ex_merged:
        b = (c, (s // 3000000) * 3000000)
        bins[b] = bins.get(b, 0) + (e - s)

    must = ("chr17", 6000000)
    ranked = [b for b, _ in sorted(bins.items(), key=lambda kv: -kv[1]) if b != must]
    chosen_wins = [must]
    seen_chrs = {"chr17"}
    for b in ranked:
        if b[0] not in seen_chrs:
            chosen_wins.append(b)
            seen_chrs.add(b[0])
        if len(chosen_wins) == 16:
            break

    tmp_all_ex = targets / "tmp_all_ex_pad50.bed"
    tmp_all_ex.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in all_ex_merged))
    ex_ssnv = subprocess.check_output(
        ["bcftools", "view", "-R", str(tmp_all_ex), "-H", str(truth / "seqc2_hcc1395/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz")],
        text=True,
    ).splitlines()
    ex_sind = subprocess.check_output(
        ["bcftools", "view", "-R", str(tmp_all_ex), "-H", str(truth / "seqc2_hcc1395/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz")],
        text=True,
    ).splitlines()
    random.Random(20260301).shuffle(ex_ssnv)
    extra_spans = []
    for line in ex_sind + ex_ssnv[:95]:
        p = line.split("\t")
        if p[0] in AUTOSOMES:
            pos = int(p[1])
            extra_spans.append((p[0], max(0, pos - 25000), pos + 25000))

    fetch_spans = merge_gap([(c, b, b + 3000000) for c, b in chosen_wins] + extra_spans, 150000)
    fetch_ex_bed = targets / "final_fetch_exome_hg38.bed"
    fetch_ex_bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in fetch_spans))

    call_ex_bed = targets / "final_exome_targets_hg38.bed"
    ex_ivs = intersect_and_merge_bed(tmp_all_ex, fetch_ex_bed, call_ex_bed)
    ex_pad_ivs = merge_gap([(c, max(0, s - 200), e + 200) for c, s, e in ex_ivs], 0)
    (targets / "final_exome_targets_pad200_hg38.bed").write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in ex_pad_ivs))

    for out_name, hc_src in [
        ("final_c1_giab_hc_hg38.bed", truth / "giab_hg001/HG001_GRCh38_1_22_v4.2.1_benchmark.bed"),
        ("final_c2a_seqc2_hc_hg38.bed", truth / "seqc2_hcc1395/High-Confidence_Regions_v1.2.bed"),
    ]:
        intersect_and_merge_bed(call_ex_bed, hc_src, targets / out_name)

    rng = random.Random(20260201)
    sindel_lines = subprocess.check_output(
        ["bcftools", "view", "-H", str(truth / "seqc2_hcc1395/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz")],
        text=True,
    ).splitlines()
    ssnv_lines = subprocess.check_output(
        ["bcftools", "view", "-H", str(truth / "seqc2_hcc1395/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz")],
        text=True,
    ).splitlines()
    rng.shuffle(sindel_lines)
    rng.shuffle(ssnv_lines)

    blocks, used_bins = [], set()
    for pool, target_n in [(sindel_lines, 35), (ssnv_lines, 55)]:
        for line in pool:
            p = line.split("\t")
            if p[0] not in AUTOSOMES:
                continue
            pos = int(p[1])
            key = (p[0], pos // 500000)
            if key in used_bins:
                continue
            used_bins.add(key)
            blocks.append((p[0], max(0, pos - 30000), pos + 30000))
            if len(blocks) == target_n:
                break

    fetch_wgs = merge_gap(blocks, 10000)
    fetch_wgs_bed = targets / "final_fetch_wgs_55blk_hg38.bed"
    fetch_wgs_bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in fetch_wgs))
    c2b_hc = targets / "final_c2b_seqc2_hc_hg38.bed"
    intersect_and_merge_bed(fetch_wgs_bed, truth / "seqc2_hcc1395/High-Confidence_Regions_v1.2.bed", c2b_hc)

    for src_bed, dst_bed in [
        (call_ex_bed, targets / "final_exome_targets_v1matched_hg38.bed"),
        (c2b_hc, targets / "final_c2b_seqc2_hc_v1matched_hg38.bed"),
        (c3_bed, targets / "cohort3_avenio_shared_v1matched_hg38.bed"),
    ]:
        lines_out = []
        for l in src_bed.read_text().splitlines():
            if l:
                c, s, e = l.split("\t")[:3]
                lines_out.append(f"{c}\t{int(s)+1}\t{int(e)+1}\n")
        dst_bed.write_text("".join(lines_out))

    items = build_staging_catalog(pub, sorted({c for c, _, _ in ex_ivs}), include_expanded=include_expanded)
    manifest_out = work_dir / "staging_items.tsv"
    with manifest_out.open("w") as fh:
        fh.write("batch_id\tkind\tsample\turl\tout_path\n")
        for idx, (kind, sm, u, out_p) in enumerate(items):
            fh.write(f"{(idx % num_batches) + 1}\t{kind}\t{sm}\t{u}\t{out_p}\n")
    print(f"Prepared {len(items)} staging items across {num_batches} batches -> {manifest_out}", flush=True)


def publish_bam(local_bam: Path, out_path: Path, threads: int, digest_cache: DigestCache | None = None):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["samtools", "index", "-@", str(threads), str(local_bam)], check=True)
    subprocess.run(["samtools", "quickcheck", str(local_bam)], check=True)
    tmp_dst = out_path.with_suffix(".bam.tmp")
    tmp_bai = Path(str(out_path) + ".bai.tmp")
    shutil.copy2(local_bam, tmp_dst)
    shutil.copy2(str(local_bam) + ".bai", tmp_bai)
    tmp_dst.replace(out_path)
    bai_dst = Path(str(out_path) + ".bai")
    tmp_bai.replace(bai_dst)
    if digest_cache is not None:
        digest_cache.record(out_path)
        digest_cache.record(bai_dst)
        digest_cache.save()


def execute_batch(work_dir: Path, ref_fasta: Path, bwa_ref: Path, batch_id: int, threads: int):
    targets = work_dir / "targets"
    manifest = work_dir / "staging_items.tsv"
    dcache = DigestCache(work_dir / "provenance_digests.json")
    if ref_fasta.exists():
        dcache.digest(ref_fasta)
        dcache.save()
    rows = [r for r in csv.DictReader(manifest.open(), delimiter="\t") if int(r["batch_id"]) == batch_id]
    io_t = str(max(1, min(4, threads)))
    bwa_t = str(max(1, threads))
    with tempfile.TemporaryDirectory() as tmp:
        tmp_root = Path(tmp)
        for r in rows:
            kind, sm, url, out_path = r["kind"], r["sample"], r["url"], Path(r["out_path"])
            idx_ok = Path(str(out_path) + ".bai").exists() or Path(str(out_path) + ".tbi").exists()
            if out_path.exists() and out_path.stat().st_size > 0 and idx_ok:
                continue
            work = tmp_root / f"item_{sm}"
            work.mkdir(parents=True, exist_ok=True)
            try:
                if kind in ("slice_cram_exome", "slice_bam_exome"):
                    raw_bam = work / "raw.bam"
                    cmd = ["samtools", "view", "-@", io_t, "-b", "-M", "-L", str(targets / "final_fetch_exome_hg38.bed"), "-o", str(raw_bam), url]
                    if kind == "slice_cram_exome":
                        cmd[5:5] = ["-T", str(ref_fasta)]
                    run_retry(cmd)
                    subprocess.run(["samtools", "index", "-@", io_t, str(raw_bam)], check=True)
                    clean_bam = work / "clean.bam"
                    run_pipe([
                        ["samtools", "view", "-@", io_t, "-b", "-M", "-L", str(targets / "final_exome_targets_pad200_hg38.bed"), str(raw_bam)],
                        ["samtools", "addreplacerg", "-@", io_t, "-r", f"ID:{sm}\tSM:{sm}", "-m", "overwrite_all", "-o", str(clean_bam), "-"],
                    ])
                    publish_bam(clean_bam, out_path, int(io_t), dcache)
                elif kind in ("slice_cram_wgs", "slice_bam_wgs"):
                    raw_bam = work / "raw.bam"
                    cmd = ["samtools", "view", "-@", io_t, "-b", "-M", "-L", str(targets / "final_fetch_wgs_55blk_hg38.bed"), "-o", str(raw_bam), url]
                    if kind == "slice_cram_wgs":
                        cmd[5:5] = ["-T", str(ref_fasta)]
                    run_retry(cmd)
                    clean_bam = work / "clean.bam"
                    subprocess.run(["samtools", "addreplacerg", "-@", io_t, "-r", f"ID:{sm}\tSM:{sm}", "-m", "overwrite_all", "-o", str(clean_bam), str(raw_bam)], check=True)
                    publish_bam(clean_bam, out_path, int(io_t), dcache)
                elif kind in ("fetch_bam_avenio", "fetch_bam_avenio_pad200"):
                    raw_bam = work / "raw.bam"
                    run_retry(["curl", "-fsSL", "--retry", "3", "-o", str(raw_bam), url])
                    subprocess.run(["samtools", "index", "-@", io_t, str(raw_bam)], check=True)
                    clean_bam = work / "clean.bam"
                    slice_bed = targets / ("cohort3_avenio_shared_pad200_hg38.bed" if kind == "fetch_bam_avenio_pad200" else "cohort3_avenio_shared_hg38.bed")
                    run_pipe([
                        ["samtools", "view", "-@", io_t, "-b", "-M", "-L", str(slice_bed), str(raw_bam)],
                        ["samtools", "addreplacerg", "-@", io_t, "-r", f"ID:{sm}\tSM:{sm}", "-m", "overwrite_all", "-o", str(clean_bam), "-"],
                    ])
                    publish_bam(clean_bam, out_path, int(io_t), dcache)
                elif kind == "align_avenio_fastq":
                    fq1, fq2 = url.split(";")
                    r1, r2 = work / "r1.fq.gz", work / "r2.fq.gz"
                    run_retry(["curl", "-fsSL", "--retry", "3", "-o", str(r1), fq1])
                    run_retry(["curl", "-fsSL", "--retry", "3", "-o", str(r2), fq2])
                    dedup_bam = work / "dedup.bam"
                    run_pipe([
                        ["bwa", "mem", "-t", bwa_t, "-R", format_bwa_read_group(sm), str(bwa_ref), str(r1), str(r2)],
                        ["samtools", "fixmate", "-@", io_t, "-m", "-", "-"],
                        ["samtools", "sort", "-@", io_t, "-m", "1G", "-"],
                        ["samtools", "markdup", "-@", io_t, "-r", "-", str(dedup_bam)],
                    ])
                    subprocess.run(["samtools", "index", "-@", io_t, str(dedup_bam)], check=True)
                    clean_bam = work / "clean.bam"
                    subprocess.run(["samtools", "view", "-@", io_t, "-b", "-M", "-L", str(targets / "cohort3_avenio_shared_hg38.bed"), "-o", str(clean_bam), str(dedup_bam)], check=True)
                    publish_bam(clean_bam, out_path, int(io_t), dcache)
                elif kind == "slice_nygc_vcf":
                    clean_vcf = work / "clean.vcf.gz"
                    out_path.parent.mkdir(parents=True, exist_ok=True)
                    run_retry(["bcftools", "view", "-R", str(targets / "final_exome_targets_hg38.bed"), "-Oz", "-o", str(clean_vcf), url])
                    subprocess.run(["bcftools", "index", "-ft", str(clean_vcf)], check=True)
                    shutil.copy2(clean_vcf, out_path)
                    shutil.copy2(str(clean_vcf) + ".tbi", str(out_path) + ".tbi")
                    dcache.record(out_path)
                    dcache.save()
            finally:
                shutil.rmtree(work, ignore_errors=True)


def self_test():
    assert merge_gap([("chr1", 10, 20), ("chr1", 18, 30), ("chr2", 5, 10)], 0) == [("chr1", 10, 30), ("chr2", 5, 10)]
    for fn in (
        "cohort1_50_1000g.tsv",
        "prjeb45628_all.tsv",
        "prjeb110902_deduped.tsv",
        "cohort3_seqc2_samples.tsv",
        "cohort3_sampleb_germline_hg38.tsv",
        "cohort4_ffpe_srp162370.tsv",
        "cohort3_avenio_shared_hg38.bed",
        "PREDEFINED_PROTOCOL.md",
        "PREDEFINED_PROTOCOL.sha256",
    ):
        p = MANIFESTS / fn
        assert p.exists(), f"Missing manifest {p}"
        assert b"\r" not in p.read_bytes(), f"CRLF detected in {p}"

    # Verify space-safe pipeline helper and complete catalog counts.
    with tempfile.TemporaryDirectory(prefix="ns stage test ") as folder:
        root = Path(folder)
        items_base = build_staging_catalog(root / "pub", ["chr1", "chr17"], include_expanded=False)
        items_full = build_staging_catalog(root / "pub", ["chr1", "chr17"], include_expanded=True)
        # Baseline: 50 C1 + 28 C2B + 4 C2A + 7 C2B_SEQC2 + 36 C3A + 3 LBx + 30 C3B + 2 NYGC = 160
        assert len(items_base) == 160, len(items_base)
        # Expanded adds 40 extra PosDeduped + 76 Deduped + 47 PRJEB110902 + 8 Cohort4 FFPE = +171 -> 331
        assert len(items_full) == 331, len(items_full)
        out_txt = root / "pipe out.txt"
        run_pipe([["python3", "-c", "print('alpha\\nbeta')"], ["python3", "-c", "import sys; sys.stdout.write(sys.stdin.read().upper())"]], stdout_path=out_txt)
        assert out_txt.read_text() == "ALPHA\nBETA\n"

        # Finding A1 & A5: verify --suite parser and escaped BWA 0.7.18 @RG string.
        rg_str = format_bwa_read_group("SEQC2_SampleEp_lowVAF")
        assert rg_str == "@RG\\tID:SEQC2_SampleEp_lowVAF\\tSM:SEQC2_SampleEp_lowVAF" and "\t" not in rg_str
        ap = build_arg_parser()
        ns_rel = ap.parse_args(["--suite", "release", "--work-dir", str(root), "--reference", str(root / "r.fa")])
        ns_base = ap.parse_args(["--suite", "baseline", "--work-dir", str(root), "--reference", str(root / "r.fa")])
        ns_201 = ap.parse_args(["--suite", "issue201", "--work-dir", str(root), "--reference", str(root / "r.fa")])
        assert (ns_rel.suite, ns_base.suite, ns_201.suite) == ("release", "baseline", "issue201")

        # Finding 3.A: full-reference digest detects both in-target and flanking outside-BED single-base edits.
        sam_bin = shutil.which("samtools")
        if sam_bin:
            dcache = DigestCache(root / "digests.json")
            ref_fa = root / "ref.fa"
            ref_fa.write_text(">chr1\nACGTACGTAC\n>chr2\nTTTTGGGGCC\n")
            subprocess.run([sam_bin, "faidx", str(ref_fa)], check=True)
            h1 = reference_fasta_sha256(ref_fa, dcache)
            # Mutate one nucleotide inside chr1:2-6 keeping identical file byte size.
            ref_fa.write_text(">chr1\nACTTACGTAC\n>chr2\nTTTTGGGGCC\n")
            h2 = reference_fasta_sha256(ref_fa, dcache)
            assert h1 != h2
            # Mutate one flanking nucleotide outside chr1:2-6 (index 6) keeping identical file byte size.
            ref_fa.write_text(">chr1\nACTTACTTAC\n>chr2\nTTTTGGGGCC\n")
            h3 = reference_fasta_sha256(ref_fa, dcache)
            assert h3 != h2 and h3 != h1

            # Finding 3.D: >2 MiB FASTA in-place single-base edit with preserved size and restored mtime_ns
            # MUST invalidate both in-memory and persistent DigestCache via ctime_ns, and schema-1 caches
            # or trust_persisted=False MUST never return stale digests or stale BAM @RG sample metadata.
            big_fa = root / "big_ref.fa"
            big_body = ("ACGT" * 20) + "\n"
            n_lines = (LIVE_HASH_MAX_BYTES // len(big_body)) + 64
            big_fa.write_text(">chr1\n" + (big_body * n_lines))
            assert big_fa.stat().st_size > LIVE_HASH_MAX_BYTES
            orig_st = big_fa.stat()
            cache_file = root / "persisted_digests.json"
            dc_a = DigestCache(cache_file)
            big_h1 = dc_a.digest(big_fa)
            dc_a.save()
            assert json.loads(cache_file.read_text())["schema"] == DIGEST_CACHE_SCHEMA

            # Modify one nucleotide in-place keeping identical inode + file size, then restore original mtime_ns.
            time.sleep(0.005)
            with big_fa.open("r+b") as fh_mut:
                fh_mut.seek(7)
                cur_b = fh_mut.read(1)
                fh_mut.seek(7)
                fh_mut.write(b"T" if cur_b != b"T" else b"G")
            os.utime(big_fa, ns=(orig_st.st_atime_ns, orig_st.st_mtime_ns))
            after_st = big_fa.stat()
            assert after_st.st_size == orig_st.st_size and after_st.st_mtime_ns == orig_st.st_mtime_ns
            assert after_st.st_ctime_ns != orig_st.st_ctime_ns
            assert dc_a.digest(big_fa) != big_h1, "In-memory DigestCache failed to invalidate after mtime rollback"
            dc_b = DigestCache(cache_file)
            big_h2 = dc_b.digest(big_fa)
            assert big_h2 != big_h1 and big_h2 == sha256_file(big_fa), "Persistent DigestCache returned stale SHA-256"

            # Old schema-1 cache file (without ctime_ns) MUST be ignored rather than trusted.
            stale_s1 = {
                "schema": 1,
                "files": {
                    str(big_fa.resolve()): {
                        "dev": after_st.st_dev,
                        "ino": after_st.st_ino,
                        "size": after_st.st_size,
                        "mtime_ns": after_st.st_mtime_ns,
                        "sha256": "0" * 64,
                        "rg_samples": ["STALE_SAMPLE"],
                    }
                },
            }
            cache_file.write_text(json.dumps(stale_s1))
            dc_s1 = DigestCache(cache_file)
            assert str(big_fa.resolve()) not in dc_s1.entries
            assert dc_s1.digest(big_fa) == big_h2

            # trust_persisted=False MUST ignore even a forged schema-2 entry and never overwrite cache_file on save().
            forged_s2 = {
                "schema": DIGEST_CACHE_SCHEMA,
                "files": {
                    str(big_fa.resolve()): {
                        "dev": after_st.st_dev,
                        "ino": after_st.st_ino,
                        "size": after_st.st_size,
                        "mtime_ns": after_st.st_mtime_ns,
                        "ctime_ns": after_st.st_ctime_ns,
                        "sha256": "f" * 64,
                        "rg_samples": ["FORGED"],
                    }
                },
            }
            forged_bytes = json.dumps(forged_s2).encode()
            cache_file.write_bytes(forged_bytes)
            dc_fresh = DigestCache(cache_file, trust_persisted=False)
            assert dc_fresh.digest(big_fa) == big_h2
            # Verify in-memory deduplication still avoids rehashing the same file within one fresh reconciliation.
            assert (str(big_fa.resolve()), after_st.st_dev, after_st.st_ino, after_st.st_size, after_st.st_mtime_ns, after_st.st_ctime_ns) in dc_fresh._mem_sha
            dc_fresh.save()
            assert cache_file.read_bytes() == forged_bytes

            # BAM @RG SM: invalidation when BAM source changes (even after digest() and restored mtime_ns).
            bam_p = root / "rg_test.bam"
            sam_sm1 = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n@RG\tID:r1\tSM:DONOR_A\n"
            sam_sm2 = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n@RG\tID:r1\tSM:DONOR_B\n"
            subprocess.run([sam_bin, "view", "-b", "-o", str(bam_p), "-"], input=sam_sm1.encode(), check=True)
            bam_st1 = bam_p.stat()
            dc_bam = DigestCache(root / "bam_digests.json")
            assert dc_bam.bam_samples(bam_p) == ["DONOR_A"]
            dc_bam.save()
            time.sleep(0.005)
            subprocess.run([sam_bin, "view", "-b", "-o", str(bam_p), "-"], input=sam_sm2.encode(), check=True)
            os.utime(bam_p, ns=(bam_st1.st_atime_ns, bam_st1.st_mtime_ns))
            _ = dc_bam.digest(bam_p)
            assert dc_bam.bam_samples(bam_p) == ["DONOR_B"]
    print("stage.py self-test OK")


def build_arg_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--suite", choices=["release", "baseline", "issue201"], default="release", help="Validation suite to stage (release and issue201 include expanded cohorts; baseline stages initial 4 cohorts)")
    ap.add_argument("--work-dir", type=Path, help="Workspace directory for targets and staged public_data")
    ap.add_argument("--reference", type=Path, help="Indexed GRCh38 FASTA")
    ap.add_argument("--bwa-index", type=Path, help="BWA index prefix for GRCh38 (defaults to --reference)")
    ap.add_argument("--refflat", type=Path, help="Optional local refFlat.txt.gz (downloaded from UCSC if omitted)")
    ap.add_argument("--threads", type=int, default=4, help="Worker threads per staging task")
    ap.add_argument("--num-batches", type=int, default=24)
    ap.add_argument("--baseline-only", action="store_true", help="Alias for --suite baseline")
    ap.add_argument("--prepare-only", action="store_true", help="Only fetch truth sets and generate target BEDs + staging_items.tsv")
    ap.add_argument("--batch", type=int, help="Execute one batch ID (1..num-batches); omit to run all batches sequentially")
    return ap


def main():
    ap = build_arg_parser()
    args = ap.parse_args()
    if args.self_test:
        self_test()
        return
    if not args.work_dir or not args.reference:
        ap.error("--work-dir and --reference are required")
    bwa_ref = args.bwa_index or args.reference
    include_expanded = (args.suite != "baseline") and not args.baseline_only
    if not (args.work_dir / "staging_items.tsv").exists() or args.prepare_only:
        rf = fetch_truth_and_annotations(args.work_dir / "public_data/truth", args.refflat)
        prepare_targets_and_manifest(args.work_dir, rf, args.num_batches, include_expanded=include_expanded)
    if args.prepare_only:
        return
    batches = [args.batch] if args.batch else list(range(1, args.num_batches + 1))
    for bid in batches:
        execute_batch(args.work_dir, args.reference, bwa_ref, bid, max(1, args.threads))


if __name__ == "__main__":
    main()
