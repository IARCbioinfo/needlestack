#!/usr/bin/env python3
"""Prepare normalized benchmark truth sets and execute baseline (v1.1 vs pre-v2) or release (v2.0.0 + R2) Needlestack runs (Python 3.10+)."""

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

from stage import CHR_ORDER, MANIFESTS, intersect_and_merge_bed, run_pipe

HERE = Path(__file__).resolve().parent


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def binary_metadata(ns2_bin: Path) -> tuple[str, str]:
    resolved = ns2_bin.resolve()
    digest = sha256_file(resolved) if resolved.exists() else "missing"
    version = "unknown"
    if resolved.exists():
        p = subprocess.run([str(resolved), "--version"], capture_output=True, text=True)
        if p.returncode == 0 and p.stdout.strip():
            version = p.stdout.splitlines()[0].strip()
    return version, digest


def compute_provenance_key(spec: dict, ref_fasta: Path, bin_digest: str) -> str:
    bed_path = Path(spec["bed"]) if spec.get("bed") else None
    bed_digest = sha256_file(bed_path) if (bed_path and bed_path.exists()) else str(spec.get("bed", ""))
    bams_meta = []
    for b in spec.get("bams", []):
        bp = Path(b)
        st = bp.stat() if bp.exists() else None
        bams_meta.append([bp.name, st.st_size if st else -1])
    src_vcf = Path(spec["count_source_vcf"]) if spec.get("count_source_vcf") else None
    src_digest = sha256_file(src_vcf) if (src_vcf and src_vcf.exists()) else str(spec.get("count_source_vcf", ""))
    payload = {
        "suite": spec.get("suite", "release"),
        "task_id": spec["task_id"],
        "engine": spec["engine"],
        "binary_sha256": bin_digest if spec["engine"].startswith("v2_") else "v1.1_nextflow",
        "reference_name": ref_fasta.name,
        "bed_sha256": bed_digest,
        "count_source_sha256": src_digest,
        "bams": bams_meta,
        "pairs": spec.get("pairs") or [],
        "solver": spec.get("solver"),
        "min_qval": spec.get("min_qval"),
        "extra_robust": spec.get("extra_robust"),
        "max_depth": spec.get("max_depth"),
        "sb_snv": spec.get("sb_snv"),
        "sb_indel": spec.get("sb_indel"),
        "reheader_to_first_bam": bool(spec.get("reheader_to_first_bam", False)),
        "extra_args": spec.get("extra_args") or [],
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def norm_truth_vcf(in_vcf: Path, region_bed: Path, ref_fasta: Path, out_vcf_gz: Path):
    if out_vcf_gz.exists() and Path(str(out_vcf_gz) + ".tbi").exists():
        return
    out_vcf_gz.parent.mkdir(parents=True, exist_ok=True)
    run_pipe([
        ["bcftools", "view", "-T", str(region_bed), str(in_vcf)],
        ["bcftools", "sort", "-Ou"],
        ["bcftools", "norm", "-f", str(ref_fasta), "-m", "-any", "-Oz", "-o", str(out_vcf_gz)],
    ])
    subprocess.run(["bcftools", "index", "-ft", str(out_vcf_gz)], check=True)


def prepare_derived_inputs(work_dir: Path, ref_fasta: Path):
    pub = work_dir / "public_data"
    truth = pub / "truth"
    targets = work_dir / "targets"
    norm_dir = pub / "normalized_truth"
    norm_dir.mkdir(parents=True, exist_ok=True)

    norm_truth_vcf(
        truth / "giab_hg001/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
        targets / "final_c1_giab_hc_hg38.bed",
        ref_fasta,
        norm_dir / "giab_hg001_c1_norm.vcf.gz",
    )

    donors_50 = [r["sample"] for r in csv.DictReader((MANIFESTS / "cohort1_50_1000g.tsv").open(), delimiter="\t")]
    nygc_out = norm_dir / "nygc_50donors_c1_norm.vcf.gz"
    if not (nygc_out.exists() and Path(str(nygc_out) + ".tbi").exists()):
        nygc_slices = sorted(
            (pub / "nygc_30x_panel").glob("nygc_chr*.vcf.gz"),
            key=lambda p: CHR_ORDER[p.name.replace("nygc_", "").replace(".vcf.gz", "")],
        )
        run_pipe([
            ["bcftools", "concat", "-a", *(str(p) for p in nygc_slices)],
            ["bcftools", "view", "-s", ",".join(donors_50), "-c", "1"],
            ["bcftools", "norm", "-f", str(ref_fasta), "-m", "-any", "-Oz", "-o", str(nygc_out)],
        ])
        subprocess.run(["bcftools", "index", "-ft", str(nygc_out)], check=True)

    core_bed = targets / "final_exome_core2000_hg38.bed"
    core_v1_bed = targets / "final_exome_core2000_v1matched_hg38.bed"
    if not core_bed.exists():
        full_bed = targets / "final_exome_targets_hg38.bed"
        somatic_ex = set(
            subprocess.check_output(
                [
                    "bedtools", "intersect", "-a", str(full_bed), "-b",
                    str(truth / "seqc2_hcc1395/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"),
                    str(truth / "seqc2_hcc1395/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz"),
                    "-u",
                ],
                text=True,
            ).splitlines()
        )
        indel_ex = set(
            subprocess.check_output(
                ["bedtools", "intersect", "-a", str(full_bed), "-b", str(norm_dir / "giab_hg001_c1_norm.vcf.gz"), "-u"],
                text=True,
            ).splitlines()
        )
        all_lines = [l for l in full_bed.read_text().splitlines() if l]
        tp53_ex = {l for l in all_lines if l.split("\t")[0] == "chr17" and 7660000 <= int(l.split("\t")[1]) <= 7690000}
        chosen = set(somatic_ex) | set(tp53_ex)
        for l in all_lines:
            if len(chosen) >= 2000:
                break
            if l in indel_ex:
                chosen.add(l)
        for l in all_lines[::6]:
            if len(chosen) >= 2000:
                break
            chosen.add(l)
        ordered = sorted(chosen, key=lambda l: (CHR_ORDER[l.split("\t")[0]], int(l.split("\t")[1]), int(l.split("\t")[2])))
        core_bed.write_text("\n".join(ordered) + "\n")
        core_v1_bed.write_text("".join(f"{l.split()[0]}\t{int(l.split()[1])+1}\t{int(l.split()[2])+1}\n" for l in ordered))
        for out_name, hc_src in [
            ("final_c2a_core2000_seqc2_hc_hg38.bed", truth / "seqc2_hcc1395/High-Confidence_Regions_v1.2.bed"),
            ("final_c1_core2000_giab_hc_hg38.bed", truth / "giab_hg001/HG001_GRCh38_1_22_v4.2.1_benchmark.bed"),
        ]:
            intersect_and_merge_bed(core_bed, hc_src, targets / out_name)

    for label, hc_bed in [
        ("c2a", targets / "final_c2a_core2000_seqc2_hc_hg38.bed"),
        ("c2b", targets / "final_c2b_seqc2_hc_hg38.bed"),
    ]:
        out_t = norm_dir / f"seqc2_{label}_somatic_norm.vcf.gz"
        if not (out_t.exists() and Path(str(out_t) + ".tbi").exists()):
            tmp_snv = norm_dir / f"tmp_{label}_snv.vcf.gz"
            tmp_ind = norm_dir / f"tmp_{label}_ind.vcf.gz"
            subprocess.run(["bcftools", "view", "-R", str(hc_bed), "-Oz", "-o", str(tmp_snv), str(truth / "seqc2_hcc1395/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz")], check=True)
            subprocess.run(["bcftools", "index", "-ft", str(tmp_snv)], check=True)
            subprocess.run(["bcftools", "view", "-R", str(hc_bed), "-Oz", "-o", str(tmp_ind), str(truth / "seqc2_hcc1395/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz")], check=True)
            subprocess.run(["bcftools", "index", "-ft", str(tmp_ind)], check=True)
            run_pipe([
                ["bcftools", "concat", "-a", str(tmp_snv), str(tmp_ind)],
                ["bcftools", "sort", "-Ou"],
                ["bcftools", "norm", "-f", str(ref_fasta), "-m", "-any", "-Oz", "-o", str(out_t)],
            ])
            subprocess.run(["bcftools", "index", "-ft", str(out_t)], check=True)
            for p in (tmp_snv, Path(str(tmp_snv) + ".tbi"), tmp_ind, Path(str(tmp_ind) + ".tbi")):
                p.unlink(missing_ok=True)

    gl_hcc = norm_dir / "hcc1395bl_c2a_germline_norm.vcf.gz"
    if not (gl_hcc.exists() and Path(str(gl_hcc) + ".tbi").exists()):
        n1, n2 = pub / "c2a_wes_bams/HCC1395BL_WES_N1.bam", pub / "c2a_wes_bams/HCC1395BL_WES_N2.bam"
        run_pipe([
            ["bcftools", "mpileup", "-a", "FORMAT/DP,FORMAT/AD", "-Ou", "-f", str(ref_fasta), "-R", str(targets / "final_c2a_core2000_seqc2_hc_hg38.bed"), "-d", "1000", "-Q", "20", "-q", "20", str(n1), str(n2)],
            ["bcftools", "call", "-mv", "-Ou"],
            ["bcftools", "view", "-i", 'QUAL>=100 && COUNT(GT="alt")==2 && MIN(FMT/DP)>=25'],
            ["bcftools", "norm", "-f", str(ref_fasta), "-m", "-any", "-Oz", "-o", str(gl_hcc)],
        ])
        subprocess.run(["bcftools", "index", "-ft", str(gl_hcc)], check=True)

    low_n = pub / "c2a_wes_bams/HCC1395BL_WES_N1_15x.bam"
    if not (low_n.exists() and Path(str(low_n) + ".bai").exists()):
        n1 = pub / "c2a_wes_bams/HCC1395BL_WES_N1.bam"
        cov_txt = subprocess.check_output(["samtools", "bedcov", str(core_bed), str(n1)], text=True)
        tot_bp = sum(int(l.split("\t")[2]) - int(l.split("\t")[1]) for l in cov_txt.splitlines() if l)
        tot_cov = sum(int(l.split("\t")[3]) for l in cov_txt.splitlines() if l)
        mean_dp = tot_cov / max(1, tot_bp)
        frac = min(0.5, max(0.05, 15.0 / max(15.0, mean_dp)))
        seed_frac = f"42.{int(round(frac * 1000)):03d}"
        run_pipe([
            ["samtools", "view", "-@", "4", "-b", "-s", seed_frac, str(n1)],
            ["samtools", "addreplacerg", "-@", "4", "-r", "ID:HCC1395BL_WES_N1_15x\tSM:HCC1395BL_WES_N1_15x", "-m", "overwrite_all", "-o", str(low_n), "-"],
        ])
        subprocess.run(["samtools", "index", "-@", "4", str(low_n)], check=True)

    c3_ctr = targets / "final_c3_avenio_ctr_hg38.bed"
    if not c3_ctr.exists():
        intersect_and_merge_bed(targets / "cohort3_avenio_shared_hg38.bed", truth / "seqc2_lbx/CTR_hg38.bed.gz", c3_ctr)
    c3_neg = targets / "final_c3_avenio_known_neg_hg38.bed"
    if not c3_neg.exists():
        intersect_and_merge_bed(c3_ctr, truth / "seqc2_lbx/KnownNegatives_hg38.bed.gz", c3_neg)
    norm_truth_vcf(truth / "seqc2_lbx/KnownPositives_hg19ToHg38.vcf.gz", c3_ctr, ref_fasta, norm_dir / "seqc2_c3_known_positives_norm.vcf.gz")

    c3b_bed = targets / "cohort3b_ultradeep80_hg38.bed"
    c3b_v1_bed = targets / "cohort3b_ultradeep80_v1matched_hg38.bed"
    if not c3b_bed.exists():
        c3_lines = [l for l in (targets / "cohort3_avenio_shared_hg38.bed").read_text().splitlines() if l]
        tp53_c3 = [l for l in c3_lines if l.split("\t")[0] == "chr17" and 7660000 <= int(l.split("\t")[1]) <= 7690000]
        picked = sorted(list(dict.fromkeys(tp53_c3 + c3_lines[::3]))[:80], key=lambda l: (CHR_ORDER[l.split("\t")[0]], int(l.split("\t")[1]), int(l.split("\t")[2])))
        c3b_bed.write_text("\n".join(picked) + "\n")
        c3b_v1_bed.write_text("".join(f"{l.split()[0]}\t{int(l.split()[1])+1}\t{int(l.split()[2])+1}\n" for l in picked))


def _manifest_c3_lists(pub: Path):
    rows_45628 = list(csv.DictReader((MANIFESTS / "prjeb45628_all.tsv").open(), delimiter="\t"))
    pos_aliases = [r["sample_alias"] for r in sorted([x for x in rows_45628 if "PosDeduped-" in x["submitted_ftp"]], key=lambda r: int(r["sample_alias"].split("_")[0]))]
    dedup_aliases = [r["sample_alias"] for r in sorted([x for x in rows_45628 if "/Deduped-" in x["submitted_ftp"]], key=lambda r: int(r["sample_alias"].split("_")[0]))]
    sort_aliases = [r["sample_alias"] for r in sorted([x for x in rows_45628 if "Sorted-" in x["submitted_ftp"]], key=lambda r: int(r["sample_alias"].split("_")[0]))]
    p110902 = [r["sample"] for r in csv.DictReader((MANIFESTS / "prjeb110902_deduped.tsv").open(), delimiter="\t")]

    # Allow extra40 PosDeduped BAMs either in public_data/c3a_cfdna_posdedup_bams or experiments/c3a_extra40_bams.
    exp_extra = pub.parent / "experiments/c3a_extra40_bams"
    pos_76 = []
    for al in pos_aliases:
        p_main = pub / f"c3a_cfdna_posdedup_bams/LIBIO_{al}.bam"
        p_alt = exp_extra / f"LIBIO_{al}.bam"
        pos_76.append(str(p_alt if (not p_main.exists() and p_alt.exists()) else p_main))
    dedup_76 = [str(pub / f"c3c_prjeb45628_deduped_bams/LIBIO_{al}.bam") for al in dedup_aliases]
    raw_30 = [str(pub / f"c3b_cfdna_sorted_bams/LIBIO_RAW_{al}.bam") for al in sort_aliases[:30]]
    p110902_47 = [str(pub / f"c3c_prjeb110902_deduped_bams/{sm}.bam") for sm in p110902]
    return pos_76, dedup_76, raw_30, p110902_47


def build_baseline_specs(work_dir: Path, default_threads: int):
    """Exact 137-task historical comparison suite (553c3f3 pre-v2 defaults vs v1.1)."""
    pub = work_dir / "public_data"
    targets = work_dir / "targets"
    runs = work_dir / "runs"
    donors_50 = [r["sample"] for r in csv.DictReader((MANIFESTS / "cohort1_50_1000g.tsv").open(), delimiter="\t")]
    c1_bams_50 = [str(pub / f"c1_exome_bams/{sm}.bam") for sm in donors_50]
    c1_bams_30, c1_bams_15 = c1_bams_50[:30], c1_bams_50[:15]
    bg_exome_28 = c1_bams_50[1:29]
    bg_wgs_28 = [str(pub / f"c2b_wgs_bams/{sm}.bam") for sm in donors_50[1:29]]
    pos_76, _, libio_raw, _ = _manifest_c3_lists(pub)
    libio_pos = sorted(pos_76[:36])

    stage1 = []

    def add(task_id, engine, bams, bed, **kw):
        # Pin historical pre-v2 statistical settings explicitly on v2_native so baseline
        # tasks remain reproducible even when invoked with the v2.0.0 binary.
        extra_robust = bool(kw.pop("extra_robust", False))
        min_qval = kw.pop("min_qval", 50)
        sb_snv = kw.pop("sb_snv", None)
        sb_indel = kw.pop("sb_indel", None)
        extra_args = list(kw.pop("extra_args", []))
        if engine == "v2_native":
            base_flags = [
                "--p-adjust", "bh",
                "--legacy-gt",
                "--extra-robust" if extra_robust else "--no-extra-robust",
                "--extra-min", "0.1",
            ]
            if "--sb-snv" not in extra_args:
                base_flags.extend(["--sb-snv", str(sb_snv if sb_snv is not None else 100)])
            if "--sb-indel" not in extra_args:
                base_flags.extend(["--sb-indel", str(sb_indel if sb_indel is not None else 100)])
            extra_args = base_flags + extra_args
        stage1.append({
            "suite": "baseline",
            "task_id": task_id,
            "out_dir": str(runs / task_id),
            "engine": engine,
            "bams": bams,
            "bed": str(bed),
            "threads": kw.pop("threads", default_threads),
            "min_qval": min_qval,
            "extra_robust": extra_robust,
            "sb_snv": sb_snv,
            "sb_indel": sb_indel,
            "extra_args": extra_args,
            **kw,
        })

    full_ex, full_ex_v1m = targets / "final_exome_targets_hg38.bed", targets / "final_exome_targets_v1matched_hg38.bed"
    core_ex, core_ex_v1m = targets / "final_exome_core2000_hg38.bed", targets / "final_exome_core2000_v1matched_hg38.bed"

    add("c1_full_v1_default", "v1.1_nextflow", c1_bams_50, full_ex)
    add("c1_full_v1_matched", "v1.1_nextflow", c1_bams_50, full_ex_v1m)
    for slv in ["compat", "legacy", "profile"]:
        add(f"c1_full_v2_{slv}", "v2_native", c1_bams_50, full_ex, solver=slv)
    add("c1_full_v2_compat_extra", "v2_native", c1_bams_50, full_ex, solver="compat", extra_robust=True)
    add("c1_full_v2_profile_extra", "v2_native", c1_bams_50, full_ex, solver="profile", extra_robust=True)
    add("c1_full_v2_compat_q0", "v2_native", c1_bams_50, full_ex, solver="compat", min_qval=0)
    add("c1_full_v2_profile_q0", "v2_native", c1_bams_50, full_ex, solver="profile", min_qval=0)
    add("c1_full_v2_compat_extra_q0", "v2_native", c1_bams_50, full_ex, solver="compat", extra_robust=True, min_qval=0)

    add("c1_core_v1_default", "v1.1_nextflow", c1_bams_50, core_ex)
    add("c1_core_v1_matched", "v1.1_nextflow", c1_bams_50, core_ex_v1m)
    add("c1_core_v1_matched_q0", "v1.1_nextflow", c1_bams_50, core_ex_v1m, min_qval=0)
    add("c1_core_v2_compat", "v2_native", c1_bams_50, core_ex, solver="compat")
    add("c1_core_v2_compat_q0", "v2_native", c1_bams_50, core_ex, solver="compat", min_qval=0)
    add("c1_core_v2_profile_q0", "v2_native", c1_bams_50, core_ex, solver="profile", min_qval=0)
    for n_sz, sub_bams in [(15, c1_bams_15), (30, c1_bams_30)]:
        add(f"c1_core_N{n_sz}_v1_matched", "v1.1_nextflow", sub_bams, core_ex_v1m)
        add(f"c1_core_N{n_sz}_v2_compat", "v2_native", sub_bams, core_ex, solver="compat")
        add(f"c1_core_N{n_sz}_v2_compat_extra", "v2_native", sub_bams, core_ex, solver="compat", extra_robust=True)
        add(f"c1_core_N{n_sz}_v2_profile", "v2_native", sub_bams, core_ex, solver="profile")

    t1, t2 = str(pub / "c2a_wes_bams/HCC1395_WES_T1.bam"), str(pub / "c2a_wes_bams/HCC1395_WES_T2.bam")
    n1, n1_15x = str(pub / "c2a_wes_bams/HCC1395BL_WES_N1.bam"), str(pub / "c2a_wes_bams/HCC1395BL_WES_N1_15x.bam")
    c2a_bams = [t1, n1, *bg_exome_28]
    # Note: historical v1.1 pairing compatibility table pairs all 30 samples; release suite leaves controls unpaired.
    bg_pairs = [(Path(bg_exome_28[2 * k]).stem, Path(bg_exome_28[2 * k + 1]).stem) for k in range(14)]
    std_pairs = [("HCC1395_WES_T1", "HCC1395BL_WES_N1"), *bg_pairs]

    add("c2a_std_v1_default", "v1.1_nextflow", c2a_bams, core_ex, pairs=std_pairs)
    add("c2a_std_v1_matched", "v1.1_nextflow", c2a_bams, core_ex_v1m, pairs=std_pairs)
    add("c2a_std_v1_matched_q0", "v1.1_nextflow", c2a_bams, core_ex_v1m, pairs=std_pairs, min_qval=0)
    for slv in ["compat", "legacy", "profile"]:
        add(f"c2a_std_v2_{slv}", "v2_native", c2a_bams, core_ex, solver=slv, pairs=std_pairs)
    add("c2a_std_v2_compat_extra", "v2_native", c2a_bams, core_ex, solver="compat", extra_robust=True, pairs=std_pairs)
    add("c2a_std_v2_compat_q0", "v2_native", c2a_bams, core_ex, solver="compat", pairs=std_pairs, min_qval=0)
    add("c2a_std_v2_profile_q0", "v2_native", c2a_bams, core_ex, solver="profile", pairs=std_pairs, min_qval=0)

    c2a_shared_bams = [t1, t2, n1, *bg_exome_28]
    shared_pairs = [("HCC1395_WES_T1", "HCC1395BL_WES_N1"), ("HCC1395_WES_T2", "HCC1395BL_WES_N1"), *bg_pairs[:13]]
    add("c2a_shared_v1_matched", "v1.1_nextflow", c2a_shared_bams, core_ex_v1m, pairs=shared_pairs, allow_expected_v1_failure=True)
    add("c2a_shared_v2_compat", "v2_native", c2a_shared_bams, core_ex, solver="compat", pairs=shared_pairs)
    add("c2a_shared_v2_profile", "v2_native", c2a_shared_bams, core_ex, solver="profile", pairs=shared_pairs)

    c2a_lown_bams = [t1, n1_15x, *bg_exome_28]
    lown_pairs = [("HCC1395_WES_T1", "HCC1395BL_WES_N1_15x"), *bg_pairs]
    add("c2a_lownorm_v1_matched", "v1.1_nextflow", c2a_lown_bams, core_ex_v1m, pairs=lown_pairs)
    add("c2a_lownorm_v2_compat", "v2_native", c2a_lown_bams, core_ex, solver="compat", pairs=lown_pairs)
    add("c2a_lownorm_v2_profile", "v2_native", c2a_lown_bams, core_ex, solver="profile", pairs=lown_pairs)

    add("c2a_strictsb_v1_matched", "v1.1_nextflow", c2a_bams, core_ex_v1m, pairs=std_pairs, sb_snv=4, sb_indel=6)
    add("c2a_strictsb_v2_compat", "v2_native", c2a_bams, core_ex, solver="compat", pairs=std_pairs, sb_snv=4, sb_indel=6)
    add("c2a_strictsb_v2_profile", "v2_native", c2a_bams, core_ex, solver="profile", pairs=std_pairs, sb_snv=4, sb_indel=6)

    wgs_bed, wgs_bed_v1m = targets / "final_c2b_seqc2_hc_hg38.bed", targets / "final_c2b_seqc2_hc_v1matched_hg38.bed"
    wgs_n1 = str(pub / "c2b_wgs_bams/HCC1395BL_WGS_N1.bam")
    wgs_bg_pairs = [(Path(bg_wgs_28[2 * k]).stem, Path(bg_wgs_28[2 * k + 1]).stem) for k in range(14)]
    for pur in ["0pct", "5pct", "10pct", "20pct", "50pct", "100pct"]:
        t_sm = f"HCC1395_SPP_{pur}"
        bams_p = [str(pub / f"c2b_wgs_bams/{t_sm}.bam"), wgs_n1, *bg_wgs_28]
        pairs_p = [(t_sm, "HCC1395BL_WGS_N1"), *wgs_bg_pairs]
        add(f"c2b_{pur}_v1_default", "v1.1_nextflow", bams_p, wgs_bed, pairs=pairs_p)
        add(f"c2b_{pur}_v1_matched", "v1.1_nextflow", bams_p, wgs_bed_v1m, pairs=pairs_p)
        for slv in ["compat", "legacy", "profile"]:
            add(f"c2b_{pur}_v2_{slv}", "v2_native", bams_p, wgs_bed, solver=slv, pairs=pairs_p)
        add(f"c2b_{pur}_v2_compat_q0", "v2_native", bams_p, wgs_bed, solver="compat", pairs=pairs_p, min_qval=0)
        add(f"c2b_{pur}_v2_profile_q0", "v2_native", bams_p, wgs_bed, solver="profile", pairs=pairs_p, min_qval=0)

    c3_bed, c3_bed_v1m = targets / "cohort3_avenio_shared_hg38.bed", targets / "cohort3_avenio_shared_v1matched_hg38.bed"
    bf_bam = str(pub / "c3a_cfdna_posdedup_bams/SEQC2_SampleBf_0pct.bam")
    for mix_tag, mix_fn in [("Ep", "SEQC2_SampleEp_lowVAF.bam"), ("Df", "SEQC2_SampleDf_ultralowVAF.bam")]:
        bams_c3 = [*libio_pos, bf_bam, str(pub / f"c3a_cfdna_posdedup_bams/{mix_fn}")]
        add(f"c3a_{mix_tag}_v1_default", "v1.1_nextflow", bams_c3, c3_bed)
        add(f"c3a_{mix_tag}_v1_matched", "v1.1_nextflow", bams_c3, c3_bed_v1m)
        add(f"c3a_{mix_tag}_v1_matched_q0", "v1.1_nextflow", bams_c3, c3_bed_v1m, min_qval=0)
        for slv in ["compat", "legacy", "profile"]:
            add(f"c3a_{mix_tag}_v2_{slv}", "v2_native", bams_c3, c3_bed, solver=slv)
        add(f"c3a_{mix_tag}_v2_compat_extra", "v2_native", bams_c3, c3_bed, solver="compat", extra_robust=True)
        add(f"c3a_{mix_tag}_v2_profile_extra", "v2_native", bams_c3, c3_bed, solver="profile", extra_robust=True)
        add(f"c3a_{mix_tag}_v2_compat_q0", "v2_native", bams_c3, c3_bed, solver="compat", min_qval=0)
        add(f"c3a_{mix_tag}_v2_profile_q0", "v2_native", bams_c3, c3_bed, solver="profile", min_qval=0)
        if mix_tag == "Ep":
            add("c3a_Ep_v2_compat_t32", "v2_native", bams_c3, c3_bed, solver="compat", threads=32)
        else:
            add("c3a_Df_rehdr_v1_matched", "v1.1_nextflow", bams_c3, c3_bed_v1m, reheader_to_first_bam=True)
            add("c3a_Df_rehdr_v2_compat", "v2_native", bams_c3, c3_bed, solver="compat", reheader_to_first_bam=True)

    c3b_bed, c3b_bed_v1m = targets / "cohort3b_ultradeep80_hg38.bed", targets / "cohort3b_ultradeep80_v1matched_hg38.bed"
    add("c3b_raw_v1_default", "v1.1_nextflow", libio_raw, c3b_bed)
    add("c3b_raw_v1_matched", "v1.1_nextflow", libio_raw, c3b_bed_v1m)
    add("c3b_raw_v2_compat_d0", "v2_native", libio_raw, c3b_bed, solver="compat", max_depth=0)
    add("c3b_raw_v2_compat_d50k", "v2_native", libio_raw, c3b_bed, solver="compat", max_depth=50000)
    add("c3b_raw_v2_profile_d0", "v2_native", libio_raw, c3b_bed, solver="profile", max_depth=0)

    for t_cnt in [1, 2, 4, 8, 16, 32]:
        add(f"c1_core_v2_compat_t{t_cnt}", "v2_native", c1_bams_50, core_ex, solver="compat", threads=t_cnt)
    add("c1_full_v2_compat_t8", "v2_native", c1_bams_50, full_ex, solver="compat", threads=8)

    stage2 = []
    for base_tag, q0_v1, q0_v2 in [
        ("c1_core", "c1_core_v1_matched_q0", "c1_core_v2_compat_q0"),
        ("c2a_std", "c2a_std_v1_matched_q0", "c2a_std_v2_compat_q0"),
        ("c3a_Ep", "c3a_Ep_v1_matched_q0", "c3a_Ep_v2_compat_q0"),
    ]:
        for cnt_label, src_task in [("v1counts", q0_v1), ("v2counts", q0_v2)]:
            for slv in ["legacy", "compat", "profile"]:
                tid = f"decomp_{base_tag}_{cnt_label}_ann_{slv}"
                stage2.append({
                    "suite": "baseline",
                    "task_id": tid,
                    "out_dir": str(runs / tid),
                    "engine": "v2_annotate",
                    "count_source_vcf": str(runs / src_task / "calls.vcf"),
                    "solver": slv,
                    "extra_args": ["--p-adjust", "bh", "--no-extra-robust", "--extra-min", "0.1"],
                    "threads": min(4, default_threads),
                })
    return stage1, stage2


def build_release_specs(work_dir: Path, default_threads: int):
    """Reproducible v2.0.0 release validation + R2 expanded suite (Cohorts 1, 2A, 2B, 3A/3B, 3C, 4)."""
    pub = work_dir / "public_data"
    targets = work_dir / "targets"
    runs = work_dir / "runs_v2_0_0"
    donors_50 = [r["sample"] for r in csv.DictReader((MANIFESTS / "cohort1_50_1000g.tsv").open(), delimiter="\t")]
    c1_bams_50 = [str(pub / f"c1_exome_bams/{sm}.bam") for sm in donors_50]
    c1_bams_30, c1_bams_15 = c1_bams_50[:30], c1_bams_50[:15]
    bg_exome_28 = c1_bams_50[1:29]
    bg_wgs_28 = [str(pub / f"c2b_wgs_bams/{sm}.bam") for sm in donors_50[1:29]]
    pos_76, dedup_76, libio_raw_30, prjeb110902_47 = _manifest_c3_lists(pub)

    full_ex = str(targets / "final_exome_targets_hg38.bed")
    core_ex = str(targets / "final_exome_core2000_hg38.bed")
    wgs_bed = str(targets / "final_c2b_seqc2_hc_hg38.bed")
    c3_bed = str(targets / "cohort3_avenio_shared_hg38.bed")
    c3b_bed = str(targets / "cohort3b_ultradeep80_hg38.bed")

    tasks = []

    def add(task_id, bams, bed, threads=default_threads, extra_args=None, pairs=None):
        tasks.append({
            "suite": "release",
            "task_id": task_id,
            "out_dir": str(runs / task_id),
            "engine": "v2_native",
            "bams": list(bams),
            "bed": str(bed),
            "threads": threads,
            "extra_args": list(extra_args or []),
            "pairs": list(pairs) if pairs else None,
        })

    # 1. Cohort 1 (germline WES N=50, thread invariance, and same-carrier #130 dosage isolation)
    add("c1_core_n50_v200_t32", c1_bams_50, core_ex, threads=default_threads)
    add("c1_core_n50_v200_t1", c1_bams_50, core_ex, threads=1)
    add("c1_full_v200", c1_bams_50, full_ex, threads=default_threads)
    add("c1_full_v200_legacy_gt", c1_bams_50, full_ex, threads=default_threads, extra_args=["--legacy-gt"])
    add("c1_full_v200_q0", c1_bams_50, full_ex, threads=default_threads, extra_args=["--min-qval", "0"])
    add("c1_core_n50_v200_legacy", c1_bams_50, core_ex, threads=default_threads, extra_args=["--legacy-model"])
    add("c1_core_n15_v200", c1_bams_15, core_ex, threads=default_threads)
    add("c1_core_n15_v200_noextra", c1_bams_15, core_ex, threads=default_threads, extra_args=["--no-extra-robust"])
    add("c1_core_n30_v200", c1_bams_30, core_ex, threads=default_threads)

    # 2. Cohort 2A (matched WES somatic; unrelated background donors kept UNPAIRED per M6)
    t1 = str(pub / "c2a_wes_bams/HCC1395_WES_T1.bam")
    t2 = str(pub / "c2a_wes_bams/HCC1395_WES_T2.bam")
    n1 = str(pub / "c2a_wes_bams/HCC1395BL_WES_N1.bam")
    n1_15x = str(pub / "c2a_wes_bams/HCC1395BL_WES_N1_15x.bam")

    std_bams = [t1, n1, *bg_exome_28]
    true_pair = [("HCC1395_WES_T1", "HCC1395BL_WES_N1")]
    bg_exome_pairs = [(Path(bg_exome_28[2 * k]).stem, Path(bg_exome_28[2 * k + 1]).stem) for k in range(14)]
    add("c2a_std_v200", std_bams, core_ex, pairs=true_pair)
    add("c2a_std_v200_q0", std_bams, core_ex, extra_args=["--min-qval", "0"], pairs=true_pair)
    add("c2a_std_v200_legacy", std_bams, core_ex, extra_args=["--legacy-model"], pairs=true_pair)
    add("c2a_std_v200_artpairs", std_bams, core_ex, pairs=[*true_pair, *bg_exome_pairs])

    shared_bams = [t1, t2, n1, *bg_exome_28]
    add("c2a_shared_v200", shared_bams, core_ex, pairs=[("HCC1395_WES_T1", "HCC1395BL_WES_N1"), ("HCC1395_WES_T2", "HCC1395BL_WES_N1")])

    lown_bams = [t1, n1_15x, *bg_exome_28]
    add("c2a_lownorm_v200", lown_bams, core_ex, pairs=[("HCC1395_WES_T1", "HCC1395BL_WES_N1_15x")])

    # 3. Cohort 2B (200x WGS purity dilutions; unrelated 30x WGS donors kept UNPAIRED per M6)
    wgs_n1 = str(pub / "c2b_wgs_bams/HCC1395BL_WGS_N1.bam")
    for pur in ["0pct", "5pct", "10pct", "20pct", "50pct", "100pct"]:
        t_sm = f"HCC1395_SPP_{pur}"
        bams_p = [str(pub / f"c2b_wgs_bams/{t_sm}.bam"), wgs_n1, *bg_wgs_28]
        pair_p = [(t_sm, "HCC1395BL_WGS_N1")]
        add(f"c2b_{pur}_v200_dp20", bams_p, wgs_bed, extra_args=["--min-dp", "20"], pairs=pair_p)
        add(f"c2b_{pur}_v200_dp20_q0", bams_p, wgs_bed, extra_args=["--min-dp", "20", "--min-qval", "0"], pairs=pair_p)
        if pur in ("0pct", "20pct", "100pct"):
            add(f"c2b_{pur}_v200_dp30", bams_p, wgs_bed, extra_args=["--min-dp", "30"], pairs=pair_p)
        if pur == "100pct":
            add("c2b_100pct_v200_legacy", bams_p, wgs_bed, extra_args=["--min-dp", "30", "--legacy-model"], pairs=pair_p)

    # 4. Cohorts 3A, 3B, and N=15..78 PosDeduped scaling
    bf_bam = str(pub / "c3a_cfdna_posdedup_bams/SEQC2_SampleBf_0pct.bam")
    ep_bam = str(pub / "c3a_cfdna_posdedup_bams/SEQC2_SampleEp_lowVAF.bam")
    df_bam = str(pub / "c3a_cfdna_posdedup_bams/SEQC2_SampleDf_ultralowVAF.bam")
    c3a_pos_36 = sorted(pos_76[:36])
    for mix_tag, mix_bam in [("Ep", ep_bam), ("Df", df_bam)]:
        bams_38 = [*c3a_pos_36, bf_bam, mix_bam]
        add(f"c3a_{mix_tag}_v200_q13", bams_38, c3_bed)
        add(f"c3a_{mix_tag}_v200_q25", bams_38, c3_bed, extra_args=["-Q", "25"])
        add(f"c3a_{mix_tag}_v200_legacy", bams_38, c3_bed, extra_args=["--legacy-model"])

    add("c3b_raw_d0_v200", libio_raw_30, c3b_bed, extra_args=["-d", "0"])
    add("c3b_raw_d50000_v200", libio_raw_30, c3b_bed, extra_args=["-d", "50000"])

    bams_78_ep = [*pos_76, bf_bam, ep_bam]
    bams_78_df = [*pos_76, bf_bam, df_bam]
    add("c3_n78_Ep_v200_q13", bams_78_ep, c3_bed)
    add("c3_n78_Ep_v200_q25", bams_78_ep, c3_bed, extra_args=["-Q", "25"])
    add("c3_n78_Ep_v200_q25_q0", bams_78_ep, c3_bed, extra_args=["-Q", "25", "--min-qval", "0"])
    add("c3_n15_Ep_v200_q25", [*pos_76[:13], bf_bam, ep_bam], c3_bed, extra_args=["-Q", "25"])
    add("c3_n25_Ep_v200_q25", [*pos_76[:23], bf_bam, ep_bam], c3_bed, extra_args=["-Q", "25"])
    add("c3_n55_Ep_v200_q25", [*pos_76[:53], bf_bam, ep_bam], c3_bed, extra_args=["-Q", "25"])
    add("c3_n78_Df_v200_q13", bams_78_df, c3_bed)
    add("c3_n78_Df_v200_q25", bams_78_df, c3_bed, extra_args=["-Q", "25"])

    # 5. Cohort 3C: Matched UMI Deduped N=78, separate single-spike N=124 (M10), and 126-BAM scaling exercise
    bams_dedup_78_ep = [*dedup_76, bf_bam, ep_bam]
    bams_dedup_78_df = [*dedup_76, bf_bam, df_bam]
    add("c3c_n78_dedup_Ep_v200_q13", bams_dedup_78_ep, c3_bed)
    add("c3c_n78_dedup_Ep_v200_q25", bams_dedup_78_ep, c3_bed, extra_args=["-Q", "25"])
    add("c3c_n78_dedup_Df_v200_q13", bams_dedup_78_df, c3_bed)
    add("c3c_n78_dedup_Df_v200_q25", bams_dedup_78_df, c3_bed, extra_args=["-Q", "25"])

    bams_124_ep = [*dedup_76, *prjeb110902_47, bf_bam, ep_bam]
    bams_124_df = [*dedup_76, *prjeb110902_47, bf_bam, df_bam]
    add("c3c_n124_Ep_v200_q13", bams_124_ep, c3_bed)
    add("c3c_n124_Ep_v200_q25", bams_124_ep, c3_bed, extra_args=["-Q", "25"])
    add("c3c_n124_Df_v200_q13", bams_124_df, c3_bed)
    add("c3c_n124_Df_v200_q25", bams_124_df, c3_bed, extra_args=["-Q", "25"])

    bams_126_scaling = [*dedup_76, *prjeb110902_47, bf_bam, ep_bam, df_bam]
    add("c3c_n125_v200_q13", bams_126_scaling, c3_bed)
    add("c3c_n125_v200_q25", bams_126_scaling, c3_bed, extra_args=["-Q", "25"])

    # 6. Cohort 4: FFPE WES 1h, 2h, 6h, 24h + 24h FFPE_T / Frozen_N (background donors UNPAIRED per M6)
    for tp in ["1h", "2h", "6h", "24h"]:
        ft = str(pub / f"c4_ffpe_wes_bams/HCC1395_FFPE_{tp}_T.bam")
        fn = str(pub / f"c4_ffpe_wes_bams/HCC1395BL_FFPE_{tp}_N.bam")
        bams_4 = [ft, fn, *bg_exome_28]
        pair_4 = [(f"HCC1395_FFPE_{tp}_T", f"HCC1395BL_FFPE_{tp}_N")]
        add(f"c4_{tp}_v200_default", bams_4, core_ex, pairs=pair_4)
        add(f"c4_{tp}_v200_q25", bams_4, core_ex, extra_args=["-Q", "25"], pairs=pair_4)
        add(f"c4_{tp}_v200_nobaq", bams_4, core_ex, extra_args=["-B"], pairs=pair_4)
        add(f"c4_{tp}_v200_legacy", bams_4, core_ex, extra_args=["--legacy-model"], pairs=pair_4)

    ft24 = str(pub / "c4_ffpe_wes_bams/HCC1395_FFPE_24h_T.bam")
    bams_4f = [ft24, n1, *bg_exome_28]
    pair_4f = [("HCC1395_FFPE_24h_T", "HCC1395BL_WES_N1")]
    add("c4_24h_frozenN_v200_default", bams_4f, core_ex, pairs=pair_4f)
    add("c4_24h_frozenN_v200_legacy", bams_4f, core_ex, extra_args=["--legacy-model"], pairs=pair_4f)

    return tasks, []


def build_specs(work_dir: Path, default_threads: int, suite: str = "release"):
    if suite == "baseline":
        return build_baseline_specs(work_dir, default_threads)
    return build_release_specs(work_dir, default_threads)


def parse_gnu_time(time_log: Path):
    if not time_log.exists():
        return {}
    txt = time_log.read_text(errors="ignore")
    m = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", txt)
    m2 = re.search(r"User time \(seconds\):\s*([0-9.]+)", txt)
    m3 = re.search(r"System time \(seconds\):\s*([0-9.]+)", txt)
    return {
        "max_rss_kb": int(m.group(1)) if m else None,
        "user_sec": float(m2.group(1)) if m2 else None,
        "sys_sec": float(m3.group(1)) if m3 else None,
    }


def export_count_only_vcf(src_vcf: Path, dst_vcf_gz: Path):
    plain = dst_vcf_gz.with_suffix("")
    with src_vcf.open() as fin, plain.open("w") as fout:
        for line in fin:
            if line.startswith("##"):
                if any(line.startswith(p) for p in ("##fileformat=", "##contig=", "##reference=")):
                    fout.write(line)
                continue
            if line.startswith("#CHROM"):
                fout.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                fout.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
                fout.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths RO,AO">\n')
                fout.write(line)
                continue
            p = line.rstrip("\n").split("\t")
            fmt = p[8].split(":")
            i_dp, i_ro, i_ao = fmt.index("DP"), fmt.index("RO"), fmt.index("AO")
            cells = []
            for s in p[9:]:
                vals = s.split(":")
                dp_s, ro_s, ao_s = vals[i_dp], vals[i_ro], vals[i_ao]
                if dp_s in (".", "0", "NA") or ro_s in (".", "NA") or ao_s in (".", "NA"):
                    cells.append("./.:0:.,.")
                else:
                    cells.append(f"./.:{dp_s}:{ro_s},{ao_s}")
            fout.write("\t".join([p[0], p[1], ".", p[3], p[4], ".", ".", ".", "GT:DP:AD", *cells]) + "\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)


def run_single_task(
    spec: dict,
    ref_fasta: Path,
    ns2_bin: Path,
    v1_dir: Path | None,
    converter_bin: Path | None,
    force: bool = False,
):
    task_id = spec["task_id"]
    out_dir = Path(spec["out_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    done_json, out_vcf = out_dir / "metrics.json", out_dir / "calls.vcf"
    bin_ver, bin_digest = binary_metadata(ns2_bin)
    prov_key = compute_provenance_key(spec, ref_fasta, bin_digest)

    if not force and done_json.exists() and out_vcf.exists() and out_vcf.stat().st_size > 0:
        try:
            existing = json.loads(done_json.read_text())
        except json.JSONDecodeError:
            existing = {}
        if existing.get("provenance_key") == prov_key:
            print(f"[SKIP] {task_id} matches provenance {prov_key[:12]}", flush=True)
            return
        print(f"[RERUN] {task_id} cache invalidated (provenance changed)", flush=True)

    env = os.environ.copy()
    if converter_bin:
        env["PATH"] = f"{converter_bin.parent}:" + env.get("PATH", "")
    if v1_dir:
        env["PATH"] = f"{v1_dir / 'bin'}:" + env.get("PATH", "")
    env.setdefault("NXF_VER", "22.10.8")

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        bam_dir = work / "bams"
        bam_dir.mkdir()
        bams = []
        first_hdr = None
        for bam_str in spec.get("bams", []):
            src_bam = Path(bam_str).resolve()
            if spec.get("reheader_to_first_bam"):
                if first_hdr is None:
                    first_hdr = subprocess.check_output(["samtools", "view", "-H", str(src_bam)], text=True)
                sm_lines = [ln for ln in subprocess.check_output(["samtools", "view", "-H", str(src_bam)], text=True).splitlines() if ln.startswith("@RG")]
                sq_lines = [ln for ln in first_hdr.splitlines() if not ln.startswith("@RG")]
                hdr_file = work / f"{src_bam.stem}.hdr.sam"
                hdr_file.write_text("\n".join(sq_lines + sm_lines) + "\n")
                dst_bam = bam_dir / src_bam.name
                with dst_bam.open("wb") as out_fh:
                    subprocess.run(["samtools", "reheader", str(hdr_file), str(src_bam)], stdout=out_fh, check=True)
                subprocess.run(["samtools", "index", str(dst_bam)], check=True)
            else:
                dst_bam = bam_dir / src_bam.name
                dst_bam.symlink_to(src_bam)
                bai = Path(f"{src_bam}.bai")
                if not bai.exists():
                    bai = src_bam.with_suffix(".bai")
                (bam_dir / f"{src_bam.name}.bai").symlink_to(bai)
            bams.append(dst_bam)
        if spec["engine"] == "v1.1_nextflow":
            bams.sort()

        ref_link = work / "ref.fasta"
        ref_link.symlink_to(ref_fasta.resolve())
        (work / "ref.fasta.fai").symlink_to(Path(f"{ref_fasta.resolve()}.fai"))

        pairs_path = None
        if spec.get("pairs"):
            pairs_path = work / "tn_pairs.txt"
            pairs_path.write_text("TUMOR\tNORMAL\n" + "".join(f"{t}\t{n}\n" for t, n in spec["pairs"]))

        time_log = work / "gnu_time.txt"
        time_prefix = ["/usr/bin/time", "-v", "-o", str(time_log)] if Path("/usr/bin/time").exists() and os.uname().sysname == "Linux" else []
        threads = int(spec.get("threads", 8))
        engine = spec["engine"]
        extra_args = list(spec.get("extra_args") or [])

        if engine == "v1.1_nextflow":
            if not v1_dir:
                raise ValueError("--v1-dir is required to execute v1.1_nextflow tasks")
            nxf_out = work / "v1_out"
            nxf_out.mkdir()
            min_qval = str(spec.get("min_qval", 50))
            core_cmd = [
                "nextflow", "run", str(v1_dir / "needlestack.nf"),
                "--input_bams", str(bam_dir), "--ref", str(ref_link), "--bed", spec["bed"],
                "--output_folder", str(nxf_out), "--output_vcf", "calls.vcf",
                "--nsplit", str(threads), "--min_qval", min_qval, "--plots", "NONE", "-w", str(work / "nxf_work"),
            ]
            if spec.get("extra_robust"):
                core_cmd.append("--extra_robust_gl")
            if pairs_path:
                core_cmd.extend(["--tn_pairs", str(pairs_path)])
            if spec.get("sb_snv") is not None:
                core_cmd.extend(["--sb_snv", str(spec["sb_snv"])])
            if spec.get("sb_indel") is not None:
                core_cmd.extend(["--sb_indel", str(spec["sb_indel"])])
            produced_vcf = nxf_out / "calls.vcf"
        elif engine == "v2_native":
            produced_vcf = work / "calls.vcf"
            bam_list = work / "bams.list"
            bam_list.write_text("\n".join(str(b) for b in bams) + "\n")
            core_cmd = [
                str(ns2_bin.resolve()), "call",
                "--threads", str(threads), "--reference", str(ref_fasta.resolve()),
                "--bed", spec["bed"], "--bam-list", str(bam_list), "--force",
                "--output", str(produced_vcf),
            ]
            if spec.get("min_qval") is not None:
                core_cmd.extend(["--min-qval", str(spec["min_qval"])])
            if spec.get("solver") is not None and "--legacy-model" not in extra_args:
                core_cmd.extend(["--solver", spec["solver"]])
            if pairs_path:
                core_cmd.extend(["--pairs", str(pairs_path)])
            if spec.get("max_depth") is not None:
                core_cmd.extend(["--max-depth", str(spec["max_depth"])])
            core_cmd.extend(extra_args)
        elif engine == "v2_annotate":
            cnt_vcf_gz = work / "counts_only.vcf.gz"
            export_count_only_vcf(Path(spec["count_source_vcf"]), cnt_vcf_gz)
            produced_vcf = work / "calls.vcf"
            core_cmd = [
                str(ns2_bin.resolve()), "annotate",
                "--threads", str(threads), "--output", str(produced_vcf),
            ]
            if spec.get("solver") is not None and "--legacy-model" not in extra_args:
                core_cmd.extend(["--solver", spec["solver"]])
            core_cmd.extend(extra_args)
            core_cmd.append(str(cnt_vcf_gz))
        else:
            raise ValueError(f"Unknown engine: {engine}")

        t0 = time.perf_counter()
        proc = subprocess.run([*time_prefix, *core_cmd], cwd=str(work), env=env, capture_output=True, text=True)
        wall_s = time.perf_counter() - t0
        (out_dir / "stdout.log").write_text(proc.stdout[-25000:])
        (out_dir / "stderr.log").write_text(proc.stderr[-25000:])
        if proc.returncode != 0:
            if spec.get("allow_expected_v1_failure"):
                return
            raise RuntimeError(f"Task {task_id} failed (rc={proc.returncode}): {proc.stderr[-1500:]}")

        tmp_vcf = out_dir / f"calls.vcf.{os.getpid()}.tmp"
        shutil.copy2(produced_vcf, tmp_vcf)
        tmp_vcf.replace(out_vcf)
        tstats = parse_gnu_time(time_log)
        n_records = sum(1 for l in out_vcf.open() if not l.startswith("#"))
        meta = {
            "task_id": task_id,
            "suite": spec.get("suite", "release"),
            "status": "OK",
            "engine": engine,
            "binary_version": bin_ver,
            "binary_sha256": bin_digest,
            "provenance_key": prov_key,
            "solver": "legacy" if "--legacy-model" in extra_args else spec.get("solver", "v1.1" if engine == "v1.1_nextflow" else "compat"),
            "threads": threads,
            "n_bams": len(spec.get("bams", [])),
            "pairs": spec.get("pairs") or [],
            "extra_args": extra_args,
            "command": core_cmd,
            "wall_sec": round(wall_s, 3),
            "n_emitted_records": n_records,
            **tstats,
        }
        tmp_json = out_dir / f"metrics.json.{os.getpid()}.tmp"
        tmp_json.write_text(json.dumps(meta, indent=2))
        tmp_json.replace(done_json)
        print(f"[OK] {task_id}: wall={wall_s:.2f}s records={n_records}", flush=True)


def self_test():
    with tempfile.TemporaryDirectory(prefix="ns run test ") as folder:
        root = Path(folder)
        b1, b2 = build_specs(root, 32, suite="baseline")
        assert len(b1) + len(b2) == 137, (len(b1), len(b2))
        r1, r2 = build_specs(root, 32, suite="release")
        assert len(r1) == 75 and len(r2) == 0, len(r1)
        # Verify M6: release somatic cohorts contain ONLY genuine tumour-normal pairs.
        by_id = {s["task_id"]: s for s in r1}
        assert by_id["c2a_std_v200"]["pairs"] == [("HCC1395_WES_T1", "HCC1395BL_WES_N1")]
        assert by_id["c2b_100pct_v200_dp30"]["pairs"] == [("HCC1395_SPP_100pct", "HCC1395BL_WGS_N1")]
        assert by_id["c4_24h_v200_default"]["pairs"] == [("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")]
        # Verify baseline compat vs compat_extra have distinct provenance keys under v2.0.0.
        base_id = {s["task_id"]: s for s in b1}
        ref_dummy = root / "ref.fa"
        ref_dummy.write_text(">chr1\nACGT\n")
        assert compute_provenance_key(base_id["c1_full_v2_compat"], ref_dummy, "abc") != compute_provenance_key(
            base_id["c1_full_v2_compat_extra"], ref_dummy, "abc"
        )

        # End-to-end execution + provenance cache invalidation check when tools are available.
        ns_bin = HERE.parents[1] / "build/needlestack"
        sam_bin = shutil.which("samtools")
        if ns_bin.exists() and sam_bin:
            seq = "ACGT" * 250
            ref_dummy.write_text(">chr1\n" + seq + "\n")
            subprocess.run([sam_bin, "faidx", str(ref_dummy)], check=True)
            bed = root / "panel target.bed"
            bed.write_text("chr1\t0\t200\n")
            bams = []
            for i in range(12):
                sam_txt = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len(seq)}\n@RG\tID:r\tSM:S{i:02d}\n"]
                for j in range(40):
                    s = list(seq[:40])
                    if i == 0 and j < 18:
                        s[10] = "T" if s[10] != "T" else "G"
                    sam_txt.append(f"r{j}\t0\tchr1\t1\t60\t40M\t*\t0\t0\t{''.join(s)}\t{'I'*40}\tRG:Z:r\n")
                bp = root / f"S{i:02d}.bam"
                subprocess.run([sam_bin, "view", "-b", "-o", str(bp), "-"], input="".join(sam_txt).encode(), check=True)
                subprocess.run([sam_bin, "index", str(bp)], check=True)
                bams.append(str(bp))
            out_d = root / "mini run"
            sp = {"suite": "release", "task_id": "mini", "out_dir": str(out_d), "engine": "v2_native", "bams": bams, "bed": str(bed), "threads": 2, "extra_args": ["-B"]}
            run_single_task(sp, ref_dummy, ns_bin, None, None)
            m1 = json.loads((out_d / "metrics.json").read_text())
            assert m1["n_emitted_records"] == 1
            # Changing extra_args must invalidate provenance cache and rerun.
            sp2 = {**sp, "extra_args": ["-B", "--min-qval", "999"]}
            run_single_task(sp2, ref_dummy, ns_bin, None, None)
            m2 = json.loads((out_d / "metrics.json").read_text())
            assert m2["provenance_key"] != m1["provenance_key"] and m2["n_emitted_records"] == 0
    print("run.py self-test OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--suite", choices=["release", "baseline"], default="release", help="Experiment suite: release (v2.0.0 + R2) or baseline (v1.1 vs pre-v2)")
    ap.add_argument("--work-dir", type=Path)
    ap.add_argument("--reference", type=Path)
    ap.add_argument("--needlestack", "--needlestack-v2", dest="needlestack", type=Path, default=HERE.parents[1] / "build/needlestack")
    ap.add_argument("--v1-dir", "--needlestack-v1-dir", dest="v1_dir", type=Path, help="Checkout of Needlestack v1.1 tag")
    ap.add_argument("--converter", "--mpileup2readcounts", dest="converter", type=Path, help="Compiled mpileup2readcounts binary (019f7d8)")
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--stage", choices=["prep", "1", "2", "all"], default="all")
    ap.add_argument("--bucket", type=int, help="1-based bucket index for parallel/Slurm array execution")
    ap.add_argument("--num-buckets", type=int, default=1)
    ap.add_argument("--task-filter", type=str, help="Optional regex filter on task_id")
    ap.add_argument("--force", action="store_true", help="Rerun tasks even if provenance matches")
    ap.add_argument("--skip-v1", action="store_true", help="Run only native v2 benchmark tasks")
    args = ap.parse_args()
    if args.self_test:
        self_test()
        return
    if not args.work_dir or not args.reference:
        ap.error("--work-dir and --reference are required")
    if args.stage in ("prep", "all"):
        prepare_derived_inputs(args.work_dir, args.reference)
        if args.stage == "prep":
            return
    s1, s2 = build_specs(args.work_dir, args.threads, suite=args.suite)
    if args.skip_v1:
        s1 = [s for s in s1 if s["engine"] != "v1.1_nextflow"]
        s2 = [s for s in s2 if "v1counts" not in s["task_id"]]
    if args.task_filter:
        rx = re.compile(args.task_filter)
        s1 = [s for s in s1 if rx.search(s["task_id"])]
        s2 = [s for s in s2 if rx.search(s["task_id"])]
    if args.stage in ("1", "all"):
        tasks = [s for i, s in enumerate(s1) if (not args.bucket) or ((i % args.num_buckets) + 1 == args.bucket)]
        for sp in tasks:
            run_single_task(sp, args.reference, args.needlestack, args.v1_dir, args.converter, force=args.force)
    if args.stage in ("2", "all") and s2 and (not args.bucket or args.bucket == 1):
        for sp in s2:
            run_single_task(sp, args.reference, args.needlestack, args.v1_dir, args.converter, force=args.force)


if __name__ == "__main__":
    main()
