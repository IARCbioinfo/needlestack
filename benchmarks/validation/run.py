#!/usr/bin/env python3
"""Prepare normalized benchmark truth sets and execute Stage 1 (end-to-end) and Stage 2 (annotate decomposition) Needlestack runs."""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MANIFESTS = HERE / "manifests"
CHR_ORDER = {f"chr{i}": i for i in range(1, 23)}


def norm_truth_vcf(in_vcf: Path, region_bed: Path, ref_fasta: Path, out_vcf_gz: Path):
    if out_vcf_gz.exists() and Path(str(out_vcf_gz) + ".tbi").exists():
        return
    subprocess.run(
        f"set -euo pipefail; zcat {in_vcf} | bcftools view -T {region_bed} | bcftools sort -Ou | bcftools norm -f {ref_fasta} -m -any -Oz -o {out_vcf_gz}",
        shell=True,
        executable="/bin/bash",
        check=True,
    )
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
        samples_arg = ",".join(donors_50)
        files_arg = " ".join(str(p) for p in nygc_slices)
        subprocess.run(
            f"set -euo pipefail; bcftools concat -a {files_arg} | bcftools view -s {samples_arg} -c 1 | bcftools norm -f {ref_fasta} -m -any -Oz -o {nygc_out}",
            shell=True,
            executable="/bin/bash",
            check=True,
        )
        subprocess.run(["bcftools", "index", "-ft", str(nygc_out)], check=True)

    core_bed = targets / "final_exome_core2000_hg38.bed"
    core_v1_bed = targets / "final_exome_core2000_v1matched_hg38.bed"
    if not core_bed.exists():
        full_bed = targets / "final_exome_targets_hg38.bed"
        somatic_ex = set(
            subprocess.check_output(
                ["bedtools", "intersect", "-a", str(full_bed), "-b", str(truth / "seqc2_hcc1395/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"), str(truth / "seqc2_hcc1395/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz"), "-u"],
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
            subprocess.run(
                f"set -euo pipefail; bedtools intersect -a {core_bed} -b {hc_src} | sort -k1,1V -k2,2n | bedtools merge -i stdin > {targets / out_name}",
                shell=True,
                executable="/bin/bash",
                check=True,
            )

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
            subprocess.run(
                f"set -euo pipefail; bcftools concat -a {tmp_snv} {tmp_ind} | bcftools sort -Ou | bcftools norm -f {ref_fasta} -m -any -Oz -o {out_t}",
                shell=True,
                executable="/bin/bash",
                check=True,
            )
            subprocess.run(["bcftools", "index", "-ft", str(out_t)], check=True)
            for p in (tmp_snv, Path(str(tmp_snv) + ".tbi"), tmp_ind, Path(str(tmp_ind) + ".tbi")):
                p.unlink(missing_ok=True)

    gl_hcc = norm_dir / "hcc1395bl_c2a_germline_norm.vcf.gz"
    if not (gl_hcc.exists() and Path(str(gl_hcc) + ".tbi").exists()):
        n1, n2 = pub / "c2a_wes_bams/HCC1395BL_WES_N1.bam", pub / "c2a_wes_bams/HCC1395BL_WES_N2.bam"
        subprocess.run(
            f"set -euo pipefail; bcftools mpileup -a FORMAT/DP,FORMAT/AD -Ou -f {ref_fasta} -R {targets}/final_c2a_core2000_seqc2_hc_hg38.bed -d 1000 -Q 20 -q 20 {n1} {n2} "
            f"| bcftools call -mv -Ou | bcftools view -i 'QUAL>=100 && COUNT(GT=\"alt\")==2 && MIN(FMT/DP)>=25' | bcftools norm -f {ref_fasta} -m -any -Oz -o {gl_hcc}",
            shell=True,
            executable="/bin/bash",
            check=True,
        )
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
        subprocess.run(
            f"set -euo pipefail; samtools view -@ 4 -b -s {seed_frac} {n1} | samtools addreplacerg -@ 4 -r 'ID:HCC1395BL_WES_N1_15x\\tSM:HCC1395BL_WES_N1_15x' -m overwrite_all -o {low_n} -",
            shell=True,
            executable="/bin/bash",
            check=True,
        )
        subprocess.run(["samtools", "index", "-@", "4", str(low_n)], check=True)

    c3_ctr = targets / "final_c3_avenio_ctr_hg38.bed"
    if not c3_ctr.exists():
        subprocess.run(
            f"set -euo pipefail; bedtools intersect -a {targets}/cohort3_avenio_shared_hg38.bed -b {truth}/seqc2_lbx/CTR_hg38.bed.gz | sort -k1,1V -k2,2n | bedtools merge -i stdin > {c3_ctr}",
            shell=True,
            executable="/bin/bash",
            check=True,
        )
    c3_neg = targets / "final_c3_avenio_known_neg_hg38.bed"
    if not c3_neg.exists():
        subprocess.run(
            f"set -euo pipefail; bedtools intersect -a {c3_ctr} -b {truth}/seqc2_lbx/KnownNegatives_hg38.bed.gz | sort -k1,1V -k2,2n | bedtools merge -i stdin > {c3_neg}",
            shell=True,
            executable="/bin/bash",
            check=True,
        )
    norm_truth_vcf(truth / "seqc2_lbx/KnownPositives_hg19ToHg38.vcf.gz", c3_ctr, ref_fasta, norm_dir / "seqc2_c3_known_positives_norm.vcf.gz")

    c3b_bed = targets / "cohort3b_ultradeep80_hg38.bed"
    c3b_v1_bed = targets / "cohort3b_ultradeep80_v1matched_hg38.bed"
    if not c3b_bed.exists():
        c3_lines = [l for l in (targets / "cohort3_avenio_shared_hg38.bed").read_text().splitlines() if l]
        tp53_c3 = [l for l in c3_lines if l.split("\t")[0] == "chr17" and 7660000 <= int(l.split("\t")[1]) <= 7690000]
        picked = sorted(list(dict.fromkeys(tp53_c3 + c3_lines[::3]))[:80], key=lambda l: (CHR_ORDER[l.split("\t")[0]], int(l.split("\t")[1]), int(l.split("\t")[2])))
        c3b_bed.write_text("\n".join(picked) + "\n")
        c3b_v1_bed.write_text("".join(f"{l.split()[0]}\t{int(l.split()[1])+1}\t{int(l.split()[2])+1}\n" for l in picked))


def build_specs(work_dir: Path, default_threads: int):
    pub = work_dir / "public_data"
    targets = work_dir / "targets"
    runs = work_dir / "runs"
    donors_50 = [r["sample"] for r in csv.DictReader((MANIFESTS / "cohort1_50_1000g.tsv").open(), delimiter="\t")]
    c1_bams_50 = [str(pub / f"c1_exome_bams/{sm}.bam") for sm in donors_50]
    c1_bams_30, c1_bams_15 = c1_bams_50[:30], c1_bams_50[:15]
    bg_exome_28 = c1_bams_50[1:29]
    bg_wgs_28 = [str(pub / f"c2b_wgs_bams/{sm}.bam") for sm in donors_50[1:29]]
    libio_pos = sorted(str(p) for p in (pub / "c3a_cfdna_posdedup_bams").glob("LIBIO_*.bam"))
    libio_raw = sorted(str(p) for p in (pub / "c3b_cfdna_sorted_bams").glob("LIBIO_RAW_*.bam"))

    stage1 = []

    def add(task_id, engine, bams, bed, **kw):
        stage1.append({"task_id": task_id, "out_dir": str(runs / task_id), "engine": engine, "bams": bams, "bed": str(bed), "threads": kw.pop("threads", default_threads), **kw})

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
    add("c2a_strictsb_v2_compat", "v2_native", c2a_bams, core_ex, solver="compat", pairs=std_pairs, extra_args=["--sb-snv", "4", "--sb-indel", "6"])
    add("c2a_strictsb_v2_profile", "v2_native", c2a_bams, core_ex, solver="profile", pairs=std_pairs, extra_args=["--sb-snv", "4", "--sb-indel", "6"])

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
                stage2.append({"task_id": tid, "out_dir": str(runs / tid), "engine": "v2_annotate", "count_source_vcf": str(runs / src_task / "calls.vcf"), "solver": slv, "threads": min(4, default_threads)})
    return stage1, stage2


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


def run_single_task(spec: dict, ref_fasta: Path, ns2_bin: Path, v1_dir: Path | None, converter_bin: Path | None):
    task_id = spec["task_id"]
    out_dir = Path(spec["out_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    done_json, out_vcf = out_dir / "metrics.json", out_dir / "calls.vcf"
    if done_json.exists() and out_vcf.exists() and out_vcf.stat().st_size > 0:
        print(f"[SKIP] {task_id} already completed", flush=True)
        return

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
        for bam_str in spec.get("bams", []):
            src_bam = Path(bam_str).resolve()
            dst_bam = bam_dir / src_bam.name
            dst_bam.symlink_to(src_bam)
            (bam_dir / f"{src_bam.name}.bai").symlink_to(Path(f"{src_bam}.bai"))
            bams.append(dst_bam)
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
        min_qval = str(spec.get("min_qval", 50))
        engine = spec["engine"]

        if engine == "v1.1_nextflow":
            if not v1_dir:
                raise ValueError("--v1-dir is required to execute v1.1_nextflow tasks")
            nxf_out = work / "v1_out"
            nxf_out.mkdir()
            cmd = [
                *time_prefix, "nextflow", "run", str(v1_dir / "needlestack.nf"),
                "--input_bams", str(bam_dir), "--ref", str(ref_link), "--bed", spec["bed"],
                "--output_folder", str(nxf_out), "--output_vcf", "calls.vcf",
                "--nsplit", str(threads), "--min_qval", min_qval, "--plots", "NONE", "-w", str(work / "nxf_work"),
            ]
            if spec.get("extra_robust"):
                cmd.append("--extra_robust_gl")
            if pairs_path:
                cmd.extend(["--tn_pairs", str(pairs_path)])
            if spec.get("sb_snv") is not None:
                cmd.extend(["--sb_snv", str(spec["sb_snv"])])
            if spec.get("sb_indel") is not None:
                cmd.extend(["--sb_indel", str(spec["sb_indel"])])
            produced_vcf = nxf_out / "calls.vcf"
        elif engine == "v2_native":
            produced_vcf = work / "calls.vcf"
            cmd = [
                *time_prefix, str(ns2_bin.resolve()), "call",
                "--threads", str(threads), "--reference", str(ref_fasta.resolve()),
                "--bed", spec["bed"], "--min-qval", min_qval,
                "--solver", spec.get("solver", "compat"), "--output", str(produced_vcf),
            ]
            if spec.get("extra_robust"):
                cmd.append("--extra-robust")
            if pairs_path:
                cmd.extend(["--pairs", str(pairs_path)])
            if spec.get("max_depth") is not None:
                cmd.extend(["--max-depth", str(spec["max_depth"])])
            if spec.get("extra_args"):
                cmd.extend(spec["extra_args"])
            cmd.extend(str(b) for b in bams)
        elif engine == "v2_annotate":
            cnt_vcf_gz = work / "counts_only.vcf.gz"
            export_count_only_vcf(Path(spec["count_source_vcf"]), cnt_vcf_gz)
            produced_vcf = work / "calls.vcf"
            cmd = [*time_prefix, str(ns2_bin.resolve()), "annotate", "--threads", str(threads), "--solver", spec.get("solver", "compat"), "--output", str(produced_vcf), str(cnt_vcf_gz)]
        else:
            raise ValueError(f"Unknown engine: {engine}")

        t0 = time.perf_counter()
        proc = subprocess.run(cmd, cwd=str(work), env=env, capture_output=True, text=True)
        wall_s = time.perf_counter() - t0
        (out_dir / "stdout.log").write_text(proc.stdout[-25000:])
        (out_dir / "stderr.log").write_text(proc.stderr[-25000:])
        if proc.returncode != 0:
            if spec.get("allow_expected_v1_failure"):
                return
            raise RuntimeError(f"Task {task_id} failed (rc={proc.returncode}): {proc.stderr[-1500:]}")
        shutil.copy2(produced_vcf, out_vcf)
        tstats = parse_gnu_time(time_log)
        n_records = sum(1 for l in out_vcf.open() if not l.startswith("#"))
        meta = {
            "task_id": task_id, "status": "OK", "engine": engine,
            "solver": spec.get("solver", "v1.1" if engine == "v1.1_nextflow" else "compat"),
            "threads": threads, "min_qval": float(min_qval),
            "extra_robust": bool(spec.get("extra_robust", False)),
            "wall_sec": round(wall_s, 3), "n_emitted_records": n_records, **tstats,
        }
        done_json.write_text(json.dumps(meta, indent=2))
        print(f"[OK] {task_id}: wall={wall_s:.2f}s records={n_records}", flush=True)


def self_test():
    s1, s2 = build_specs(Path("/tmp/ns2_dummy_val"), 32)
    assert len(s1) == 116 and len(s2) == 18
    print(f"run.py self-test OK: {len(s1)} Stage 1 + {len(s2)} Stage 2 benchmark specifications")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--work-dir", type=Path)
    ap.add_argument("--reference", type=Path)
    ap.add_argument("--needlestack", type=Path, default=HERE.parents[1] / "build/needlestack")
    ap.add_argument("--v1-dir", type=Path, help="Checkout of Needlestack v1.1 tag (with R 4.x bed_cut.r and samtools 1.21 --max-idepth shims applied)")
    ap.add_argument("--converter", type=Path, help="Compiled mpileup2readcounts binary (019f7d8)")
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--stage", choices=["prep", "1", "2", "all"], default="all")
    ap.add_argument("--bucket", type=int, help="1-based bucket index for parallel/Slurm array execution")
    ap.add_argument("--num-buckets", type=int, default=1)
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
    s1, s2 = build_specs(args.work_dir, args.threads)
    if args.skip_v1:
        s1 = [s for s in s1 if s["engine"] != "v1.1_nextflow"]
        s2 = [s for s in s2 if "v1counts" not in s["task_id"]]
    if args.stage in ("1", "all"):
        tasks = [s for i, s in enumerate(s1) if (not args.bucket) or ((i % args.num_buckets) + 1 == args.bucket)]
        for sp in tasks:
            run_single_task(sp, args.reference, args.needlestack, args.v1_dir, args.converter)
    if args.stage in ("2", "all") and (not args.bucket or args.bucket == 1):
        for sp in s2:
            run_single_task(sp, args.reference, args.needlestack, args.v1_dir, args.converter)


if __name__ == "__main__":
    main()
