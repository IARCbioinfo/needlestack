#!/usr/bin/env python3
"""Prepare normalized benchmark truth sets and execute baseline (v1.1 vs pre-v2), release (v2.0.0), or issue201 Needlestack runs (Python 3.10+)."""

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

from stage import (
    CHR_ORDER,
    MANIFESTS,
    DigestCache,
    intersect_and_merge_bed,
    merge_gap,
    reference_fasta_sha256,
    run_pipe,
    sha256_file,
)

HERE = Path(__file__).resolve().parent
PROVENANCE_SCHEMA = 3


def expected_effective_settings(spec: dict) -> dict:
    """Resolve exact model and calling options implied by a task spec and its extra_args."""
    engine = spec["engine"]
    extra_args = list(spec.get("extra_args") or [])
    csm = spec.get("canonical_stat_model") or {}
    is_legacy_baseline = csm.get("p_adjust") == "bh"

    s = {
        "solver": spec.get("solver") or ("v1.1" if engine == "v1.1_nextflow" else "compat"),
        "p_adjust": csm.get("p_adjust", "bh" if engine == "v1.1_nextflow" else "none"),
        "min_qval": float(spec["min_qval"]) if spec.get("min_qval") is not None else (50.0 if (engine == "v1.1_nextflow" or is_legacy_baseline) else 65.0),
        "min_dp": 30,
        "min_ao": 3,
        "min_af": 0.0,
        "extra_robust": bool(spec["extra_robust"]) if spec.get("extra_robust") is not None else bool(csm.get("extra_robust", False if (engine == "v1.1_nextflow" or is_legacy_baseline) else True)),
        "extra_af": 0.2,
        "extra_min": float(csm.get("extra_min", 0.1 if (engine == "v1.1_nextflow" or is_legacy_baseline) else 0.0)),
        "extra_max": 0.8 if engine == "v1.1_nextflow" else 0.5,
        "min_bq": 13,
        "min_mapq": 0,
        "max_depth": int(spec["max_depth"]) if spec.get("max_depth") is not None else (50000 if engine == "v1.1_nextflow" else 0),
        "baq": True,
        "redo_baq": False,
        "all_snvs": False,
        "indels": True,
        "sb_type": "SOR",
        "sb_snv": float(spec["sb_snv"]) if spec.get("sb_snv") is not None else float(csm.get("sb_snv", 100.0 if (engine == "v1.1_nextflow" or is_legacy_baseline) else 4.0)),
        "sb_indel": float(spec["sb_indel"]) if spec.get("sb_indel") is not None else float(csm.get("sb_indel", 100.0 if (engine == "v1.1_nextflow" or is_legacy_baseline) else 10.0)),
        "legacy_gt": (csm.get("gt_mode") == "legacy_75pct") or (engine == "v1.1_nextflow"),
        "paired": bool(spec.get("pairs")),
    }
    i = 0
    while i < len(extra_args):
        a = extra_args[i]
        if a == "--legacy-model":
            s.update({
                "solver": "legacy", "p_adjust": "bh", "min_qval": 50.0,
                "extra_robust": False, "extra_min": 0.1, "legacy_gt": True,
                "sb_snv": 1000.0 if s["sb_type"] == "FS" else 100.0,
                "sb_indel": 1000.0 if s["sb_type"] == "FS" else 100.0,
            })
        elif a == "--solver" and i + 1 < len(extra_args):
            s["solver"] = extra_args[i + 1]; i += 1
        elif a == "--p-adjust" and i + 1 < len(extra_args):
            s["p_adjust"] = extra_args[i + 1]; i += 1
        elif a == "--min-qval" and i + 1 < len(extra_args):
            s["min_qval"] = float(extra_args[i + 1]); i += 1
        elif a == "--min-dp" and i + 1 < len(extra_args):
            s["min_dp"] = int(extra_args[i + 1]); i += 1
        elif a == "--min-ao" and i + 1 < len(extra_args):
            s["min_ao"] = int(extra_args[i + 1]); i += 1
        elif a == "--min-af" and i + 1 < len(extra_args):
            s["min_af"] = float(extra_args[i + 1]); i += 1
        elif a == "--extra-robust":
            s["extra_robust"] = True
        elif a == "--no-extra-robust":
            s["extra_robust"] = False
        elif a == "--extra-af" and i + 1 < len(extra_args):
            s["extra_af"] = float(extra_args[i + 1]); i += 1
        elif a == "--extra-min" and i + 1 < len(extra_args):
            s["extra_min"] = float(extra_args[i + 1]); i += 1
        elif a == "--extra-max" and i + 1 < len(extra_args):
            s["extra_max"] = float(extra_args[i + 1]); i += 1
        elif a in ("-Q", "--min-baseq") and i + 1 < len(extra_args):
            s["min_bq"] = int(extra_args[i + 1]); i += 1
        elif a in ("-q", "--min-mapq") and i + 1 < len(extra_args):
            s["min_mapq"] = int(extra_args[i + 1]); i += 1
        elif a in ("-d", "--max-depth") and i + 1 < len(extra_args):
            s["max_depth"] = int(extra_args[i + 1]); i += 1
        elif a in ("-B", "--no-baq"):
            s["baq"] = False; s["redo_baq"] = False
        elif a in ("-E", "--redo-baq"):
            s["baq"] = True; s["redo_baq"] = True
        elif a == "--all-snvs":
            s["all_snvs"] = True
        elif a == "--no-indels":
            s["indels"] = False
        elif a == "--sb-type" and i + 1 < len(extra_args):
            s["sb_type"] = extra_args[i + 1]; i += 1
        elif a == "--sb-snv" and i + 1 < len(extra_args):
            s["sb_snv"] = float(extra_args[i + 1]); i += 1
        elif a == "--sb-indel" and i + 1 < len(extra_args):
            s["sb_indel"] = float(extra_args[i + 1]); i += 1
        elif a == "--legacy-gt":
            s["legacy_gt"] = True
        i += 1
    return s


def binary_metadata(ns2_bin: Path) -> tuple[str, str]:
    resolved = ns2_bin.resolve()
    digest = sha256_file(resolved) if resolved.exists() else "missing"
    version = "unknown"
    if resolved.exists():
        p = subprocess.run([str(resolved), "--version"], capture_output=True, text=True)
        if p.returncode == 0 and p.stdout.strip():
            version = p.stdout.splitlines()[0].strip()
    return version, digest


def probe_ns2_capabilities(ns2_bin: Path | None) -> dict[str, bool]:
    """Probe whether ns2_bin supports v2.0.0 calibration flags absent in historical 553c3f3."""
    default_v200 = {
        "p_adjust": True,
        "legacy_gt": True,
        "no_extra_robust": True,
        "legacy_model": True,
    }
    if ns2_bin is None or not ns2_bin.exists():
        return default_v200
    p = subprocess.run([str(ns2_bin.resolve()), "call", "--help"], capture_output=True, text=True)
    help_txt = (p.stdout or "") + "\n" + (p.stderr or "")
    if not help_txt.strip():
        return default_v200
    return {
        "p_adjust": "--p-adjust" in help_txt,
        "legacy_gt": "--legacy-gt" in help_txt,
        "no_extra_robust": "--no-extra-robust" in help_txt,
        "legacy_model": "--legacy-model" in help_txt,
    }


def v1_pipeline_identity(v1_dir: Path | None, converter_bin: Path | None) -> dict:
    info: dict[str, str] = {}
    if v1_dir and v1_dir.exists():
        nf = v1_dir / "needlestack.nf"
        if nf.exists():
            info["needlestack_nf_sha256"] = sha256_file(nf)
        bin_dir = v1_dir / "bin"
        if bin_dir.is_dir():
            h = hashlib.sha256()
            for p in sorted(x for x in bin_dir.iterdir() if x.is_file()):
                h.update(p.name.encode() + b"\0" + sha256_file(p).encode() + b"\n")
            info["v1_bin_dir_sha256"] = h.hexdigest()
    if converter_bin and converter_bin.exists():
        info["mpileup2readcounts_sha256"] = sha256_file(converter_bin.resolve())
    return info or {"status": "v1.1_unpinned"}


def compute_provenance_v2(
    spec: dict,
    ref_fasta: Path,
    bin_digest: str,
    digest_cache: DigestCache | None = None,
    v1_dir: Path | None = None,
    converter_bin: Path | None = None,
) -> tuple[str, dict]:
    """Compute a path-normalized provenance key covering binary, options, threads, reference bases, and input digests."""
    dcache = digest_cache or DigestCache(None)
    bed_path = Path(spec["bed"]) if spec.get("bed") else None
    bed_digest = dcache.digest(bed_path) if (bed_path and bed_path.exists()) else f"missing:{Path(spec['bed']).name}" if spec.get("bed") else None

    ref_fasta_digest = reference_fasta_sha256(ref_fasta, dcache) if ref_fasta.exists() else f"missing:{ref_fasta.name}"
    fai_path = Path(f"{ref_fasta.resolve()}.fai") if ref_fasta.exists() else None
    ref_fai_digest = sha256_file(fai_path) if (fai_path and fai_path.exists()) else None

    raw_bams = [Path(b) for b in spec.get("bams", [])]
    if spec["engine"] == "v1.1_nextflow" or spec.get("suite") == "baseline":
        raw_bams = sorted(raw_bams, key=lambda p: p.name)
    bams_meta = []
    for bp in raw_bams:
        if bp.exists():
            bai = Path(f"{bp}.bai")
            if not bai.exists():
                bai = bp.with_suffix(".bai")
            bams_meta.append({
                "name": bp.name,
                "samples": dcache.bam_samples(bp),
                "bam_sha256": dcache.digest(bp),
                "bai_sha256": dcache.digest(bai) if bai.exists() else "missing",
            })
        else:
            bams_meta.append({"name": bp.name, "samples": [bp.stem], "bam_sha256": "missing", "bai_sha256": "missing"})

    src_vcf = Path(spec["count_source_vcf"]) if spec.get("count_source_vcf") else None
    src_digest = dcache.digest(src_vcf) if (src_vcf and src_vcf.exists()) else (f"missing:{src_vcf.name}" if src_vcf else None)
    extra_src_vcfs = [Path(p) for p in (spec.get("extra_count_source_vcfs") or [])]
    extra_src_digests = [
        dcache.digest(ev) if ev.exists() else f"missing:{ev.name}"
        for ev in extra_src_vcfs
    ]

    extra_args = list(spec.get("extra_args") or [])
    engine = spec["engine"]
    exec_id = (
        {"kind": engine, "binary_sha256": bin_digest}
        if engine.startswith("v2_")
        else {"kind": "v1.1_nextflow", **v1_pipeline_identity(v1_dir, converter_bin)}
    )
    resolved_settings = expected_effective_settings(spec)
    effective_options = {
        "threads": int(spec.get("threads", 8)),
        "reheader_to_first_bam": bool(spec.get("reheader_to_first_bam", False)),
        "settings": resolved_settings,
        "extra_args": extra_args,
    }
    payload = {
        "provenance_schema": PROVENANCE_SCHEMA,
        "suite": spec.get("suite", "release"),
        "task_id": spec["task_id"],
        "executable": exec_id,
        "effective_options": effective_options,
        "reference_fai_sha256": ref_fai_digest,
        "reference_fasta_sha256": ref_fasta_digest,
        "bed_sha256": bed_digest,
        "count_source_sha256": src_digest,
        "extra_count_source_sha256s": extra_src_digests,
        "pairs": [list(p) for p in (spec.get("pairs") or [])],
        "bams": bams_meta,
    }
    bams_manifest_sha = hashlib.sha256(json.dumps(bams_meta, sort_keys=True).encode()).hexdigest()
    prov_key = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    ordered_samples = [sm for item in bams_meta for sm in item["samples"]]
    if not ordered_samples and src_vcf and src_vcf.exists():
        opener_s = gzip.open if src_vcf.suffix == ".gz" else open
        with opener_s(src_vcf, "rt") as fhs:
            for lns in fhs:
                if lns.startswith("#CHROM\t"):
                    ordered_samples = lns.rstrip("\n").split("\t")[9:]
                    break
    summary = {
        "provenance_schema": PROVENANCE_SCHEMA,
        "executable": exec_id,
        "effective_options": effective_options,
        "reference_fai_sha256": ref_fai_digest,
        "reference_fasta_sha256": ref_fasta_digest,
        "bed_sha256": bed_digest,
        "count_source_sha256": src_digest,
        "extra_count_source_sha256s": extra_src_digests,
        "bams_manifest_sha256": bams_manifest_sha,
        "n_bams": len(bams_meta),
        "ordered_samples": ordered_samples,
    }
    return prov_key, summary


def compute_provenance_key(
    spec: dict,
    ref_fasta: Path,
    bin_digest: str,
    digest_cache: DigestCache | None = None,
    v1_dir: Path | None = None,
    converter_bin: Path | None = None,
) -> str:
    key, _ = compute_provenance_v2(spec, ref_fasta, bin_digest, digest_cache, v1_dir, converter_bin)
    return key


def _is_sha256_hex(val: object) -> bool:
    return isinstance(val, str) and len(val) == 64 and all(c in "0123456789abcdef" for c in val)


def _compute_legacy_schema1_keys(
    spec: dict,
    ref_fasta: Path,
    bin_digest: str,
    dcache: DigestCache | None = None,
) -> set[str]:
    """Recompute historical Schema-1 (11f1993 runs_v2_0_0/) provenance key(s), accepting symlinked FASTA basenames."""
    dc = dcache or DigestCache(None)
    bed_path = Path(spec["bed"]) if spec.get("bed") else None
    bed_digest = dc.digest(bed_path) if (bed_path and bed_path.exists()) else str(spec.get("bed", ""))
    bams_meta = []
    for b in spec.get("bams", []):
        bp = Path(b)
        st = bp.stat() if bp.exists() else None
        bams_meta.append([bp.name, st.st_size if st else -1])
    src_vcf = Path(spec["count_source_vcf"]) if spec.get("count_source_vcf") else None
    src_digest = dc.digest(src_vcf) if (src_vcf and src_vcf.exists()) else str(spec.get("count_source_vcf", ""))
    ref_names = {ref_fasta.name}
    if ref_fasta.exists():
        ref_names.add(ref_fasta.resolve().name)
    keys: set[str] = set()
    for rname in ref_names:
        payload = {
            "suite": spec.get("suite", "release"),
            "task_id": spec["task_id"],
            "engine": spec["engine"],
            "binary_sha256": bin_digest if spec["engine"].startswith("v2_") else "v1.1_nextflow",
            "reference_name": rname,
            "bed_sha256": bed_digest,
            "count_source_sha256": src_digest,
            "bams": bams_meta,
            "pairs": [list(p) for p in (spec.get("pairs") or [])],
            "solver": spec.get("solver"),
            "min_qval": spec.get("min_qval"),
            "extra_robust": spec.get("extra_robust"),
            "max_depth": spec.get("max_depth"),
            "sb_snv": spec.get("sb_snv"),
            "sb_indel": spec.get("sb_indel"),
            "reheader_to_first_bam": bool(spec.get("reheader_to_first_bam", False)),
            "extra_args": list(spec.get("extra_args") or []),
        }
        keys.add(hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest())
    return keys


def _compute_legacy_schema2_key(
    spec: dict,
    ref_fasta: Path,
    bin_digest: str,
    recorded_target_seq_sha256: str,
    dcache: DigestCache | None = None,
    v1_dir: Path | None = None,
    converter_bin: Path | None = None,
) -> str:
    """Recompute historical Schema-2 (9e73ec0 runs_issue201 Stage-1 BAM) provenance key against live spec & inputs."""
    dc = dcache or DigestCache(None)
    bed_path = Path(spec["bed"]) if spec.get("bed") else None
    bed_digest = dc.digest(bed_path) if (bed_path and bed_path.exists()) else f"missing:{Path(spec['bed']).name}" if spec.get("bed") else None
    fai_path = Path(f"{ref_fasta.resolve()}.fai") if ref_fasta.exists() else None
    ref_fai_digest = sha256_file(fai_path) if (fai_path and fai_path.exists()) else None
    bams_meta = []
    for b in spec.get("bams", []):
        bp = Path(b)
        if bp.exists():
            bai = Path(f"{bp}.bai")
            if not bai.exists():
                bai = bp.with_suffix(".bai")
            bams_meta.append({
                "name": bp.name,
                "samples": dc.bam_samples(bp),
                "bam_sha256": dc.digest(bp),
                "bai_sha256": dc.digest(bai) if bai.exists() else "missing",
            })
        else:
            bams_meta.append({"name": bp.name, "samples": [bp.stem], "bam_sha256": "missing", "bai_sha256": "missing"})
    src_vcf = Path(spec["count_source_vcf"]) if spec.get("count_source_vcf") else None
    src_digest = dc.digest(src_vcf) if (src_vcf and src_vcf.exists()) else (f"missing:{src_vcf.name}" if src_vcf else None)
    extra_args = list(spec.get("extra_args") or [])
    engine = spec["engine"]
    exec_id = (
        {"kind": engine, "binary_sha256": bin_digest}
        if engine.startswith("v2_")
        else {"kind": "v1.1_nextflow", **v1_pipeline_identity(v1_dir, converter_bin)}
    )
    effective_options = {
        "threads": int(spec.get("threads", 8)),
        "solver": "legacy" if "--legacy-model" in extra_args else spec.get("solver", "v1.1" if engine == "v1.1_nextflow" else "compat"),
        "min_qval": spec.get("min_qval"),
        "extra_robust": spec.get("extra_robust"),
        "max_depth": spec.get("max_depth"),
        "sb_snv": spec.get("sb_snv"),
        "sb_indel": spec.get("sb_indel"),
        "reheader_to_first_bam": bool(spec.get("reheader_to_first_bam", False)),
        "canonical_stat_model": spec.get("canonical_stat_model"),
        "extra_args": extra_args,
    }
    payload = {
        "provenance_schema": 2,
        "suite": spec.get("suite", "release"),
        "task_id": spec["task_id"],
        "executable": exec_id,
        "effective_options": effective_options,
        "reference_fai_sha256": ref_fai_digest,
        "reference_target_seq_sha256": recorded_target_seq_sha256,
        "bed_sha256": bed_digest,
        "count_source_sha256": src_digest,
        "pairs": [list(p) for p in (spec.get("pairs") or [])],
        "bams": bams_meta,
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def verify_recorded_command(
    cmd: object,
    spec: dict,
    ref_fasta: Path,
    exp_settings: dict,
    default_threads: int = 32,
) -> list[str]:
    """Parse recorded CLI argv and verify every normalized effective option against `spec` and `exp_settings`."""
    if not isinstance(cmd, list) or len(cmd) < 2 or not all(isinstance(x, str) for x in cmd):
        return ["CMD_INVALID_ARGV"]
    errs: list[str] = []
    engine = spec["engine"]
    exp_threads = int(spec.get("threads", default_threads))

    if engine == "v1.1_nextflow":
        if cmd[:2] != ["nextflow", "run"] or len(cmd) < 3 or Path(cmd[2]).name != "needlestack.nf":
            return [f"CMD_V1_HEAD_MISMATCH:{cmd[:3]!r}"]
        v1_threads = None
        v1_qval = 50.0
        v1_extra = False
        v1_pairs = False
        v1_bed_name = None
        v1_sb_snv = 100.0
        v1_sb_indel = 100.0
        i = 3
        while i < len(cmd):
            a = cmd[i]
            if a in ("--input_bams", "--ref", "--output_folder", "--output_vcf", "--plots", "-w"):
                if i + 1 >= len(cmd):
                    return [f"CMD_TRUNCATED_OPT:{a}"]
                i += 2
            elif a == "--bed":
                if i + 1 >= len(cmd):
                    return ["CMD_TRUNCATED_OPT:--bed"]
                v1_bed_name = Path(cmd[i + 1]).name
                i += 2
            elif a == "--nsplit":
                if i + 1 >= len(cmd):
                    return ["CMD_TRUNCATED_OPT:--nsplit"]
                v1_threads = int(cmd[i + 1])
                i += 2
            elif a == "--min_qval":
                if i + 1 >= len(cmd):
                    return ["CMD_TRUNCATED_OPT:--min_qval"]
                v1_qval = float(cmd[i + 1])
                i += 2
            elif a == "--extra_robust_gl":
                v1_extra = True
                i += 1
            elif a == "--tn_pairs":
                if i + 1 >= len(cmd):
                    return ["CMD_TRUNCATED_OPT:--tn_pairs"]
                v1_pairs = True
                i += 2
            elif a == "--sb_snv":
                if i + 1 >= len(cmd):
                    return ["CMD_TRUNCATED_OPT:--sb_snv"]
                v1_sb_snv = float(cmd[i + 1])
                i += 2
            elif a == "--sb_indel":
                if i + 1 >= len(cmd):
                    return ["CMD_TRUNCATED_OPT:--sb_indel"]
                v1_sb_indel = float(cmd[i + 1])
                i += 2
            else:
                errs.append(f"CMD_UNEXPECTED_V1_ARG:{a}")
                i += 1
        if v1_threads != exp_threads:
            errs.append(f"CMD_THREADS_MISMATCH:{v1_threads}!={exp_threads}")
        if spec.get("bed") and v1_bed_name != Path(spec["bed"]).name:
            errs.append(f"CMD_BED_NAME_MISMATCH:{v1_bed_name}!={Path(spec['bed']).name}")
        if abs(v1_qval - exp_settings["min_qval"]) > 1e-9:
            errs.append(f"CMD_MIN_QVAL_MISMATCH:{v1_qval}!={exp_settings['min_qval']}")
        if v1_extra != exp_settings["extra_robust"]:
            errs.append(f"CMD_EXTRA_ROBUST_MISMATCH:{v1_extra}!={exp_settings['extra_robust']}")
        if v1_pairs != bool(spec.get("pairs")):
            errs.append(f"CMD_PAIRS_MISMATCH:{v1_pairs}!={bool(spec.get('pairs'))}")
        if abs(v1_sb_snv - exp_settings["sb_snv"]) > 1e-9:
            errs.append(f"CMD_SB_SNV_MISMATCH:{v1_sb_snv}!={exp_settings['sb_snv']}")
        if abs(v1_sb_indel - exp_settings["sb_indel"]) > 1e-9:
            errs.append(f"CMD_SB_INDEL_MISMATCH:{v1_sb_indel}!={exp_settings['sb_indel']}")
        return errs

    exp_sub = "call" if engine == "v2_native" else "annotate"
    if cmd[1] != exp_sub:
        return [f"CMD_SUBCOMMAND_MISMATCH:{cmd[1]}!={exp_sub}"]

    # Initialize from binary compiled-in defaults (553c3f3 baseline defaults iff canonical_stat_model specifies pre-calibration BH).
    csm = spec.get("canonical_stat_model") or {}
    is_legacy_bin_defaults = (spec.get("suite") == "baseline") and (csm.get("p_adjust") == "bh")
    parsed = {
        "solver": "compat",
        "p_adjust": "bh" if is_legacy_bin_defaults else "none",
        "min_qval": 50.0 if is_legacy_bin_defaults else 65.0,
        "min_dp": 30,
        "min_ao": 3,
        "min_af": 0.0,
        "extra_robust": False if is_legacy_bin_defaults else True,
        "extra_af": 0.2,
        "extra_min": 0.1 if is_legacy_bin_defaults else 0.0,
        "extra_max": 0.5,
        "min_bq": 13,
        "min_mapq": 0,
        "max_depth": 0,
        "baq": True,
        "redo_baq": False,
        "all_snvs": False,
        "indels": True,
        "sb_type": "SOR",
        "sb_snv": 100.0 if is_legacy_bin_defaults else 4.0,
        "sb_indel": 100.0 if is_legacy_bin_defaults else 10.0,
        "legacy_gt": True if is_legacy_bin_defaults else False,
        "paired": False,
    }
    cmd_threads = None
    cmd_ref_name = None
    cmd_bed_name = None
    has_bam_list = False
    has_output = False
    saw_solver = False
    saw_legacy_model = False
    pos_args: list[str] = []

    i = 2
    try:
        while i < len(cmd):
            a = cmd[i]
            if a in ("--threads", "-t"):
                cmd_threads = int(cmd[i + 1]); i += 2
            elif a in ("--reference", "-f"):
                cmd_ref_name = Path(cmd[i + 1]).name; i += 2
            elif a in ("--bed", "-L"):
                cmd_bed_name = Path(cmd[i + 1]).name; i += 2
            elif a in ("--bam-list", "-b"):
                has_bam_list = True; i += 2
            elif a in ("--output", "-o"):
                has_output = True; i += 2
            elif a in ("--output-type", "-O", "--io-threads"):
                i += 2
            elif a == "--force":
                i += 1
            elif a == "--pairs":
                parsed["paired"] = True; i += 2
            elif a == "--legacy-model":
                saw_legacy_model = True
                parsed.update({
                    "solver": "legacy", "p_adjust": "bh", "min_qval": 50.0,
                    "extra_robust": False, "extra_min": 0.1, "legacy_gt": True,
                    "sb_snv": 1000.0 if parsed["sb_type"] == "FS" else 100.0,
                    "sb_indel": 1000.0 if parsed["sb_type"] == "FS" else 100.0,
                })
                i += 1
            elif a == "--solver":
                saw_solver = True
                parsed["solver"] = cmd[i + 1]; i += 2
            elif a == "--p-adjust":
                parsed["p_adjust"] = cmd[i + 1]; i += 2
            elif a == "--min-qval":
                parsed["min_qval"] = float(cmd[i + 1]); i += 2
            elif a == "--min-dp":
                parsed["min_dp"] = int(cmd[i + 1]); i += 2
            elif a == "--min-ao":
                parsed["min_ao"] = int(cmd[i + 1]); i += 2
            elif a == "--min-af":
                parsed["min_af"] = float(cmd[i + 1]); i += 2
            elif a == "--extra-robust":
                parsed["extra_robust"] = True; i += 1
            elif a == "--no-extra-robust":
                parsed["extra_robust"] = False; i += 1
            elif a == "--extra-af":
                parsed["extra_af"] = float(cmd[i + 1]); i += 2
            elif a == "--extra-min":
                parsed["extra_min"] = float(cmd[i + 1]); i += 2
            elif a == "--extra-max":
                parsed["extra_max"] = float(cmd[i + 1]); i += 2
            elif a in ("-Q", "--min-baseq"):
                parsed["min_bq"] = int(cmd[i + 1]); i += 2
            elif a in ("-q", "--min-mapq"):
                parsed["min_mapq"] = int(cmd[i + 1]); i += 2
            elif a in ("-d", "--max-depth"):
                parsed["max_depth"] = int(cmd[i + 1]); i += 2
            elif a in ("-B", "--no-baq"):
                parsed["baq"] = False; parsed["redo_baq"] = False; i += 1
            elif a in ("-E", "--redo-baq"):
                parsed["baq"] = True; parsed["redo_baq"] = True; i += 1
            elif a == "--all-snvs":
                parsed["all_snvs"] = True; i += 1
            elif a == "--no-indels":
                parsed["indels"] = False; i += 1
            elif a == "--sb-type":
                parsed["sb_type"] = cmd[i + 1]; i += 2
            elif a == "--sb-snv":
                parsed["sb_snv"] = float(cmd[i + 1]); i += 2
            elif a == "--sb-indel":
                parsed["sb_indel"] = float(cmd[i + 1]); i += 2
            elif a == "--legacy-gt":
                parsed["legacy_gt"] = True; i += 1
            elif a.startswith("-"):
                errs.append(f"CMD_UNEXPECTED_OPTION:{a}")
                i += 1
            else:
                pos_args.append(a)
                i += 1
    except (IndexError, ValueError) as exc:
        return [f"CMD_PARSE_ERROR:{exc}"]

    if saw_solver and saw_legacy_model:
        errs.append("CMD_CONFLICTING_SOLVER_AND_LEGACY_MODEL")
    if cmd_threads != exp_threads:
        errs.append(f"CMD_THREADS_MISMATCH:{cmd_threads}!={exp_threads}")
    if not has_output:
        errs.append("CMD_MISSING_OUTPUT_FLAG")

    if engine == "v2_native":
        valid_ref_names = {ref_fasta.name}
        if ref_fasta.exists():
            valid_ref_names.add(ref_fasta.resolve().name)
        if cmd_ref_name not in valid_ref_names:
            errs.append(f"CMD_REF_NAME_MISMATCH:{cmd_ref_name}!={sorted(valid_ref_names)}")
        if spec.get("bed") and cmd_bed_name != Path(spec["bed"]).name:
            errs.append(f"CMD_BED_NAME_MISMATCH:{cmd_bed_name}!={Path(spec['bed']).name}")
        if not has_bam_list and len(pos_args) != len(spec.get("bams", [])):
            errs.append("CMD_MISSING_BAM_INPUTS")
        if has_bam_list and pos_args:
            errs.append(f"CMD_UNEXPECTED_POSITIONAL_ARGS:{pos_args}")
        check_keys = tuple(parsed.keys())
    else:
        if cmd_ref_name is not None or cmd_bed_name is not None or has_bam_list:
            errs.append("CMD_UNEXPECTED_CALL_INPUT_FLAGS_ON_ANNOTATE")
        if len(pos_args) != 1:
            errs.append(f"CMD_ANNOTATE_POSITIONAL_COUNT:{len(pos_args)}")
        # Check every statistical & filtering option on annotate as well so unexpected flags (e.g. --min-qval 999) fail closed.
        check_keys = tuple(parsed.keys())

    for k in check_keys:
        pv, ev = parsed[k], exp_settings[k]
        if isinstance(ev, float):
            if abs(float(pv) - ev) > 1e-9:
                errs.append(f"CMD_EFFECTIVE_MISMATCH:{k}:{pv}!={ev}")
        elif pv != ev:
            errs.append(f"CMD_EFFECTIVE_MISMATCH:{k}:{pv}!={ev}")
    return errs


def parse_sq_header(hdr_text: str) -> list[tuple[str, int]]:
    out = []
    for ln in hdr_text.splitlines():
        if not ln.startswith("@SQ\t"):
            continue
        sn, ln_val = None, None
        for tok in ln.split("\t")[1:]:
            if tok.startswith("SN:"):
                sn = tok[3:]
            elif tok.startswith("LN:"):
                ln_val = int(tok[3:])
        if sn is not None and ln_val is not None:
            out.append((sn, ln_val))
    return out


def build_union_sq_header(bam_paths: list[Path]) -> str:
    """Build a cohort-consistent SAM header preserving the first BAM's @SQ order and appending extra contigs safely."""
    first_hdr = subprocess.check_output(["samtools", "view", "-H", str(bam_paths[0])], text=True)
    union_sq = parse_sq_header(first_hdr)
    if not union_sq:
        raise ValueError(f"First BAM {bam_paths[0].name} contains no @SQ lines")
    sq_map = dict(union_sq)
    extra_sq_lines: list[str] = []
    for bp in bam_paths[1:]:
        hdr = subprocess.check_output(["samtools", "view", "-H", str(bp)], text=True)
        for sn, length in parse_sq_header(hdr):
            if sn in sq_map:
                if sq_map[sn] != length:
                    raise ValueError(f"Incompatible contig length for {sn} in {bp.name}: {length} != {sq_map[sn]}")
            else:
                sq_map[sn] = length
                union_sq.append((sn, length))
                extra_sq_lines.append(f"@SQ\tSN:{sn}\tLN:{length}")
    if not extra_sq_lines:
        return first_hdr
    out_lines: list[str] = []
    inserted = False
    lines = first_hdr.splitlines()
    last_sq_idx = max(i for i, ln in enumerate(lines) if ln.startswith("@SQ\t"))
    for i, ln in enumerate(lines):
        out_lines.append(ln)
        if i == last_sq_idx and not inserted:
            out_lines.extend(extra_sq_lines)
            inserted = True
    return "\n".join(out_lines) + "\n"


def harmonize_bam_to_header(src_bam: Path, target_hdr_text: str, dst_bam: Path, work_dir: Path, threads: int = 2):
    """Safely align src_bam's @SQ dictionary to target_hdr_text without corrupting binary tid indices."""
    target_sq = parse_sq_header(target_hdr_text)
    if not target_sq:
        raise ValueError("Target BAM header contains no @SQ lines")
    src_hdr_text = subprocess.check_output(["samtools", "view", "-H", str(src_bam)], text=True)
    src_sq = parse_sq_header(src_hdr_text)
    target_map = dict(target_sq)
    for sn, length in src_sq:
        if sn in target_map and target_map[sn] != length:
            raise ValueError(f"Incompatible contig length for {sn} in {src_bam.name}: {length} != {target_map[sn]}")

    sm_pg_lines = [ln for ln in src_hdr_text.splitlines() if ln.startswith(("@RG\t", "@PG\t", "@CO\t"))]
    base_lines = [ln for ln in target_hdr_text.splitlines() if not ln.startswith(("@RG\t", "@PG\t", "@CO\t"))]
    merged_hdr = "\n".join(base_lines + sm_pg_lines) + "\n"

    t_str = str(max(1, min(4, threads)))
    # Binary `samtools reheader` is tid-safe iff src_sq is an exact ordered prefix of target_sq
    # (so every existing binary tid/mtid 0..len(src_sq)-1 still denotes the exact same contig SN and LN).
    if src_sq == target_sq[: len(src_sq)]:
        hdr_file = work_dir / f"{src_bam.stem}.hdr.sam"
        hdr_file.write_text(merged_hdr)
        with dst_bam.open("wb") as out_fh:
            subprocess.run(["samtools", "reheader", str(hdr_file), str(src_bam)], stdout=out_fh, check=True)
        subprocess.run(["samtools", "index", "-@", t_str, str(dst_bam)], check=True)
        return

    # Sequence ordering differs: perform a full text SAM round-trip + coordinate sort
    # so HTSlib remaps every RNAME/RNEXT by contig name rather than preserving old integer tids.
    sam_tmp = work_dir / f"{src_bam.stem}.remap.sam"
    with sam_tmp.open("w") as sam_out:
        sam_out.write(merged_hdr)
        p_view = subprocess.Popen(["samtools", "view", "-@", t_str, str(src_bam)], stdout=subprocess.PIPE, text=True)
        assert p_view.stdout is not None
        for line in p_view.stdout:
            cols = line.split("\t", 8)
            if len(cols) < 7:
                continue
            rname, rnext = cols[2], cols[6]
            if rname != "*" and rname not in target_map:
                p_view.kill()
                raise ValueError(f"Read in {src_bam.name} maps to contig {rname!r} absent from target BAM header")
            if rnext not in ("*", "=") and rnext not in target_map:
                p_view.kill()
                raise ValueError(f"Mate in {src_bam.name} maps to contig {rnext!r} absent from target BAM header")
            sam_out.write(line)
        rc = p_view.wait()
        if rc != 0:
            raise RuntimeError(f"samtools view failed on {src_bam} (rc={rc})")

    run_pipe([
        ["samtools", "view", "-@", t_str, "-b", str(sam_tmp)],
        ["samtools", "sort", "-@", t_str, "-o", str(dst_bam), "-"],
    ])
    sam_tmp.unlink(missing_ok=True)
    subprocess.run(["samtools", "index", "-@", t_str, str(dst_bam)], check=True)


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


def write_truth_loci_bed(norm_vcf_gz: Path, hc_bed: Path, out_bed: Path, pad: int = 5):
    """Build a compact padded BED around normalized truth alleles inside hc_bed for unbiased locus counting."""
    if out_bed.exists() and out_bed.stat().st_size > 0:
        return
    hc_by_chr: dict[str, list[tuple[int, int]]] = {}
    for ln in hc_bed.read_text().splitlines():
        if ln and not ln.startswith("#"):
            p = ln.split("\t")
            hc_by_chr.setdefault(p[0], []).append((int(p[1]), int(p[2])))
    spans = []
    with gzip.open(norm_vcf_gz, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            p = ln.split("\t")
            chrom, pos1, ref = p[0], int(p[1]), p[3]
            s0, e0 = pos1 - 1, pos1 - 1 + len(ref)
            if any( iv_s <= s0 and e0 <= iv_e for iv_s, iv_e in hc_by_chr.get(chrom, []) ):
                spans.append((chrom, max(0, s0 - pad), e0 + pad))
    merged = merge_gap(spans, 0)
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    out_bed.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in merged))


def derived_inputs_ready(work_dir: Path, suite: str = "release") -> bool:
    pub = work_dir / "public_data"
    norm = pub / "normalized_truth"
    targets = work_dir / "targets"
    required = [
        norm / "giab_hg001_c1_norm.vcf.gz",
        norm / "nygc_50donors_c1_norm.vcf.gz",
        norm / "seqc2_c2a_somatic_norm.vcf.gz",
        norm / "seqc2_c2b_somatic_norm.vcf.gz",
        norm / "hcc1395bl_c2a_germline_norm.vcf.gz",
        norm / "seqc2_c3_known_positives_norm.vcf.gz",
        targets / "final_exome_core2000_hg38.bed",
        targets / "final_c3_avenio_ctr_hg38.bed",
        targets / "cohort3b_ultradeep80_hg38.bed",
        pub / "c2a_wes_bams/HCC1395BL_WES_N1_15x.bam",
    ]
    if suite == "issue201":
        required.extend([
            targets / "final_c2a_somatic_truth_loci_pad5_hg38.bed",
            targets / "final_c2b_somatic_truth_loci_pad5_hg38.bed",
        ])
    return all(p.exists() for p in required)


def prepare_derived_inputs(work_dir: Path, ref_fasta: Path):
    pub = work_dir / "public_data"
    truth = pub / "truth"
    targets = work_dir / "targets"
    norm_dir = pub / "normalized_truth"
    norm_dir.mkdir(parents=True, exist_ok=True)
    targets.mkdir(parents=True, exist_ok=True)

    giab_src = truth / "giab_hg001/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    if giab_src.exists() and (targets / "final_c1_giab_hc_hg38.bed").exists():
        norm_truth_vcf(
            giab_src,
            targets / "final_c1_giab_hc_hg38.bed",
            ref_fasta,
            norm_dir / "giab_hg001_c1_norm.vcf.gz",
        )

    nygc_out = norm_dir / "nygc_50donors_c1_norm.vcf.gz"
    nygc_slices = sorted(
        (pub / "nygc_30x_panel").glob("nygc_chr*.vcf.gz"),
        key=lambda p: CHR_ORDER.get(p.name.replace("nygc_", "").replace(".vcf.gz", ""), 999),
    ) if (pub / "nygc_30x_panel").exists() else []
    if nygc_slices and not (nygc_out.exists() and Path(str(nygc_out) + ".tbi").exists()):
        header_samples = set()
        with gzip.open(nygc_slices[0], "rt") as fh:
            for ln in fh:
                if ln.startswith("#CHROM"):
                    header_samples = set(ln.rstrip("\n").split("\t")[9:])
                    break
        manifest_donors = [r["sample"] for r in csv.DictReader((MANIFESTS / "cohort1_50_1000g.tsv").open(), delimiter="\t")]
        donors = [s for s in manifest_donors if s in header_samples] or sorted(header_samples)
        run_pipe([
            ["bcftools", "concat", "-a", *(str(p) for p in nygc_slices)],
            ["bcftools", "view", "-s", ",".join(donors), "-c", "1"],
            ["bcftools", "norm", "-f", str(ref_fasta), "-m", "-any", "-Oz", "-o", str(nygc_out)],
        ])
        subprocess.run(["bcftools", "index", "-ft", str(nygc_out)], check=True)

    core_bed = targets / "final_exome_core2000_hg38.bed"
    core_v1_bed = targets / "final_exome_core2000_v1matched_hg38.bed"
    full_bed = targets / "final_exome_targets_hg38.bed"
    ssnv_src = truth / "seqc2_hcc1395/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz"
    sind_src = truth / "seqc2_hcc1395/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz"
    if not core_bed.exists() and full_bed.exists() and ssnv_src.exists() and sind_src.exists():
        somatic_ex = set(
            subprocess.check_output(
                ["bedtools", "intersect", "-a", str(full_bed), "-b", str(ssnv_src), str(sind_src), "-u"],
                text=True,
            ).splitlines()
        )
        indel_ex = set()
        if (norm_dir / "giab_hg001_c1_norm.vcf.gz").exists():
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
        for l in all_lines[:: max(1, min(6, len(all_lines)))]:
            if len(chosen) >= 2000:
                break
            chosen.add(l)
        if not chosen:
            chosen = set(all_lines[:2000])
        ordered = sorted(chosen, key=lambda l: (CHR_ORDER.get(l.split("\t")[0], 999), int(l.split("\t")[1]), int(l.split("\t")[2])))
        core_bed.write_text("\n".join(ordered) + "\n")
        core_v1_bed.write_text("".join(f"{l.split()[0]}\t{int(l.split()[1])+1}\t{int(l.split()[2])+1}\n" for l in ordered))
        for out_name, hc_src in [
            ("final_c2a_core2000_seqc2_hc_hg38.bed", truth / "seqc2_hcc1395/High-Confidence_Regions_v1.2.bed"),
            ("final_c1_core2000_giab_hc_hg38.bed", truth / "giab_hg001/HG001_GRCh38_1_22_v4.2.1_benchmark.bed"),
        ]:
            if hc_src.exists():
                intersect_and_merge_bed(core_bed, hc_src, targets / out_name)

    for label, hc_bed in [
        ("c2a", targets / "final_c2a_core2000_seqc2_hc_hg38.bed"),
        ("c2b", targets / "final_c2b_seqc2_hc_hg38.bed"),
    ]:
        out_t = norm_dir / f"seqc2_{label}_somatic_norm.vcf.gz"
        if hc_bed.exists() and ssnv_src.exists() and sind_src.exists() and not (out_t.exists() and Path(str(out_t) + ".tbi").exists()):
            tmp_snv = norm_dir / f"tmp_{label}_snv.vcf.gz"
            tmp_ind = norm_dir / f"tmp_{label}_ind.vcf.gz"
            subprocess.run(["bcftools", "view", "-R", str(hc_bed), "-Oz", "-o", str(tmp_snv), str(ssnv_src)], check=True)
            subprocess.run(["bcftools", "index", "-ft", str(tmp_snv)], check=True)
            subprocess.run(["bcftools", "view", "-R", str(hc_bed), "-Oz", "-o", str(tmp_ind), str(sind_src)], check=True)
            subprocess.run(["bcftools", "index", "-ft", str(tmp_ind)], check=True)
            run_pipe([
                ["bcftools", "concat", "-a", str(tmp_snv), str(tmp_ind)],
                ["bcftools", "sort", "-Ou"],
                ["bcftools", "norm", "-f", str(ref_fasta), "-m", "-any", "-Oz", "-o", str(out_t)],
            ])
            subprocess.run(["bcftools", "index", "-ft", str(out_t)], check=True)
            for p in (tmp_snv, Path(str(tmp_snv) + ".tbi"), tmp_ind, Path(str(tmp_ind) + ".tbi")):
                p.unlink(missing_ok=True)
        loci_bed = targets / f"final_{label}_somatic_truth_loci_pad5_hg38.bed"
        if out_t.exists() and hc_bed.exists():
            write_truth_loci_bed(out_t, hc_bed, loci_bed, pad=5)

    gl_hcc = norm_dir / "hcc1395bl_c2a_germline_norm.vcf.gz"
    n1, n2 = pub / "c2a_wes_bams/HCC1395BL_WES_N1.bam", pub / "c2a_wes_bams/HCC1395BL_WES_N2.bam"
    if n1.exists() and n2.exists() and (targets / "final_c2a_core2000_seqc2_hc_hg38.bed").exists() and not (gl_hcc.exists() and Path(str(gl_hcc) + ".tbi").exists()):
        run_pipe([
            ["bcftools", "mpileup", "-a", "FORMAT/DP,FORMAT/AD", "-Ou", "-f", str(ref_fasta), "-R", str(targets / "final_c2a_core2000_seqc2_hc_hg38.bed"), "-d", "1000", "-Q", "20", "-q", "20", str(n1), str(n2)],
            ["bcftools", "call", "-mv", "-Ou"],
            ["bcftools", "view", "-i", 'QUAL>=100 && COUNT(GT="alt")==2 && MIN(FMT/DP)>=25'],
            ["bcftools", "norm", "-f", str(ref_fasta), "-m", "-any", "-Oz", "-o", str(gl_hcc)],
        ])
        subprocess.run(["bcftools", "index", "-ft", str(gl_hcc)], check=True)

    low_n = pub / "c2a_wes_bams/HCC1395BL_WES_N1_15x.bam"
    if n1.exists() and core_bed.exists() and not (low_n.exists() and Path(str(low_n) + ".bai").exists()):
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

    c3_shared = targets / "cohort3_avenio_shared_hg38.bed"
    c3_ctr = targets / "final_c3_avenio_ctr_hg38.bed"
    if c3_shared.exists() and (truth / "seqc2_lbx/CTR_hg38.bed.gz").exists() and not c3_ctr.exists():
        intersect_and_merge_bed(c3_shared, truth / "seqc2_lbx/CTR_hg38.bed.gz", c3_ctr)
    c3_neg = targets / "final_c3_avenio_known_neg_hg38.bed"
    if c3_ctr.exists() and (truth / "seqc2_lbx/KnownNegatives_hg38.bed.gz").exists() and not c3_neg.exists():
        intersect_and_merge_bed(c3_ctr, truth / "seqc2_lbx/KnownNegatives_hg38.bed.gz", c3_neg)
    if c3_ctr.exists() and (truth / "seqc2_lbx/KnownPositives_hg19ToHg38.vcf.gz").exists():
        norm_truth_vcf(truth / "seqc2_lbx/KnownPositives_hg19ToHg38.vcf.gz", c3_ctr, ref_fasta, norm_dir / "seqc2_c3_known_positives_norm.vcf.gz")

    c3b_bed = targets / "cohort3b_ultradeep80_hg38.bed"
    c3b_v1_bed = targets / "cohort3b_ultradeep80_v1matched_hg38.bed"
    if c3_shared.exists() and not c3b_bed.exists():
        c3_lines = [l for l in c3_shared.read_text().splitlines() if l]
        tp53_c3 = [l for l in c3_lines if l.split("\t")[0] == "chr17" and 7660000 <= int(l.split("\t")[1]) <= 7690000]
        picked = sorted(list(dict.fromkeys(tp53_c3 + c3_lines[::3]))[:80], key=lambda l: (CHR_ORDER.get(l.split("\t")[0], 999), int(l.split("\t")[1]), int(l.split("\t")[2])))
        c3b_bed.write_text("\n".join(picked) + "\n")
        c3b_v1_bed.write_text("".join(f"{l.split()[0]}\t{int(l.split()[1])+1}\t{int(l.split()[2])+1}\n" for l in picked))


def _manifest_c3_lists(pub: Path):
    rows_45628 = list(csv.DictReader((MANIFESTS / "prjeb45628_all.tsv").open(), delimiter="\t"))
    pos_aliases = [r["sample_alias"] for r in sorted([x for x in rows_45628 if "PosDeduped-" in x["submitted_ftp"]], key=lambda r: int(r["sample_alias"].split("_")[0]))]
    dedup_aliases = [r["sample_alias"] for r in sorted([x for x in rows_45628 if "/Deduped-" in x["submitted_ftp"]], key=lambda r: int(r["sample_alias"].split("_")[0]))]
    sort_aliases = [r["sample_alias"] for r in sorted([x for x in rows_45628 if "Sorted-" in x["submitted_ftp"]], key=lambda r: int(r["sample_alias"].split("_")[0]))]
    p110902 = [r["sample"] for r in csv.DictReader((MANIFESTS / "prjeb110902_deduped.tsv").open(), delimiter="\t")]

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


def build_baseline_specs(work_dir: Path, default_threads: int, ns2_caps: dict[str, bool] | None = None):
    """Exact 137-task historical comparison suite (553c3f3 pre-v2 defaults vs v1.1)."""
    caps = ns2_caps or {"p_adjust": True, "legacy_gt": True, "no_extra_robust": True, "legacy_model": True}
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
        # Support both the historical 553c3f3 binary (where BH, 75% GT, extra_robust=off,
        # extra_min=0.1, SOR=100 were compiled-in defaults) and the v2.0.0 binary (where
        # explicit compatibility flags reproduce those pre-calibration settings).
        extra_robust = bool(kw.pop("extra_robust", False))
        min_qval = kw.pop("min_qval", 50)
        sb_snv = kw.pop("sb_snv", None)
        sb_indel = kw.pop("sb_indel", None)
        extra_args = list(kw.pop("extra_args", []))
        if engine == "v2_native":
            base_flags: list[str] = []
            if caps.get("p_adjust", True):
                base_flags.extend(["--p-adjust", "bh"])
            if caps.get("legacy_gt", True):
                base_flags.append("--legacy-gt")
            if extra_robust:
                base_flags.append("--extra-robust")
            elif caps.get("no_extra_robust", True):
                base_flags.append("--no-extra-robust")
            if caps.get("p_adjust", True) or extra_robust:
                base_flags.extend(["--extra-min", "0.1"])
            if "--sb-snv" not in extra_args and (sb_snv is not None or caps.get("p_adjust", True)):
                base_flags.extend(["--sb-snv", str(sb_snv if sb_snv is not None else 100)])
            if "--sb-indel" not in extra_args and (sb_indel is not None or caps.get("p_adjust", True)):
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
            "canonical_stat_model": {
                "p_adjust": "bh",
                "gt_mode": "legacy_75pct",
                "extra_robust": extra_robust,
                "extra_min": 0.1,
                "sb_snv": sb_snv if sb_snv is not None else 100,
                "sb_indel": sb_indel if sb_indel is not None else 100,
            } if engine == "v2_native" else None,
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
            # In the archived 137-task campaign, c3a_Ep_v2_compat ran at 8 threads as the counterpart to c3a_Ep_v2_compat_t32.
            t_override = min(8, default_threads) if (mix_tag == "Ep" and slv == "compat") else default_threads
            add(f"c3a_{mix_tag}_v2_{slv}", "v2_native", bams_c3, c3_bed, solver=slv, threads=t_override)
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

    ann_extra: list[str] = []
    if caps.get("p_adjust", True):
        ann_extra.extend(["--p-adjust", "bh"])
    if caps.get("no_extra_robust", True):
        ann_extra.extend(["--no-extra-robust", "--extra-min", "0.1"])

    stage2 = []
    for base_tag, q0_v1, q0_v2, decomp_threads in [
        ("c1_core", "c1_core_v1_matched_q0", "c1_core_v2_compat_q0", min(4, default_threads)),
        ("c2a_std", "c2a_std_v1_matched_q0", "c2a_std_v2_compat_q0", default_threads),
        ("c3a_Ep", "c3a_Ep_v1_matched_q0", "c3a_Ep_v2_compat_q0", default_threads),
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
                    "canonical_stat_model": {"p_adjust": "bh", "extra_robust": False, "extra_min": 0.1},
                    "extra_args": list(ann_extra),
                    "threads": decomp_threads,
                })
    return stage1, stage2


def build_release_specs(work_dir: Path, default_threads: int):
    """Reproducible v2.0.0 release validation + expanded suite (Cohorts 1, 2A, 2B, 3A/3B, 3C, 4)."""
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

    # 1. Cohort 1 (germline WES N=50, thread invariance, and same-carrier binomial LLR vs 75% dosage isolation)
    add("c1_core_n50_v200_t32", c1_bams_50, core_ex, threads=default_threads)
    add("c1_core_n50_v200_t1", c1_bams_50, core_ex, threads=1)
    add("c1_full_v200", c1_bams_50, full_ex, threads=default_threads)
    add("c1_full_v200_legacy_gt", c1_bams_50, full_ex, threads=default_threads, extra_args=["--legacy-gt"])
    add("c1_full_v200_q0", c1_bams_50, full_ex, threads=default_threads, extra_args=["--min-qval", "0"])
    add("c1_core_n50_v200_legacy", c1_bams_50, core_ex, threads=default_threads, extra_args=["--legacy-model"])
    add("c1_core_n15_v200", c1_bams_15, core_ex, threads=default_threads)
    add("c1_core_n15_v200_noextra", c1_bams_15, core_ex, threads=default_threads, extra_args=["--no-extra-robust"])
    add("c1_core_n30_v200", c1_bams_30, core_ex, threads=default_threads)

    # 2. Cohort 2A (matched WES somatic; unrelated background donors kept unpaired)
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

    # 3. Cohort 2B (200x WGS purity dilutions; unrelated 30x WGS donors kept unpaired)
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

    # 5. Cohort 3C: Matched UMI-background N=78, single-spike 125-BAM runs (task IDs c3c_n124_* retained for archive compatibility),
    # and 126-BAM combined scaling run (task IDs c3c_n125_* retained for archive compatibility).
    bams_dedup_78_ep = [*dedup_76, bf_bam, ep_bam]
    bams_dedup_78_df = [*dedup_76, bf_bam, df_bam]
    add("c3c_n78_dedup_Ep_v200_q13", bams_dedup_78_ep, c3_bed)
    add("c3c_n78_dedup_Ep_v200_q25", bams_dedup_78_ep, c3_bed, extra_args=["-Q", "25"])
    add("c3c_n78_dedup_Df_v200_q13", bams_dedup_78_df, c3_bed)
    add("c3c_n78_dedup_Df_v200_q25", bams_dedup_78_df, c3_bed, extra_args=["-Q", "25"])

    bams_125_ep = [*dedup_76, *prjeb110902_47, bf_bam, ep_bam]
    bams_125_df = [*dedup_76, *prjeb110902_47, bf_bam, df_bam]
    add("c3c_n124_Ep_v200_q13", bams_125_ep, c3_bed)
    add("c3c_n124_Ep_v200_q25", bams_125_ep, c3_bed, extra_args=["-Q", "25"])
    add("c3c_n124_Df_v200_q13", bams_125_df, c3_bed)
    add("c3c_n124_Df_v200_q25", bams_125_df, c3_bed, extra_args=["-Q", "25"])

    bams_126_scaling = [*dedup_76, *prjeb110902_47, bf_bam, ep_bam, df_bam]
    add("c3c_n125_v200_q13", bams_126_scaling, c3_bed)
    add("c3c_n125_v200_q25", bams_126_scaling, c3_bed, extra_args=["-Q", "25"])

    # 6. Cohort 4: FFPE WES 1h, 2h, 6h, 24h + 24h FFPE_T / Frozen_N (background donors unpaired)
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


def build_issue201_specs(work_dir: Path, default_threads: int, runs_subdir: str = "runs_issue201"):
    """Targeted supplemental tasks in runs_issue201/ for #201 closure while reusing runs_v2_0_0/ and runs/."""
    pub = work_dir / "public_data"
    targets = work_dir / "targets"
    runs_v2 = work_dir / "runs_v2_0_0"
    runs_201 = work_dir / runs_subdir
    donors_50 = [r["sample"] for r in csv.DictReader((MANIFESTS / "cohort1_50_1000g.tsv").open(), delimiter="\t")]
    c1_bams_50 = [str(pub / f"c1_exome_bams/{sm}.bam") for sm in donors_50]
    bg_exome_28 = c1_bams_50[1:29]
    bg_wgs_28 = [str(pub / f"c2b_wgs_bams/{sm}.bam") for sm in donors_50[1:29]]
    pos_76, dedup_76, _, _ = _manifest_c3_lists(pub)

    full_ex = str(targets / "final_exome_targets_hg38.bed")
    core_ex = str(targets / "final_exome_core2000_hg38.bed")
    wgs_bed = str(targets / "final_c2b_seqc2_hc_hg38.bed")
    c3_bed = str(targets / "cohort3_avenio_shared_hg38.bed")
    c2a_loci_bed = str(targets / "final_c2a_somatic_truth_loci_pad5_hg38.bed")
    c2b_loci_bed = str(targets / "final_c2b_somatic_truth_loci_pad5_hg38.bed")

    t1 = str(pub / "c2a_wes_bams/HCC1395_WES_T1.bam")
    t2 = str(pub / "c2a_wes_bams/HCC1395_WES_T2.bam")
    n1 = str(pub / "c2a_wes_bams/HCC1395BL_WES_N1.bam")
    n1_15x = str(pub / "c2a_wes_bams/HCC1395BL_WES_N1_15x.bam")
    wgs_n1 = str(pub / "c2b_wgs_bams/HCC1395BL_WGS_N1.bam")
    bf_bam = str(pub / "c3a_cfdna_posdedup_bams/SEQC2_SampleBf_0pct.bam")
    ep_bam = str(pub / "c3a_cfdna_posdedup_bams/SEQC2_SampleEp_lowVAF.bam")
    df_bam = str(pub / "c3a_cfdna_posdedup_bams/SEQC2_SampleDf_ultralowVAF.bam")
    c3a_pos_36 = sorted(pos_76[:36])

    stage1 = []

    def add_call(task_id, bams, bed, extra_args=None, pairs=None, threads=default_threads):
        stage1.append({
            "suite": "issue201",
            "task_id": task_id,
            "out_dir": str(runs_201 / task_id),
            "engine": "v2_native",
            "bams": list(bams),
            "bed": str(bed),
            "threads": threads,
            "extra_args": list(extra_args or []),
            "pairs": list(pairs) if pairs else None,
        })

    # A. Sample-specific unbiased truth-locus read counts (Finding C: T1, T2, FFPE 1h..24h, and WGS 0..100%).
    wes_ffpe_12 = [
        t1, t2, n1, n1_15x,
        *(str(pub / f"c4_ffpe_wes_bams/HCC1395_FFPE_{tp}_T.bam") for tp in ("1h", "2h", "6h", "24h")),
        *(str(pub / f"c4_ffpe_wes_bams/HCC1395BL_FFPE_{tp}_N.bam") for tp in ("1h", "2h", "6h", "24h")),
    ]
    unbiased_flags = ["--min-qval", "0", "--min-ao", "1", "--min-af", "0", "--min-dp", "1", "--all-snvs", "--sb-snv", "1000", "--sb-indel", "1000"]
    add_call("i201_truth_counts_c2a_c4_default", wes_ffpe_12, c2a_loci_bed, extra_args=unbiased_flags, threads=min(8, default_threads))
    add_call("i201_truth_counts_c2a_c4_q25", wes_ffpe_12, c2a_loci_bed, extra_args=["-Q", "25", *unbiased_flags], threads=min(8, default_threads))
    add_call("i201_truth_counts_c2a_c4_nobaq", wes_ffpe_12, c2a_loci_bed, extra_args=["-B", *unbiased_flags], threads=min(8, default_threads))

    wgs_11 = [
        *(str(pub / f"c2b_wgs_bams/HCC1395_SPP_{pur}.bam") for pur in ("0pct", "5pct", "10pct", "20pct", "50pct", "100pct")),
        wgs_n1,
        *bg_wgs_28[:4],
    ]
    add_call("i201_truth_counts_c2b_wgs", wgs_11, c2b_loci_bed, extra_args=unbiased_flags, threads=min(8, default_threads))

    # B. Missing QVAL=0 candidate-count VCFs for cohorts not already covered by runs_v2_0_0/*_q0.
    q0_flags = ["--min-qval", "0", "--sb-snv", "1000", "--sb-indel", "1000"]
    add_call(
        "i201_c2a_shared_v200_q0",
        [t1, t2, n1, *bg_exome_28],
        core_ex,
        extra_args=q0_flags,
        pairs=[("HCC1395_WES_T1", "HCC1395BL_WES_N1"), ("HCC1395_WES_T2", "HCC1395BL_WES_N1")],
    )
    add_call(
        "i201_c2a_lownorm_v200_q0",
        [t1, n1_15x, *bg_exome_28],
        core_ex,
        extra_args=q0_flags,
        pairs=[("HCC1395_WES_T1", "HCC1395BL_WES_N1_15x")],
    )
    add_call(
        "i201_c2b_100pct_v200_dp30_q0",
        [str(pub / "c2b_wgs_bams/HCC1395_SPP_100pct.bam"), wgs_n1, *bg_wgs_28],
        wgs_bed,
        extra_args=["--min-dp", "30", *q0_flags],
        pairs=[("HCC1395_SPP_100pct", "HCC1395BL_WGS_N1")],
    )
    add_call("i201_c3a_Ep_v200_q13_q0", [*c3a_pos_36, bf_bam, ep_bam], c3_bed, extra_args=q0_flags)
    add_call("i201_c3a_Ep_v200_q25_q0", [*c3a_pos_36, bf_bam, ep_bam], c3_bed, extra_args=["-Q", "25", *q0_flags])
    add_call("i201_c3a_Df_v200_q25_q0", [*c3a_pos_36, bf_bam, df_bam], c3_bed, extra_args=["-Q", "25", *q0_flags])
    add_call("i201_c3c_n78_dedup_Ep_v200_q25_q0", [*dedup_76, bf_bam, ep_bam], c3_bed, extra_args=["-Q", "25", *q0_flags])
    add_call(
        "i201_c4_24h_v200_default_q0",
        [str(pub / "c4_ffpe_wes_bams/HCC1395_FFPE_24h_T.bam"), str(pub / "c4_ffpe_wes_bams/HCC1395BL_FFPE_24h_N.bam"), *bg_exome_28],
        core_ex,
        extra_args=q0_flags,
        pairs=[("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")],
    )

    # C. Unbiased `--no-extra-robust --min-qval 0` candidate supplements (Finding 2.D) so union(q0_extra, q0_noextra)
    # covers every candidate site eligible under either `--extra-robust` or `--no-extra-robust` / `--legacy-model`.
    q0_noextra_flags = ["--no-extra-robust", *q0_flags]
    noextra_q0_arms = [
        ("c1_full", c1_bams_50, full_ex, q0_noextra_flags, None),
        ("c2a_std", [t1, n1, *bg_exome_28], core_ex, q0_noextra_flags, [("HCC1395_WES_T1", "HCC1395BL_WES_N1")]),
        ("c2a_shared", [t1, t2, n1, *bg_exome_28], core_ex, q0_noextra_flags, [("HCC1395_WES_T1", "HCC1395BL_WES_N1"), ("HCC1395_WES_T2", "HCC1395BL_WES_N1")]),
        ("c2a_lownorm", [t1, n1_15x, *bg_exome_28], core_ex, q0_noextra_flags, [("HCC1395_WES_T1", "HCC1395BL_WES_N1_15x")]),
        ("c2b_0pct_dp20", [str(pub / "c2b_wgs_bams/HCC1395_SPP_0pct.bam"), wgs_n1, *bg_wgs_28], wgs_bed, ["--min-dp", "20", *q0_noextra_flags], [("HCC1395_SPP_0pct", "HCC1395BL_WGS_N1")]),
        ("c2b_5pct_dp20", [str(pub / "c2b_wgs_bams/HCC1395_SPP_5pct.bam"), wgs_n1, *bg_wgs_28], wgs_bed, ["--min-dp", "20", *q0_noextra_flags], [("HCC1395_SPP_5pct", "HCC1395BL_WGS_N1")]),
        ("c2b_20pct_dp20", [str(pub / "c2b_wgs_bams/HCC1395_SPP_20pct.bam"), wgs_n1, *bg_wgs_28], wgs_bed, ["--min-dp", "20", *q0_noextra_flags], [("HCC1395_SPP_20pct", "HCC1395BL_WGS_N1")]),
        ("c2b_100pct_dp20", [str(pub / "c2b_wgs_bams/HCC1395_SPP_100pct.bam"), wgs_n1, *bg_wgs_28], wgs_bed, ["--min-dp", "20", *q0_noextra_flags], [("HCC1395_SPP_100pct", "HCC1395BL_WGS_N1")]),
        ("c2b_100pct_dp30", [str(pub / "c2b_wgs_bams/HCC1395_SPP_100pct.bam"), wgs_n1, *bg_wgs_28], wgs_bed, ["--min-dp", "30", *q0_noextra_flags], [("HCC1395_SPP_100pct", "HCC1395BL_WGS_N1")]),
        ("c3a_Ep_q13", [*c3a_pos_36, bf_bam, ep_bam], c3_bed, q0_noextra_flags, None),
        ("c3a_Ep_q25", [*c3a_pos_36, bf_bam, ep_bam], c3_bed, ["-Q", "25", *q0_noextra_flags], None),
        ("c3a_Df_q25", [*c3a_pos_36, bf_bam, df_bam], c3_bed, ["-Q", "25", *q0_noextra_flags], None),
        ("c3_n78_Ep_q25", [*pos_76, bf_bam, ep_bam], c3_bed, ["-Q", "25", *q0_noextra_flags], None),
        ("c3c_n78_dedup_Ep_q25", [*dedup_76, bf_bam, ep_bam], c3_bed, ["-Q", "25", *q0_noextra_flags], None),
        ("c4_24h_default", [str(pub / "c4_ffpe_wes_bams/HCC1395_FFPE_24h_T.bam"), str(pub / "c4_ffpe_wes_bams/HCC1395BL_FFPE_24h_N.bam"), *bg_exome_28], core_ex, q0_noextra_flags, [("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")]),
    ]
    for coh_tag, arm_bams, arm_bed, arm_flags, arm_pairs in noextra_q0_arms:
        add_call(f"i201_q0_noextra_{coh_tag}", arm_bams, arm_bed, extra_args=arm_flags, pairs=arm_pairs)

    # D. Representative direct `needlestack call` runs to verify exact parity against union(q0_extra, q0_noextra) + annotate.
    add_call("i201_direct_c1_full_profile", c1_bams_50, full_ex, extra_args=["--solver", "profile"])
    add_call("i201_direct_c1_full_noextra", c1_bams_50, full_ex, extra_args=["--no-extra-robust"])
    add_call("i201_direct_c2a_std_profile", [t1, n1, *bg_exome_28], core_ex, extra_args=["--solver", "profile"], pairs=[("HCC1395_WES_T1", "HCC1395BL_WES_N1")])
    add_call("i201_direct_c2a_std_noextra", [t1, n1, *bg_exome_28], core_ex, extra_args=["--no-extra-robust"], pairs=[("HCC1395_WES_T1", "HCC1395BL_WES_N1")])
    add_call("i201_direct_c2a_lownorm_profile", [t1, n1_15x, *bg_exome_28], core_ex, extra_args=["--solver", "profile"], pairs=[("HCC1395_WES_T1", "HCC1395BL_WES_N1_15x")])
    add_call(
        "i201_direct_c2b_20pct_dp20_profile",
        [str(pub / "c2b_wgs_bams/HCC1395_SPP_20pct.bam"), wgs_n1, *bg_wgs_28],
        wgs_bed,
        extra_args=["--min-dp", "20", "--solver", "profile"],
        pairs=[("HCC1395_SPP_20pct", "HCC1395BL_WGS_N1")],
    )
    add_call("i201_direct_c3a_Ep_q25_profile", [*c3a_pos_36, bf_bam, ep_bam], c3_bed, extra_args=["-Q", "25", "--solver", "profile"])
    add_call(
        "i201_direct_c4_24h_profile",
        [str(pub / "c4_ffpe_wes_bams/HCC1395_FFPE_24h_T.bam"), str(pub / "c4_ffpe_wes_bams/HCC1395BL_FFPE_24h_N.bam"), *bg_exome_28],
        core_ex,
        extra_args=["--solver", "profile"],
        pairs=[("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")],
    )

    # E. Stage 2: 6-way solver and carrier-exclusion annotations from union(q0_extra, q0_noextra) count VCFs (zero BAM I/O).
    q0_sources = [
        ("c1_full", runs_v2 / "c1_full_v200_q0/calls.vcf", []),
        ("c2a_std", runs_v2 / "c2a_std_v200_q0/calls.vcf", []),
        ("c2a_shared", runs_201 / "i201_c2a_shared_v200_q0/calls.vcf", []),
        ("c2a_lownorm", runs_201 / "i201_c2a_lownorm_v200_q0/calls.vcf", []),
        ("c2b_0pct_dp20", runs_v2 / "c2b_0pct_v200_dp20_q0/calls.vcf", ["--min-dp", "20"]),
        ("c2b_5pct_dp20", runs_v2 / "c2b_5pct_v200_dp20_q0/calls.vcf", ["--min-dp", "20"]),
        ("c2b_20pct_dp20", runs_v2 / "c2b_20pct_v200_dp20_q0/calls.vcf", ["--min-dp", "20"]),
        ("c2b_100pct_dp20", runs_v2 / "c2b_100pct_v200_dp20_q0/calls.vcf", ["--min-dp", "20"]),
        ("c2b_100pct_dp30", runs_201 / "i201_c2b_100pct_v200_dp30_q0/calls.vcf", ["--min-dp", "30"]),
        ("c3a_Ep_q13", runs_201 / "i201_c3a_Ep_v200_q13_q0/calls.vcf", []),
        ("c3a_Ep_q25", runs_201 / "i201_c3a_Ep_v200_q25_q0/calls.vcf", []),
        ("c3a_Df_q25", runs_201 / "i201_c3a_Df_v200_q25_q0/calls.vcf", []),
        ("c3_n78_Ep_q25", runs_v2 / "c3_n78_Ep_v200_q25_q0/calls.vcf", []),
        ("c3c_n78_dedup_Ep_q25", runs_201 / "i201_c3c_n78_dedup_Ep_v200_q25_q0/calls.vcf", []),
        ("c4_24h_default", runs_201 / "i201_c4_24h_v200_default_q0/calls.vcf", []),
    ]
    solver_modes = [
        ("compat_default", "compat", []),
        ("compat_noextra", "compat", ["--no-extra-robust"]),
        ("profile_default", "profile", []),
        ("profile_noextra", "profile", ["--no-extra-robust"]),
        ("solver_legacy_matched", "legacy", []),
        ("legacy_model", None, ["--legacy-model"]),
    ]
    stage2 = []
    for coh_tag, src_vcf, base_ann_args in q0_sources:
        noextra_src = runs_201 / f"i201_q0_noextra_{coh_tag}/calls.vcf"
        for mode_tag, slv, mode_args in solver_modes:
            tid = f"i201_ann_{coh_tag}__{mode_tag}"
            stage2.append({
                "suite": "issue201",
                "task_id": tid,
                "out_dir": str(runs_201 / tid),
                "engine": "v2_annotate",
                "count_source_vcf": str(src_vcf),
                "extra_count_source_vcfs": [str(noextra_src)],
                "solver": slv,
                "extra_args": [*base_ann_args, *mode_args],
                "threads": min(8, default_threads),
            })
    return stage1, stage2


def build_specs(work_dir: Path, default_threads: int, suite: str = "release", ns2_caps: dict[str, bool] | None = None, issue201_subdir: str = "runs_issue201"):
    if suite == "baseline":
        return build_baseline_specs(work_dir, default_threads, ns2_caps=ns2_caps)
    if suite == "issue201":
        return build_issue201_specs(work_dir, default_threads, runs_subdir=issue201_subdir)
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


def _parse_kv_header(raw_inner: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for m in re.finditer(r'([A-Za-z0-9_]+)=(?:"([^"]*)"|([^,>]*))', raw_inner):
        out[m.group(1)] = m.group(2) if m.group(2) is not None else m.group(3)
    return out


def inspect_vcf_integrity(vcf_path: Path) -> dict:
    """Validate VCF header, embedded Needlestack settings, sample columns on every record, and SHA-256."""
    if not vcf_path.exists():
        return {
            "exists": False, "valid_header": False, "valid_sample_columns": False,
            "n_records": None, "samples": [], "vcf_sha256": None, "header_meta": {},
        }
    has_fileformat = False
    has_chrom = False
    valid_cols = True
    samples: list[str] = []
    header_meta: dict = {}
    n_records = 0
    expected_ncols = 9
    opener = gzip.open if vcf_path.suffix == ".gz" else open
    try:
        with opener(vcf_path, "rt") as fh:
            for line in fh:
                if line.startswith("##fileformat=VCF"):
                    has_fileformat = True
                elif line.startswith("##source="):
                    header_meta["source"] = line.strip()[len("##source="):]
                elif line.startswith("##needlestackModel=<") and line.rstrip().endswith(">"):
                    header_meta["model"] = _parse_kv_header(line.strip()[len("##needlestackModel=<"):-1])
                elif line.startswith("##needlestackCall=<") and line.rstrip().endswith(">"):
                    header_meta["call"] = _parse_kv_header(line.strip()[len("##needlestackCall=<"):-1])
                elif line.startswith("##needlestackAnnotation=<") and line.rstrip().endswith(">"):
                    header_meta["annotation"] = _parse_kv_header(line.strip()[len("##needlestackAnnotation=<"):-1])
                elif line.startswith("##filter="):
                    header_meta["v1_filter"] = line.strip()[len("##filter="):].strip('"')
                elif line.startswith("##"):
                    continue
                elif line.startswith("#CHROM\t"):
                    has_chrom = True
                    cols_h = line.rstrip("\n").split("\t")
                    samples = cols_h[9:]
                    expected_ncols = 9 + len(samples)
                elif line.strip():
                    if not has_chrom:
                        valid_cols = False
                        break
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) != expected_ncols or any(c == "" for c in cols):
                        valid_cols = False
                        break
                    n_records += 1
    except (OSError, EOFError, UnicodeDecodeError):
        valid_cols = False
    valid = has_fileformat and has_chrom and valid_cols
    return {
        "exists": True,
        "valid_header": valid,
        "valid_sample_columns": valid_cols and has_chrom,
        "n_records": n_records if valid else None,
        "samples": samples,
        "vcf_sha256": sha256_file(vcf_path) if valid else None,
        "header_meta": header_meta,
    }


def export_count_only_vcf(src_vcf: Path, dst_vcf_gz: Path, extra_src_vcfs: list[Path] | None = None):
    """Strip statistical annotations from one or more QVAL=0 VCFs (unioning candidate alleles and permuting sample columns to match src_vcf)."""
    plain = dst_vcf_gz.with_suffix("")
    kept_headers: list[str] = []
    contig_rank: dict[str, int] = {}
    primary_samples: list[str] = []
    seen_keys: set[tuple[str, int, str, str]] = set()
    rows: list[tuple[int, str, int, str, str, str]] = []

    def _read_count_vcf(vpath: Path, is_primary: bool):
        nonlocal primary_samples
        opener = gzip.open if vpath.suffix == ".gz" else open
        perm: list[int] | None = None
        with opener(vpath, "rt") as fin:
            for line in fin:
                if line.startswith("##"):
                    if is_primary and any(line.startswith(p) for p in ("##fileformat=", "##contig=", "##reference=")):
                        kept_headers.append(line)
                        if line.startswith("##contig=<"):
                            m_id = re.search(r"ID=([^,>]+)", line)
                            if m_id and m_id.group(1) not in contig_rank:
                                contig_rank[m_id.group(1)] = len(contig_rank)
                    continue
                if line.startswith("#CHROM\t"):
                    sms = line.rstrip("\n").split("\t")[9:]
                    if is_primary:
                        primary_samples = sms
                        perm = list(range(len(sms)))
                    else:
                        if set(sms) != set(primary_samples) or len(sms) != len(primary_samples):
                            raise ValueError(f"Sample mismatch between {src_vcf} and {vpath}")
                        idx_map = {s: i for i, s in enumerate(sms)}
                        perm = [idx_map[s] for s in primary_samples]
                    continue
                if not line.strip():
                    continue
                assert perm is not None
                p = line.rstrip("\n").split("\t")
                key = (p[0], int(p[1]), p[3], p[4])
                if key in seen_keys:
                    continue
                seen_keys.add(key)
                fmt = p[8].split(":")
                i_dp, i_ro, i_ao = fmt.index("DP"), fmt.index("RO"), fmt.index("AO")
                i_sb = fmt.index("SB") if "SB" in fmt else None
                raw_cells = p[9:]
                cells = []
                for src_i in perm:
                    vals = raw_cells[src_i].split(":")
                    dp_s, ro_s, ao_s = vals[i_dp], vals[i_ro], vals[i_ao]
                    sb_s = vals[i_sb] if (i_sb is not None and i_sb < len(vals)) else ".,.,.,."
                    if dp_s in (".", "0", "NA") or ro_s in (".", "NA") or ao_s in (".", "NA"):
                        cells.append(f"./.:0:.,.:{sb_s}")
                    else:
                        cells.append(f"./.:{dp_s}:{ro_s},{ao_s}:{sb_s}")
                c_rank = contig_rank.get(p[0], CHR_ORDER.get(p[0], 999999))
                row_txt = "\t".join([p[0], p[1], ".", p[3], p[4], ".", ".", ".", "GT:DP:AD:SB", *cells]) + "\n"
                rows.append((c_rank, p[0], key[1], p[3], p[4], row_txt))

    _read_count_vcf(src_vcf, is_primary=True)
    for extra_v in (extra_src_vcfs or []):
        if extra_v.exists():
            _read_count_vcf(extra_v, is_primary=False)

    if extra_src_vcfs:
        rows.sort(key=lambda r: (r[0], r[1], r[2], r[3], r[4]))

    with plain.open("w") as fout:
        for hln in kept_headers:
            fout.write(hln)
        fout.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fout.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        fout.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths RO,AO">\n')
        fout.write('##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Strand counts Rf,Rr,Af,Ar">\n')
        fout.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *primary_samples]) + "\n")
        for r in rows:
            fout.write(r[5])
    subprocess.run(["bgzip", "-f", str(plain)], check=True)


def run_single_task(
    spec: dict,
    ref_fasta: Path,
    ns2_bin: Path,
    v1_dir: Path | None,
    converter_bin: Path | None,
    force: bool = False,
    digest_cache: DigestCache | None = None,
):
    task_id = spec["task_id"]
    out_dir = Path(spec["out_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    done_json, out_vcf = out_dir / "metrics.json", out_dir / "calls.vcf"
    bin_ver, bin_digest = binary_metadata(ns2_bin)
    dcache = digest_cache or DigestCache(None)
    prov_key, prov_summary = compute_provenance_v2(spec, ref_fasta, bin_digest, dcache, v1_dir, converter_bin)
    dcache.save()

    if not force and done_json.exists() and out_vcf.exists():
        try:
            existing = json.loads(done_json.read_text())
        except json.JSONDecodeError:
            existing = {}
        vcf_check = inspect_vcf_integrity(out_vcf)
        ver = verify_task_against_spec(
            spec,
            existing,
            vcf_check,
            out_vcf,
            ref_fasta,
            bin_digest,
            prov_summary,
            prov_key,
            default_threads=int(spec.get("threads", 8)),
            dcache=dcache,
            v1_dir=v1_dir,
            converter_bin=converter_bin,
        )
        if (
            existing.get("provenance_schema") == PROVENANCE_SCHEMA
            and _is_sha256_hex(existing.get("vcf_sha256"))
            and existing.get("vcf_sha256") == vcf_check.get("vcf_sha256")
            and ver["status"] == "VERIFIED_CONTEMPORANEOUS"
            and ver["verified_for_reuse"] is True
        ):
            print(f"[SKIP] {task_id} matches provenance {prov_key[:12]}", flush=True)
            return
        print(f"[RERUN] {task_id} cache invalidated ({ver['status']}: {ver['reasons'][:3]})", flush=True)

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
        threads = int(spec.get("threads", 8))
        resolved_bams = [Path(b).resolve() for b in spec.get("bams", [])]
        union_hdr = build_union_sq_header(resolved_bams) if (spec.get("reheader_to_first_bam") and resolved_bams) else None
        for src_bam in resolved_bams:
            if union_hdr is not None:
                dst_bam = bam_dir / src_bam.name
                harmonize_bam_to_header(src_bam, union_hdr, dst_bam, work, threads=threads)
            else:
                dst_bam = bam_dir / src_bam.name
                dst_bam.symlink_to(src_bam)
                bai = Path(f"{src_bam}.bai")
                if not bai.exists():
                    bai = src_bam.with_suffix(".bai")
                (bam_dir / f"{src_bam.name}.bai").symlink_to(bai)
            bams.append(dst_bam)
        if spec["engine"] == "v1.1_nextflow" or spec.get("suite") == "baseline":
            bams.sort(key=lambda p: p.name)

        ref_link = work / "ref.fasta"
        ref_link.symlink_to(ref_fasta.resolve())
        (work / "ref.fasta.fai").symlink_to(Path(f"{ref_fasta.resolve()}.fai"))

        pairs_path = None
        if spec.get("pairs"):
            pairs_path = work / "tn_pairs.txt"
            pairs_path.write_text("TUMOR\tNORMAL\n" + "".join(f"{t}\t{n}\n" for t, n in spec["pairs"]))

        time_log = work / "gnu_time.txt"
        time_prefix = ["/usr/bin/time", "-v", "-o", str(time_log)] if Path("/usr/bin/time").exists() and os.uname().sysname == "Linux" else []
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
            extra_srcs = [Path(p) for p in (spec.get("extra_count_source_vcfs") or [])]
            missing_extra = [str(p) for p in extra_srcs if not p.exists()]
            if missing_extra:
                raise FileNotFoundError(f"Task {task_id} missing supplementary count source VCF(s): {missing_extra}")
            export_count_only_vcf(Path(spec["count_source_vcf"]), cnt_vcf_gz, extra_src_vcfs=extra_srcs)
            produced_vcf = work / "calls.vcf"
            core_cmd = [
                str(ns2_bin.resolve()), "annotate",
                "--threads", str(threads), "--force", "--output", str(produced_vcf),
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
                fail_meta = {
                    "task_id": task_id,
                    "suite": spec.get("suite", "release"),
                    "status": "EXPECTED_V1_FAILURE",
                    "return_code": proc.returncode,
                    "engine": engine,
                    "provenance_key": prov_key,
                    "provenance_schema": PROVENANCE_SCHEMA,
                    "provenance_inputs": prov_summary,
                }
                (out_dir / "metrics.json").write_text(json.dumps(fail_meta, indent=2))
                return
            raise RuntimeError(f"Task {task_id} failed (rc={proc.returncode}): {proc.stderr[-1500:]}")

        tmp_vcf = out_dir / f"calls.vcf.{os.getpid()}.tmp"
        shutil.copy2(produced_vcf, tmp_vcf)
        tmp_vcf.replace(out_vcf)
        vcf_check = inspect_vcf_integrity(out_vcf)
        if not vcf_check["valid_header"]:
            raise RuntimeError(f"Task {task_id} produced an invalid or truncated VCF header: {out_vcf}")
        tstats = parse_gnu_time(time_log)
        meta = {
            "task_id": task_id,
            "suite": spec.get("suite", "release"),
            "status": "OK",
            "engine": engine,
            "binary_version": bin_ver,
            "binary_sha256": bin_digest,
            "provenance_schema": PROVENANCE_SCHEMA,
            "provenance_key": prov_key,
            "provenance_inputs": prov_summary,
            "vcf_sha256": vcf_check["vcf_sha256"],
            "solver": expected_effective_settings(spec)["solver"],
            "threads": threads,
            "reheader_to_first_bam": bool(spec.get("reheader_to_first_bam", False)),
            "n_bams": len(spec.get("bams", [])),
            "pairs": spec.get("pairs") or [],
            "extra_args": extra_args,
            "command": core_cmd,
            "wall_sec": round(wall_s, 3),
            "n_emitted_records": vcf_check["n_records"],
            **tstats,
        }
        tmp_json = out_dir / f"metrics.json.{os.getpid()}.tmp"
        tmp_json.write_text(json.dumps(meta, indent=2))
        tmp_json.replace(done_json)
        print(f"[OK] {task_id}: wall={wall_s:.2f}s records={vcf_check['n_records']}", flush=True)


def verify_task_against_spec(
    spec: dict,
    meta: dict,
    vcheck: dict,
    vpath: Path,
    ref_fasta: Path,
    expected_bin_digest: str,
    prov_summary: dict,
    live_prov_key: str,
    default_threads: int = 32,
    dcache: DigestCache | None = None,
    v1_dir: Path | None = None,
    converter_bin: Path | None = None,
) -> dict:
    """Fail-closed task verifier: Schema-3 tasks must satisfy every contemporary check; historical tiers apply only to genuine historical schemas."""
    reasons: list[str] = []
    missing_fields: list[str] = []
    engine = spec["engine"]
    exp = expected_effective_settings(spec)
    exp_reheader = bool(spec.get("reheader_to_first_bam", False))
    rec_schema = meta.get("provenance_schema")

    # Reject unsupported future or malformed provenance_schema values immediately.
    if rec_schema is not None and (isinstance(rec_schema, bool) or not isinstance(rec_schema, int) or rec_schema not in (1, 2, PROVENANCE_SCHEMA)):
        reasons.append(f"UNSUPPORTED_PROVENANCE_SCHEMA:{rec_schema!r}")

    if meta.get("task_id") != spec["task_id"]:
        reasons.append(f"TASK_ID_MISMATCH:{meta.get('task_id')}!={spec['task_id']}")
    if meta.get("status") != "OK":
        reasons.append(f"STATUS_NOT_OK:{meta.get('status')}")
    if meta.get("engine") != engine:
        reasons.append(f"ENGINE_MISMATCH:{meta.get('engine')}!={engine}")
    if meta.get("threads") != int(spec.get("threads", default_threads)):
        reasons.append(f"THREADS_MISMATCH:{meta.get('threads')}!={int(spec.get('threads', default_threads))}")
    if meta.get("engine") == "v1.1_nextflow":
        rec_solver = "v1.1"
    else:
        rec_ea = list(meta.get("extra_args") or [])
        rec_solver = meta.get("solver")
        if "--legacy-model" in rec_ea:
            rec_solver = "legacy"
        elif "--solver" in rec_ea:
            si = rec_ea.index("--solver")
            if si + 1 < len(rec_ea):
                rec_solver = rec_ea[si + 1]
    if rec_solver != exp["solver"]:
        reasons.append(f"SOLVER_MISMATCH:{rec_solver}!={exp['solver']}")

    if not vcheck["exists"]:
        reasons.append("MISSING_VCF")
    elif not vcheck["valid_header"] or not vcheck["valid_sample_columns"]:
        reasons.append("INVALID_OR_TRUNCATED_VCF")
    elif vcheck["n_records"] != meta.get("n_emitted_records"):
        reasons.append(f"RECORD_COUNT_MISMATCH:{vcheck['n_records']}!={meta.get('n_emitted_records')}")

    if "vcf_sha256" in meta and meta.get("vcf_sha256") is not None:
        if not _is_sha256_hex(meta.get("vcf_sha256")) or vcheck.get("vcf_sha256") != meta.get("vcf_sha256"):
            reasons.append("VCF_SHA256_MISMATCH")
    elif rec_schema in (2, PROVENANCE_SCHEMA):
        reasons.append("MISSING_CONTEMPORARY_VCF_SHA256")
    else:
        missing_fields.append("vcf_sha256")

    expected_samples = prov_summary["ordered_samples"]
    if expected_samples and vcheck["samples"] != expected_samples:
        if set(vcheck["samples"]) == set(expected_samples) and len(vcheck["samples"]) == len(expected_samples):
            reasons.append("SAMPLE_ORDER_MISMATCH")
        else:
            reasons.append("SAMPLE_SET_MISMATCH")

    # Verify executable identity.
    recorded_bin_sha = meta.get("binary_sha256")
    hm = vcheck.get("header_meta", {})
    if engine.startswith("v2_"):
        if recorded_bin_sha:
            if not _is_sha256_hex(recorded_bin_sha):
                reasons.append("INVALID_BINARY_SHA256")
            elif expected_bin_digest not in ("missing", "") and recorded_bin_sha != expected_bin_digest:
                reasons.append("BINARY_SHA256_MISMATCH")
        elif rec_schema in (1, 2, PROVENANCE_SCHEMA) or "provenance_key" in meta:
            reasons.append("MISSING_BINARY_SHA256")
        else:
            missing_fields.append("binary_sha256")
            if not str(hm.get("source", "")).startswith("needlestack-2."):
                reasons.append(f"UNEXPECTED_VCF_SOURCE:{hm.get('source')}")
    else:
        if hm.get("source") != "needlestack v1.1":
            reasons.append(f"UNEXPECTED_V1_SOURCE:{hm.get('source')}")

    # Verify options recorded in metrics.json when present.
    if "min_qval" in meta and meta["min_qval"] is not None and abs(float(meta["min_qval"]) - exp["min_qval"]) > 1e-9:
        reasons.append(f"METRICS_MIN_QVAL_MISMATCH:{meta['min_qval']}!={exp['min_qval']}")
    if "extra_robust" in meta and meta["extra_robust"] is not None and bool(meta["extra_robust"]) != exp["extra_robust"]:
        reasons.append(f"METRICS_EXTRA_ROBUST_MISMATCH:{meta['extra_robust']}!={exp['extra_robust']}")
    if "reheader_to_first_bam" in meta and meta["reheader_to_first_bam"] is not None:
        if bool(meta["reheader_to_first_bam"]) != exp_reheader:
            reasons.append(f"REHEADER_TO_FIRST_BAM_MISMATCH:{meta['reheader_to_first_bam']}!={exp_reheader}")
    if "extra_args" in meta:
        if list(meta["extra_args"]) != list(spec.get("extra_args") or []):
            reasons.append(f"EXTRA_ARGS_MISMATCH:{meta['extra_args']}!={spec.get('extra_args') or []}")
    elif rec_schema in (1, 2, PROVENANCE_SCHEMA) or "provenance_key" in meta:
        reasons.append("MISSING_EXTRA_ARGS")
    if "pairs" in meta:
        rec_pairs = [list(p) for p in (meta["pairs"] or [])]
        exp_pairs = [list(p) for p in (spec.get("pairs") or [])]
        if rec_pairs != exp_pairs:
            reasons.append("PAIRS_MISMATCH")
    elif rec_schema in (1, 2, PROVENANCE_SCHEMA) or "provenance_key" in meta:
        reasons.append("MISSING_PAIRS_FIELD")
    if "n_bams" in meta and engine == "v2_native":
        if int(meta["n_bams"]) != len(spec.get("bams", [])):
            reasons.append(f"N_BAMS_MISMATCH:{meta['n_bams']}!={len(spec.get('bams', []))}")

    # Verify full normalized effective CLI arguments whenever command is present (and require command on schemas 1/2/3).
    if "command" in meta:
        cmd_errs = verify_recorded_command(meta["command"], spec, ref_fasta, exp, default_threads=default_threads)
        reasons.extend(cmd_errs)
    elif rec_schema in (1, 2, PROVENANCE_SCHEMA) or "provenance_key" in meta:
        reasons.append("MISSING_RECORDED_COMMAND")
    else:
        missing_fields.append("command")

    # Verify effective options directly against embedded VCF headers (cannot be spoofed by incomplete metrics.json).
    if vcheck["valid_header"]:
        if engine.startswith("v2_"):
            mdl = hm.get("model", {})
            if not mdl:
                reasons.append("MISSING_VCF_MODEL_HEADER")
            else:
                if mdl.get("solver") != exp["solver"]:
                    reasons.append(f"HDR_SOLVER:{mdl.get('solver')}!={exp['solver']}")
                if int(mdl.get("minDP", -1)) != exp["min_dp"]:
                    reasons.append(f"HDR_MIN_DP:{mdl.get('minDP')}!={exp['min_dp']}")
                if int(mdl.get("minAO", -1)) != exp["min_ao"]:
                    reasons.append(f"HDR_MIN_AO:{mdl.get('minAO')}!={exp['min_ao']}")
                if abs(float(mdl.get("minAF", -1)) - exp["min_af"]) > 1e-9:
                    reasons.append(f"HDR_MIN_AF:{mdl.get('minAF')}!={exp['min_af']}")
                if (mdl.get("extraRobust") == "1") != exp["extra_robust"]:
                    reasons.append(f"HDR_EXTRA_ROBUST:{mdl.get('extraRobust')}!={exp['extra_robust']}")
                if abs(float(mdl.get("extraAF", -1)) - exp["extra_af"]) > 1e-9:
                    reasons.append(f"HDR_EXTRA_AF:{mdl.get('extraAF')}!={exp['extra_af']}")
                if abs(float(mdl.get("extraMin", -1)) - exp["extra_min"]) > 1e-9:
                    reasons.append(f"HDR_EXTRA_MIN:{mdl.get('extraMin')}!={exp['extra_min']}")
                if abs(float(mdl.get("extraMax", -1)) - exp["extra_max"]) > 1e-9:
                    reasons.append(f"HDR_EXTRA_MAX:{mdl.get('extraMax')}!={exp['extra_max']}")
                if "p_adjust" in mdl and mdl["p_adjust"] != exp["p_adjust"]:
                    reasons.append(f"HDR_P_ADJUST:{mdl['p_adjust']}!={exp['p_adjust']}")
            if engine == "v2_native":
                cl = hm.get("call", {})
                if not cl:
                    reasons.append("MISSING_VCF_CALL_HEADER")
                else:
                    if abs(float(cl.get("minQVAL", -1)) - exp["min_qval"]) > 1e-9:
                        reasons.append(f"HDR_MIN_QVAL:{cl.get('minQVAL')}!={exp['min_qval']}")
                    if int(cl.get("minBQ", -1)) != exp["min_bq"]:
                        reasons.append(f"HDR_MIN_BQ:{cl.get('minBQ')}!={exp['min_bq']}")
                    if int(cl.get("minMAPQ", -1)) != exp["min_mapq"]:
                        reasons.append(f"HDR_MIN_MAPQ:{cl.get('minMAPQ')}!={exp['min_mapq']}")
                    if int(cl.get("maxDepth", -1)) != exp["max_depth"]:
                        reasons.append(f"HDR_MAX_DEPTH:{cl.get('maxDepth')}!={exp['max_depth']}")
                    if (cl.get("BAQ") == "1") != exp["baq"]:
                        reasons.append(f"HDR_BAQ:{cl.get('BAQ')}!={exp['baq']}")
                    if (cl.get("redoBAQ") == "1") != exp["redo_baq"]:
                        reasons.append(f"HDR_REDO_BAQ:{cl.get('redoBAQ')}!={exp['redo_baq']}")
                    if (cl.get("allSNVs") == "1") != exp["all_snvs"]:
                        reasons.append(f"HDR_ALL_SNVS:{cl.get('allSNVs')}!={exp['all_snvs']}")
                    if (cl.get("indels") == "1") != exp["indels"]:
                        reasons.append(f"HDR_INDELS:{cl.get('indels')}!={exp['indels']}")
                    if cl.get("bias") != exp["sb_type"]:
                        reasons.append(f"HDR_SB_TYPE:{cl.get('bias')}!={exp['sb_type']}")
                    if abs(float(cl.get("snvLimit", -1)) - exp["sb_snv"]) > 1e-9:
                        reasons.append(f"HDR_SB_SNV:{cl.get('snvLimit')}!={exp['sb_snv']}")
                    if abs(float(cl.get("indelLimit", -1)) - exp["indel_limit" if "indel_limit" in exp else "sb_indel"]) > 1e-9:
                        reasons.append(f"HDR_SB_INDEL:{cl.get('indelLimit')}!={exp['sb_indel']}")
                    if "paired" in cl and (cl["paired"] == "1") != exp["paired"]:
                        reasons.append(f"HDR_PAIRED:{cl['paired']}!={exp['paired']}")
                    if "legacyGT" in cl and (cl["legacyGT"] == "1") != exp["legacy_gt"]:
                        reasons.append(f"HDR_LEGACY_GT:{cl['legacyGT']}!={exp['legacy_gt']}")
        else:
            flt_txt = hm.get("v1_filter", "")
            m_flt = re.search(
                r"QVAL > ([0-9.]+) & ([A-Z]+)_SNV < ([0-9.]+) & [A-Z]+_INDEL < ([0-9.]+) & min\(AO\) >= ([0-9]+) & min\(AF\) >= ([0-9.]+) & min\(DP\) >= ([0-9]+)",
                flt_txt,
            )
            if not m_flt:
                reasons.append("MISSING_V1_FILTER_HEADER")
            else:
                if abs(float(m_flt.group(1)) - exp["min_qval"]) > 1e-9:
                    reasons.append(f"V1_HDR_MIN_QVAL:{m_flt.group(1)}!={exp['min_qval']}")
                if m_flt.group(2) != exp["sb_type"]:
                    reasons.append(f"V1_HDR_SB_TYPE:{m_flt.group(2)}!={exp['sb_type']}")
                if abs(float(m_flt.group(3)) - exp["sb_snv"]) > 1e-9:
                    reasons.append(f"V1_HDR_SB_SNV:{m_flt.group(3)}!={exp['sb_snv']}")
                if abs(float(m_flt.group(4)) - exp["sb_indel"]) > 1e-9:
                    reasons.append(f"V1_HDR_SB_INDEL:{m_flt.group(4)}!={exp['sb_indel']}")

    # Strictly dispatch provenance-key and input-digest checks by recorded schema (never downgrade failed contemporary tasks).
    vcf_mtime_ns = vpath.stat().st_mtime_ns if vpath.exists() else 0
    rec_pi = meta.get("provenance_inputs")
    rec_pk = meta.get("provenance_key")

    if rec_schema == PROVENANCE_SCHEMA:
        if not _is_sha256_hex(rec_pk) or rec_pk != live_prov_key:
            reasons.append("CONTEMPORARY_PROVENANCE_KEY_MISMATCH")
        if not isinstance(rec_pi, dict):
            reasons.append("MISSING_CONTEMPORARY_PROVENANCE_INPUTS")
        else:
            if rec_pi.get("provenance_schema") != PROVENANCE_SCHEMA:
                reasons.append(f"INPUTS_SCHEMA_MISMATCH:{rec_pi.get('provenance_schema')}")
            rec_eo = rec_pi.get("effective_options")
            if not isinstance(rec_eo, dict):
                reasons.append("MISSING_EFFECTIVE_OPTIONS")
            else:
                if bool(rec_eo.get("reheader_to_first_bam", False)) != exp_reheader:
                    reasons.append(f"REHEADER_TO_FIRST_BAM_MISMATCH:{rec_eo.get('reheader_to_first_bam')}!={exp_reheader}")
                if rec_eo != prov_summary.get("effective_options"):
                    reasons.append("EFFECTIVE_OPTIONS_MISMATCH")
            if rec_pi.get("executable") != prov_summary.get("executable"):
                reasons.append("EXECUTABLE_IDENTITY_MISMATCH")
            for digest_field in (
                "bed_sha256",
                "bams_manifest_sha256",
                "count_source_sha256",
                "reference_fai_sha256",
                "reference_fasta_sha256",
            ):
                if digest_field not in rec_pi or rec_pi.get(digest_field) != prov_summary.get(digest_field):
                    reasons.append(f"INPUT_DIGEST_MISMATCH:{digest_field}")
            if rec_pi.get("extra_count_source_sha256s", []) != prov_summary.get("extra_count_source_sha256s", []):
                reasons.append("INPUT_DIGEST_MISMATCH:extra_count_source_sha256s")
        if missing_fields:
            reasons.append(f"CONTEMPORARY_MISSING_FIELDS:{','.join(missing_fields)}")
    elif rec_schema == 2:
        if not isinstance(rec_pi, dict):
            reasons.append("MISSING_SCHEMA2_PROVENANCE_INPUTS")
        else:
            rec_eo = rec_pi.get("effective_options")
            if not isinstance(rec_eo, dict) or bool(rec_eo.get("reheader_to_first_bam", False)) != exp_reheader:
                reasons.append("REHEADER_TO_FIRST_BAM_MISMATCH")
            for digest_field in ("bed_sha256", "bams_manifest_sha256", "count_source_sha256", "reference_fai_sha256"):
                if rec_pi.get(digest_field) != prov_summary.get(digest_field):
                    reasons.append(f"INPUT_DIGEST_MISMATCH:{digest_field}")
            tseq_sha = rec_pi.get("reference_target_seq_sha256")
            if not isinstance(tseq_sha, str) or not tseq_sha:
                reasons.append("MISSING_SCHEMA2_TARGET_SEQ_SHA256")
            else:
                eff_bin = expected_bin_digest if expected_bin_digest not in ("missing", "") else (recorded_bin_sha or "missing")
                exp_s2_key = _compute_legacy_schema2_key(spec, ref_fasta, eff_bin, tseq_sha, dcache, v1_dir, converter_bin)
                if not _is_sha256_hex(rec_pk) or rec_pk != exp_s2_key:
                    reasons.append("SCHEMA2_PROVENANCE_KEY_MISMATCH")
            missing_fields.append("full_reference_fasta_sha256")
            if ref_fasta.exists() and ref_fasta.resolve().stat().st_mtime_ns > vcf_mtime_ns:
                reasons.append("INPUT_MODIFIED_AFTER_OUTPUT:reference_fasta")
    elif rec_schema == 1 or (rec_schema is None and "provenance_key" in meta):
        if rec_pi is not None:
            reasons.append("INCONSISTENT_SCHEMA1_PROVENANCE_INPUTS")
        eff_bin = expected_bin_digest if expected_bin_digest not in ("missing", "") else (recorded_bin_sha or "missing")
        s1_keys = _compute_legacy_schema1_keys(spec, ref_fasta, eff_bin, dcache)
        if not _is_sha256_hex(rec_pk) or rec_pk not in s1_keys:
            reasons.append("SCHEMA1_PROVENANCE_KEY_MISMATCH")
        missing_fields.append("contemporaneous_input_sha256s")
        input_paths_s1: list[tuple[str, Path]] = []
        if engine != "v2_annotate":
            input_paths_s1.append(("reference_fasta", ref_fasta))
        if spec.get("bed"):
            input_paths_s1.append(("bed", Path(spec["bed"])))
        for b in spec.get("bams", []):
            input_paths_s1.append((f"bam:{Path(b).name}", Path(b)))
        if spec.get("count_source_vcf"):
            input_paths_s1.append(("count_source_vcf", Path(spec["count_source_vcf"])))
        for ev in (spec.get("extra_count_source_vcfs") or []):
            input_paths_s1.append((f"extra_count_source:{Path(ev).name}", Path(ev)))
        for lbl, ip in input_paths_s1:
            if not ip.exists():
                reasons.append(f"MISSING_INPUT:{lbl}")
            elif ip.resolve().stat().st_mtime_ns > vcf_mtime_ns:
                reasons.append(f"INPUT_MODIFIED_AFTER_OUTPUT:{lbl}")
    elif rec_schema is None:
        # Unversioned historical baseline record (runs/): reject hybrid tampered records that carry partial schema-2/3 fields.
        if rec_pi is not None or "vcf_sha256" in meta:
            reasons.append("INCONSISTENT_MISSING_PROVENANCE_SCHEMA")
        if "reheader_to_first_bam" not in meta:
            missing_fields.append("reheader_to_first_bam")
        missing_fields.append("contemporaneous_input_sha256s")
        input_paths: list[tuple[str, Path]] = []
        if engine != "v2_annotate":
            input_paths.append(("reference_fasta", ref_fasta))
        if spec.get("bed"):
            input_paths.append(("bed", Path(spec["bed"])))
        for b in spec.get("bams", []):
            input_paths.append((f"bam:{Path(b).name}", Path(b)))
        if spec.get("count_source_vcf"):
            input_paths.append(("count_source_vcf", Path(spec["count_source_vcf"])))
        for ev in (spec.get("extra_count_source_vcfs") or []):
            input_paths.append((f"extra_count_source:{Path(ev).name}", Path(ev)))
        for lbl, ip in input_paths:
            if not ip.exists():
                reasons.append(f"MISSING_INPUT:{lbl}")
            elif ip.resolve().stat().st_mtime_ns > vcf_mtime_ns:
                reasons.append(f"INPUT_MODIFIED_AFTER_OUTPUT:{lbl}")

    if reasons:
        tier = "MISMATCH"
        verified = False
    elif rec_schema == PROVENANCE_SCHEMA:
        tier = "VERIFIED_CONTEMPORANEOUS"
        verified = True
    elif rec_schema in (1, 2) or (rec_schema is None and "provenance_key" in meta):
        tier = "HISTORICALLY_CORROBORATED_WITH_BINARY_HASH"
        verified = True
    else:
        tier = "HISTORICALLY_CORROBORATED_INCOMPLETE_PROVENANCE"
        verified = True

    return {
        "status": tier,
        "verified_for_reuse": verified,
        "reasons": reasons,
        "missing_historical_fields": missing_fields,
        "legacy_recorded_provenance_key": meta.get("provenance_key"),
        "recorded_provenance_schema": meta.get("provenance_schema"),
        "recorded_binary_sha256": recorded_bin_sha,
        "computed_provenance_v3": live_prov_key,
        "vcf_sha256": vcheck["vcf_sha256"],
        "n_emitted_records": vcheck["n_records"],
    }


def reconcile_existing_runs(
    work_dir: Path,
    ref_fasta: Path,
    ns2_bin: Path,
    v1_dir: Path | None,
    converter_bin: Path | None,
    baseline_ns2_bin: Path | None,
    default_threads: int,
    out_manifest: Path,
    issue201_subdir: str = "runs_issue201",
) -> dict:
    """Non-destructively audit completed Osiris runs/, runs_v2_0_0/, and runs_issue201/ without fabricating missing provenance."""
    dcache = DigestCache(work_dir / "provenance_digests.json")
    _, cur_bin_digest = binary_metadata(ns2_bin)
    base_bin = baseline_ns2_bin if (baseline_ns2_bin and baseline_ns2_bin.exists()) else ns2_bin
    _, base_bin_digest = binary_metadata(base_bin) if (base_bin and base_bin.exists()) else ("unknown", "missing")
    base_caps = probe_ns2_capabilities(base_bin)
    cur_caps = probe_ns2_capabilities(ns2_bin)

    result: dict = {"schema": 2, "provenance_schema": PROVENANCE_SCHEMA, "generated_at_epoch": round(time.time(), 3), "suites": {}}
    for suite_name, bin_d, caps in [
        ("release", cur_bin_digest, cur_caps),
        ("baseline", base_bin_digest, base_caps),
        ("issue201", cur_bin_digest, cur_caps),
    ]:
        s1, s2 = build_specs(work_dir, default_threads, suite=suite_name, ns2_caps=caps, issue201_subdir=issue201_subdir)
        entries = {}
        counts = {
            "verified_contemporaneous": 0,
            "historically_corroborated_with_binary_hash": 0,
            "historically_corroborated_incomplete_provenance": 0,
            "expected_v1_failure": 0,
            "mismatch_or_missing": 0,
        }
        for sp in [*s1, *s2]:
            tid = sp["task_id"]
            out_dir = Path(sp["out_dir"])
            mpath, vpath = out_dir / "metrics.json", out_dir / "calls.vcf"
            prov_key, prov_summary = compute_provenance_v2(sp, ref_fasta, bin_d, dcache, v1_dir, converter_bin)
            if not mpath.exists() and sp.get("allow_expected_v1_failure"):
                entries[tid] = {
                    "status": "EXPECTED_V1_FAILURE",
                    "verified_for_reuse": True,
                    "reasons": [],
                    "missing_historical_fields": ["metrics_json_not_emitted_on_v1_shared_normal_crash"],
                    "computed_provenance_v3": prov_key,
                    "note": "Historical v1.1 shared-normal incompatibility (expected failure; no output VCF emitted).",
                }
                counts["expected_v1_failure"] += 1
                continue
            if not mpath.exists():
                entries[tid] = {
                    "status": "MISSING_METRICS",
                    "verified_for_reuse": False,
                    "reasons": ["MISSING_METRICS"],
                    "missing_historical_fields": [],
                    "computed_provenance_v3": prov_key,
                }
                counts["mismatch_or_missing"] += 1
                continue
            try:
                meta = json.loads(mpath.read_text())
            except json.JSONDecodeError:
                entries[tid] = {
                    "status": "CORRUPT_METRICS",
                    "verified_for_reuse": False,
                    "reasons": ["CORRUPT_METRICS"],
                    "missing_historical_fields": [],
                    "computed_provenance_v3": prov_key,
                }
                counts["mismatch_or_missing"] += 1
                continue
            if meta.get("status") == "EXPECTED_V1_FAILURE" and sp.get("allow_expected_v1_failure"):
                entries[tid] = {
                    "status": "EXPECTED_V1_FAILURE",
                    "verified_for_reuse": True,
                    "reasons": [],
                    "missing_historical_fields": [],
                    "computed_provenance_v3": prov_key,
                }
                counts["expected_v1_failure"] += 1
                continue

            vcheck = inspect_vcf_integrity(vpath)
            entry = verify_task_against_spec(
                sp,
                meta,
                vcheck,
                vpath,
                ref_fasta,
                bin_d,
                prov_summary,
                prov_key,
                default_threads=default_threads,
                dcache=dcache,
                v1_dir=v1_dir,
                converter_bin=converter_bin,
            )
            entries[tid] = entry
            st_key = entry["status"].lower()
            if st_key in counts:
                counts[st_key] += 1
            else:
                counts["mismatch_or_missing"] += 1
        result["suites"][suite_name] = {"expected_tasks": len(s1) + len(s2), "summary": counts, "tasks": entries}

    dcache.save()
    out_manifest.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_manifest.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result, indent=2))
    tmp.replace(out_manifest)
    print(f"Wrote reconciled provenance manifest to {out_manifest}: { {k: v['summary'] for k, v in result['suites'].items()} }", flush=True)
    return result


def self_test():
    with tempfile.TemporaryDirectory(prefix="ns run test ") as folder:
        root = Path(folder)
        b1, b2 = build_specs(root, 32, suite="baseline")
        assert len(b1) + len(b2) == 137, (len(b1), len(b2))
        r1, r2 = build_specs(root, 32, suite="release")
        assert len(r1) == 75 and len(r2) == 0, len(r1)
        i1, i2 = build_specs(root, 32, suite="issue201")
        assert len(i1) == 35 and len(i2) == 90, (len(i1), len(i2))

        # Finding A4: verify 0/137 baseline thread-count discrepancies against committed validation_summary.json.
        archived_baseline = HERE / "results/validation_summary.json"
        if archived_baseline.exists():
            arch_rt = json.loads(archived_baseline.read_text()).get("runtime_and_memory", {})
            for sp in [*b1, *b2]:
                if sp["task_id"] in arch_rt:
                    assert sp["threads"] == arch_rt[sp["task_id"]]["threads"], (
                        sp["task_id"], sp["threads"], arch_rt[sp["task_id"]]["threads"]
                    )

        # Finding A3: verify 553c3f3 capability fallback strips unavailable flags (--p-adjust, --legacy-gt, --no-extra-robust).
        b1_553, b2_553 = build_specs(
            root, 32, suite="baseline",
            ns2_caps={"p_adjust": False, "legacy_gt": False, "no_extra_robust": False, "legacy_model": False},
        )
        for sp in [*b1_553, *b2_553]:
            for forbidden in ("--p-adjust", "--legacy-gt", "--no-extra-robust"):
                assert forbidden not in sp["extra_args"], (sp["task_id"], sp["extra_args"])
        by_553 = {s["task_id"]: s for s in b1_553}
        assert "--extra-robust" in by_553["c1_full_v2_compat_extra"]["extra_args"]
        assert "--extra-robust" not in by_553["c1_full_v2_compat"]["extra_args"]

        # Verify release somatic cohorts contain only genuine tumour-normal pairs.
        by_id = {s["task_id"]: s for s in r1}
        assert by_id["c2a_std_v200"]["pairs"] == [("HCC1395_WES_T1", "HCC1395BL_WES_N1")]
        assert by_id["c2b_100pct_v200_dp30"]["pairs"] == [("HCC1395_SPP_100pct", "HCC1395BL_WGS_N1")]
        assert by_id["c4_24h_v200_default"]["pairs"] == [("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")]

        # Verify baseline compat vs compat_extra have distinct provenance keys even under 553c3f3 flag fallback.
        ref_dummy = root / "ref.fa"
        ref_dummy.write_text(">chr1\nACGT\n")
        assert compute_provenance_key(by_553["c1_full_v2_compat"], ref_dummy, "abc") != compute_provenance_key(
            by_553["c1_full_v2_compat_extra"], ref_dummy, "abc"
        )

        # End-to-end execution, Finding B cache invalidation counterexamples, and Finding E safe @SQ harmonization.
        ns_bin = HERE.parents[1] / "build/needlestack"
        sam_bin = shutil.which("samtools")
        if ns_bin.exists() and sam_bin:
            seq1 = "ACGT" * 250
            seq2 = "TGCA" * 250
            ref_dummy.write_text(f">chr1\n{seq1}\n>chr2\n{seq2}\n")
            subprocess.run([sam_bin, "faidx", str(ref_dummy)], check=True)
            bed = root / "panel target.bed"
            bed.write_text("chr1\t0\t120\nchr2\t0\t120\n")
            bams = []
            for i in range(12):
                sam_txt = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len(seq1)}\n@SQ\tSN:chr2\tLN:{len(seq2)}\n@RG\tID:r\tSM:S{i:02d}\n"]
                for j in range(40):
                    s = list(seq1[:40])
                    if i == 0 and j < 18:
                        # Reference base at 1-based pos 11 (0-based index 10) is 'G' ("ACGT"*250 -> index 10 is 'G'); mutate to 'T'.
                        s[10] = "T"
                    sam_txt.append(f"r1_{j}\t0\tchr1\t1\t60\t40M\t*\t0\t0\t{''.join(s)}\t{'I'*40}\tRG:Z:r\n")
                bp = root / f"S{i:02d}.bam"
                subprocess.run([sam_bin, "view", "-b", "-o", str(bp), "-"], input="".join(sam_txt).encode(), check=True)
                subprocess.run([sam_bin, "index", str(bp)], check=True)
                bams.append(str(bp))

            out_d = root / "mini run"
            sp = {"suite": "release", "task_id": "mini", "out_dir": str(out_d), "engine": "v2_native", "bams": bams, "bed": str(bed), "threads": 2, "extra_args": ["-B"]}
            run_single_task(sp, ref_dummy, ns_bin, None, None)
            m1 = json.loads((out_d / "metrics.json").read_text())
            vcf1 = [l.split("\t")[:5] for l in (out_d / "calls.vcf").read_text().splitlines() if not l.startswith("#")]
            assert m1["n_emitted_records"] == 1 and vcf1 == [["chr1", "11", ".", "G", "T"]], vcf1

            # Finding B1: changing thread count (-t 2 -> -t 1) MUST invalidate cache and update recorded threads.
            sp_t1 = {**sp, "threads": 1}
            run_single_task(sp_t1, ref_dummy, ns_bin, None, None)
            m_t1 = json.loads((out_d / "metrics.json").read_text())
            assert m_t1["provenance_key"] != m1["provenance_key"] and m_t1["threads"] == 1

            # Finding B2 (reviewer counterexample): changing the reference nucleotide at pos 11 ('G' -> 'T') with identical
            # FASTA byte size MUST invalidate the cache and recompute T>G in S01..S11 instead of reusing obsolete G>T!
            seq1_mut = seq1[:10] + "T" + seq1[11:]
            assert len(seq1_mut) == len(seq1)
            ref_dummy.write_text(f">chr1\n{seq1_mut}\n>chr2\n{seq2}\n")
            run_single_task(sp_t1, ref_dummy, ns_bin, None, None)
            m_mut = json.loads((out_d / "metrics.json").read_text())
            vcf_mut = [l.split("\t")[:5] for l in (out_d / "calls.vcf").read_text().splitlines() if not l.startswith("#")]
            assert m_mut["provenance_key"] != m_t1["provenance_key"]
            assert any(r[:5] == ["chr1", "11", ".", "T", "G"] for r in vcf_mut), vcf_mut

            # Restore reference and test Finding 3.A (reviewer counterexample):
            # 1-base BED interval [10, 11) (1-based pos 11); mutating flanking nucleotide at 1-based pos 12 (0-based index 11,
            # immediately OUTSIDE the 1-bp BED) MUST invalidate the cache and update INFO/CONT!
            ref_dummy.write_text(f">chr1\n{seq1}\n>chr2\n{seq2}\n")
            bed_1bp = root / "one_base.bed"
            bed_1bp.write_text("chr1\t10\t11\n")
            sp_1bp = {**sp_t1, "task_id": "mini_1bp", "out_dir": str(root / "mini_1bp"), "bed": str(bed_1bp)}
            run_single_task(sp_1bp, ref_dummy, ns_bin, None, None)
            m_1bp_a = json.loads((Path(sp_1bp["out_dir"]) / "metrics.json").read_text())
            cont_a = [l.split("\t")[7] for l in (Path(sp_1bp["out_dir"]) / "calls.vcf").read_text().splitlines() if not l.startswith("#")][0]
            assert "CONT=TACxTAC" in cont_a, cont_a
            flank_base_new = "A" if seq1[11] != "A" else "G"
            seq1_flank = seq1[:11] + flank_base_new + seq1[12:]
            assert len(seq1_flank) == len(seq1)
            ref_dummy.write_text(f">chr1\n{seq1_flank}\n>chr2\n{seq2}\n")
            run_single_task(sp_1bp, ref_dummy, ns_bin, None, None)
            m_1bp_b = json.loads((Path(sp_1bp["out_dir"]) / "metrics.json").read_text())
            cont_b = [l.split("\t")[7] for l in (Path(sp_1bp["out_dir"]) / "calls.vcf").read_text().splitlines() if not l.startswith("#")][0]
            assert m_1bp_b["provenance_key"] != m_1bp_a["provenance_key"]
            assert f"CONT=TACx{flank_base_new}AC" in cont_b, (cont_a, cont_b)

            # Finding 3.B adversarial reconciliation tests (options mismatch `--min-qval 999`, sample-order swap,
            # truncated sample column, and post-hoc input modification on a historical schema-1 task).
            ref_dummy.write_text(f">chr1\n{seq1}\n>chr2\n{seq2}\n")
            run_single_task(sp_t1, ref_dummy, ns_bin, None, None)
            m_good = json.loads((out_d / "metrics.json").read_text())
            vc_good = inspect_vcf_integrity(out_d / "calls.vcf")
            _, bin_sha = binary_metadata(ns_bin)
            pk_good, ps_good = compute_provenance_v2(sp_t1, ref_dummy, bin_sha)
            v_ok = verify_task_against_spec(sp_t1, m_good, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_good, pk_good, default_threads=1)
            assert v_ok["status"] == "VERIFIED_CONTEMPORANEOUS" and v_ok["verified_for_reuse"] is True, v_ok

            # 3.A Fail-closed contemporary Schema-3 adversarial counterexamples (all 4 reviewer counterexamples + future schema):
            # A.1 Replacing only metrics.json provenance_key with 64 zeros MUST return MISMATCH (never downgrade to historical)
            #     and MUST invalidate run_single_task cache!
            m_zero_pk = {**m_good, "provenance_key": "0" * 64}
            v_zero_pk = verify_task_against_spec(sp_t1, m_zero_pk, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_good, pk_good, default_threads=1)
            assert v_zero_pk["status"] == "MISMATCH" and v_zero_pk["verified_for_reuse"] is False, v_zero_pk
            assert "CONTEMPORARY_PROVENANCE_KEY_MISMATCH" in v_zero_pk["reasons"], v_zero_pk

            # A.2 Appending ["--min-qval", "999"] to recorded command while preserving extra_args MUST return MISMATCH!
            m_bad_cmd = {**m_good, "command": [*m_good["command"], "--min-qval", "999"]}
            v_bad_cmd = verify_task_against_spec(sp_t1, m_bad_cmd, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_good, pk_good, default_threads=1)
            assert v_bad_cmd["status"] == "MISMATCH" and v_bad_cmd["verified_for_reuse"] is False, v_bad_cmd
            assert any("CMD_EFFECTIVE_MISMATCH:min_qval" in r for r in v_bad_cmd["reasons"]), v_bad_cmd

            # A.3 Changing reheader_to_first_bam in expected spec MUST return MISMATCH (on Schema-3 AND Schema-1/2, never downgrade)!
            sp_rehdr = {**sp_t1, "reheader_to_first_bam": True}
            pk_rehdr, ps_rehdr = compute_provenance_v2(sp_rehdr, ref_dummy, bin_sha)
            assert pk_rehdr != pk_good
            v_rehdr_s3 = verify_task_against_spec(sp_rehdr, m_good, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_rehdr, pk_rehdr, default_threads=1)
            assert v_rehdr_s3["status"] == "MISMATCH" and v_rehdr_s3["verified_for_reuse"] is False, v_rehdr_s3
            assert any("REHEADER_TO_FIRST_BAM_MISMATCH" in r for r in v_rehdr_s3["reasons"]), v_rehdr_s3
            # Also verify Schema-1 historical record (provenance_schema=None, provenance_key present) rejects reheader_to_first_bam flip and zeroed key!
            s1_pk = next(iter(_compute_legacy_schema1_keys(sp_t1, ref_dummy, bin_sha)))
            m_schema1 = {
                k: v for k, v in m_good.items()
                if k not in ("provenance_schema", "provenance_inputs", "vcf_sha256", "reheader_to_first_bam")
            }
            m_schema1["provenance_key"] = s1_pk
            v_s1_ok = verify_task_against_spec(sp_t1, m_schema1, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_good, pk_good, default_threads=1)
            assert v_s1_ok["status"] == "HISTORICALLY_CORROBORATED_WITH_BINARY_HASH" and v_s1_ok["verified_for_reuse"] is True, v_s1_ok
            v_s1_rehdr = verify_task_against_spec(sp_rehdr, m_schema1, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_rehdr, pk_rehdr, default_threads=1)
            assert v_s1_rehdr["status"] == "MISMATCH" and v_s1_rehdr["verified_for_reuse"] is False, v_s1_rehdr

            # A.4 Missing or None vcf_sha256 on Schema-3 MUST return MISMATCH AND invalidate run_single_task cache reuse!
            for m_novcf in ({k: v for k, v in m_good.items() if k != "vcf_sha256"}, {**m_good, "vcf_sha256": None}):
                v_novcf = verify_task_against_spec(sp_t1, m_novcf, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_good, pk_good, default_threads=1)
                assert v_novcf["status"] == "MISMATCH" and v_novcf["verified_for_reuse"] is False, v_novcf
                assert "MISSING_CONTEMPORARY_VCF_SHA256" in v_novcf["reasons"], v_novcf

            # A.5 Unsupported future provenance_schema MUST return MISMATCH!
            v_future = verify_task_against_spec(sp_t1, {**m_good, "provenance_schema": 99}, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_good, pk_good, default_threads=1)
            assert v_future["status"] == "MISMATCH" and any("UNSUPPORTED_PROVENANCE_SCHEMA" in r for r in v_future["reasons"]), v_future

            # Verify live run_single_task cache invalidation on A.1 (zeroed provenance_key), A.2 (tampered command), and A.4 (missing vcf_sha256)!
            for tampered_meta in (m_zero_pk, m_bad_cmd, {**m_good, "vcf_sha256": None}):
                (out_d / "metrics.json").write_text(json.dumps(tampered_meta, indent=2))
                run_single_task(sp_t1, ref_dummy, ns_bin, None, None)
                repaired = json.loads((out_d / "metrics.json").read_text())
                assert repaired["provenance_key"] == pk_good
                assert "--min-qval" not in repaired["command"]
                assert verify_recorded_command(repaired["command"], sp_t1, ref_dummy, expected_effective_settings(sp_t1), default_threads=1) == []
                assert _is_sha256_hex(repaired.get("vcf_sha256")) and repaired["vcf_sha256"] == vc_good["vcf_sha256"]

            # 3.B.1 Reviewer counterexample: add `--min-qval 999` to spec without rerunning -> reconciliation MUST reject!
            sp_q999 = {**sp_t1, "extra_args": ["-B", "--min-qval", "999"]}
            pk_q999, ps_q999 = compute_provenance_v2(sp_q999, ref_dummy, bin_sha)
            v_q999 = verify_task_against_spec(sp_q999, m_good, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_q999, pk_q999, default_threads=1)
            assert v_q999["status"] == "MISMATCH" and v_q999["verified_for_reuse"] is False, v_q999
            assert any("MIN_QVAL" in r or "EXTRA_ARGS" in r for r in v_q999["reasons"]), v_q999

            # Strip metrics.json down to historical baseline fields (no extra_args, no command, no provenance_inputs, no binary_sha256)
            # and confirm VCF `##needlestackCall` header STILL catches `--min-qval 999`, sample-order swaps, and post-hoc input edits!
            m_hist = {"task_id": "mini", "status": "OK", "engine": "v2_native", "solver": "compat", "threads": 1, "n_emitted_records": 1}
            v_hist_ok = verify_task_against_spec(sp_t1, m_hist, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_good, pk_good, default_threads=1)
            assert v_hist_ok["status"] == "HISTORICALLY_CORROBORATED_INCOMPLETE_PROVENANCE" and v_hist_ok["verified_for_reuse"] is True
            assert "binary_sha256" in v_hist_ok["missing_historical_fields"] and "contemporaneous_input_sha256s" in v_hist_ok["missing_historical_fields"]
            v_hist_q999 = verify_task_against_spec(sp_q999, m_hist, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_q999, pk_q999, default_threads=1)
            assert v_hist_q999["status"] == "MISMATCH" and v_hist_q999["verified_for_reuse"] is False
            assert any("HDR_MIN_QVAL" in r for r in v_hist_q999["reasons"]), v_hist_q999

            # 3.B.2 Swapping sample ordering [S00, S01, ...] -> [S01, S00, ...] MUST fail with SAMPLE_ORDER_MISMATCH!
            sp_swapped = {**sp_t1, "bams": [bams[1], bams[0], *bams[2:]]}
            pk_sw, ps_sw = compute_provenance_v2(sp_swapped, ref_dummy, bin_sha)
            v_sw = verify_task_against_spec(sp_swapped, m_hist, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_sw, pk_sw, default_threads=1)
            assert v_sw["status"] == "MISMATCH" and "SAMPLE_ORDER_MISMATCH" in v_sw["reasons"], v_sw

            # 3.B.3 Truncated VCF record (dropping final sample column) MUST fail inspect_vcf_integrity!
            trunc_cols_vcf = root / "trunc_cols.vcf"
            lines_orig = (out_d / "calls.vcf").read_text().splitlines()
            trunc_cols_vcf.write_text("\n".join(lines_orig[:-1] + ["\t".join(lines_orig[-1].split("\t")[:-1])]) + "\n")
            vc_trunc = inspect_vcf_integrity(trunc_cols_vcf)
            assert not vc_trunc["valid_header"] and not vc_trunc["valid_sample_columns"], vc_trunc

            # 3.B.4 Union export_count_only_vcf merges missing alleles and permutes sample columns accurately.
            bgzip_bin = shutil.which("bgzip")
            if bgzip_bin:
                v_a = root / "cnt_a.vcf"
                v_b = root / "cnt_b.vcf"
                v_a.write_text(
                    "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS00\tS01\n"
                    "chr1\t20\t.\tA\tG\t50\tPASS\t.\tDP:RO:AO:SB\t30:20:10:10,10,5,5\t40:40:0:20,20,0,0\n"
                )
                v_b.write_text(
                    "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1000>\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS01\tS00\n"
                    "chr1\t10\t.\tC\tT\t50\tPASS\t.\tDP:RO:AO:SB\t50:50:0:25,25,0,0\t25:15:10:8,7,5,5\n"
                    "chr1\t20\t.\tA\tG\t50\tPASS\t.\tDP:RO:AO:SB\t40:40:0:20,20,0,0\t30:20:10:10,10,5,5\n"
                )
                merged_gz = root / "merged_cnt.vcf.gz"
                export_count_only_vcf(v_a, merged_gz, extra_src_vcfs=[v_b])
                with gzip.open(merged_gz, "rt") as fhm:
                    m_lines = [l.strip() for l in fhm if not l.startswith("##")]
                assert m_lines[0].endswith("\tS00\tS01")
                assert len(m_lines) == 3 and m_lines[1].startswith("chr1\t10\t") and m_lines[2].startswith("chr1\t20\t")
                # Verify S00 (25:15,10) and S01 (50:50,0) were permuted into primary header order [S00, S01]!
                c10 = m_lines[1].split("\t")
                assert c10[9] == "./.:25:15,10:8,7,5,5" and c10[10] == "./.:50:50,0:25,25,0,0", c10

            # Test Finding B3: same-size BAM replacement MUST invalidate provenance (and fail historical mtime check!).
            m_restored = m_good
            orig_bytes = Path(bams[0]).read_bytes()
            # Build an uncompressed BAM (-u) padded or check live hash replacement: construct another BAM with exact same byte length if possible or pad trailing zero BGZF EOF block?
            # Even better: overwrite S00.bam with different alignment content and verify provenance_key changes; also verify DigestCache live-hashes <=32 MiB regardless of identical st_size.
            sam_alt = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len(seq1)}\n@SQ\tSN:chr2\tLN:{len(seq2)}\n@RG\tID:r\tSM:S00\n"]
            for j in range(40):
                sam_alt.append(f"r1_{j}\t0\tchr1\t1\t60\t40M\t*\t0\t0\t{seq1[:40]}\t{'I'*40}\tRG:Z:r\n")
            alt_bam = root / "alt.bam"
            subprocess.run([sam_bin, "view", "-b", "-o", str(alt_bam), "-"], input="".join(sam_alt).encode(), check=True)
            alt_bytes = alt_bam.read_bytes()
            # Pad the shorter BAM with empty valid BGZF EOF block(s) (28 bytes each) or test exact same-size file bytes on BED/BAM!
            # Actually, appending arbitrary zero bytes isn't valid BGZF, whereas creating a BAM whose read name length adjusts raw size to match orig_bytes gives an EXACT same-byte-size valid BAM!
            best_bam_bytes = None
            for qlen in range(1, 120):
                sam_try = [sam_alt[0]] + [f"{'x'*qlen}_{j:02d}\t0\tchr1\t1\t60\t40M\t*\t0\t0\t{seq1[:40]}\t{'I'*40}\tRG:Z:r\n" for j in range(40)]
                subprocess.run([sam_bin, "view", "-b", "-o", str(alt_bam), "-"], input="".join(sam_try).encode(), check=True)
                if alt_bam.stat().st_size == len(orig_bytes):
                    best_bam_bytes = alt_bam.read_bytes()
                    break
            if best_bam_bytes is not None:
                Path(bams[0]).write_bytes(best_bam_bytes)
                assert Path(bams[0]).stat().st_size == len(orig_bytes)
            else:
                shutil.copy2(alt_bam, bams[0])
            subprocess.run([sam_bin, "index", bams[0]], check=True)
            # Before rerunning, verify historical reconciliation detects that S00.bam was modified after calls.vcf!
            pk_post, ps_post = compute_provenance_v2(sp_t1, ref_dummy, bin_sha)
            v_post_tamper = verify_task_against_spec(sp_t1, m_hist, vc_good, out_d / "calls.vcf", ref_dummy, bin_sha, ps_post, pk_post, default_threads=1)
            assert v_post_tamper["status"] == "MISMATCH" and any("INPUT_MODIFIED_AFTER_OUTPUT" in r for r in v_post_tamper["reasons"]), v_post_tamper
            run_single_task(sp_t1, ref_dummy, ns_bin, None, None)
            m_samesize = json.loads((out_d / "metrics.json").read_text())
            assert m_samesize["provenance_key"] != m_restored["provenance_key"] and m_samesize["n_emitted_records"] == 0

            # Finding E: verify safe BAM header harmonization when @SQ order is reversed (chr2, chr1 vs chr1, chr2)
            # and verify ValueError on contig length mismatch.
            target_hdr = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len(seq1)}\n@SQ\tSN:chr2\tLN:{len(seq2)}\n@RG\tID:r1\tSM:A\n"
            rev_sam = (
                f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr2\tLN:{len(seq2)}\n@SQ\tSN:chr1\tLN:{len(seq1)}\n@RG\tID:r2\tSM:B\n"
                f"read_chr2\t0\tchr2\t15\t60\t40M\t*\t0\t0\t{seq2[14:54]}\t{'I'*40}\tRG:Z:r2\n"
            )
            rev_bam = root / "rev.bam"
            subprocess.run([sam_bin, "view", "-b", "-o", str(rev_bam), "-"], input=rev_sam.encode(), check=True)
            subprocess.run([sam_bin, "index", str(rev_bam)], check=True)
            harm_bam = root / "harm.bam"
            harmonize_bam_to_header(rev_bam, target_hdr, harm_bam, root)
            harm_reads = subprocess.check_output([sam_bin, "view", str(harm_bam), "chr2:1-100"], text=True).splitlines()
            assert len(harm_reads) == 1 and harm_reads[0].split("\t")[2] == "chr2" and harm_reads[0].split("\t")[3] == "15"
            bad_hdr = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len(seq1)+5}\n@SQ\tSN:chr2\tLN:{len(seq2)}\n"
            try:
                harmonize_bam_to_header(rev_bam, bad_hdr, root / "bad.bam", root)
                raise AssertionError("Expected ValueError on @SQ LN mismatch")
            except ValueError:
                pass
    print("run.py self-test OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument(
        "--suite",
        choices=["release", "baseline", "issue201"],
        default="release",
        help="Experiment suite: release (v2.0.0), baseline (v1.1 vs pre-v2), or issue201 (#201 supplemental validation)",
    )
    ap.add_argument("--work-dir", type=Path)
    ap.add_argument("--reference", type=Path)
    ap.add_argument("--needlestack", "--needlestack-v2", dest="needlestack", type=Path, default=HERE.parents[1] / "build/needlestack")
    ap.add_argument("--baseline-needlestack", type=Path, help="Optional historical 553c3f3 binary for --reconcile-existing")
    ap.add_argument("--v1-dir", "--needlestack-v1-dir", dest="v1_dir", type=Path, help="Checkout of Needlestack v1.1 tag")
    ap.add_argument("--converter", "--mpileup2readcounts", dest="converter", type=Path, help="Compiled mpileup2readcounts binary (019f7d8)")
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--stage", choices=["prep", "1", "2", "all"], default="all")
    ap.add_argument("--bucket", type=int, help="1-based bucket index for parallel/Slurm array execution")
    ap.add_argument("--num-buckets", type=int, default=1)
    ap.add_argument("--task-filter", type=str, help="Optional regex filter on task_id")
    ap.add_argument("--force", action="store_true", help="Rerun tasks even if provenance matches")
    ap.add_argument("--skip-v1", action="store_true", help="Run only native v2 benchmark tasks")
    ap.add_argument("--issue201-subdir", default="runs_issue201", help="Subdirectory under --work-dir for --suite issue201 outputs")
    ap.add_argument("--reconcile-existing", action="store_true", help="Non-destructively reconcile existing runs/, runs_v2_0_0/, and runs_issue201/ provenance")
    ap.add_argument("--reconcile-out", type=Path, help="Output JSON path for --reconcile-existing (defaults to <work_dir>/<issue201-subdir>/reconciled_provenance.json)")
    args = ap.parse_args()
    if args.self_test:
        self_test()
        return
    if not args.work_dir or not args.reference:
        ap.error("--work-dir and --reference are required")
    if args.reconcile_existing:
        out_p = args.reconcile_out or (args.work_dir / args.issue201_subdir / "reconciled_provenance.json")
        reconcile_existing_runs(
            args.work_dir, args.reference, args.needlestack, args.v1_dir, args.converter,
            args.baseline_needlestack, args.threads, out_p, issue201_subdir=args.issue201_subdir,
        )
        return

    if args.stage in ("prep", "all"):
        prepare_derived_inputs(args.work_dir, args.reference)
        if args.stage == "prep":
            return
    elif not derived_inputs_ready(args.work_dir, args.suite):
        # Finding A2: single-process `--stage 1` or `--stage 2` prepares derived inputs automatically;
        # multi-bucket parallel execution fails fast rather than racing on truth normalization.
        if args.num_buckets > 1 and args.bucket and args.bucket > 1:
            raise RuntimeError("Derived inputs are missing; run `--stage prep` once before multi-bucket `--stage 1` execution")
        prepare_derived_inputs(args.work_dir, args.reference)

    ns2_caps = probe_ns2_capabilities(args.needlestack)
    dcache = DigestCache(args.work_dir / "provenance_digests.json")
    s1, s2 = build_specs(args.work_dir, args.threads, suite=args.suite, ns2_caps=ns2_caps, issue201_subdir=args.issue201_subdir)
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
            run_single_task(sp, args.reference, args.needlestack, args.v1_dir, args.converter, force=args.force, digest_cache=dcache)
    if args.stage in ("2", "all") and s2:
        tasks2 = [s for i, s in enumerate(s2) if (not args.bucket) or ((i % args.num_buckets) + 1 == args.bucket)]
        for sp in tasks2:
            run_single_task(sp, args.reference, args.needlestack, args.v1_dir, args.converter, force=args.force, digest_cache=dcache)
    dcache.save()


if __name__ == "__main__":
    main()
