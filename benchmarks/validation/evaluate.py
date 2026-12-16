#!/usr/bin/env python3
"""Evaluate Needlestack baseline (v1.1 vs pre-v2), release (v2.0.0), and #201 multi-sample validation cohorts (Python 3.10+)."""

import argparse
import csv
import gc
import gzip
import json
import math
import random
import re
import statistics
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
MANIFESTS = HERE / "manifests"


def load_ref_contigs(ref_fasta: Path, chrs):
    seqs = {}
    for c in sorted(chrs):
        fa = subprocess.check_output(["samtools", "faidx", str(ref_fasta), c], text=True)
        seqs[c] = "".join(fa.splitlines()[1:]).upper()
    return seqs


def normalize_allele(chrom: str, pos: int, ref: str, alt: str, seqs: dict) -> tuple[str, int, str, str]:
    """Exact Tan et al. (2015) left-alignment and parsimony trimming, including pos == 1 edge handling."""
    ref, alt = ref.upper(), alt.upper()
    if ref == alt or chrom not in seqs or any(b not in "ACGTN" for b in ref + alt):
        return (chrom, pos, ref, alt)
    s = seqs[chrom]
    while ref[-1] == alt[-1]:
        if len(ref) == 1 and len(alt) == 1:
            break
        if (len(ref) == 1 or len(alt) == 1) and pos == 1:
            break
        ref, alt = ref[:-1], alt[:-1]
        if not ref or not alt:
            pos -= 1
            base = s[pos - 1]
            ref, alt = base + ref, base + alt
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return (chrom, pos, ref, alt)


def load_bed_intervals(bed_path: Path):
    raw_by_chr = defaultdict(list)
    for line in bed_path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        p = line.split("\t")
        s, e = int(p[1]), int(p[2])
        if e > s:
            raw_by_chr[p[0]].append((s, e))
    by_chr = {}
    total_bp = 0
    for c, ivs in raw_by_chr.items():
        ivs.sort()
        merged = []
        for s, e in ivs:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        by_chr[c] = merged
        total_bp += sum(e - s for s, e in merged)
    return by_chr, total_bp


def in_bed(chrom: str, pos_1based: int, ref_len: int, bed_by_chr: dict) -> bool:
    """Return True iff the complete reference allele span [pos0, pos0 + ref_len) lies inside a callable BED interval."""
    ivs = bed_by_chr.get(chrom)
    if not ivs or pos_1based < 1 or ref_len < 1:
        return False
    p0 = pos_1based - 1
    end0 = p0 + ref_len
    lo, hi = 0, len(ivs) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        s, e = ivs[mid]
        if p0 < s:
            hi = mid - 1
        elif p0 >= e:
            lo = mid + 1
        else:
            return end0 <= e
    return False


def wilson_ci(k: int, n: int, z: float = 1.959963984540054):
    if n <= 0:
        return (None, None, None)
    p = min(1.0, max(0.0, k / n))
    denom = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = (z / denom) * math.sqrt(max(0.0, (p * (1.0 - p) / n) + (z * z / (4.0 * n * n))))
    return (p, max(0.0, center - half), min(1.0, center + half))


def fmt_ci(lo, hi, digits: int = 5):
    return None if (lo is None or hi is None) else [round(lo, digits), round(hi, digits)]


def fmt_prop(p, digits: int = 5):
    return None if p is None else round(p, digits)


BOOTSTRAP_SEED = 20261213
BOOTSTRAP_REPLICATES = 2000
MIN_BOOTSTRAP_CLUSTERS = 50


def canon_cluster_key(ck: tuple[str, int]) -> tuple[int, str, int]:
    """Canonical order-invariant sort key for 100-kb genomic locus clusters `(chrom, pos_1based // 100000)`."""
    chrom, bin_idx = ck
    s = chrom[3:] if chrom.startswith("chr") else chrom
    if s.isdigit():
        c_ord = int(s)
    elif s == "X":
        c_ord = 23
    elif s == "Y":
        c_ord = 24
    elif s in ("M", "MT"):
        c_ord = 25
    else:
        c_ord = 99
    return (c_ord, chrom, bin_idx)


def ordered_cluster_values(cluster_map: dict) -> list:
    return [cluster_map[k] for k in sorted(cluster_map.keys(), key=canon_cluster_key)]


def cluster_bootstrap_recall(locus_hits, n_boot: int = BOOTSTRAP_REPLICATES, seed: int = BOOTSTRAP_SEED):
    if not locus_hits or sum(tot for _, tot in locus_hits) <= 0:
        return (None, None)
    rng = random.Random(seed)
    m = len(locus_hits)
    vals = []
    for _ in range(n_boot):
        tp_s, tot_s = 0, 0
        for _ in range(m):
            tp, tot = locus_hits[rng.randrange(m)]
            tp_s += tp
            tot_s += tot
        if tot_s > 0:
            vals.append(tp_s / tot_s)
    if not vals:
        return (None, None)
    vals.sort()
    return (vals[int(0.025 * len(vals))], vals[int(0.975 * len(vals))])


def paired_cluster_bootstrap_diff(cluster_pairs, n_boot: int = BOOTSTRAP_REPLICATES, seed: int = BOOTSTRAP_SEED):
    """Paired 100-kb locus-cluster bootstrap 95% CI for (rate_a - rate_b) preserving within-locus correlation."""
    if not cluster_pairs:
        return (None, None, None)
    num_a_tot = sum(x[0] for x in cluster_pairs)
    den_a_tot = sum(x[1] for x in cluster_pairs)
    num_b_tot = sum(x[2] for x in cluster_pairs)
    den_b_tot = sum(x[3] for x in cluster_pairs)
    if den_a_tot <= 0 or den_b_tot <= 0:
        return (None, None, None)
    point = (num_a_tot / den_a_tot) - (num_b_tot / den_b_tot)
    rng = random.Random(seed)
    m = len(cluster_pairs)
    diffs = []
    for _ in range(n_boot):
        na, da, nb, db = 0, 0, 0, 0
        for _ in range(m):
            ca, cda, cb, cdb = cluster_pairs[rng.randrange(m)]
            na += ca
            da += cda
            nb += cb
            db += cdb
        if da > 0 and db > 0:
            diffs.append((na / da) - (nb / db))
    if not diffs:
        return (point, None, None)
    diffs.sort()
    return (point, diffs[int(0.025 * len(diffs))], diffs[int(0.975 * len(diffs))])


def vtype(ref: str, alt: str) -> str:
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    return "INS" if len(alt) > len(ref) else ("DEL" if len(ref) > len(alt) else "COMPLEX")


def is_homopolymer_context(chrom: str, pos: int, seqs: dict, min_run: int = 5) -> bool:
    s = seqs.get(chrom, "")
    w = s[max(0, pos - 7) : min(len(s), pos + 7)]
    return any(b * min_run in w for b in "ACGT")


def match_nearby_unmatched_indels_1to1(unmatched_fp_keys, unmatched_fn_keys, max_dist: int = 5) -> int:
    """One-to-one diagnostic count of nearby unmatched indels of the same broad type (never promoted to TP)."""
    candidates = []
    fn_list = [k for k in unmatched_fn_keys if vtype(k[2], k[3]) in ("INS", "DEL")]
    fp_list = [k for k in unmatched_fp_keys if vtype(k[2], k[3]) in ("INS", "DEL")]
    for i, fk in enumerate(fp_list):
        ft = vtype(fk[2], fk[3])
        for j, tk in enumerate(fn_list):
            if fk[0] == tk[0] and ft == vtype(tk[2], tk[3]):
                dist = abs(fk[1] - tk[1])
                if dist <= max_dist:
                    candidates.append((dist, i, j))
    candidates.sort()
    used_fp, used_fn, pairs = set(), set(), 0
    for _, i, j in candidates:
        if i not in used_fp and j not in used_fn:
            used_fp.add(i)
            used_fn.add(j)
            pairs += 1
    return pairs


def parse_needlestack_vcf(vcf_path: Path, seqs: dict):
    samples, records = [], {}
    if not vcf_path.exists():
        return samples, records
    opener = gzip.open if vcf_path.suffix == ".gz" else open
    with opener(vcf_path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            chrom, pos_s, _, ref, alt, qual_s, flt, info_s, fmt_s = p[:9]
            key = normalize_allele(chrom, int(pos_s), ref, alt, seqs)
            info = {}
            for kv in info_s.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    info[k] = v
                elif kv and kv != ".":
                    info[kv] = True
            warns = set(str(info.get("WARN", "")).replace(",", "/").split("/")) - {"", "."}
            inv_ref = "INV_REF" in warns
            fmt = fmt_s.split(":")
            f_idx = {k: i for i, k in enumerate(fmt)}
            is_v2 = "FT" in f_idx

            per_sample = {}
            for sm, cell_s in zip(samples, p[9:]):
                vals = cell_s.split(":")

                def getf(tag, default="."):
                    idx = f_idx.get(tag)
                    return vals[idx] if idx is not None and idx < len(vals) else default

                gt = getf("GT", "./.")
                ft = getf("FT", "PASS" if gt != "./." else "LowPower")
                q_tag = "QVAL_INV" if "QVAL_INV" in f_idx and getf("QVAL_INV") != "." else "QVAL"
                q_str = getf(q_tag, "0")
                q_lo_str, q_hi_str = getf("QVAL_LO", q_str), getf("QVAL_HI", q_str)

                def to_float(x, d=0.0):
                    try:
                        return float(x) if x not in (".", "NA", "NaN") else d
                    except ValueError:
                        return d

                qval = to_float(q_str, 0.0)
                q_lo = to_float(q_lo_str, qval)
                q_hi = to_float(q_hi_str, qval)
                dp_s = getf("DP", "0")
                dp = int(dp_s) if dp_s.isdigit() else 0
                ro_s, ao_s = getf("RO", "0"), getf("AO", "0")
                if "AD" in f_idx and ro_s == "0" and ao_s == "0":
                    ad_parts = getf("AD", "0,0").split(",")
                    ro = int(ad_parts[0]) if len(ad_parts) >= 2 and ad_parts[0].isdigit() else 0
                    ao = int(ad_parts[1]) if len(ad_parts) >= 2 and ad_parts[1].isdigit() else 0
                else:
                    ro = int(ro_s) if ro_s.lstrip("-").isdigit() else 0
                    ao = int(ao_s) if ao_s.lstrip("-").isdigit() else 0

                sor = to_float(getf("SOR", "-1"), -1.0)
                qmin = to_float(getf("QVAL_minAF", "0"), 0.0)
                status = getf("STATUS", ".")

                if gt in ("0/0", "0|0"):
                    alt_dosage = 0
                elif gt in ("0/1", "1/0", "0|1", "1|0"):
                    alt_dosage = 1
                elif gt in ("1/1", "1|1"):
                    alt_dosage = 2
                else:
                    alt_dosage = None

                if not is_v2 and qval >= 50.0 and ((not inv_ref and alt_dosage == 0) or (inv_ref and alt_dosage == 2)):
                    ft = "StrandBias_v1_00"

                if is_v2:
                    tested_pos = ft == "PASS" and ((not inv_ref and alt_dosage in (1, 2)) or (inv_ref and alt_dosage in (0, 1)))
                else:
                    tested_pos = (not inv_ref and alt_dosage in (1, 2)) or (inv_ref and alt_dosage in (0, 1))

                per_sample[sm] = {
                    "gt": gt, "ft": ft, "alt_dosage": alt_dosage, "tested_pos": tested_pos,
                    "qval": qval, "q_lo": q_lo, "q_hi": q_hi, "dp": dp, "ro": ro, "ao": ao,
                    "af": (ao / dp) if dp > 0 else 0.0, "sor": sor, "qmin": qmin,
                    "status": status, "sb": getf("SB", "."),
                }

            sig_s = str(info.get("SIG", ".")).split(",")[0]
            err_s = str(info.get("ERR", ".")).split(",")[0]
            records[key] = {
                "raw_pos": int(pos_s), "raw_ref": ref, "raw_alt": alt,
                "qual": float(qual_s) if qual_s not in (".", "NA", "NaN") else None,
                "filter": flt, "info": info, "warns": warns, "inv_ref": inv_ref,
                "sig": float(sig_s) if sig_s not in (".", "NA", "NaN") else None,
                "err": float(err_s) if err_s not in (".", "NA", "NaN") else None,
                "samples": per_sample,
            }
    return samples, records


def load_giab_truth(vcf_gz: Path, hc_bed_by_chr, seqs):
    truth = {}
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt = p[0], int(p[1]), p[3], p[4]
            if "," in alt or not in_bed(chrom, pos, len(ref), hc_bed_by_chr):
                continue
            gt_i = p[8].split(":").index("GT")
            dos = p[9].split(":")[gt_i].replace("|", "/").split("/").count("1")
            if dos > 0:
                truth[normalize_allele(chrom, pos, ref, alt, seqs)] = dos
    return truth


def load_nygc_truth(vcf_gz: Path, hc_bed_by_chr, seqs):
    samples, truth = [], {}
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            p = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt = p[0], int(p[1]), p[3], p[4]
            if "," in alt or p[6] not in ("PASS", ".") or not in_bed(chrom, pos, len(ref), hc_bed_by_chr):
                continue
            gt_i = p[8].split(":").index("GT")
            dosages, ac_samples = {}, 0
            for sm, cell in zip(samples, p[9:]):
                gt_tokens = cell.split(":")[gt_i].replace("|", "/").split("/")
                if "." in gt_tokens or len(gt_tokens) != 2:
                    dosages[sm] = None
                    continue
                d = gt_tokens.count("1")
                dosages[sm] = d
                ac_samples += d > 0
            if ac_samples > 0:
                truth[normalize_allele(chrom, pos, ref, alt, seqs)] = {"carrier_count": ac_samples, "dosages": dosages}
    return samples, truth


def load_somatic_truth(vcf_gz: Path, hc_bed_by_chr, seqs):
    truth = {}
    with gzip.open(vcf_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt = p[0], int(p[1]), p[3], p[4]
            if "," in alt or not in_bed(chrom, pos, len(ref), hc_bed_by_chr):
                continue
            info = dict(kv.split("=", 1) for kv in p[7].split(";") if "=" in kv)
            truth[normalize_allele(chrom, pos, ref, alt, seqs)] = info
    return truth


def load_fixed_sampleb_germline(seqs: dict) -> set[tuple[str, int, str, str]]:
    out = set()
    for row in csv.DictReader((MANIFESTS / "cohort3_sampleb_germline_hg38.tsv").open(), delimiter="\t"):
        out.add(normalize_allele(row["chrom"], int(row["pos"]), row["ref"], row["alt"], seqs))
    return out


def load_seqc2_lbx_dilutions() -> dict[str, dict]:
    out = {}
    for row in csv.DictReader((MANIFESTS / "cohort3_seqc2_samples.tsv").open(), delimiter="\t"):
        out[row["sample"]] = {
            "sra_run": row["sra_run"],
            "nominal_dilution": float(row["nominal_sample_a_fraction"]),
            "empirical_dilution": float(row["empirical_median_vaf_multiplier"]),
        }
    return out


def evaluate_giab_hg001(records, giab_truth, hc_bed_by_chr, hc_bp, seqs, sample_name="NA12878", skip_bootstrap: bool = False):
    res = {
        "SNV": Counter(), "INDEL": Counter(), "homopolymer_INDEL": Counter(), "non_homopolymer_INDEL": Counter(),
        "ALL": Counter(), "dosage": Counter(), "fp_list": [], "fn_list": [],
    }
    locus_bins = defaultdict(lambda: [0, 0])
    called_pos_keys, unmatched_fp_indels, unmatched_fn_indels = set(), [], []

    for key, rec in records.items():
        if not in_bed(key[0], key[1], len(key[2]), hc_bed_by_chr):
            continue
        sm = rec["samples"].get(sample_name)
        if not sm:
            continue
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        ind_sub = ("homopolymer_INDEL" if is_homopolymer_context(key[0], key[1], seqs) else "non_homopolymer_INDEL") if vt == "INDEL" else None
        grps = (vt, ind_sub, "ALL") if ind_sub else (vt, "ALL")
        is_alt_call = (not rec["inv_ref"] and sm["tested_pos"] and sm["alt_dosage"] in (1, 2)) or (
            rec["inv_ref"] and sm["alt_dosage"] in (1, 2) and rec["filter"] in ("PASS", ".")
        )
        if is_alt_call:
            called_pos_keys.add(key)
            if key in giab_truth:
                for grp in grps:
                    res[grp]["tp"] += 1
                true_d = giab_truth[key]
                res["dosage"][f"true{true_d}_call{sm['alt_dosage']}"] += 1
                res["dosage"]["exact_match" if true_d == sm["alt_dosage"] else "mismatch"] += 1
            else:
                for grp in grps:
                    res[grp]["fp"] += 1
                if vt == "INDEL":
                    unmatched_fp_indels.append(key)
                res["fp_list"].append({"site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "vtype": vt, "dp": sm["dp"], "ao": sm["ao"], "qval": sm["qval"], "warns": sorted(rec["warns"]), "sig": rec["sig"]})

    for key, true_d in giab_truth.items():
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        ind_sub = ("homopolymer_INDEL" if is_homopolymer_context(key[0], key[1], seqs) else "non_homopolymer_INDEL") if vt == "INDEL" else None
        grps = (vt, ind_sub, "ALL") if ind_sub else (vt, "ALL")
        bkey = (key[0], key[1] // 100000)
        locus_bins[bkey][1] += 1
        if key in called_pos_keys:
            locus_bins[bkey][0] += 1
            continue
        if vt == "INDEL":
            unmatched_fn_indels.append(key)
        rec = records.get(key)
        reason, dp_val, ao_val, q_val = "Unemitted", None, None, None
        if rec and sample_name in rec["samples"]:
            sm = rec["samples"][sample_name]
            dp_val, ao_val, q_val = sm["dp"], sm["ao"], sm["qval"]
            if sm["ft"] == "NoFit" or rec["filter"] == "NoFit":
                reason = "Abstain_NoFit"
            elif sm["ft"] == "NoDepth" or sm["dp"] == 0:
                reason = "Abstain_NoDepth"
            elif "ModelConflict" in sm["ft"]:
                reason = "Abstain_ModelConflict"
            elif "StrandBias" in sm["ft"]:
                reason = "Abstain_StrandBias"
            elif "LowPower" in sm["ft"] or sm["gt"] == "./.":
                reason = "Abstain_LowPower"
            else:
                reason = "FN_PoweredNegative"
        for grp in grps:
            res[grp]["fn_or_abstain"] += 1
            res[grp][reason] += 1
        if len(res["fn_list"]) < 40:
            res["fn_list"].append({"site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "vtype": vt, "true_dosage": true_d, "reason": reason, "dp": dp_val, "ao": ao_val, "qval": q_val})

    nearby_pairs = match_nearby_unmatched_indels_1to1(unmatched_fp_indels, unmatched_fn_indels, 5)
    summary = {}
    mb = hc_bp / 1e6
    for grp in ("ALL", "SNV", "INDEL", "homopolymer_INDEL", "non_homopolymer_INDEL"):
        c = res[grp]
        tp = c["tp"]
        tot, fp = tp + c["fn_or_abstain"], c["fp"]
        rec_p, rec_lo, rec_hi = wilson_ci(tp, tot)
        prec_p, prec_lo, prec_hi = wilson_ci(tp, tp + fp)
        summary[grp] = {
            "truth_total": tot, "tp_exact": tp, "tp": tp,
            "nearby_unmatched_indel_pairs_5bp": nearby_pairs if grp in ("ALL", "INDEL") else 0,
            "missed_total": c["fn_or_abstain"],
            "abstain_low_power": c["Abstain_LowPower"],
            "abstain_no_depth": c["Abstain_NoDepth"],
            "abstain_no_fit": c["Abstain_NoFit"],
            "abstain_model_conflict": c["Abstain_ModelConflict"], "abstain_strand_bias": c["Abstain_StrandBias"],
            "fn_powered_neg": c["FN_PoweredNegative"], "unemitted": c["Unemitted"],
            "fp": fp, "fp_per_mb": round(fp / mb, 3) if mb > 0 else None,
            "recall": fmt_prop(rec_p), "recall_wilson_95": fmt_ci(rec_lo, rec_hi),
            "precision": fmt_prop(prec_p), "precision_wilson_95": fmt_ci(prec_lo, prec_hi),
        }
    if not skip_bootstrap:
        boot_lo, boot_hi = cluster_bootstrap_recall(ordered_cluster_values(locus_bins))
        summary["ALL"]["recall_cluster_boot_95"] = fmt_ci(boot_lo, boot_hi)
    tot_dos = res["dosage"]["exact_match"] + res["dosage"]["mismatch"]
    dp_p, dp_lo, dp_hi = wilson_ci(res["dosage"]["exact_match"], tot_dos)
    summary["dosage"] = {"evaluated_tp": tot_dos, "exact_concordance": fmt_prop(dp_p), "concordance_95": fmt_ci(dp_lo, dp_hi), "matrix": dict(res["dosage"])}
    summary["fp_examples"] = res["fp_list"][:25]
    summary["fn_examples"] = res["fn_list"][:25]
    return summary


def evaluate_nygc_multisample(records, cohort_samples, nygc_truth, q0_records=None, skip_bootstrap: bool = False):
    strata = defaultdict(Counter)
    inv_ref_minor = Counter()
    locus_bins = defaultdict(lambda: [0, 0])
    n_samp = len(cohort_samples)

    for key, tinfo in nygc_truth.items():
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        dos_map = tinfo["dosages"]
        ac = sum(1 for sm in cohort_samples if (dos_map.get(sm) or 0) > 0)
        if ac == 0:
            continue
        ac_bin = "singleton_1" if ac == 1 else ("low_rec_2_8pct" if ac <= max(2, int(0.08 * n_samp)) else ("poly_10_48pct" if ac < (n_samp + 1) // 2 else "major_ge50pct"))
        rec = records.get(key)
        q0_rec = q0_records.get(key) if q0_records else rec
        is_inv = bool(rec and rec["inv_ref"])
        bkey = (key[0], key[1] // 100000)

        for sm in cohort_samples:
            if sm not in dos_map or dos_map[sm] is None:
                continue
            true_d = dos_map[sm]
            cell = rec["samples"].get(sm) if rec else None
            q0_cell = q0_rec["samples"].get(sm) if q0_rec else cell
            dp = cell["dp"] if cell is not None else (q0_cell["dp"] if q0_cell else None)
            dp_bin = "unobserved" if dp is None else ("dp_lt20" if dp < 20 else ("dp_20_29" if dp < 30 else ("dp_30_49" if dp < 50 else ("dp_50_99" if dp < 100 else "dp_ge100"))))
            called_alt = bool(cell and ((not rec["inv_ref"] and cell["tested_pos"] and cell["alt_dosage"] in (1, 2)) or (rec["inv_ref"] and cell["alt_dosage"] in (1, 2) and rec["filter"] in ("PASS", "."))))

            if true_d > 0:
                locus_bins[bkey][1] += 1
                if called_alt:
                    locus_bins[bkey][0] += 1
                for tag in ("ALL", f"vt_{vt}", f"ac_{ac_bin}", f"dp_{dp_bin}"):
                    strata[tag]["true_carriers"] += 1
                    if called_alt:
                        strata[tag]["detected_carriers"] += 1
                        if cell["alt_dosage"] == true_d:
                            strata[tag]["dosage_exact"] += 1
                        else:
                            strata[tag]["dosage_err"] += 1
                            if true_d == 1 and cell["alt_dosage"] == 2:
                                strata[tag]["het_called_hom"] += 1
                            elif true_d == 2 and cell["alt_dosage"] == 1:
                                strata[tag]["hom_called_het"] += 1
                    else:
                        if cell and (cell["ft"] == "NoFit" or rec["filter"] == "NoFit"):
                            fit_st = str(rec["info"].get("FIT", "UNKNOWN")).split(",")[0]
                            if fit_st == "SKIPPED":
                                strata[tag]["abstain_skipped_prefit"] += 1
                            else:
                                strata[tag]["abstain_nofit"] += 1
                        elif cell and (cell["ft"] == "NoDepth" or cell["dp"] == 0):
                            strata[tag]["abstain_nodepth"] += 1
                        elif cell and "ModelConflict" in cell["ft"]:
                            strata[tag]["abstain_conflict"] += 1
                        elif cell and "StrandBias" in cell["ft"]:
                            strata[tag]["abstain_sb"] += 1
                        elif cell and (cell["gt"] == "./." or "LowPower" in cell["ft"]):
                            strata[tag]["abstain_lowpower"] += 1
                        else:
                            strata[tag]["missed_neg"] += 1
            elif called_alt:
                for tag in ("ALL", f"vt_{vt}", f"ac_{ac_bin}", f"dp_{dp_bin}"):
                    strata[tag]["fp_at_panel_sites"] += 1

            if is_inv and true_d in (0, 1):
                inv_ref_minor["true_ref_carriers"] += 1
                if cell and cell["tested_pos"] and cell["alt_dosage"] in (0, 1):
                    inv_ref_minor["detected_ref_carriers"] += 1
                    inv_ref_minor["dosage_exact" if cell["alt_dosage"] == true_d else "dosage_err"] += 1
                elif cell and (cell["ft"] == "NoDepth" or cell["dp"] == 0):
                    inv_ref_minor["abstain_nodepth"] += 1
                elif cell and "ModelConflict" in cell["ft"]:
                    inv_ref_minor["abstain_conflict"] += 1
                elif cell and cell["gt"] == "./.":
                    inv_ref_minor["abstain_lowpower"] += 1

    out = {}
    for tag, c in sorted(strata.items()):
        tc, dc = c["true_carriers"], c["detected_carriers"]
        rec_p, rec_lo, rec_hi = wilson_ci(dc, tc)
        dos_p, _, _ = wilson_ci(c["dosage_exact"], dc)
        out[tag] = {
            "true_carriers": tc, "detected_carriers": dc,
            "carrier_recall": fmt_prop(rec_p), "carrier_recall_95": fmt_ci(rec_lo, rec_hi),
            "dosage_concordance": fmt_prop(dos_p), "het_called_hom": c["het_called_hom"], "hom_called_het": c["hom_called_het"],
            "abstain_lowpower": c["abstain_lowpower"], "abstain_nodepth": c["abstain_nodepth"],
            "abstain_skipped_prefit": c["abstain_skipped_prefit"], "abstain_nofit": c["abstain_nofit"],
            "abstain_conflict": c["abstain_conflict"], "abstain_sb": c["abstain_sb"],
            "fp_at_panel_sites": c["fp_at_panel_sites"],
        }
    if not skip_bootstrap and "ALL" in out:
        blo, bhi = cluster_bootstrap_recall(ordered_cluster_values(locus_bins))
        out["ALL"]["carrier_recall_cluster_boot_95"] = fmt_ci(blo, bhi)
    out["inv_ref_minor_allele"] = dict(inv_ref_minor)
    return out


def compare_dosage_same_carriers(
    recs_llr,
    recs_legacy_gt,
    cohort_samples,
    nygc_truth,
    n_boot: int = BOOTSTRAP_REPLICATES,
    seed: int = BOOTSTRAP_SEED,
):
    """Compare binomial LLR vs --legacy-gt 75% rule on the exact same accepted true carriers, with paired 100-kb locus-cluster bootstrap CIs."""
    bucket_names = [
        "ALL", "dp_lt20", "dp_ge20", "SNV", "INDEL",
        "dp_lt20_SNV", "dp_lt20_INDEL", "dp_ge20_SNV", "dp_ge20_INDEL",
        "dp_ge20_SNV_MHC_chr6", "dp_ge20_SNV_nonMHC",
    ]
    buckets = {b: Counter() for b in bucket_names}
    clusters_by_bucket: dict[str, dict[tuple[str, int], list[int]]] = {
        b: defaultdict(lambda: [0, 0, 0, 0]) for b in bucket_names
    }
    hom_called_het_af_bins = Counter()
    examples_dp_ge20_hom_to_het = []
    discordant_indel_hom_to_het = []

    for key, tinfo in nygc_truth.items():
        r_a, r_b = recs_llr.get(key), recs_legacy_gt.get(key)
        if not r_a or not r_b:
            continue
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        is_mhc = key[0] == "chr6" and 28500000 <= key[1] <= 33500000
        ckey = (key[0], key[1] // 100000)
        dos_map = tinfo["dosages"]
        for sm in cohort_samples:
            true_d = dos_map.get(sm)
            if not true_d:
                continue
            ca, cb = r_a["samples"].get(sm), r_b["samples"].get(sm)
            if not ca or not cb:
                continue
            ok_a = (not r_a["inv_ref"] and ca["tested_pos"] and ca["alt_dosage"] in (1, 2)) or (r_a["inv_ref"] and ca["alt_dosage"] in (1, 2) and r_a["filter"] in ("PASS", "."))
            ok_b = (not r_b["inv_ref"] and cb["tested_pos"] and cb["alt_dosage"] in (1, 2)) or (r_b["inv_ref"] and cb["alt_dosage"] in (1, 2) and r_b["filter"] in ("PASS", "."))
            if not (ok_a and ok_b):
                continue
            dp_tag = "dp_lt20" if ca["dp"] < 20 else "dp_ge20"
            tags = ["ALL", dp_tag, vt, f"{dp_tag}_{vt}"]
            if dp_tag == "dp_ge20" and vt == "SNV":
                tags.append("dp_ge20_SNV_MHC_chr6" if is_mhc else "dp_ge20_SNV_nonMHC")
            err_a = int(ca["alt_dosage"] != true_d)
            err_b = int(cb["alt_dosage"] != true_d)
            for btag in tags:
                buckets[btag]["shared_detected_carriers"] += 1
                buckets[btag]["true_het" if true_d == 1 else "true_hom"] += 1
                for label, d_call in (("llr", ca["alt_dosage"]), ("legacy_gt", cb["alt_dosage"])):
                    if d_call == true_d:
                        buckets[btag][f"{label}_exact"] += 1
                    elif true_d == 1 and d_call == 2:
                        buckets[btag][f"{label}_het_called_hom"] += 1
                    elif true_d == 2 and d_call == 1:
                        buckets[btag][f"{label}_hom_called_het"] += 1
                cp = clusters_by_bucket[btag][ckey]
                cp[0] += err_a
                cp[1] += 1
                cp[2] += err_b
                cp[3] += 1
            if true_d == 2 and ca["alt_dosage"] == 1 and ca["dp"] >= 20:
                af_v = ca["af"]
                afb = "af_lt0.75" if af_v < 0.75 else ("af_0.75_0.85" if af_v < 0.85 else ("af_0.85_0.90" if af_v < 0.90 else "af_ge0.90"))
                hom_called_het_af_bins[f"{vt}__{afb}"] += 1
                if cb["alt_dosage"] == 2:
                    rec_info = {
                        "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "vtype": vt, "mhc_chr6": is_mhc,
                        "sample": sm, "dp": ca["dp"], "ro": ca["ro"], "ao": ca["ao"],
                        "af": round(af_v, 4), "site_err": r_a["err"],
                    }
                    if len(examples_dp_ge20_hom_to_het) < 15:
                        examples_dp_ge20_hom_to_het.append(rec_info)
                    if vt == "INDEL":
                        discordant_indel_hom_to_het.append(rec_info)

    out: dict = {
        "bootstrap_specification": {
            "unit": "100kb_genomic_locus_cluster (chrom, pos_1based // 100000)",
            "cluster_ordering": "canonical_chromosome_then_100kb_bin",
            "n_replicates": n_boot,
            "seed": seed,
            "quantiles_95": f"empirical_sorted_indices_[{int(0.025 * n_boot)}, {int(0.975 * n_boot)}]_of_{n_boot} (2.5%, 97.5%)",
            "min_clusters_for_ci": MIN_BOOTSTRAP_CLUSTERS,
            "rate_estimand": "(sum_c e_{c,binomial_llr} / sum_c n_c) - (sum_c e_{c,legacy_75pct} / sum_c n_c) on identical detected true carriers",
            "count_estimand": "N_subgroup * error_rate_diff_proportion (ratio-standardized paired error-count difference at observed shared-carrier denominator N_subgroup)",
        }
    }
    for btag in bucket_names:
        c = buckets[btag]
        n = c["shared_detected_carriers"]
        llr_err_tot = c["llr_het_called_hom"] + c["llr_hom_called_het"]
        leg_err_tot = c["legacy_gt_het_called_hom"] + c["legacy_gt_hom_called_het"]
        ord_clusters = ordered_cluster_values(clusters_by_bucket[btag])
        n_cl = len(ord_clusters)

        if btag == "dp_ge20_SNV_MHC_chr6":
            boot_entry = {
                "supported": False,
                "n_locus_clusters_100kb": n_cl,
                "shared_carrier_denominator": n,
                "error_count_diff_point": int(llr_err_tot - leg_err_tot),
                "error_rate_diff_proportion_point": fmt_prop((llr_err_tot - leg_err_tot) / n if n else None, 6),
                "error_rate_diff_pct_points_point": round(((llr_err_tot - leg_err_tot) / n) * 100.0, 4) if n else None,
                "reason": "Single 5-Mb MHC region on chr6 (28.5-33.5 Mb) exhibits multi-megabase HLA linkage disequilibrium across <=50 contiguous 100-kb bins; independent 100-kb cluster resampling is not justified.",
            }
        elif n_cl < MIN_BOOTSTRAP_CLUSTERS or n <= 0:
            boot_entry = {
                "supported": False,
                "n_locus_clusters_100kb": n_cl,
                "shared_carrier_denominator": n,
                "error_count_diff_point": int(llr_err_tot - leg_err_tot),
                "error_rate_diff_proportion_point": fmt_prop((llr_err_tot - leg_err_tot) / n if n else None, 6),
                "error_rate_diff_pct_points_point": round(((llr_err_tot - leg_err_tot) / n) * 100.0, 4) if n else None,
                "reason": f"Only {n_cl} populated 100-kb locus clusters (< {MIN_BOOTSTRAP_CLUSTERS} minimum required for cluster-bootstrap quantiles).",
            }
        else:
            d_pt, d_lo, d_hi = paired_cluster_bootstrap_diff(ord_clusters, n_boot=n_boot, seed=seed)
            assert d_pt is not None and d_lo is not None and d_hi is not None
            boot_entry = {
                "supported": True,
                "n_locus_clusters_100kb": n_cl,
                "shared_carrier_denominator": n,
                "n_replicates": n_boot,
                "seed": seed,
                "error_rate_diff_proportion": {
                    "point": fmt_prop(d_pt, 6),
                    "ci_95": fmt_ci(d_lo, d_hi, 6),
                    "units": "error_proportion (binomial_llr - legacy_75pct_gt)",
                },
                "error_rate_diff_pct_points": {
                    "point": round(d_pt * 100.0, 4),
                    "ci_95": [round(d_lo * 100.0, 4), round(d_hi * 100.0, 4)],
                    "units": "percentage_points (binomial_llr - legacy_75pct_gt)",
                },
                "error_count_diff_at_observed_n": {
                    "point": int(llr_err_tot - leg_err_tot),
                    "ci_95": [round(d_lo * n, 1), round(d_hi * n, 1)],
                    "ci_95_rounded_int": [int(round(d_lo * n)), int(round(d_hi * n))],
                    "units": "carrier_dosage_errors_at_observed_N (N * error_rate_diff_proportion)",
                },
            }

        out[btag] = {
            "shared_detected_carriers": n,
            "n_locus_clusters_100kb": n_cl,
            "true_het": c["true_het"],
            "true_hom": c["true_hom"],
            "binomial_llr": {
                "exact": c["llr_exact"],
                "total_errors": llr_err_tot,
                "concordance": fmt_prop(c["llr_exact"] / n if n else None),
                "het_called_hom": c["llr_het_called_hom"],
                "hom_called_het": c["llr_hom_called_het"],
            },
            "legacy_75pct_gt": {
                "exact": c["legacy_gt_exact"],
                "total_errors": leg_err_tot,
                "concordance": fmt_prop(c["legacy_gt_exact"] / n if n else None),
                "het_called_hom": c["legacy_gt_het_called_hom"],
                "hom_called_het": c["legacy_gt_hom_called_het"],
            },
            "paired_cluster_bootstrap_95": boot_entry,
        }
        if btag == "ALL":
            if boot_entry["supported"]:
                out["ALL"]["error_rate_diff_llr_minus_legacy_cluster_boot_95"] = {
                    "point": boot_entry["error_rate_diff_proportion"]["point"],
                    "ci_95": boot_entry["error_rate_diff_proportion"]["ci_95"],
                }
            else:
                out["ALL"]["error_rate_diff_llr_minus_legacy_cluster_boot_95"] = {
                    "point": boot_entry["error_rate_diff_proportion_point"],
                    "ci_95": None,
                }
    indel_afs = [r["af"] for r in discordant_indel_hom_to_het]
    out["dp_ge20_llr_hom_called_het_af_breakdown"] = dict(sorted(hom_called_het_af_bins.items()))
    out["dp_ge20_discordant_indel_hom_to_het_summary"] = {
        "count": len(discordant_indel_hom_to_het),
        "min_af": min(indel_afs) if indel_afs else None,
        "max_af": max(indel_afs) if indel_afs else None,
        "all_within_0_75_to_0_90": all(0.75 <= x < 0.90 for x in indel_afs),
        "records": discordant_indel_hom_to_het,
    }
    out["dp_ge20_hom_to_het_examples"] = examples_dp_ge20_hom_to_het
    return out


def _vaf_bin_somatic(vaf_val: float) -> str:
    if vaf_val < 0.015:
        return "vaf_lt1.5pct"
    if vaf_val < 0.03:
        return "vaf_1.5_3pct"
    if vaf_val < 0.06:
        return "vaf_3_6pct"
    if vaf_val < 0.15:
        return "vaf_6_15pct"
    return "vaf_ge15pct"


def evaluate_somatic_paired(
    records,
    tumor_sample: str,
    normal_sample: str | None,
    somatic_truth: dict,
    germline_truth: dict | None,
    hc_bed_by_chr: dict,
    hc_bp: int,
    seqs: dict,
    q0_records=None,
    q0_samples: set[str] | None = None,
    count_records: dict | None = None,
    count_samples: set[str] | None = None,
    count_has_all_snvs: bool = False,
    nominal_purity: float = 1.0,
):
    counts = {
        "ALL": Counter(), "SNV": Counter(), "INDEL": Counter(),
        "homopolymer_INDEL": Counter(), "non_homopolymer_INDEL": Counter(),
    }
    status_dist_on_truth = Counter()
    status_dist_on_germline = Counter() if germline_truth is not None else None
    obs_vaf_strata = defaultdict(Counter)
    exp_vaf_strata = defaultdict(Counter)
    fp_somatic, somatic_called_keys = [], set()
    unmatched_fp_indels, unmatched_fn_indels = [], []
    ct_ga_fp, snv_fp_total = 0, 0

    # Resolve unbiased count source ONLY when tumor_sample is genuinely present in its sample header (Finding C).
    eff_cnt_recs = None
    eff_all_snvs = False
    if count_records is not None and count_samples is not None and tumor_sample in count_samples:
        eff_cnt_recs = count_records
        eff_all_snvs = count_has_all_snvs
    elif q0_records is not None:
        inferred_q0_samples = q0_samples
        if inferred_q0_samples is None and q0_records:
            inferred_q0_samples = set(next(iter(q0_records.values()))["samples"].keys())
        if inferred_q0_samples and tumor_sample in inferred_q0_samples:
            eff_cnt_recs = q0_records
            eff_all_snvs = False

    pos_cov_index: dict[tuple[str, int], int] = {}
    if eff_cnt_recs is not None and eff_all_snvs:
        for ck, crec in eff_cnt_recs.items():
            if len(ck[2]) == 1 and len(ck[3]) == 1 and tumor_sample in crec["samples"]:
                pos_cov_index[(ck[0], ck[1])] = crec["samples"][tumor_sample]["dp"]

    for key, rec in records.items():
        if not in_bed(key[0], key[1], len(key[2]), hc_bed_by_chr):
            continue
        t_cell = rec["samples"].get(tumor_sample)
        n_cell = rec["samples"].get(normal_sample) if normal_sample else None
        if not t_cell:
            continue
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        is_hp_indel = vt == "INDEL" and is_homopolymer_context(key[0], key[1], seqs)
        ind_sub = ("homopolymer_INDEL" if is_hp_indel else "non_homopolymer_INDEL") if vt == "INDEL" else None
        st = t_cell["status"]
        t_pos = t_cell["tested_pos"] and not rec["inv_ref"]
        is_somatic = t_pos and st == "SOMATIC"
        is_contam = t_pos and st.startswith("POSSIBLE_CONTAMINATION")

        if is_somatic:
            somatic_called_keys.add(key)
            if key in somatic_truth:
                counts[vt]["tp_somatic"] += 1
                counts["ALL"]["tp_somatic"] += 1
                if ind_sub:
                    counts[ind_sub]["tp_somatic"] += 1
            else:
                counts[vt]["fp_somatic"] += 1
                counts["ALL"]["fp_somatic"] += 1
                if ind_sub:
                    # Finding D: count homopolymer and non-homopolymer indel false positives symmetrically with TPs.
                    counts[ind_sub]["fp_somatic"] += 1
                if vt == "INDEL":
                    unmatched_fp_indels.append(key)
                else:
                    snv_fp_total += 1
                    if (key[2] == "C" and key[3] == "T") or (key[2] == "G" and key[3] == "A"):
                        ct_ga_fp += 1
                fp_somatic.append({
                    "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "vtype": vt,
                    "homopolymer_indel": is_hp_indel if vt == "INDEL" else None,
                    "t_dp": t_cell["dp"], "t_ao": t_cell["ao"], "t_af": round(t_cell["af"], 4), "t_qval": t_cell["qval"],
                    "n_dp": n_cell["dp"] if n_cell else None, "n_ao": n_cell["ao"] if n_cell else None, "n_gt": n_cell["gt"] if n_cell else None,
                    "in_germline_truth": (key in germline_truth) if germline_truth is not None else None,
                    "warns": sorted(rec["warns"]), "sig": rec["sig"],
                })
        elif is_contam and key in somatic_truth:
            counts[vt]["tp_flagged_contam"] += 1
            counts["ALL"]["tp_flagged_contam"] += 1
            if ind_sub:
                counts[ind_sub]["tp_flagged_contam"] += 1

    gl_leaked = None
    if germline_truth is not None:
        gl_leaked = 0
        for key in germline_truth:
            rec = records.get(key)
            t_cell = rec["samples"].get(tumor_sample) if rec else None
            if not rec or not t_cell or not in_bed(key[0], key[1], len(key[2]), hc_bed_by_chr):
                status_dist_on_germline["UNEMITTED"] += 1
                continue
            t_pos = t_cell["tested_pos"] and not rec["inv_ref"]
            st = t_cell["status"]
            status_dist_on_germline[st if t_pos else f"NEG_{t_cell['ft']}"] += 1
            if t_pos and st == "SOMATIC":
                gl_leaked += 1

    has_expected_tvaf = bool(somatic_truth) and all(isinstance(v, dict) and "TVAF" in v for v in somatic_truth.values())
    locus_bins = defaultdict(lambda: [0, 0])

    for key, tinfo in somatic_truth.items():
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        ind_sub = ("homopolymer_INDEL" if is_homopolymer_context(key[0], key[1], seqs) else "non_homopolymer_INDEL") if vt == "INDEL" else None
        counts[vt]["truth_total"] += 1
        counts["ALL"]["truth_total"] += 1
        if ind_sub:
            counts[ind_sub]["truth_total"] += 1
        bkey = (key[0], key[1] // 100000)
        locus_bins[bkey][1] += 1
        if key in somatic_called_keys:
            locus_bins[bkey][0] += 1

        if has_expected_tvaf:
            ev_bin = _vaf_bin_somatic(float(tinfo["TVAF"]) * nominal_purity)
            exp_vaf_strata[ev_bin]["truth_total"] += 1
            if key in somatic_called_keys:
                exp_vaf_strata[ev_bin]["tp_somatic"] += 1

        if eff_cnt_recs is not None:
            crec = eff_cnt_recs.get(key)
            ct = crec["samples"].get(tumor_sample) if crec else None
            if ct is not None:
                if ct["dp"] <= 0:
                    vbin = "dp_0_uncovered"
                elif ct["ao"] == 0:
                    vbin = "ao_0_covered"
                else:
                    vbin = _vaf_bin_somatic(ct["af"])
            elif eff_all_snvs:
                cov_dp = pos_cov_index.get((key[0], key[1]), 0)
                vbin = "ao_0_covered" if cov_dp > 0 else "dp_0_uncovered"
            else:
                vbin = "cohort_max_ao_lt3"
            obs_vaf_strata[vbin]["truth_total"] += 1
            if key in somatic_called_keys:
                obs_vaf_strata[vbin]["tp_somatic"] += 1

        rec = records.get(key)
        if key in somatic_called_keys:
            status_dist_on_truth["SOMATIC"] += 1
        else:
            if vt == "INDEL":
                unmatched_fn_indels.append(key)
            if rec and tumor_sample in rec["samples"]:
                tc = rec["samples"][tumor_sample]
                status_dist_on_truth[tc["status"] if (tc["tested_pos"] and not rec["inv_ref"]) else f"NOT_CALLED_{tc['ft']}"] += 1
            else:
                status_dist_on_truth["UNEMITTED"] += 1

    nearby_pairs = match_nearby_unmatched_indels_1to1(unmatched_fp_indels, unmatched_fn_indels, 5)
    mb = hc_bp / 1e6
    out = {}
    for grp in ("ALL", "SNV", "INDEL", "homopolymer_INDEL", "non_homopolymer_INDEL"):
        c = counts[grp]
        tp = c["tp_somatic"]
        tot, fp = c["truth_total"], c["fp_somatic"]
        rp, rlo, rhi = wilson_ci(tp, tot)
        pp, plo, phi = wilson_ci(tp, tp + fp)
        out[grp] = {
            "truth_total": tot, "tp_somatic": tp, "tp_exact": tp,
            "nearby_unmatched_indel_pairs_5bp": nearby_pairs if grp in ("ALL", "INDEL") else 0,
            "tp_flagged_contam": c["tp_flagged_contam"],
            "fp_somatic": fp, "fp_per_mb": round(fp / mb, 3) if mb > 0 else None,
            "recall": fmt_prop(rp), "recall_95": fmt_ci(rlo, rhi),
            "precision": fmt_prop(pp), "precision_95": fmt_ci(plo, phi),
            "germline_truth_total": len(germline_truth) if germline_truth is not None else None,
            "germline_leaked_as_somatic": gl_leaked if grp == "ALL" else None,
        }
    fp_all = counts["ALL"]["fp_somatic"]
    sboot_lo, sboot_hi = cluster_bootstrap_recall(ordered_cluster_values(locus_bins))
    out["ALL"]["recall_cluster_boot_95"] = fmt_ci(sboot_lo, sboot_hi)
    out["ALL"]["ct_ga_fp_count"] = ct_ga_fp
    out["ALL"]["snv_fp_count"] = snv_fp_total
    out["ALL"]["ct_ga_fraction_of_all_fp"] = round(ct_ga_fp / fp_all, 4) if fp_all else None
    out["ALL"]["ct_ga_fraction_of_snv_fp"] = round(ct_ga_fp / snv_fp_total, 4) if snv_fp_total else None
    out["status_on_somatic_truth"] = dict(status_dist_on_truth)
    out["status_on_germline_truth"] = dict(status_dist_on_germline) if status_dist_on_germline is not None else None

    def _fmt_strata(st_map):
        return {
            k: {
                "truth": v["truth_total"],
                "tp": v["tp_somatic"],
                "recall": round(v["tp_somatic"] / v["truth_total"], 4) if v["truth_total"] else None,
            }
            for k, v in sorted(st_map.items())
        }

    out["expected_truth_vaf_strata"] = _fmt_strata(exp_vaf_strata) if has_expected_tvaf else None
    out["observed_vaf_strata"] = _fmt_strata(obs_vaf_strata) if eff_cnt_recs is not None else None
    out["vaf_strata"] = out["observed_vaf_strata"] if out["observed_vaf_strata"] is not None else out["expected_truth_vaf_strata"]

    if out["expected_truth_vaf_strata"] is not None:
        assert sum(v["tp"] for v in out["expected_truth_vaf_strata"].values()) == out["ALL"]["tp_somatic"]
        assert sum(v["truth"] for v in out["expected_truth_vaf_strata"].values()) == out["ALL"]["truth_total"]
    if out["observed_vaf_strata"] is not None:
        assert sum(v["tp"] for v in out["observed_vaf_strata"].values()) == out["ALL"]["tp_somatic"]
        assert sum(v["truth"] for v in out["observed_vaf_strata"].values()) == out["ALL"]["truth_total"]
    if germline_truth is not None:
        assert sum(out["status_on_germline_truth"].values()) == len(germline_truth)
    out["fp_examples"] = fp_somatic[:20]
    return out


def evaluate_cfdna_lbx(
    records,
    mix_sample: str,
    neg_sample: str,
    bg_samples: list[str],
    known_pos: dict,
    sampleb_germline: set,
    known_neg_bed_by_chr: dict,
    known_neg_bp: int,
    nominal_dilution: float,
    empirical_dilution: float | None = None,
):
    tp, fn = 0, 0
    vaf_bins, abstain_reasons = defaultdict(Counter), Counter()
    locus_bins = defaultdict(lambda: [0, 0])

    for key, info in known_pos.items():
        if key in sampleb_germline:
            continue
        exp_vaf = float(info.get("VAF", 0.0)) * nominal_dilution
        vb = "1_lt0.25pct" if exp_vaf < 0.0025 else ("2_0.25_0.5pct" if exp_vaf < 0.005 else ("3_0.5_1.0pct" if exp_vaf < 0.01 else ("4_1.0_2.5pct" if exp_vaf < 0.025 else "5_ge2.5pct")))
        vaf_bins[vb]["truth"] += 1
        bkey = (key[0], key[1] // 100000)
        locus_bins[bkey][1] += 1
        rec = records.get(key)
        mc = rec["samples"].get(mix_sample) if rec else None
        if mc and mc["tested_pos"] and not rec["inv_ref"] and mc["alt_dosage"] in (1, 2):
            tp += 1
            vaf_bins[vb]["tp"] += 1
            locus_bins[bkey][0] += 1
        else:
            fn += 1
            abstain_reasons[mc["ft"] if mc else "Unemitted"] += 1

    fp_bf = []
    for key, rec in records.items():
        if rec["inv_ref"] or key in known_pos or key in sampleb_germline or not in_bed(key[0], key[1], len(key[2]), known_neg_bed_by_chr):
            continue
        bfc = rec["samples"].get(neg_sample)
        if bfc and bfc["tested_pos"] and bfc["alt_dosage"] in (1, 2) and bfc["af"] < 0.35:
            fp_bf.append({"site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "dp": bfc["dp"], "ao": bfc["ao"], "af": round(bfc["af"], 5), "qval": bfc["qval"], "warns": sorted(rec["warns"]), "sig": rec["sig"]})

    bg_lowvaf_calls = sum(
        1 for rec in records.values() if not rec["inv_ref"]
        for sm in bg_samples if (c := rec["samples"].get(sm)) and c["tested_pos"] and c["alt_dosage"] in (1, 2) and c["af"] < 0.10
    )
    tot = tp + fn
    rp, rlo, rhi = wilson_ci(tp, tot)
    cboot_lo, cboot_hi = cluster_bootstrap_recall(ordered_cluster_values(locus_bins))
    return {
        "nominal_dilution": nominal_dilution,
        "empirical_dilution": empirical_dilution,
        "sampleb_germline_excluded": len(known_pos.keys() & sampleb_germline),
        "truth_somatic_non_bf": tot,
        "tp": tp,
        "fn": fn,
        "recall": fmt_prop(rp),
        "recall_95": fmt_ci(rlo, rhi),
        "recall_cluster_boot_95": fmt_ci(cboot_lo, cboot_hi),
        "sample_bf_fp_count": len(fp_bf),
        "sample_bf_known_neg_bp": known_neg_bp,
        "sample_bf_fp_per_mb": round(len(fp_bf) / (known_neg_bp / 1e6), 3) if known_neg_bp > 0 else None,
        "sample_bf_fp_examples": fp_bf[:15],
        "bg_lowvaf_calls_per_donor": round(bg_lowvaf_calls / len(bg_samples), 3) if bg_samples else None,
        "abstain_reasons": dict(abstain_reasons),
        "vaf_strata": {k: {"truth": v["truth"], "tp": v["tp"], "recall": round(v["tp"] / v["truth"], 4) if v["truth"] else None} for k, v in sorted(vaf_bins.items())},
    }


def cfdna_dispersion_stats(records):
    errs = [r["err"] for r in records.values() if r["err"] is not None]
    sigs = [r["sig"] for r in records.values() if r["sig"] is not None]
    return {
        "n_sites": len(records),
        "median_err": round(statistics.median(errs), 7) if errs else None,
        "median_sig": round(statistics.median(sigs), 5) if sigs else None,
        "n_sig_ge_9_9": sum(1 for s in sigs if s >= 9.9),
        "n_sig_floor": sum(1 for s in sigs if s <= 0.00105),
    }


def evaluate_warning_diagnostics(records, sample_name, truth_keys, callable_bed_by_chr, mode="germline"):
    flag_stats = defaultdict(Counter)
    flags_to_track = ["CLEAN_NO_WARN", "DISPERSION_RESIDUAL", "SIG_FLOOR_0.001", "DISP_RES_AND_SIG_FLOOR", "FLAT_PROFILE", "MULTIPLE_FITS", "SINGLE_SUPPORT", "ZERO_BACKGROUND", "SLOPE_RESIDUAL", "ITER_LIMIT", "ModelConflict_withheld"]
    for key, rec in records.items():
        if not in_bed(key[0], key[1], len(key[2]), callable_bed_by_chr):
            continue
        sm = rec["samples"].get(sample_name)
        if not sm:
            continue
        is_true = key in truth_keys
        if "ModelConflict" in sm["ft"]:
            flag_stats["ModelConflict_withheld"]["total"] += 1
            flag_stats["ModelConflict_withheld"]["tp" if is_true else "fp"] += 1
            continue
        if mode == "somatic":
            called = sm["tested_pos"] and not rec["inv_ref"] and sm["status"] == "SOMATIC"
        elif mode == "cfdna_lowvaf":
            called = sm["tested_pos"] and not rec["inv_ref"] and sm["alt_dosage"] in (1, 2) and sm["af"] < 0.35
        else:
            called = (not rec["inv_ref"] and sm["tested_pos"] and sm["alt_dosage"] in (1, 2)) or (rec["inv_ref"] and sm["alt_dosage"] in (1, 2) and rec["filter"] in ("PASS", "."))
        if not called:
            continue
        w = rec["warns"] - {"INV_REF", "EXTRA_ROBUST_GL"}
        sig_floor = rec["sig"] is not None and rec["sig"] <= 0.00105
        active = {"CLEAN_NO_WARN"} if (not w and not sig_floor) else set()
        for fl in ("DISPERSION_RESIDUAL", "FLAT_PROFILE", "MULTIPLE_FITS", "SINGLE_SUPPORT", "ZERO_BACKGROUND", "SLOPE_RESIDUAL", "ITER_LIMIT"):
            if fl in w:
                active.add(fl)
        if sig_floor:
            active.add("SIG_FLOOR_0.001")
            if "DISPERSION_RESIDUAL" in w:
                active.add("DISP_RES_AND_SIG_FLOOR")
        for fl in active:
            flag_stats[fl]["total"] += 1
            flag_stats[fl]["tp" if is_true else "fp"] += 1
    return {
        fl: ({"total": 0, "tp": 0, "fp": 0, "precision": None, "fdr": None} if not (tot := flag_stats[fl]["total"]) else {"total": tot, "tp": flag_stats[fl]["tp"], "fp": flag_stats[fl]["fp"], "precision": round(flag_stats[fl]["tp"] / tot, 4), "fdr": round(flag_stats[fl]["fp"] / tot, 4)})
        for fl in flags_to_track
    }


def _tsv_cell(v) -> str:
    return "NA" if v is None else str(v)


def export_summary_tsvs(report: dict, out_dir: Path):
    """Export compact TSV summary tables alongside validation_summary.json."""
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "summary_cohort1_germline.tsv").open("w") as fh:
        fh.write("run_id\tsnv_recall\tsnv_fp\tindel_recall\tindel_fp\tall_recall\tall_fp_per_mb\tdosage_concordance\tnygc_50donor_carrier_recall\n")
        for arm, val in report.get("cohort1", {}).items():
            if not isinstance(val, dict) or "giab_hg001" not in val:
                continue
            g, n = val["giab_hg001"], val.get("nygc_50donors", {}).get("ALL", {})
            fh.write(f"{arm}\t{_tsv_cell(g['SNV']['recall'])}\t{_tsv_cell(g['SNV']['fp'])}\t{_tsv_cell(g['INDEL']['recall'])}\t{_tsv_cell(g['INDEL']['fp'])}\t{_tsv_cell(g['ALL']['recall'])}\t{_tsv_cell(g['ALL']['fp_per_mb'])}\t{_tsv_cell(g['dosage']['exact_concordance'])}\t{n.get('carrier_recall', '')}\n")

    with (out_dir / "summary_cohort2_somatic.tsv").open("w") as fh:
        fh.write("cohort\trun_id\tsnv_recall\tindel_recall\tall_recall\tsomatic_fp\tfp_per_mb\tgermline_leaked_somatic\n")
        for coh_key in ("cohort2a", "cohort2b"):
            for arm, val in report.get(coh_key, {}).items():
                if not isinstance(val, dict) or "ALL" not in val:
                    continue
                fh.write(f"{coh_key}\t{arm}\t{_tsv_cell(val['SNV']['recall'])}\t{_tsv_cell(val['INDEL']['recall'])}\t{_tsv_cell(val['ALL']['recall'])}\t{_tsv_cell(val['ALL']['fp_somatic'])}\t{_tsv_cell(val['ALL']['fp_per_mb'])}\t{_tsv_cell(val['ALL'].get('germline_leaked_as_somatic'))}\n")

    with (out_dir / "summary_cohort3_cfdna.tsv").open("w") as fh:
        fh.write("run_id\ttruth_variants\ttp\trecall\tsample_bf_fp\tsample_bf_fp_per_mb\tbg_lowvaf_calls_per_donor\n")
        for arm, val in report.get("cohort3", {}).items():
            if not isinstance(val, dict) or "recall" not in val:
                continue
            fh.write(f"{arm}\t{_tsv_cell(val['truth_somatic_non_bf'])}\t{_tsv_cell(val['tp'])}\t{_tsv_cell(val['recall'])}\t{_tsv_cell(val['sample_bf_fp_count'])}\t{_tsv_cell(val['sample_bf_fp_per_mb'])}\t{_tsv_cell(val['bg_lowvaf_calls_per_donor'])}\n")

    with (out_dir / "summary_runtime.tsv").open("w") as fh:
        fh.write("task_id\tengine\tsolver\tthreads\twall_sec\tmax_rss_kb\tn_emitted_records\n")
        for tid, m in sorted(report.get("runtime_and_memory", {}).items()):
            fh.write(f"{tid}\t{m.get('engine')}\t{m.get('solver')}\t{m.get('threads')}\t{m.get('wall_sec')}\t{m.get('max_rss_kb')}\t{m.get('n_emitted_records')}\n")


def _check_bit_identical(p1: Path, p2: Path):
    if not (p1.exists() and p2.exists()):
        return None
    b1 = [l for l in p1.read_text().splitlines() if not l.startswith("##")]
    b2 = [l for l in p2.read_text().splitlines() if not l.startswith("##")]
    diffs = sum(1 for a, b in zip(b1, b2) if a != b) + abs(len(b1) - len(b2))
    return {
        "n_records_a": max(0, len(b1) - 1),
        "n_records_b": max(0, len(b2) - 1),
        "bit_identical_vcf_body": b1 == b2,
        "line_diffs": diffs,
    }


def _sor_from_sb(sb_str: str) -> str:
    parts = sb_str.split(",")
    if len(parts) != 4:
        return "0"
    a, b, c, d = (float(x) for x in parts)
    if a and b and (c or d):
        if c and d:
            odds = (a * d) / (b * c)
            val = math.log((odds + 1.0 / odds) * (min(a, b) / max(a, b)) * (max(c, d) / min(c, d)))
            return f"{val:.4f}"
        return "99"
    if (a and d) or (b and c):
        same = c if a else d
        opp = d if a else c
        return f"{2.0 * math.log(max(1.0, opp / same)):.4f}" if same else "99"
    return "-1"


def _subset_q0_for_annotate(full_q0_vcf: Path, keep_samples: list[str], out_cnt_vcf: Path):
    drop_info = {"ERR", "SIG", "WARN", "FIT", "OTHER_FITS", "SLOPE_RES", "DISP_RES", "NS_CALL_FRAC"}
    with full_q0_vcf.open() as fin, out_cnt_vcf.open("w") as fout:
        col_idxs = []
        for line in fin:
            if line.startswith("##"):
                if any(f"ID={t}," in line for t in drop_info | {"QVAL", "QVAL_INV", "QVAL_LO", "QVAL_HI", "QVAL_minAF"}):
                    continue
                if line.startswith("##needlestack"):
                    continue
                fout.write(line)
                continue
            if line.startswith("#CHROM"):
                fout.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths RO,AO">\n')
                hdr = line.rstrip("\n").split("\t")
                sm_map = {s: 9 + i for i, s in enumerate(hdr[9:])}
                col_idxs = [sm_map[s] for s in keep_samples]
                fout.write("\t".join(hdr[:9] + keep_samples) + "\n")
                continue
            p = line.rstrip("\n").split("\t")
            fmt = p[8].split(":")
            i_dp, i_ro, i_ao = fmt.index("DP"), fmt.index("RO"), fmt.index("AO")
            i_sb = fmt.index("SB")
            cells, max_ao = [], 0
            for ci in col_idxs:
                vals = p[ci].split(":")
                dp_s, ro_s, ao_s, sb_s = vals[i_dp], vals[i_ro], vals[i_ao], vals[i_sb]
                ao_v = int(ao_s) if ao_s.isdigit() else 0
                max_ao = max(max_ao, ao_v)
                sor_s = _sor_from_sb(sb_s)
                if dp_s in (".", "0", "NA") or ro_s in (".", "NA") or ao_s in (".", "NA"):
                    cells.append(f"./.:0:.,.:{sb_s}:{sor_s}")
                else:
                    cells.append(f"./.:{dp_s}:{ro_s},{ao_s}:{sb_s}:{sor_s}")
            if max_ao >= 3:
                fout.write("\t".join([p[0], p[1], ".", p[3], p[4], ".", ".", ".", "GT:DP:AD:SB:SOR", *cells]) + "\n")


CROSS_SUITE_DEPS: dict[str, dict[str, set[str]]] = {
    "release": {
        "issue201": {
            "i201_truth_counts_c2a_c4_default",
            "i201_truth_counts_c2a_c4_q25",
            "i201_truth_counts_c2a_c4_nobaq",
            "i201_truth_counts_c2b_wgs",
            "i201_c2a_shared_v200_q0",
        },
    },
    "issue201": {
        "release": {
            "c1_full_v200",
            "c1_full_v200_legacy_gt",
            "c1_full_v200_q0",
            "c1_core_n50_v200_t32",
            "c1_core_n50_v200_legacy",
            "c2a_std_v200",
            "c2a_std_v200_legacy",
            "c2a_std_v200_q0",
            "c2b_0pct_v200_dp20_q0",
            "c2b_5pct_v200_dp20_q0",
            "c2b_20pct_v200_dp20_q0",
            "c2b_20pct_v200_dp20",
            "c2b_100pct_v200_dp20_q0",
            "c3a_Ep_v200_q25",
            "c3_n78_Ep_v200_q25_q0",
            "c4_24h_v200_default",
            "c4_24h_v200_legacy",
        },
        "baseline": {
            "c1_full_v1_matched",
            "c1_core_v1_matched",
            "c1_core_v1_matched_q0",
            "c2a_std_v1_matched",
            "c2a_std_v1_matched_q0",
            "c2b_0pct_v1_matched",
            "c2b_5pct_v1_matched",
            "c2b_20pct_v1_matched",
            "c2b_100pct_v1_matched",
            "c3a_Ep_v1_matched",
            "c3a_Ep_v1_matched_q0",
            "c3a_Df_v1_matched",
            "c3a_Df_v1_matched_q0",
        },
    },
    "baseline": {
        "issue201": {
            "i201_truth_counts_c2a_c4_default",
            "i201_truth_counts_c2b_wgs",
        },
    },
}


def validate_suite_completeness(
    work_dir: Path,
    ref_fasta: Path,
    ns_bin: Path | None,
    suite: str,
    default_threads: int = 32,
    v1_dir: Path | None = None,
    converter_bin: Path | None = None,
    baseline_ns_bin: Path | None = None,
    strict: bool = True,
    issue201_subdir: str = "runs_issue201",
    check_cross_suite: bool = True,
    task_filter: str | None = None,
    fresh_digests: bool = False,
    digest_cache: object = None,
) -> dict:
    """Live provenance, VCF sample-column, option-header, and cross-suite dependency audit."""
    from run import (
        binary_metadata,
        build_specs,
        compute_provenance_v2,
        derived_inputs_ready,
        inspect_vcf_integrity,
        probe_ns2_capabilities,
        verify_expected_v1_failure,
        verify_task_against_spec,
    )
    from stage import DigestCache

    dcache = digest_cache if isinstance(digest_cache, DigestCache) else DigestCache(
        work_dir / "provenance_digests.json", trust_persisted=not fresh_digests
    )
    _, cur_bin_digest = binary_metadata(ns_bin) if (ns_bin and ns_bin.exists()) else ("unknown", "missing")
    base_eff = baseline_ns_bin if (baseline_ns_bin and baseline_ns_bin.exists()) else ns_bin
    _, base_bin_digest = binary_metadata(base_eff) if (base_eff and base_eff.exists()) else ("unknown", "missing")
    cur_caps = probe_ns2_capabilities(ns_bin)
    base_caps = probe_ns2_capabilities(base_eff)

    def _audit_spec_list(specs_list: list[dict], target_suite: str) -> tuple[Counter, list[dict]]:
        b_digest = base_bin_digest if target_suite == "baseline" else cur_bin_digest
        c = Counter()
        probs = []
        seen_ids = set()
        for sp in specs_list:
            tid = sp["task_id"]
            if tid in seen_ids:
                c["duplicate_task_id"] += 1
                probs.append({"suite": target_suite, "task_id": tid, "issue": "DUPLICATE_TASK_ID"})
                continue
            seen_ids.add(tid)
            out_dir = Path(sp["out_dir"])
            mpath, vpath = out_dir / "metrics.json", out_dir / "calls.vcf"
            live_prov, prov_sum = compute_provenance_v2(sp, ref_fasta, b_digest, dcache, v1_dir, converter_bin)

            if not mpath.exists():
                c["missing_metrics"] += 1
                probs.append({"suite": target_suite, "task_id": tid, "issue": "MISSING_METRICS"})
                continue
            try:
                meta = json.loads(mpath.read_text())
            except json.JSONDecodeError:
                c["corrupt_metrics"] += 1
                probs.append({"suite": target_suite, "task_id": tid, "issue": "CORRUPT_METRICS"})
                continue
            if meta.get("status") == "EXPECTED_V1_FAILURE":
                ver_fail = verify_expected_v1_failure(
                    sp, meta, out_dir, ref_fasta, live_prov, prov_sum, default_threads=default_threads
                )
                if ver_fail["verified_for_reuse"]:
                    c["ok_expected_v1_failure"] += 1
                else:
                    c["mismatch_or_stale"] += 1
                    probs.append({
                        "suite": target_suite, "task_id": tid,
                        "issue": ver_fail["status"], "reasons": ver_fail["reasons"],
                    })
                continue

            vcheck = inspect_vcf_integrity(vpath)
            ver = verify_task_against_spec(
                sp,
                meta,
                vcheck,
                vpath,
                ref_fasta,
                b_digest,
                prov_sum,
                live_prov,
                default_threads=default_threads,
                dcache=dcache,
                v1_dir=v1_dir,
                converter_bin=converter_bin,
            )
            if not ver["verified_for_reuse"]:
                c["mismatch_or_stale"] += 1
                probs.append({"suite": target_suite, "task_id": tid, "issue": ver["status"], "reasons": ver["reasons"]})
                continue

            c[ver["status"].lower()] += 1
            if vcheck["n_records"] == 0:
                c["ok_empty_valid_vcf"] += 1
            else:
                c["ok_nonempty_vcf"] += 1
        return c, probs

    suite_caps = base_caps if suite == "baseline" else cur_caps
    s1, s2 = build_specs(work_dir, default_threads, suite=suite, ns2_caps=suite_caps, issue201_subdir=issue201_subdir)
    eval_specs = [*s1, *s2]
    if task_filter:
        rx_tf = re.compile(task_filter)
        eval_specs = [sp for sp in eval_specs if rx_tf.search(sp["task_id"])]
        if not eval_specs:
            raise RuntimeError(f"No tasks in suite {suite!r} matched task_filter={task_filter!r}")
    primary_counts, problems = _audit_spec_list(eval_specs, suite)

    cross_audits: dict[str, dict] = {}
    if check_cross_suite:
        for dep_suite, dep_ids in CROSS_SUITE_DEPS.get(suite, {}).items():
            # For baseline evaluation when issue201 has not been run yet, skip optional issue201 VAF-count enrichment cleanly unless present.
            if suite == "baseline" and dep_suite == "issue201" and not (work_dir / issue201_subdir).exists():
                cross_audits[dep_suite] = {"status": "optional_absent", "requested_tasks": sorted(dep_ids)}
                continue
            d_caps = base_caps if dep_suite == "baseline" else cur_caps
            ds1, ds2 = build_specs(work_dir, default_threads, suite=dep_suite, ns2_caps=d_caps, issue201_subdir=issue201_subdir)
            dep_specs = [sp for sp in [*ds1, *ds2] if sp["task_id"] in dep_ids]
            missing_spec_ids = sorted(dep_ids - {sp["task_id"] for sp in dep_specs})
            dc, dp = _audit_spec_list(dep_specs, dep_suite)
            for mid in missing_spec_ids:
                dp.append({"suite": dep_suite, "task_id": mid, "issue": "UNKNOWN_DEPENDENCY_SPEC"})
            cross_audits[dep_suite] = {
                "expected_tasks": len(dep_ids),
                "counts": dict(dc),
                "all_valid": len(dp) == 0,
                "problems": dp,
            }
            problems.extend(dp)

    derived_ok = derived_inputs_ready(work_dir, suite)
    if check_cross_suite and not derived_ok:
        problems.append({"suite": suite, "task_id": "<derived_truth_and_targets>", "issue": "MISSING_DERIVED_INPUTS"})

    dcache.save()
    audit = {
        "suite": suite,
        "expected_tasks": len(s1) + len(s2),
        "counts": dict(primary_counts),
        "derived_inputs_ready": derived_ok,
        "cross_suite_dependencies": cross_audits,
        "all_valid": len(problems) == 0,
        "problems": problems[:50],
    }
    if strict and problems:
        raise RuntimeError(f"Suite {suite!r} failed completeness/provenance audit ({len(problems)} problem(s)): {problems[:5]}")
    return audit


def sanitize_portable_metrics(m: dict, work_dir: Path | None = None) -> dict:
    """Strip host-specific cluster/home/temp paths from task metadata before writing tracked JSON summaries."""
    def _clean_str(s: str) -> str:
        if work_dir is not None:
            ws = str(work_dir)
            rs = str(work_dir.resolve())
            if ws and ws != "/":
                s = s.replace(ws, "<WORK_DIR>")
            if rs and rs != "/":
                s = s.replace(rs, "<WORK_DIR>")
        s = re.sub(r"/(?:scratch|usr/local/scratch)/[^/\s\"']+/needlestack_val", "<WORK_DIR>", s)
        s = re.sub(r"/(?:scratch|usr/local/scratch|tmp|var/folders)/[^\s\"']*?/tmp[A-Za-z0-9_]+", "<TMP_DIR>", s)
        s = re.sub(r"/(?:scratch|usr/local/scratch)/[^/\s\"']+/[^\s\"']+", "<SCRATCH_PATH>", s)
        s = re.sub(r"/data/references/[^\s\"']*/([^/\s\"']+)", r"<REF_DIR>/\1", s)
        s = re.sub(r"/data/[^\s\"']+", "<DATA_PATH>", s)
        s = re.sub(r"/(?:Users|home)/[^/\s\"']+", "<HOME>", s)
        return s

    def _walk(obj):
        if isinstance(obj, str):
            return _clean_str(obj)
        if isinstance(obj, list):
            return [_walk(x) for x in obj]
        if isinstance(obj, dict):
            return {k: _walk(v) for k, v in obj.items()}
        return obj

    return _walk(m)


def evaluate_baseline_suite(work_dir: Path, seqs: dict, out_dir: Path, audit: dict | None = None, issue201_subdir: str = "runs_issue201"):
    norm = work_dir / "public_data/normalized_truth"
    targets = work_dir / "targets"
    runs = work_dir / "runs"
    runs_201 = work_dir / issue201_subdir
    sampleb_gl = load_fixed_sampleb_germline(seqs)
    lbx_dil = load_seqc2_lbx_dilutions()

    tc_def_sm, tc_def_recs = parse_needlestack_vcf(runs_201 / "i201_truth_counts_c2a_c4_default/calls.vcf", seqs)
    tc_wgs_sm, tc_wgs_recs = parse_needlestack_vcf(runs_201 / "i201_truth_counts_c2b_wgs/calls.vcf", seqs)
    tc_def_set, tc_wgs_set = set(tc_def_sm), set(tc_wgs_sm)

    report = {
        "evaluation_note": "Corrected exact-allele, fixed-denominator, homopolymer-FP, and sample-verified VAF evaluation of archived historical baseline runs/.",
        "provenance_audit": audit,
        "runtime_and_memory": {}, "cohort1": {}, "cohort2a": {}, "cohort2b": {}, "cohort3": {}, "warnings": {},
    }
    for mfile in sorted(runs.glob("*/metrics.json")):
        m = json.loads(mfile.read_text())
        report["runtime_and_memory"][m["task_id"]] = sanitize_portable_metrics(m, work_dir)

    c1_hc_bed, c1_hc_bp = load_bed_intervals(targets / "final_c1_giab_hc_hg38.bed")
    giab_truth = load_giab_truth(norm / "giab_hg001_c1_norm.vcf.gz", c1_hc_bed, seqs)
    _, nygc_truth = load_nygc_truth(norm / "nygc_50donors_c1_norm.vcf.gz", c1_hc_bed, seqs)
    _, c1_q0_compat = parse_needlestack_vcf(runs / "c1_full_v2_compat_q0/calls.vcf", seqs)
    for arm in ["c1_full_v1_default", "c1_full_v1_matched", "c1_full_v2_compat", "c1_full_v2_legacy", "c1_full_v2_profile", "c1_full_v2_compat_extra", "c1_full_v2_profile_extra"]:
        sm_list, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
        if recs:
            report["cohort1"][arm] = {
                "giab_hg001": evaluate_giab_hg001(recs, giab_truth, c1_hc_bed, c1_hc_bp, seqs, "NA12878"),
                "nygc_50donors": evaluate_nygc_multisample(recs, sm_list, nygc_truth, c1_q0_compat),
            }

    c2a_hc_bed, c2a_hc_bp = load_bed_intervals(targets / "final_c2a_core2000_seqc2_hc_hg38.bed")
    c2a_som_truth = load_somatic_truth(norm / "seqc2_c2a_somatic_norm.vcf.gz", c2a_hc_bed, seqs)
    c2a_gl_truth = {k: v for k, v in load_somatic_truth(norm / "hcc1395bl_c2a_germline_norm.vcf.gz", c2a_hc_bed, seqs).items() if k not in c2a_som_truth}
    c2a_q0_sm, c2a_q0_compat = parse_needlestack_vcf(runs / "c2a_std_v2_compat_q0/calls.vcf", seqs)
    c2a_q0_set = set(c2a_q0_sm)
    for arm in ["c2a_std_v1_default", "c2a_std_v1_matched", "c2a_std_v2_compat", "c2a_std_v2_legacy", "c2a_std_v2_profile", "c2a_std_v2_compat_extra", "c2a_shared_v1_matched", "c2a_shared_v2_compat", "c2a_shared_v2_profile", "c2a_lownorm_v1_matched", "c2a_lownorm_v2_compat", "c2a_lownorm_v2_profile", "c2a_strictsb_v1_matched", "c2a_strictsb_v2_compat", "c2a_strictsb_v2_profile"]:
        _, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
        if recs:
            n_sm = "HCC1395BL_WES_N1_15x" if "lownorm" in arm else "HCC1395BL_WES_N1"
            report["cohort2a"][arm] = evaluate_somatic_paired(
                recs, "HCC1395_WES_T1", n_sm, c2a_som_truth, c2a_gl_truth, c2a_hc_bed, c2a_hc_bp, seqs,
                q0_records=c2a_q0_compat, q0_samples=c2a_q0_set,
                count_records=(tc_def_recs or None), count_samples=(tc_def_set or None), count_has_all_snvs=bool(tc_def_recs),
            )

    c2b_hc_bed, c2b_hc_bp = load_bed_intervals(targets / "final_c2b_seqc2_hc_hg38.bed")
    c2b_som_truth = load_somatic_truth(norm / "seqc2_c2b_somatic_norm.vcf.gz", c2b_hc_bed, seqs)
    pur_map = {"0pct": 0.0, "5pct": 0.05, "10pct": 0.10, "20pct": 0.20, "50pct": 0.50, "100pct": 1.0}
    for pur, pfrac in pur_map.items():
        q0_sm, q0_p = parse_needlestack_vcf(runs / f"c2b_{pur}_v2_compat_q0/calls.vcf", seqs)
        q0_set = set(q0_sm)
        for slv in ["v1_default", "v1_matched", "v2_compat", "v2_legacy", "v2_profile"]:
            arm = f"c2b_{pur}_{slv}"
            _, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
            if recs or (runs / arm / "metrics.json").exists():
                report["cohort2b"][arm] = evaluate_somatic_paired(
                    recs, f"HCC1395_SPP_{pur}", "HCC1395BL_WGS_N1", {} if pur == "0pct" else c2b_som_truth,
                    None, c2b_hc_bed, c2b_hc_bp, seqs,
                    q0_records=q0_p, q0_samples=q0_set,
                    count_records=(tc_wgs_recs if (tc_wgs_recs and pur != "0pct") else None),
                    count_samples=(tc_wgs_set if (tc_wgs_recs and pur != "0pct") else None),
                    count_has_all_snvs=bool(tc_wgs_recs), nominal_purity=pfrac,
                )

    c3_ctr_bed, _ = load_bed_intervals(targets / "final_c3_avenio_ctr_hg38.bed")
    c3_neg_bed, c3_neg_bp = load_bed_intervals(targets / "final_c3_avenio_known_neg_hg38.bed")
    c3_kp = load_somatic_truth(norm / "seqc2_c3_known_positives_norm.vcf.gz", c3_ctr_bed, seqs)
    for mix_tag, mix_sm in [("Ep", "SEQC2_SampleEp_lowVAF"), ("Df", "SEQC2_SampleDf_ultralowVAF")]:
        dinfo = lbx_dil[mix_sm]
        slv_list = ["v1_default", "v1_matched", "v2_compat", "v2_legacy", "v2_profile", "v2_compat_extra", "v2_profile_extra"]
        if mix_tag == "Df":
            slv_list += ["rehdr_v1_matched", "rehdr_v2_compat"]
        for slv in slv_list:
            arm = f"c3a_{mix_tag}_{slv}"
            sm_list, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
            if recs:
                report["cohort3"][arm] = evaluate_cfdna_lbx(recs, mix_sm, "SEQC2_SampleBf_0pct", [s for s in sm_list if s.startswith("LIBIO_")], c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, dinfo["nominal_dilution"], dinfo["empirical_dilution"])

    for label, arm, sm, tkeys, cbed, mode in [
        ("c1_giab_compat", "c1_full_v2_compat", "NA12878", set(giab_truth.keys()), c1_hc_bed, "germline"),
        ("c1_giab_profile", "c1_full_v2_profile", "NA12878", set(giab_truth.keys()), c1_hc_bed, "germline"),
        ("c2a_wes_compat", "c2a_std_v2_compat", "HCC1395_WES_T1", set(c2a_som_truth.keys()), c2a_hc_bed, "somatic"),
        ("c2a_wes_profile", "c2a_std_v2_profile", "HCC1395_WES_T1", set(c2a_som_truth.keys()), c2a_hc_bed, "somatic"),
        ("c2b_100pct_compat", "c2b_100pct_v2_compat", "HCC1395_SPP_100pct", set(c2b_som_truth.keys()), c2b_hc_bed, "somatic"),
        ("c2b_100pct_profile", "c2b_100pct_v2_profile", "HCC1395_SPP_100pct", set(c2b_som_truth.keys()), c2b_hc_bed, "somatic"),
        ("c3a_Ep_compat", "c3a_Ep_v2_compat", "SEQC2_SampleEp_lowVAF", set(c3_kp.keys()) - sampleb_gl, c3_ctr_bed, "cfdna_lowvaf"),
        ("c3a_Ep_profile", "c3a_Ep_v2_profile", "SEQC2_SampleEp_lowVAF", set(c3_kp.keys()) - sampleb_gl, c3_ctr_bed, "cfdna_lowvaf"),
    ]:
        _, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
        if recs:
            report["warnings"][label] = evaluate_warning_diagnostics(recs, sm, tkeys, cbed, mode)

    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "validation_summary.json").write_text(json.dumps(report, indent=2))
    export_summary_tsvs(report, out_dir)
    print(f"Wrote validation_summary.json and TSV tables to {out_dir}")


def evaluate_release_suite(work_dir: Path, seqs: dict, out_dir: Path, ns_bin: Path | None = None, audit: dict | None = None, issue201_subdir: str = "runs_issue201"):
    norm = work_dir / "public_data/normalized_truth"
    targets = work_dir / "targets"
    runs = work_dir / "runs_v2_0_0"
    runs_201 = work_dir / issue201_subdir
    sampleb_gl = load_fixed_sampleb_germline(seqs)
    lbx_dil = load_seqc2_lbx_dilutions()

    # Load sample-specific unbiased truth-locus counts when available (Finding C).
    tc_def_sm, tc_def_recs = parse_needlestack_vcf(runs_201 / "i201_truth_counts_c2a_c4_default/calls.vcf", seqs)
    tc_q25_sm, tc_q25_recs = parse_needlestack_vcf(runs_201 / "i201_truth_counts_c2a_c4_q25/calls.vcf", seqs)
    tc_nb_sm, tc_nb_recs = parse_needlestack_vcf(runs_201 / "i201_truth_counts_c2a_c4_nobaq/calls.vcf", seqs)
    tc_wgs_sm, tc_wgs_recs = parse_needlestack_vcf(runs_201 / "i201_truth_counts_c2b_wgs/calls.vcf", seqs)
    tc_by_mode = {
        "default": (set(tc_def_sm), tc_def_recs),
        "legacy": (set(tc_def_sm), tc_def_recs),
        "q25": (set(tc_q25_sm), tc_q25_recs),
        "nobaq": (set(tc_nb_sm), tc_nb_recs),
    }
    tc_wgs_set = set(tc_wgs_sm)

    rt = {}
    for mfile in sorted(runs.glob("*/metrics.json")):
        m = json.loads(mfile.read_text())
        if "provenance_key" in m:
            rt[m["task_id"]] = sanitize_portable_metrics(m, work_dir)

    # 1. Cohort 1
    c1_hc_bed, c1_hc_bp = load_bed_intervals(targets / "final_c1_giab_hc_hg38.bed")
    c1_core_bed, c1_core_bp = load_bed_intervals(targets / "final_c1_core2000_giab_hc_hg38.bed")
    giab_full = load_giab_truth(norm / "giab_hg001_c1_norm.vcf.gz", c1_hc_bed, seqs)
    giab_core = load_giab_truth(norm / "giab_hg001_c1_norm.vcf.gz", c1_core_bed, seqs)
    _, nygc_full = load_nygc_truth(norm / "nygc_50donors_c1_norm.vcf.gz", c1_hc_bed, seqs)
    _, nygc_core = load_nygc_truth(norm / "nygc_50donors_c1_norm.vcf.gz", c1_core_bed, seqs)

    _, c1_q0 = parse_needlestack_vcf(runs / "c1_full_v200_q0/calls.vcf", seqs)
    if not c1_q0 and (work_dir / "runs/c1_full_v2_compat_q0/calls.vcf").exists():
        _, c1_q0 = parse_needlestack_vcf(work_dir / "runs/c1_full_v2_compat_q0/calls.vcf", seqs)

    c1_res = {
        "bit_identity_core2000_t1_vs_t32": _check_bit_identical(
            runs / "c1_core_n50_v200_t1/calls.vcf", runs / "c1_core_n50_v200_t32/calls.vcf"
        )
    }
    sm_full, recs_full = parse_needlestack_vcf(runs / "c1_full_v200/calls.vcf", seqs)
    if recs_full:
        c1_res["c1_full_v200"] = {
            "giab_hg001": evaluate_giab_hg001(recs_full, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878"),
            "nygc_50donors": evaluate_nygc_multisample(recs_full, sm_full, nygc_full, c1_q0),
        }
        _, recs_lgt = parse_needlestack_vcf(runs / "c1_full_v200_legacy_gt/calls.vcf", seqs)
        if recs_lgt:
            c1_res["c1_full_v200_legacy_gt"] = {
                "giab_hg001": evaluate_giab_hg001(recs_lgt, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878"),
                "nygc_50donors": evaluate_nygc_multisample(recs_lgt, sm_full, nygc_full, c1_q0),
            }
            c1_res["dosage_llr_vs_legacy_gt_same_carriers"] = compare_dosage_same_carriers(
                recs_full, recs_lgt, sm_full, nygc_full
            )
        del recs_lgt
    del recs_full, c1_q0, giab_full, nygc_full
    gc.collect()

    for tid in ["c1_core_n50_v200_t32", "c1_core_n50_v200_legacy", "c1_core_n15_v200", "c1_core_n15_v200_noextra", "c1_core_n30_v200"]:
        sm_list, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
        if recs:
            c1_res[tid] = {
                "giab_hg001": evaluate_giab_hg001(recs, giab_core, c1_core_bed, c1_core_bp, seqs, "NA12878"),
                "nygc_donors": evaluate_nygc_multisample(recs, sm_list, nygc_core),
            }
        del recs
    del giab_core, nygc_core
    gc.collect()

    # 2. Cohort 2A (unpaired controls vs artificial-pairs diagnostic; sample-verified observed VAF + expected TVAF)
    c2a_hc_bed, c2a_hc_bp = load_bed_intervals(targets / "final_c2a_core2000_seqc2_hc_hg38.bed")
    c2a_som = load_somatic_truth(norm / "seqc2_c2a_somatic_norm.vcf.gz", c2a_hc_bed, seqs)
    c2a_gl = {k: v for k, v in load_somatic_truth(norm / "hcc1395bl_c2a_germline_norm.vcf.gz", c2a_hc_bed, seqs).items() if k not in c2a_som}
    c2a_q0_sm, c2a_q0 = parse_needlestack_vcf(runs / "c2a_std_v200_q0/calls.vcf", seqs)
    c2a_q0_set = set(c2a_q0_sm)
    c2a_shared_q0_sm, c2a_shared_q0 = parse_needlestack_vcf(runs_201 / "i201_c2a_shared_v200_q0/calls.vcf", seqs)
    c2a_shared_q0_set = set(c2a_shared_q0_sm)
    def_set, def_recs = tc_by_mode["default"]
    c2a_res = {}
    for tid in ["c2a_std_v200", "c2a_std_v200_legacy", "c2a_std_v200_artpairs", "c2a_shared_v200", "c2a_lownorm_v200"]:
        _, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
        if recs:
            n_sm = "HCC1395BL_WES_N1_15x" if "lownorm" in tid else "HCC1395BL_WES_N1"
            c2a_res[tid] = evaluate_somatic_paired(
                recs, "HCC1395_WES_T1", n_sm, c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs,
                q0_records=c2a_q0, q0_samples=c2a_q0_set,
                count_records=(def_recs or None), count_samples=(def_set or None), count_has_all_snvs=bool(def_recs),
                nominal_purity=1.0,
            )
            if tid == "c2a_shared_v200":
                c2a_res["c2a_shared_v200_T2"] = evaluate_somatic_paired(
                    recs, "HCC1395_WES_T2", "HCC1395BL_WES_N1", c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs,
                    q0_records=(c2a_shared_q0 or c2a_q0), q0_samples=(c2a_shared_q0_set or c2a_q0_set),
                    count_records=(def_recs or None), count_samples=(def_set or None), count_has_all_snvs=bool(def_recs),
                    nominal_purity=1.0,
                )

    # 3. Cohort 2B (unpaired controls; germline truth unavailable for WGS tiles -> reported as None)
    c2b_hc_bed, c2b_hc_bp = load_bed_intervals(targets / "final_c2b_seqc2_hc_hg38.bed")
    c2b_som = load_somatic_truth(norm / "seqc2_c2b_somatic_norm.vcf.gz", c2b_hc_bed, seqs)
    c2b_res, c2b_kkt = {}, {}
    pur_map = {"0pct": 0.0, "5pct": 0.05, "10pct": 0.10, "20pct": 0.20, "50pct": 0.50, "100pct": 1.0}
    for pur, pfrac in pur_map.items():
        q0_sm, q0_p = parse_needlestack_vcf(runs / f"c2b_{pur}_v200_dp20_q0/calls.vcf", seqs)
        q0_set = set(q0_sm)
        for sfx in ["dp20", "dp30", "legacy"]:
            tid = f"c2b_{pur}_v200_{sfx}"
            _, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
            if recs or (runs / tid / "metrics.json").exists():
                c2b_res[tid] = evaluate_somatic_paired(
                    recs, f"HCC1395_SPP_{pur}", "HCC1395BL_WGS_N1",
                    {} if pur == "0pct" else c2b_som, None, c2b_hc_bed, c2b_hc_bp, seqs,
                    q0_records=q0_p, q0_samples=q0_set,
                    count_records=(tc_wgs_recs if (tc_wgs_recs and pur != "0pct") else None),
                    count_samples=(tc_wgs_set if (tc_wgs_recs and pur != "0pct") else None),
                    count_has_all_snvs=bool(tc_wgs_recs), nominal_purity=pfrac,
                )
                if pur == "100pct":
                    c2b_kkt[tid] = cfdna_dispersion_stats(recs)
            del recs
        del q0_p
        gc.collect()

    # 4. Cohorts 3A, 3B, and N=15..78 scaling
    c3_ctr_bed, _ = load_bed_intervals(targets / "final_c3_avenio_ctr_hg38.bed")
    c3_neg_bed, c3_neg_bp = load_bed_intervals(targets / "final_c3_avenio_known_neg_hg38.bed")
    c3_kp = load_somatic_truth(norm / "seqc2_c3_known_positives_norm.vcf.gz", c3_ctr_bed, seqs)
    c3_res = {}
    for mix_tag, mix_sm in [("Ep", "SEQC2_SampleEp_lowVAF"), ("Df", "SEQC2_SampleDf_ultralowVAF")]:
        dinfo = lbx_dil[mix_sm]
        for sfx in ["q13", "q25", "legacy"]:
            tid = f"c3a_{mix_tag}_v200_{sfx}"
            sm_list, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
            if recs:
                ev = evaluate_cfdna_lbx(recs, mix_sm, "SEQC2_SampleBf_0pct", [s for s in sm_list if s.startswith("LIBIO_")], c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, dinfo["nominal_dilution"], dinfo["empirical_dilution"])
                ev["dispersion"] = cfdna_dispersion_stats(recs)
                c3_res[tid] = ev
        for n_tag in ["n15", "n25", "n55", "n78"]:
            for q_tag in (["q13", "q25"] if n_tag == "n78" else ["q25"]):
                tid = f"c3_{n_tag}_{mix_tag}_v200_{q_tag}"
                sm_list, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
                if recs:
                    ev = evaluate_cfdna_lbx(recs, mix_sm, "SEQC2_SampleBf_0pct", [s for s in sm_list if s.startswith("LIBIO_")], c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, dinfo["nominal_dilution"], dinfo["empirical_dilution"])
                    ev["dispersion"] = cfdna_dispersion_stats(recs)
                    c3_res[tid] = ev

    c3_res["c3b_raw_d0_vs_d50000"] = _check_bit_identical(
        runs / "c3b_raw_d0_v200/calls.vcf", runs / "c3b_raw_d50000_v200/calls.vcf"
    )

    ann_scaling = {}
    q0_n78 = runs / "c3_n78_Ep_v200_q25_q0/calls.vcf"
    if ns_bin and ns_bin.exists() and q0_n78.exists():
        sm78, _ = parse_needlestack_vcf(q0_n78, seqs)
        libio_76 = [s for s in sm78 if s.startswith("LIBIO_")]
        kp_non_bf = {k: v for k, v in c3_kp.items() if k not in sampleb_gl}
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            for n_tot in (15, 25, 38, 55, 78):
                bg_sub = libio_76[: n_tot - 2]
                keep = [*bg_sub, "SEQC2_SampleBf_0pct", "SEQC2_SampleEp_lowVAF"]
                cnt_vcf = td / f"cnt_{n_tot}.vcf"
                _subset_q0_for_annotate(q0_n78, keep, cnt_vcf)
                for tag, flags, qthr, sb_lim in [
                    ("v200_none_q65", [], 65.0, (4.0, 10.0)),
                    ("legacy_bh_q50", ["--legacy-model"], 50.0, (100.0, 100.0)),
                ]:
                    out_v = td / f"ann_{n_tot}_{tag}.vcf"
                    subprocess.run([str(ns_bin), "annotate", "-t", "4", *flags, "-o", str(out_v), str(cnt_vcf)], check=True, capture_output=True)
                    _, arecs = parse_needlestack_vcf(out_v, seqs)

                    def pass_ann(cell, vt):
                        lim = sb_lim[0] if vt == "SNV" else sb_lim[1]
                        return cell["dp"] > 0 and cell["qval"] >= qthr and (cell["sor"] <= lim or cell["sor"] < 0)

                    tp = sum(1 for k in kp_non_bf if (r := arecs.get(k)) and not r["inv_ref"] and pass_ann(r["samples"]["SEQC2_SampleEp_lowVAF"], vtype(k[2], k[3])))
                    bf_fp = sum(1 for k, r in arecs.items() if not r["inv_ref"] and k not in c3_kp and k not in sampleb_gl and in_bed(k[0], k[1], len(k[2]), c3_neg_bed) and pass_ann(r["samples"]["SEQC2_SampleBf_0pct"], vtype(k[2], k[3])) and r["samples"]["SEQC2_SampleBf_0pct"]["af"] < 0.35)
                    bg_calls = sum(1 for k, r in arecs.items() if not r["inv_ref"] for sm in bg_sub if pass_ann(r["samples"][sm], vtype(k[2], k[3])) and r["samples"][sm]["af"] < 0.10)
                    ann_scaling[f"N{n_tot}_{tag}"] = {
                        "tp": tp, "truth": len(kp_non_bf), "recall": round(tp / len(kp_non_bf), 5),
                        "bf_fp": bf_fp, "bg_lowvaf_per_donor": round(bg_calls / len(bg_sub), 3),
                    }

    # 5. Cohort 3C (Expanded: matched N=78 UMI-background vs PosDeduped-background, single-spike 125-BAM runs, and 126-BAM scaling run)
    umi_bg_note = (
        "Clinical background donors are UMI-deduplicated (Deduped), whereas SEQC2 SampleBf, SampleEp, and SampleDf "
        "retain position-deduplicated inputs (PosDeduped); SampleBf false-positive counts reflect both SIG=0.001 floor "
        "collapse on clean UMI backgrounds and this background-vs-control deduplication difference."
    )
    c3c_umi_vs_pos = {}
    for tid, mix_sm in [
        ("c3_n78_Ep_v200_q13", "SEQC2_SampleEp_lowVAF"),
        ("c3_n78_Ep_v200_q25", "SEQC2_SampleEp_lowVAF"),
        ("c3c_n78_dedup_Ep_v200_q13", "SEQC2_SampleEp_lowVAF"),
        ("c3c_n78_dedup_Ep_v200_q25", "SEQC2_SampleEp_lowVAF"),
        ("c3_n78_Df_v200_q13", "SEQC2_SampleDf_ultralowVAF"),
        ("c3_n78_Df_v200_q25", "SEQC2_SampleDf_ultralowVAF"),
        ("c3c_n78_dedup_Df_v200_q13", "SEQC2_SampleDf_ultralowVAF"),
        ("c3c_n78_dedup_Df_v200_q25", "SEQC2_SampleDf_ultralowVAF"),
    ]:
        sm_list, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
        if recs:
            dinfo = lbx_dil[mix_sm]
            bg_list = [s for s in sm_list if s.startswith("LIBIO_")]
            ev = evaluate_cfdna_lbx(recs, mix_sm, "SEQC2_SampleBf_0pct", bg_list, c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, dinfo["nominal_dilution"], dinfo["empirical_dilution"])
            is_dedup_bg = "_dedup_" in tid
            ev["experiment_composition"] = {
                "n_total_bams": len(sm_list),
                "n_clinical_backgrounds": len(bg_list),
                "clinical_background_processing": "UMI_Deduped" if is_dedup_bg else "PosDeduped",
                "seqc2_control_and_spike_processing": "PosDeduped",
                "interpretation_note": umi_bg_note if is_dedup_bg else "Matched position-deduplicated backgrounds and SEQC2 controls.",
            }
            ev["dispersion"] = cfdna_dispersion_stats(recs)
            ev["runtime"] = rt.get(tid)
            c3c_umi_vs_pos[tid] = ev

    c3c_n124_single = {}
    for tid, mix_sm in [
        ("c3c_n124_Ep_v200_q13", "SEQC2_SampleEp_lowVAF"),
        ("c3c_n124_Ep_v200_q25", "SEQC2_SampleEp_lowVAF"),
        ("c3c_n124_Df_v200_q13", "SEQC2_SampleDf_ultralowVAF"),
        ("c3c_n124_Df_v200_q25", "SEQC2_SampleDf_ultralowVAF"),
    ]:
        sm_list, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
        if recs:
            dinfo = lbx_dil[mix_sm]
            libio_bg = [s for s in sm_list if s.startswith("LIBIO_")]
            p110902_bg = [s for s in sm_list if s.startswith("PRJEB110902_")]
            ev = evaluate_cfdna_lbx(recs, mix_sm, "SEQC2_SampleBf_0pct", libio_bg + p110902_bg, c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, dinfo["nominal_dilution"], dinfo["empirical_dilution"])
            c_libio = sum(1 for r in recs.values() if not r["inv_ref"] for s in libio_bg if (c := r["samples"].get(s)) and c["tested_pos"] and c["alt_dosage"] in (1, 2) and c["af"] < 0.10)
            c_110902 = sum(1 for r in recs.values() if not r["inv_ref"] for s in p110902_bg if (c := r["samples"].get(s)) and c["tested_pos"] and c["alt_dosage"] in (1, 2) and c["af"] < 0.10)
            ev["experiment_composition"] = {
                "n_total_bams": len(sm_list),
                "n_clinical_backgrounds": len(libio_bg) + len(p110902_bg),
                "n_neg_controls": 1,
                "n_spike_samples": 1,
                "clinical_background_processing": "UMI_Deduped (76 PRJEB45628 + 47 PRJEB110902 = 123 donors)",
                "seqc2_control_and_spike_processing": "PosDeduped (SampleBf + 1 spike = 2 samples; 125 BAMs total)",
                "interpretation_note": umi_bg_note,
            }
            ev["prjeb45628_76_bg_lowvaf_per_donor"] = round(c_libio / len(libio_bg), 3) if libio_bg else None
            ev["prjeb110902_47_bg_lowvaf_per_donor"] = round(c_110902 / len(p110902_bg), 3) if p110902_bg else None
            ev["dispersion"] = cfdna_dispersion_stats(recs)
            ev["runtime"] = rt.get(tid)
            c3c_n124_single[tid] = ev

    c3c_n125_scaling = {}
    for tid in ["c3c_n125_v200_q13", "c3c_n125_v200_q25"]:
        sm_list, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
        if recs:
            libio_bg = [s for s in sm_list if s.startswith("LIBIO_")]
            p110902_bg = [s for s in sm_list if s.startswith("PRJEB110902_")]
            c_libio = sum(1 for r in recs.values() if not r["inv_ref"] for s in libio_bg if (c := r["samples"].get(s)) and c["tested_pos"] and c["alt_dosage"] in (1, 2) and c["af"] < 0.10)
            c_110902 = sum(1 for r in recs.values() if not r["inv_ref"] for s in p110902_bg if (c := r["samples"].get(s)) and c["tested_pos"] and c["alt_dosage"] in (1, 2) and c["af"] < 0.10)
            c3c_n125_scaling[tid] = {
                "note": "126-BAM combined scaling exercise (123 clinical UMI backgrounds + SampleBf + SampleEp + SampleDf; shared spike-ins appear as doubletons; use single-spike 125-BAM runs for singleton sensitivity).",
                "experiment_composition": {
                    "n_total_bams": len(sm_list),
                    "n_clinical_backgrounds": len(libio_bg) + len(p110902_bg),
                    "n_neg_controls": 1,
                    "n_spike_samples": 2,
                },
                "prjeb45628_76_bg_lowvaf_per_donor": round(c_libio / len(libio_bg), 3) if libio_bg else None,
                "prjeb110902_47_bg_lowvaf_per_donor": round(c_110902 / len(p110902_bg), 3) if p110902_bg else None,
                "dispersion": cfdna_dispersion_stats(recs),
                "runtime": rt.get(tid),
            }

    # 6. Cohort 4 (FFPE WES: sample-specific unbiased counts per counting mode + SEQC2 TVAF expected VAF)
    c4_res = {}
    for tp in ["1h", "2h", "6h", "24h"]:
        for mode in ["default", "q25", "nobaq", "legacy"]:
            tid = f"c4_{tp}_v200_{mode}"
            _, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
            if recs:
                m_set, m_recs = tc_by_mode[mode]
                ev = evaluate_somatic_paired(
                    recs, f"HCC1395_FFPE_{tp}_T", f"HCC1395BL_FFPE_{tp}_N",
                    c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs,
                    q0_records=c2a_q0, q0_samples=c2a_q0_set,
                    count_records=(m_recs or None), count_samples=(m_set or None), count_has_all_snvs=bool(m_recs),
                    nominal_purity=1.0,
                )
                ev["runtime"] = rt.get(tid)
                c4_res[tid] = ev
    for mode in ["default", "legacy"]:
        tid = f"c4_24h_frozenN_v200_{mode}"
        _, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
        if recs:
            m_set, m_recs = tc_by_mode[mode]
            ev = evaluate_somatic_paired(
                recs, "HCC1395_FFPE_24h_T", "HCC1395BL_WES_N1",
                c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs,
                q0_records=c2a_q0, q0_samples=c2a_q0_set,
                count_records=(m_recs or None), count_samples=(m_set or None), count_has_all_snvs=bool(m_recs),
                nominal_purity=1.0,
            )
            ev["runtime"] = rt.get(tid)
            c4_res[tid] = ev
    for tid in ["c2a_std_v200", "c2a_std_v200_legacy"]:
        _, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
        if recs:
            c4_res[f"ref_frozen_{tid}"] = evaluate_somatic_paired(
                recs, "HCC1395_WES_T1", "HCC1395BL_WES_N1",
                c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs,
                q0_records=c2a_q0, q0_samples=c2a_q0_set,
                count_records=(def_recs or None), count_samples=(def_set or None), count_has_all_snvs=bool(def_recs),
                nominal_purity=1.0,
            )

    v2_summary = {
        "provenance_audit": audit,
        "runtime_and_memory": rt,
        "cohort1": c1_res,
        "cohort2a": c2a_res,
        "cohort2b": c2b_res,
        "cohort2b_kkt_dispersion": c2b_kkt,
        "cohort3": c3_res,
        "cohort3_annotate_scaling": ann_scaling,
    }
    expanded_summary = {
        "cohort3c_umi_vs_posdedup_n78": c3c_umi_vs_pos,
        "cohort3c_n124_single_spike": c3c_n124_single,
        "cohort3c_n125_scaling": c3c_n125_scaling,
        "cohort4_ffpe_wes": c4_res,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "v2_0_0_validation_summary.json").write_text(json.dumps(v2_summary, indent=2))
    (out_dir / "expanded_cohort_results.json").write_text(json.dumps(expanded_summary, indent=2))
    print(f"Wrote v2_0_0_validation_summary.json and expanded_cohort_results.json to {out_dir}")


def self_test():
    # Verify host/cluster path sanitization on task metrics.
    cleaned = sanitize_portable_metrics(
        {
            "command": [
                "/scratch/alice/needlestack_val/toolchain/needlestack-v2.0.0",
                "-f", "/data/references/Homo_sapiens/GRCh38/Homo_sapiens_assembly38.fasta",
                "-L", "/scratch/alice/needlestack_val/targets/final_exome_core2000_hg38.bed",
                "-b", "/scratch/alice/job_1001/tmp0e8ocp7o/bams.list",
                "-o", "/Users/alice/tmp/out.vcf",
            ]
        },
        Path("/scratch/alice/needlestack_val"),
    )
    cleaned_json = json.dumps(cleaned)
    assert "alice" not in cleaned_json and "/scratch/" not in cleaned_json and "/Users/" not in cleaned_json, cleaned_json
    assert "<WORK_DIR>/targets/final_exome_core2000_hg38.bed" in cleaned_json

    seqs = {"chr1": "AAACGTAAAAACGT"}
    # M7a: pos == 1 deletion normalization must never yield empty ALT.
    assert normalize_allele("chr1", 1, "AA", "A", seqs) == ("chr1", 1, "AA", "A")
    assert normalize_allele("chr1", 1, "AAA", "AA", seqs) == ("chr1", 1, "AA", "A")
    assert normalize_allele("chr1", 8, "AA", "A", seqs) == ("chr1", 6, "TA", "T")

    # M7b: full reference span must lie inside callable BED interval.
    bed = {"chr1": [(10, 20)]}
    assert in_bed("chr1", 19, 2, bed) and not in_bed("chr1", 20, 2, bed)

    # M9a: zero-denominator Wilson CI returns None rather than (0.0, 0.0, 0.0).
    assert wilson_ci(0, 0) == (None, None, None)
    p, lo, hi = wilson_ci(95, 100)
    assert 0.88 < lo < p == 0.95 < hi < 0.98

    # M7c: exact normalized allele matching on all three reviewer counterexamples.
    som_truth = {("chr1", 12, "ACG", "A"): {}}
    gl_truth = {("chr1", 14, "T", "C"): {}, ("chr1", 16, "A", "G"): {}}
    hc_bed, hc_bp = {"chr1": [(0, 100)]}, 100

    def mk_cell(st="SOMATIC", pos_flag=True, af=0.25):
        return {"gt": "0/1", "ft": "PASS", "alt_dosage": 1, "tested_pos": pos_flag, "qval": 90.0, "q_lo": 90.0, "q_hi": 90.0, "dp": 100, "ro": 75, "ao": 25, "af": af, "sor": 0.5, "qmin": 120.0, "status": st, "sb": "38,37,12,13"}

    def mk_rec(key):
        return {"raw_pos": key[1], "raw_ref": key[2], "raw_alt": key[3], "qual": 90.0, "filter": "PASS", "info": {}, "warns": set(), "inv_ref": False, "sig": 0.01, "err": 1e-4, "samples": {"T": mk_cell(), "N": mk_cell(st=".", pos_flag=False, af=0.0)}}

    # Case 1: different deletion 2 bp away -> 0% recall, 0% precision, 1 nearby diagnostic pair.
    r1 = evaluate_somatic_paired({("chr1", 14, "GTA", "G"): mk_rec(("chr1", 14, "GTA", "G"))}, "T", "N", som_truth, gl_truth, hc_bed, hc_bp, seqs)
    assert r1["ALL"]["tp_somatic"] == 0 and r1["ALL"]["fp_somatic"] == 1 and r1["ALL"]["recall"] == 0.0 and r1["ALL"]["precision"] == 0.0
    assert r1["ALL"]["nearby_unmatched_indel_pairs_5bp"] == 1

    # Case 2: two different nearby deletions -> valid CI, no crash, 0 TP, 2 FP, 1 1-to-1 nearby pair.
    r2 = evaluate_somatic_paired({
        ("chr1", 13, "CGT", "C"): mk_rec(("chr1", 13, "CGT", "C")),
        ("chr1", 15, "TAA", "T"): mk_rec(("chr1", 15, "TAA", "T")),
    }, "T", "N", som_truth, gl_truth, hc_bed, hc_bp, seqs)
    assert r2["ALL"]["tp_somatic"] == 0 and r2["ALL"]["fp_somatic"] == 2 and r2["ALL"]["nearby_unmatched_indel_pairs_5bp"] == 1
    assert r2["ALL"]["precision_95"][0] == 0.0 and 0.0 < r2["ALL"]["precision_95"][1] <= 1.0

    # Case 3: nearby SNV alone -> 0 TP in both overall and vaf_strata, plus fixed germline denominator (2) and None when absent.
    q0_stub = {("chr1", 12, "ACG", "A"): {"samples": {"T": mk_cell(af=0.18), "N": mk_cell(st=".", pos_flag=False, af=0.0)}}}
    r3 = evaluate_somatic_paired(
        {("chr1", 13, "C", "T"): mk_rec(("chr1", 13, "C", "T"))},
        "T", "N", som_truth, gl_truth, hc_bed, hc_bp, seqs, q0_records=q0_stub,
    )
    assert r3["ALL"]["tp_somatic"] == 0 and sum(v["tp"] for v in r3["vaf_strata"].values()) == 0
    assert sum(r3["status_on_germline_truth"].values()) == 2 and r3["ALL"]["germline_truth_total"] == 2
    r3_nogl = evaluate_somatic_paired({}, "T", "N", som_truth, None, hc_bed, hc_bp, seqs)
    assert r3_nogl["ALL"]["germline_leaked_as_somatic"] is None and r3_nogl["status_on_germline_truth"] is None
    assert r3_nogl["observed_vaf_strata"] is None

    # Finding C regression test: passing a T1-only QVAL=0 dataset when evaluating T2 or FFPE must NEVER
    # classify T2/FFPE true positives as unobserved (observed_vaf_strata must be None while expected_truth_vaf_strata works).
    som_truth_tvaf = {("chr1", 12, "ACG", "A"): {"TVAF": "0.24"}}
    t2_rec = {
        "raw_pos": 12, "raw_ref": "ACG", "raw_alt": "A", "qual": 90.0, "filter": "PASS",
        "info": {}, "warns": set(), "inv_ref": False, "sig": 0.01, "err": 1e-4,
        "samples": {"T2_FFPE": mk_cell(st="SOMATIC", pos_flag=True, af=0.22), "N": mk_cell(st=".", pos_flag=False, af=0.0)},
    }
    r_missing_q0 = evaluate_somatic_paired(
        {("chr1", 12, "ACG", "A"): t2_rec},
        "T2_FFPE", "N", som_truth_tvaf, None, hc_bed, hc_bp, seqs, q0_records=q0_stub,
    )
    assert r_missing_q0["ALL"]["tp_somatic"] == 1
    assert r_missing_q0["observed_vaf_strata"] is None
    assert r_missing_q0["expected_truth_vaf_strata"]["vaf_ge15pct"] == {"truth": 1, "tp": 1, "recall": 1.0}
    r_with_counts = evaluate_somatic_paired(
        {("chr1", 12, "ACG", "A"): t2_rec},
        "T2_FFPE", "N", som_truth_tvaf, None, hc_bed, hc_bp, seqs,
        count_records={("chr1", 12, "ACG", "A"): t2_rec}, count_samples={"T2_FFPE", "N"}, count_has_all_snvs=True,
    )
    assert r_with_counts["observed_vaf_strata"]["vaf_ge15pct"] == {"truth": 1, "tp": 1, "recall": 1.0}

    # Finding D regression test (reviewer counterexample on all-A reference):
    # Truth AA>A, Calls AA>A and AAA>A -> homopolymer_INDEL precision MUST be 50% (0.5), never 100%.
    seqs_all_a = {"chr1": "A" * 40}
    hp_truth = {("chr1", 10, "AA", "A"): {"TVAF": "0.30"}}
    hp_calls = {
        ("chr1", 10, "AA", "A"): mk_rec(("chr1", 10, "AA", "A")),
        ("chr1", 10, "AAA", "A"): mk_rec(("chr1", 10, "AAA", "A")),
    }
    r_hp = evaluate_somatic_paired(hp_calls, "T", "N", hp_truth, None, hc_bed, hc_bp, seqs_all_a)
    assert r_hp["homopolymer_INDEL"]["tp_somatic"] == 1 and r_hp["homopolymer_INDEL"]["fp_somatic"] == 1
    assert r_hp["homopolymer_INDEL"]["precision"] == 0.5, r_hp["homopolymer_INDEL"]
    g_hp = evaluate_giab_hg001(
        {k: {**v, "samples": {"NA12878": mk_cell(st=".")}} for k, v in hp_calls.items()},
        {("chr1", 10, "AA", "A"): 1}, hc_bed, hc_bp, seqs_all_a, "NA12878",
    )
    assert g_hp["homopolymer_INDEL"]["tp"] == 1 and g_hp["homopolymer_INDEL"]["fp"] == 1 and g_hp["homopolymer_INDEL"]["precision"] == 0.5

    # M8: verify SampleEp (0.04) < SampleDf (0.20) dilution order and 29 fixed SampleB germline alleles.
    dils = load_seqc2_lbx_dilutions()
    assert dils["SEQC2_SampleEp_lowVAF"]["nominal_dilution"] == 0.04
    assert dils["SEQC2_SampleDf_ultralowVAF"]["nominal_dilution"] == 0.20
    assert len(load_fixed_sampleb_germline({})) == 29

    # Finding 3.C unit check: paired 100-kb locus-cluster dosage bootstrap exports deterministic rate & count CIs
    # across >=50 independent clusters, is invariant to truth-dict insertion order, and excludes single-region MHC chr6.
    dos_llr, dos_leg, dos_truth = {}, {}, {}
    for cl_i in range(60):
        pos = cl_i * 100000 + 500
        k_snv = ("chr1", pos, "A", "G")
        # In first 18 clusters, legacy_75pct makes a het_called_hom error at DP=12 while binomial LLR gets exact 0/1.
        leg_dos = 2 if cl_i < 18 else 1
        dos_llr[k_snv] = {
            "inv_ref": False, "filter": "PASS", "err": 1e-3,
            "samples": {"S0": {"dp": 12, "ro": 3, "ao": 9, "af": 0.75, "tested_pos": True, "alt_dosage": 1}},
        }
        dos_leg[k_snv] = {
            "inv_ref": False, "filter": "PASS", "err": 1e-3,
            "samples": {"S0": {"dp": 12, "ro": 3, "ao": 9, "af": 0.75, "tested_pos": True, "alt_dosage": leg_dos}},
        }
        dos_truth[k_snv] = {"dosages": {"S0": 1}}
    k_mhc = ("chr6", 30000000, "C", "T")
    dos_llr[k_mhc] = {"inv_ref": False, "filter": "PASS", "err": 1e-3, "samples": {"S0": {"dp": 40, "ro": 20, "ao": 20, "af": 0.5, "tested_pos": True, "alt_dosage": 1}}}
    dos_leg[k_mhc] = {"inv_ref": False, "filter": "PASS", "err": 1e-3, "samples": {"S0": {"dp": 40, "ro": 20, "ao": 20, "af": 0.5, "tested_pos": True, "alt_dosage": 1}}}
    dos_truth[k_mhc] = {"dosages": {"S0": 1}}

    df_fwd = compare_dosage_same_carriers(dos_llr, dos_leg, ["S0"], dos_truth)
    df_rev = compare_dosage_same_carriers(dos_llr, dos_leg, ["S0"], dict(reversed(list(dos_truth.items()))))
    assert df_fwd["ALL"]["paired_cluster_bootstrap_95"] == df_rev["ALL"]["paired_cluster_bootstrap_95"]
    b_all = df_fwd["ALL"]["paired_cluster_bootstrap_95"]
    assert b_all["supported"] is True and b_all["n_locus_clusters_100kb"] == 61
    assert b_all["error_count_diff_at_observed_n"]["point"] == -18
    assert b_all["error_count_diff_at_observed_n"]["ci_95"][1] < 0
    assert df_fwd["dp_ge20_SNV_MHC_chr6"]["paired_cluster_bootstrap_95"]["supported"] is False

    # Fresh miniature end-to-end test: stage targets -> run --stage 1 (auto prepare_derived_inputs + 553c3f3 mock check)
    # -> validate_suite_completeness (legitimate 0-record VCF vs missing/stale VCF) -> evaluate.
    _mini_end_to_end_self_test()
    print("evaluate.py self-test OK")


def _mini_end_to_end_self_test():
    import shutil
    from run import inspect_vcf_integrity, run_single_task

    ns_bin = HERE.parents[1] / "build/needlestack"
    sam_bin = shutil.which("samtools")
    bcf_bin = shutil.which("bcftools")
    bed_bin = shutil.which("bedtools")
    if not (ns_bin.exists() and sam_bin and bcf_bin and bed_bin):
        return

    with tempfile.TemporaryDirectory(prefix="ns e2e mini ") as folder:
        root = Path(folder)
        seq = "ACGT" * 200
        ref = root / "ref.fa"
        ref.write_text(f">chr17\n{seq}\n")
        subprocess.run([sam_bin, "faidx", str(ref)], check=True)

        # Build miniature staged workspace (targets + truth VCFs + c1/c2a BAMs) WITHOUT running `--stage prep`,
        # then verify `run.py --stage 1` auto-runs `prepare_derived_inputs()`!
        targets = root / "targets"
        truth = root / "public_data/truth"
        (truth / "giab_hg001").mkdir(parents=True)
        (truth / "seqc2_hcc1395").mkdir(parents=True)
        (truth / "seqc2_lbx").mkdir(parents=True)
        (root / "public_data/nygc_30x_panel").mkdir(parents=True)
        (root / "public_data/c1_exome_bams").mkdir(parents=True)
        (root / "public_data/c2a_wes_bams").mkdir(parents=True)
        targets.mkdir(parents=True)

        for bname in ("final_exome_targets_hg38.bed", "final_c1_giab_hc_hg38.bed", "final_c2b_seqc2_hc_hg38.bed", "cohort3_avenio_shared_hg38.bed"):
            (targets / bname).write_text("chr17\t0\t300\n")
        (truth / "giab_hg001/HG001_GRCh38_1_22_v4.2.1_benchmark.bed").write_text("chr17\t0\t300\n")
        (truth / "seqc2_hcc1395/High-Confidence_Regions_v1.2.bed").write_text("chr17\t0\t300\n")

        def write_bgz_vcf(path_gz: Path, body: str):
            subprocess.run([bcf_bin, "view", "-Oz", "-o", str(path_gz), "-"], input=body.encode(), check=True)
            subprocess.run([bcf_bin, "index", "-ft", str(path_gz)], check=True)

        hdr_base = f"##fileformat=VCFv4.2\n##contig=<ID=chr17,length={len(seq)}>\n"
        write_bgz_vcf(
            truth / "giab_hg001/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
            hdr_base + '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\n'
            f"chr17\t21\t.\t{seq[20]}\tT\t99\tPASS\t.\tGT\t0/1\n",
        )
        write_bgz_vcf(
            root / "public_data/nygc_30x_panel/nygc_chr17.vcf.gz",
            hdr_base + '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\tHG00096\n'
            f"chr17\t21\t.\t{seq[20]}\tT\t99\tPASS\t.\tGT\t0/1\t0/0\n",
        )
        som_hdr = hdr_base + '##INFO=<ID=TVAF,Number=1,Type=Float,Description="TVAF">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        write_bgz_vcf(truth / "seqc2_hcc1395/high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz", som_hdr + f"chr17\t41\t.\t{seq[40]}\tT\t99\tPASS\tTVAF=0.35\n")
        write_bgz_vcf(truth / "seqc2_hcc1395/high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz", som_hdr)
        subprocess.run(["gzip", "-c"], input=b"chr17\t0\t300\n", stdout=(truth / "seqc2_lbx/CTR_hg38.bed.gz").open("wb"), check=True)
        subprocess.run(["gzip", "-c"], input=b"chr17\t0\t300\n", stdout=(truth / "seqc2_lbx/KnownNegatives_hg38.bed.gz").open("wb"), check=True)
        write_bgz_vcf(truth / "seqc2_lbx/KnownPositives_hg19ToHg38.vcf.gz", som_hdr)

        all_c1_donors = [r["sample"] for r in csv.DictReader((MANIFESTS / "cohort1_50_1000g.tsv").open(), delimiter="\t")]
        donors = all_c1_donors[:15]
        for idx, sm in enumerate(all_c1_donors[:29]):
            sam_t = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr17\tLN:{len(seq)}\n@RG\tID:r\tSM:{sm}\n"]
            for j in range(40):
                rd = list(seq[:80])
                if idx == 0 and j < 20:
                    rd[20] = "T"
                flag = 16 if (j % 2) else 0
                sam_t.append(f"r{j}\t{flag}\tchr17\t1\t60\t80M\t*\t0\t0\t{''.join(rd)}\t{'I'*80}\tRG:Z:r\n")
            bp = root / f"public_data/c1_exome_bams/{sm}.bam"
            subprocess.run([sam_bin, "view", "-b", "-o", str(bp), "-"], input="".join(sam_t).encode(), check=True)
            subprocess.run([sam_bin, "index", str(bp)], check=True)

        for sm, is_tum in [("HCC1395_WES_T1", True), ("HCC1395BL_WES_N1", False), ("HCC1395BL_WES_N2", False)]:
            sam_t = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr17\tLN:{len(seq)}\n@RG\tID:r\tSM:{sm}\n"]
            for j in range(44):
                rd = list(seq[:80])
                if is_tum and j < 18:
                    rd[40] = "T"
                flag = 16 if (j % 2) else 0
                sam_t.append(f"r{j}\t{flag}\tchr17\t1\t60\t80M\t*\t0\t0\t{''.join(rd)}\t{'I'*80}\tRG:Z:r\n")
            bp = root / f"public_data/c2a_wes_bams/{sm}.bam"
            subprocess.run([sam_bin, "view", "-b", "-o", str(bp), "-"], input="".join(sam_t).encode(), check=True)
            subprocess.run([sam_bin, "index", str(bp)], check=True)

        # Finding A2: execute `run.py --stage 1` directly without `--stage prep` and verify derived inputs + VCF output!
        subprocess.run([
            "python3", str(HERE / "run.py"),
            "--suite", "release", "--stage", "1", "--threads", "2",
            "--work-dir", str(root), "--reference", str(ref), "--needlestack", str(ns_bin),
            "--task-filter", "^c1_core_n15_v200$",
        ], check=True)
        assert (root / "targets/final_exome_core2000_hg38.bed").exists()
        assert (root / "public_data/c2a_wes_bams/HCC1395BL_WES_N1_15x.bam").exists()
        v_c1 = root / "runs_v2_0_0/c1_core_n15_v200/calls.vcf"
        vc1_info = inspect_vcf_integrity(v_c1)
        assert (vc1_info["exists"], vc1_info["valid_header"], vc1_info["valid_sample_columns"], vc1_info["n_records"], vc1_info["samples"]) == (
            True, True, True, 1, donors,
        )
        assert vc1_info["header_meta"]["call"]["minQVAL"] == "65"

        # Finding 3.B end-to-end reviewer counterexample: run reconcile_existing_runs on c1_core_n15_v200,
        # confirm it is VERIFIED_CONTEMPORANEOUS, then tamper with the VCF/spec equivalence by simulating a spec
        # with `--min-qval 999` against that 1-record output and confirm reconciliation rejects it!
        from run import binary_metadata, build_specs, compute_provenance_v2, reconcile_existing_runs, verify_task_against_spec
        rec_manifest = root / "reconciled_test.json"
        rec_res = reconcile_existing_runs(root, ref, ns_bin, None, None, None, 2, rec_manifest)
        c15_rec = rec_res["suites"]["release"]["tasks"]["c1_core_n15_v200"]
        assert c15_rec["status"] == "VERIFIED_CONTEMPORANEOUS" and c15_rec["verified_for_reuse"] is True, c15_rec
        rel_specs_2, _ = build_specs(root, 2, suite="release")
        c15_spec = next(s for s in rel_specs_2 if s["task_id"] == "c1_core_n15_v200")
        c15_q999 = {**c15_spec, "extra_args": ["--min-qval", "999"]}
        _, b_sha = binary_metadata(ns_bin)
        pk999, ps999 = compute_provenance_v2(c15_q999, ref, b_sha)
        tampered_check = verify_task_against_spec(
            c15_q999, json.loads((v_c1.parent / "metrics.json").read_text()), vc1_info, v_c1, ref, b_sha, ps999, pk999, default_threads=2
        )
        assert tampered_check["status"] == "MISMATCH" and tampered_check["verified_for_reuse"] is False, tampered_check

        # Finding 3.A strict suite rejection tests: validate_suite_completeness(strict=True) MUST pass on clean Schema-3
        # output and MUST raise RuntimeError on all four reviewer counterexamples (zeroed provenance_key, tampered command
        # `--min-qval 999`, missing vcf_sha256, and flipped reheader_to_first_bam)!
        aud_c15_ok = validate_suite_completeness(
            root, ref, ns_bin, suite="release", default_threads=2, strict=True,
            check_cross_suite=False, task_filter=r"^c1_core_n15_v200$",
        )
        assert aud_c15_ok["all_valid"] and aud_c15_ok["counts"]["verified_contemporaneous"] == 1, aud_c15_ok
        # Section 3.E: confirm an entirely absent historical shared-normal task (`c2a_shared_v1_matched`)
        # is reported as MISSING_METRICS (0 expected_v1_failure) rather than accepted without positive failure evidence!
        assert rec_res["suites"]["baseline"]["summary"]["expected_v1_failure"] == 0, rec_res["suites"]["baseline"]["summary"]
        assert rec_res["suites"]["baseline"]["tasks"]["c2a_shared_v1_matched"]["status"] == "MISSING_METRICS"
        try:
            validate_suite_completeness(
                root, ref, ns_bin, suite="baseline", default_threads=2, strict=True,
                check_cross_suite=False, task_filter=r"^c2a_shared_v1_matched$",
            )
            raise AssertionError("Expected absent c2a_shared_v1_matched to fail strict completeness audit")
        except RuntimeError:
            pass

        orig_m_bytes = (v_c1.parent / "metrics.json").read_bytes()
        orig_m_dict = json.loads(orig_m_bytes)
        for label_3a, bad_meta in [
            ("zero_provenance_key", {**orig_m_dict, "provenance_key": "0" * 64}),
            ("tampered_command_q999", {**orig_m_dict, "command": [*orig_m_dict["command"], "--min-qval", "999"]}),
            ("tampered_command_nan", {**orig_m_dict, "command": [*orig_m_dict["command"], "--min-qval", "nan"]}),
            ("tampered_command_trailing_io", {**orig_m_dict, "command": [*orig_m_dict["command"], "--io-threads"]}),
            ("tampered_ordered_samples", {
                **orig_m_dict,
                "provenance_inputs": {**orig_m_dict["provenance_inputs"], "ordered_samples": ["WRONG"]},
            }),
            ("tampered_n_bams", {
                **orig_m_dict,
                "provenance_inputs": {**orig_m_dict["provenance_inputs"], "n_bams": 1},
            }),
            ("stripped_provenance_downgrade", {
                k: v for k, v in orig_m_dict.items()
                if k not in ("provenance_schema", "provenance_key", "provenance_inputs", "vcf_sha256")
            }),
            ("missing_vcf_sha256", {k: v for k, v in orig_m_dict.items() if k != "vcf_sha256"}),
            ("flipped_reheader_flag", {
                **orig_m_dict,
                "reheader_to_first_bam": True,
                "provenance_inputs": {
                    **orig_m_dict["provenance_inputs"],
                    "effective_options": {**orig_m_dict["provenance_inputs"]["effective_options"], "reheader_to_first_bam": True},
                },
            }),
        ]:
            (v_c1.parent / "metrics.json").write_text(json.dumps(bad_meta, indent=2))
            try:
                validate_suite_completeness(
                    root, ref, ns_bin, suite="release", default_threads=2, strict=True,
                    check_cross_suite=False, task_filter=r"^c1_core_n15_v200$",
                )
                raise AssertionError(f"Expected strict suite completeness check to reject {label_3a}")
            except RuntimeError:
                pass
        (v_c1.parent / "metrics.json").write_bytes(orig_m_bytes)

        # Section 3.A strict suite test for `--min-qval 999` inserted BEFORE `--legacy-model`:
        subprocess.run([
            "python3", str(HERE / "run.py"),
            "--suite", "release", "--stage", "1", "--threads", "2",
            "--work-dir", str(root), "--reference", str(ref), "--needlestack", str(ns_bin),
            "--task-filter", "^c2a_std_v200_legacy$",
        ], check=True)
        m_c2a_leg_p = root / "runs_v2_0_0/c2a_std_v200_legacy/metrics.json"
        m_c2a_leg = json.loads(m_c2a_leg_p.read_text())
        idx_lm = m_c2a_leg["command"].index("--legacy-model")
        m_c2a_bad = {**m_c2a_leg, "command": [*m_c2a_leg["command"][:idx_lm], "--min-qval", "999", *m_c2a_leg["command"][idx_lm:]]}
        m_c2a_leg_p.write_text(json.dumps(m_c2a_bad, indent=2))
        try:
            validate_suite_completeness(
                root, ref, ns_bin, suite="release", default_threads=2, strict=True,
                check_cross_suite=False, task_filter=r"^c2a_std_v200_legacy$",
            )
            raise AssertionError("Expected strict suite check to reject --min-qval 999 before --legacy-model")
        except RuntimeError:
            pass
        m_c2a_leg_p.write_text(json.dumps(m_c2a_leg, indent=2))

        # Finding A3: mock a 553c3f3 binary that rejects --p-adjust, --legacy-gt, and --no-extra-robust,
        # and verify `run.py --suite baseline --stage 1` succeeds end-to-end!
        mock_553 = root / "needlestack_553c3f3_mock.py"
        mock_553.write_text(
            "#!/usr/bin/env python3\n"
            "import os, sys\n"
            "for bad in ('--p-adjust', '--legacy-gt', '--no-extra-robust', '--legacy-model'):\n"
            "    if bad in sys.argv:\n"
            "        sys.stderr.write(f'unknown option {bad}\\n'); sys.exit(2)\n"
            "if '--help' in sys.argv:\n"
            "    print('Usage: needlestack call [--solver compat|profile|legacy] [--extra-robust]'); sys.exit(0)\n"
            f"os.execv({str(ns_bin)!r}, [{str(ns_bin)!r}, *sys.argv[1:]])\n"
        )
        mock_553.chmod(0o755)
        subprocess.run([
            "python3", str(HERE / "run.py"),
            "--suite", "baseline", "--stage", "1", "--threads", "2", "--skip-v1",
            "--work-dir", str(root), "--reference", str(ref), "--needlestack", str(mock_553),
            "--task-filter", "^c1_core_N15_v2_compat$",
        ], check=True)
        assert inspect_vcf_integrity(root / "runs/c1_core_N15_v2_compat/calls.vcf")["n_records"] == 1

        # Finding B: distinguish legitimate 0-record VCF from truncated/missing VCF and from stale provenance.
        empty_dir = root / "empty_valid"
        run_single_task(
            {
                "suite": "release", "task_id": "empty_ok", "out_dir": str(empty_dir),
                "engine": "v2_native", "bams": [str(root / f"public_data/c1_exome_bams/{sm}.bam") for sm in donors],
                "bed": str(targets / "final_exome_core2000_hg38.bed"), "threads": 1, "extra_args": ["--min-qval", "999"],
            },
            ref, ns_bin, None, None,
        )
        v_empty = inspect_vcf_integrity(empty_dir / "calls.vcf")
        assert v_empty["valid_header"] and v_empty["n_records"] == 0
        trunc_vcf = root / "trunc.vcf"
        trunc_vcf.write_text("")
        assert not inspect_vcf_integrity(trunc_vcf)["valid_header"]
        try:
            validate_suite_completeness(root, ref, ns_bin, suite="release", default_threads=2, strict=True)
            raise AssertionError("Expected incomplete suite to fail strict completeness audit")
        except RuntimeError:
            pass


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--suite", choices=["release", "baseline", "issue201", "all"], default="release")
    ap.add_argument("--from-json", type=Path, help="Export TSV summary tables directly from an existing validation_summary.json")
    ap.add_argument("--work-dir", type=Path, help="Workspace containing targets, public_data/normalized_truth, and runs / runs_v2_0_0 / runs_issue201")
    ap.add_argument("--reference", type=Path, help="Indexed GRCh38 FASTA")
    ap.add_argument("--needlestack", "--needlestack-v2", dest="needlestack", type=Path, default=HERE.parents[1] / "build/needlestack")
    ap.add_argument("--baseline-needlestack", type=Path, help="Optional historical 553c3f3 binary for baseline provenance checks")
    ap.add_argument("--v1-dir", "--needlestack-v1-dir", dest="v1_dir", type=Path)
    ap.add_argument("--converter", "--mpileup2readcounts", dest="converter", type=Path)
    ap.add_argument("--threads", type=int, default=32, help="Expected default thread count for provenance audit")
    ap.add_argument("--issue201-subdir", default="runs_issue201", help="Subdirectory under --work-dir for --suite issue201 outputs")
    ap.add_argument("--fresh-digests", action="store_true", help="Recompute SHA-256 digests and BAM @RG metadata without trusting persisted provenance_digests.json")
    ap.add_argument("--allow-partial", action="store_true", help="Record provenance audit warnings without aborting on missing/stale tasks")
    ap.add_argument("--out-dir", type=Path, required=False, default=HERE / "results")
    args = ap.parse_args()
    if args.self_test:
        self_test()
        return
    if args.from_json:
        rep = json.loads(args.from_json.read_text())
        export_summary_tsvs(rep, args.out_dir)
        print(f"Exported TSV summary tables to {args.out_dir}")
        return
    if not args.work_dir or not args.reference:
        ap.error("--work-dir and --reference (or --from-json) are required")

    strict = not args.allow_partial
    seqs = load_ref_contigs(args.reference, [f"chr{i}" for i in range(1, 23)])
    if args.suite == "baseline":
        aud = validate_suite_completeness(
            args.work_dir, args.reference, args.needlestack, "baseline",
            default_threads=args.threads, v1_dir=args.v1_dir, converter_bin=args.converter,
            baseline_ns_bin=args.baseline_needlestack, strict=strict, issue201_subdir=args.issue201_subdir,
            fresh_digests=args.fresh_digests,
        )
        evaluate_baseline_suite(args.work_dir, seqs, args.out_dir, audit=aud, issue201_subdir=args.issue201_subdir)
    elif args.suite == "release":
        aud = validate_suite_completeness(
            args.work_dir, args.reference, args.needlestack, "release",
            default_threads=args.threads, strict=strict, issue201_subdir=args.issue201_subdir,
            fresh_digests=args.fresh_digests,
        )
        evaluate_release_suite(args.work_dir, seqs, args.out_dir, args.needlestack, audit=aud, issue201_subdir=args.issue201_subdir)
    elif args.suite == "issue201":
        from issue201 import evaluate_issue201_suite
        aud_201 = validate_suite_completeness(
            args.work_dir, args.reference, args.needlestack, "issue201",
            default_threads=args.threads, v1_dir=args.v1_dir, converter_bin=args.converter,
            baseline_ns_bin=args.baseline_needlestack, strict=strict, issue201_subdir=args.issue201_subdir,
            fresh_digests=args.fresh_digests,
        )
        s201 = evaluate_issue201_suite(args.work_dir, seqs, args.out_dir, issue201_subdir=args.issue201_subdir)
        s201["provenance_audit"] = aud_201
        (args.out_dir / "issue201_validation_summary.json").write_text(json.dumps(s201, indent=2))
    elif args.suite == "all":
        from issue201 import evaluate_issue201_suite
        from stage import DigestCache
        shared_dc = DigestCache(args.work_dir / "provenance_digests.json", trust_persisted=not args.fresh_digests)
        aud_rel = validate_suite_completeness(
            args.work_dir, args.reference, args.needlestack, "release",
            default_threads=args.threads, strict=strict, issue201_subdir=args.issue201_subdir,
            fresh_digests=args.fresh_digests, digest_cache=shared_dc,
        )
        aud_201 = validate_suite_completeness(
            args.work_dir, args.reference, args.needlestack, "issue201",
            default_threads=args.threads, v1_dir=args.v1_dir, converter_bin=args.converter,
            baseline_ns_bin=args.baseline_needlestack, strict=strict, issue201_subdir=args.issue201_subdir,
            fresh_digests=args.fresh_digests, digest_cache=shared_dc,
        )
        evaluate_release_suite(args.work_dir, seqs, args.out_dir, args.needlestack, audit=aud_rel, issue201_subdir=args.issue201_subdir)
        s201 = evaluate_issue201_suite(args.work_dir, seqs, args.out_dir, issue201_subdir=args.issue201_subdir)
        s201["provenance_audit"] = aud_201
        (args.out_dir / "issue201_validation_summary.json").write_text(json.dumps(s201, indent=2))


if __name__ == "__main__":
    main()
