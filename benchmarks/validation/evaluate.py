#!/usr/bin/env python3
"""Evaluate Needlestack baseline (v1.1 vs pre-v2) and release (v2.0.0 + R2) multi-sample validation cohorts (Python 3.10+)."""

import argparse
import csv
import gc
import gzip
import json
import math
import random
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


def cluster_bootstrap_recall(locus_hits, n_boot: int = 2000, seed: int = 20261213):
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


def evaluate_giab_hg001(records, giab_truth, hc_bed_by_chr, hc_bp, seqs, sample_name="NA12878"):
    res = {"SNV": Counter(), "INDEL": Counter(), "ALL": Counter(), "dosage": Counter(), "fp_list": [], "fn_list": []}
    locus_bins = defaultdict(lambda: [0, 0])
    called_pos_keys, unmatched_fp_indels, unmatched_fn_indels = set(), [], []

    for key, rec in records.items():
        if not in_bed(key[0], key[1], len(key[2]), hc_bed_by_chr):
            continue
        sm = rec["samples"].get(sample_name)
        if not sm:
            continue
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        is_alt_call = (not rec["inv_ref"] and sm["tested_pos"] and sm["alt_dosage"] in (1, 2)) or (
            rec["inv_ref"] and sm["alt_dosage"] in (1, 2) and rec["filter"] in ("PASS", ".")
        )
        if is_alt_call:
            called_pos_keys.add(key)
            if key in giab_truth:
                for grp in (vt, "ALL"):
                    res[grp]["tp"] += 1
                true_d = giab_truth[key]
                res["dosage"][f"true{true_d}_call{sm['alt_dosage']}"] += 1
                res["dosage"]["exact_match" if true_d == sm["alt_dosage"] else "mismatch"] += 1
            else:
                res[vt]["fp"] += 1
                res["ALL"]["fp"] += 1
                if vt == "INDEL":
                    unmatched_fp_indels.append(key)
                res["fp_list"].append({"site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "vtype": vt, "dp": sm["dp"], "ao": sm["ao"], "qval": sm["qval"], "warns": sorted(rec["warns"]), "sig": rec["sig"]})

    for key, true_d in giab_truth.items():
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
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
            if "ModelConflict" in sm["ft"]:
                reason = "Abstain_ModelConflict"
            elif "StrandBias" in sm["ft"]:
                reason = "Abstain_StrandBias"
            elif "LowPower" in sm["ft"] or sm["gt"] == "./.":
                reason = "Abstain_LowPower_or_NoFit"
            else:
                reason = "FN_PoweredNegative"
        for grp in (vt, "ALL"):
            res[grp]["fn_or_abstain"] += 1
            res[grp][reason] += 1
        if len(res["fn_list"]) < 40:
            res["fn_list"].append({"site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "vtype": vt, "true_dosage": true_d, "reason": reason, "dp": dp_val, "ao": ao_val, "qval": q_val})

    nearby_pairs = match_nearby_unmatched_indels_1to1(unmatched_fp_indels, unmatched_fn_indels, 5)
    summary = {}
    mb = hc_bp / 1e6
    for grp in ("ALL", "SNV", "INDEL"):
        c = res[grp]
        tp = c["tp"]
        tot, fp = tp + c["fn_or_abstain"], c["fp"]
        rec_p, rec_lo, rec_hi = wilson_ci(tp, tot)
        prec_p, prec_lo, prec_hi = wilson_ci(tp, tp + fp)
        summary[grp] = {
            "truth_total": tot, "tp_exact": tp, "tp": tp,
            "nearby_unmatched_indel_pairs_5bp": nearby_pairs if grp != "SNV" else 0,
            "missed_total": c["fn_or_abstain"], "abstain_low_power": c["Abstain_LowPower_or_NoFit"],
            "abstain_model_conflict": c["Abstain_ModelConflict"], "abstain_strand_bias": c["Abstain_StrandBias"],
            "fn_powered_neg": c["FN_PoweredNegative"], "unemitted": c["Unemitted"],
            "fp": fp, "fp_per_mb": round(fp / mb, 3) if mb > 0 else None,
            "recall": fmt_prop(rec_p), "recall_wilson_95": fmt_ci(rec_lo, rec_hi),
            "precision": fmt_prop(prec_p), "precision_wilson_95": fmt_ci(prec_lo, prec_hi),
        }
    boot_lo, boot_hi = cluster_bootstrap_recall(list(locus_bins.values()))
    summary["ALL"]["recall_cluster_boot_95"] = fmt_ci(boot_lo, boot_hi)
    tot_dos = res["dosage"]["exact_match"] + res["dosage"]["mismatch"]
    dp_p, dp_lo, dp_hi = wilson_ci(res["dosage"]["exact_match"], tot_dos)
    summary["dosage"] = {"evaluated_tp": tot_dos, "exact_concordance": fmt_prop(dp_p), "concordance_95": fmt_ci(dp_lo, dp_hi), "matrix": dict(res["dosage"])}
    summary["fp_examples"] = res["fp_list"][:25]
    summary["fn_examples"] = res["fn_list"][:25]
    return summary


def evaluate_nygc_multisample(records, cohort_samples, nygc_truth, q0_records=None):
    strata = defaultdict(Counter)
    inv_ref_minor = Counter()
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
                        if cell and "ModelConflict" in cell["ft"]:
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
            "abstain_lowpower": c["abstain_lowpower"], "abstain_conflict": c["abstain_conflict"], "abstain_sb": c["abstain_sb"],
            "fp_at_panel_sites": c["fp_at_panel_sites"],
        }
    out["inv_ref_minor_allele"] = dict(inv_ref_minor)
    return out


def compare_dosage_same_carriers(recs_llr, recs_legacy_gt, cohort_samples, nygc_truth):
    """Compare binomial LLR vs --legacy-gt 75% rule on the exact same accepted true carriers (#130)."""
    buckets = {"ALL": Counter(), "dp_lt20": Counter(), "dp_ge20": Counter()}
    for key, tinfo in nygc_truth.items():
        r_a, r_b = recs_llr.get(key), recs_legacy_gt.get(key)
        if not r_a or not r_b:
            continue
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
            for btag in ("ALL", "dp_lt20" if ca["dp"] < 20 else "dp_ge20"):
                buckets[btag]["shared_detected_carriers"] += 1
                for label, d_call in (("llr", ca["alt_dosage"]), ("legacy_gt", cb["alt_dosage"])):
                    if d_call == true_d:
                        buckets[btag][f"{label}_exact"] += 1
                    elif true_d == 1 and d_call == 2:
                        buckets[btag][f"{label}_het_called_hom"] += 1
                    elif true_d == 2 and d_call == 1:
                        buckets[btag][f"{label}_hom_called_het"] += 1
    out = {}
    for btag, c in buckets.items():
        n = c["shared_detected_carriers"]
        out[btag] = {
            "shared_detected_carriers": n,
            "binomial_llr": {
                "exact": c["llr_exact"],
                "concordance": fmt_prop(c["llr_exact"] / n if n else None),
                "het_called_hom": c["llr_het_called_hom"],
                "hom_called_het": c["llr_hom_called_het"],
            },
            "legacy_75pct_gt": {
                "exact": c["legacy_gt_exact"],
                "concordance": fmt_prop(c["legacy_gt_exact"] / n if n else None),
                "het_called_hom": c["legacy_gt_het_called_hom"],
                "hom_called_het": c["legacy_gt_hom_called_het"],
            },
        }
    return out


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
):
    counts = {"ALL": Counter(), "SNV": Counter(), "INDEL": Counter(), "homopolymer_INDEL": Counter()}
    status_dist_on_truth = Counter()
    status_dist_on_germline = Counter() if germline_truth is not None else None
    vaf_strata = defaultdict(Counter)
    fp_somatic, somatic_called_keys = [], set()
    unmatched_fp_indels, unmatched_fn_indels = [], []
    ct_ga_fp, snv_fp_total = 0, 0

    for key, rec in records.items():
        if not in_bed(key[0], key[1], len(key[2]), hc_bed_by_chr):
            continue
        t_cell = rec["samples"].get(tumor_sample)
        n_cell = rec["samples"].get(normal_sample) if normal_sample else None
        if not t_cell:
            continue
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        st = t_cell["status"]
        t_pos = t_cell["tested_pos"] and not rec["inv_ref"]
        is_somatic = t_pos and st == "SOMATIC"
        is_contam = t_pos and st.startswith("POSSIBLE_CONTAMINATION")

        if is_somatic:
            somatic_called_keys.add(key)
            if key in somatic_truth:
                counts[vt]["tp_somatic"] += 1
                counts["ALL"]["tp_somatic"] += 1
                if vt == "INDEL" and is_homopolymer_context(key[0], key[1], seqs):
                    counts["homopolymer_INDEL"]["tp_somatic"] += 1
            else:
                counts[vt]["fp_somatic"] += 1
                counts["ALL"]["fp_somatic"] += 1
                if vt == "INDEL":
                    unmatched_fp_indels.append(key)
                else:
                    snv_fp_total += 1
                    if (key[2] == "C" and key[3] == "T") or (key[2] == "G" and key[3] == "A"):
                        ct_ga_fp += 1
                fp_somatic.append({
                    "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "vtype": vt,
                    "t_dp": t_cell["dp"], "t_ao": t_cell["ao"], "t_af": round(t_cell["af"], 4), "t_qval": t_cell["qval"],
                    "n_dp": n_cell["dp"] if n_cell else None, "n_ao": n_cell["ao"] if n_cell else None, "n_gt": n_cell["gt"] if n_cell else None,
                    "in_germline_truth": (key in germline_truth) if germline_truth is not None else None,
                    "warns": sorted(rec["warns"]), "sig": rec["sig"],
                })
        elif is_contam and key in somatic_truth:
            counts[vt]["tp_flagged_contam"] += 1
            counts["ALL"]["tp_flagged_contam"] += 1

    # M9: evaluate germline leakage against the fixed independent germline_truth set (including unemitted alleles).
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

    for key in somatic_truth:
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        counts[vt]["truth_total"] += 1
        counts["ALL"]["truth_total"] += 1
        if vt == "INDEL" and is_homopolymer_context(key[0], key[1], seqs):
            counts["homopolymer_INDEL"]["truth_total"] += 1

        rec = records.get(key)
        q0_rec = q0_records.get(key) if q0_records else rec
        q0_t = q0_rec["samples"].get(tumor_sample) if q0_rec else None
        obs_af = q0_t["af"] if (q0_t and q0_t["dp"] > 0) else None
        vbin = "ao_lt3_unobserved" if obs_af is None else ("vaf_lt1.5pct" if obs_af < 0.015 else ("vaf_1.5_3pct" if obs_af < 0.03 else ("vaf_3_6pct" if obs_af < 0.06 else ("vaf_6_15pct" if obs_af < 0.15 else "vaf_ge15pct"))))
        vaf_strata[vbin]["truth_total"] += 1

        if key in somatic_called_keys:
            status_dist_on_truth["SOMATIC"] += 1
            vaf_strata[vbin]["tp_somatic"] += 1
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
    for grp in ("ALL", "SNV", "INDEL", "homopolymer_INDEL"):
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
    out["ALL"]["ct_ga_fp_count"] = ct_ga_fp
    out["ALL"]["snv_fp_count"] = snv_fp_total
    out["ALL"]["ct_ga_fraction_of_all_fp"] = round(ct_ga_fp / fp_all, 4) if fp_all else None
    out["ALL"]["ct_ga_fraction_of_snv_fp"] = round(ct_ga_fp / snv_fp_total, 4) if snv_fp_total else None
    out["status_on_somatic_truth"] = dict(status_dist_on_truth)
    out["status_on_germline_truth"] = dict(status_dist_on_germline) if status_dist_on_germline is not None else None
    out["vaf_strata"] = {
        k: {
            "truth": v["truth_total"],
            "tp": v["tp_somatic"],
            "recall": round(v["tp_somatic"] / v["truth_total"], 4) if v["truth_total"] else None,
        }
        for k, v in sorted(vaf_strata.items())
    }
    assert sum(v["tp"] for v in out["vaf_strata"].values()) == out["ALL"]["tp_somatic"]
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

    for key, info in known_pos.items():
        if key in sampleb_germline:
            continue
        exp_vaf = float(info.get("VAF", 0.0)) * nominal_dilution
        vb = "1_lt0.25pct" if exp_vaf < 0.0025 else ("2_0.25_0.5pct" if exp_vaf < 0.005 else ("3_0.5_1.0pct" if exp_vaf < 0.01 else ("4_1.0_2.5pct" if exp_vaf < 0.025 else "5_ge2.5pct")))
        vaf_bins[vb]["truth"] += 1
        rec = records.get(key)
        mc = rec["samples"].get(mix_sample) if rec else None
        if mc and mc["tested_pos"] and not rec["inv_ref"] and mc["alt_dosage"] in (1, 2):
            tp += 1
            vaf_bins[vb]["tp"] += 1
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
    return {
        "nominal_dilution": nominal_dilution,
        "empirical_dilution": empirical_dilution,
        "sampleb_germline_excluded": len(known_pos.keys() & sampleb_germline),
        "truth_somatic_non_bf": tot,
        "tp": tp,
        "fn": fn,
        "recall": fmt_prop(rp),
        "recall_95": fmt_ci(rlo, rhi),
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


def evaluate_baseline_suite(work_dir: Path, seqs: dict, out_dir: Path):
    norm = work_dir / "public_data/normalized_truth"
    targets = work_dir / "targets"
    runs = work_dir / "runs"
    sampleb_gl = load_fixed_sampleb_germline(seqs)
    lbx_dil = load_seqc2_lbx_dilutions()

    report = {"runtime_and_memory": {}, "cohort1": {}, "cohort2a": {}, "cohort2b": {}, "cohort3": {}, "warnings": {}}
    for mfile in sorted(runs.glob("*/metrics.json")):
        m = json.loads(mfile.read_text())
        report["runtime_and_memory"][m["task_id"]] = m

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
    _, c2a_q0_compat = parse_needlestack_vcf(runs / "c2a_std_v2_compat_q0/calls.vcf", seqs)
    for arm in ["c2a_std_v1_default", "c2a_std_v1_matched", "c2a_std_v2_compat", "c2a_std_v2_legacy", "c2a_std_v2_profile", "c2a_std_v2_compat_extra", "c2a_shared_v1_matched", "c2a_shared_v2_compat", "c2a_shared_v2_profile", "c2a_lownorm_v1_matched", "c2a_lownorm_v2_compat", "c2a_lownorm_v2_profile", "c2a_strictsb_v1_matched", "c2a_strictsb_v2_compat", "c2a_strictsb_v2_profile"]:
        _, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
        if recs:
            n_sm = "HCC1395BL_WES_N1_15x" if "lownorm" in arm else "HCC1395BL_WES_N1"
            report["cohort2a"][arm] = evaluate_somatic_paired(recs, "HCC1395_WES_T1", n_sm, c2a_som_truth, c2a_gl_truth, c2a_hc_bed, c2a_hc_bp, seqs, c2a_q0_compat)

    c2b_hc_bed, c2b_hc_bp = load_bed_intervals(targets / "final_c2b_seqc2_hc_hg38.bed")
    c2b_som_truth = load_somatic_truth(norm / "seqc2_c2b_somatic_norm.vcf.gz", c2b_hc_bed, seqs)
    for pur in ["0pct", "5pct", "10pct", "20pct", "50pct", "100pct"]:
        _, q0_p = parse_needlestack_vcf(runs / f"c2b_{pur}_v2_compat_q0/calls.vcf", seqs)
        for slv in ["v1_default", "v1_matched", "v2_compat", "v2_legacy", "v2_profile"]:
            arm = f"c2b_{pur}_{slv}"
            _, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
            if recs or (runs / arm / "metrics.json").exists():
                report["cohort2b"][arm] = evaluate_somatic_paired(recs, f"HCC1395_SPP_{pur}", "HCC1395BL_WGS_N1", {} if pur == "0pct" else c2b_som_truth, None, c2b_hc_bed, c2b_hc_bp, seqs, q0_p)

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


def evaluate_release_suite(work_dir: Path, seqs: dict, out_dir: Path, ns_bin: Path | None = None):
    norm = work_dir / "public_data/normalized_truth"
    targets = work_dir / "targets"
    runs = work_dir / "runs_v2_0_0"
    sampleb_gl = load_fixed_sampleb_germline(seqs)
    lbx_dil = load_seqc2_lbx_dilutions()

    rt = {}
    for mfile in sorted(runs.glob("*/metrics.json")):
        m = json.loads(mfile.read_text())
        if "provenance_key" in m:
            rt[m["task_id"]] = m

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

    # 2. Cohort 2A (unpaired controls vs artificial-pairs diagnostic)
    c2a_hc_bed, c2a_hc_bp = load_bed_intervals(targets / "final_c2a_core2000_seqc2_hc_hg38.bed")
    c2a_som = load_somatic_truth(norm / "seqc2_c2a_somatic_norm.vcf.gz", c2a_hc_bed, seqs)
    c2a_gl = {k: v for k, v in load_somatic_truth(norm / "hcc1395bl_c2a_germline_norm.vcf.gz", c2a_hc_bed, seqs).items() if k not in c2a_som}
    _, c2a_q0 = parse_needlestack_vcf(runs / "c2a_std_v200_q0/calls.vcf", seqs)
    c2a_res = {}
    for tid in ["c2a_std_v200", "c2a_std_v200_legacy", "c2a_std_v200_artpairs", "c2a_shared_v200", "c2a_lownorm_v200"]:
        _, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
        if recs:
            n_sm = "HCC1395BL_WES_N1_15x" if "lownorm" in tid else "HCC1395BL_WES_N1"
            c2a_res[tid] = evaluate_somatic_paired(recs, "HCC1395_WES_T1", n_sm, c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs, c2a_q0)
            if tid == "c2a_shared_v200":
                c2a_res["c2a_shared_v200_T2"] = evaluate_somatic_paired(recs, "HCC1395_WES_T2", "HCC1395BL_WES_N1", c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs, c2a_q0)

    # 3. Cohort 2B (unpaired controls; germline truth unavailable for WGS tiles -> reported as None)
    c2b_hc_bed, c2b_hc_bp = load_bed_intervals(targets / "final_c2b_seqc2_hc_hg38.bed")
    c2b_som = load_somatic_truth(norm / "seqc2_c2b_somatic_norm.vcf.gz", c2b_hc_bed, seqs)
    c2b_res, c2b_kkt = {}, {}
    for pur in ["0pct", "5pct", "10pct", "20pct", "50pct", "100pct"]:
        _, q0_p = parse_needlestack_vcf(runs / f"c2b_{pur}_v200_dp20_q0/calls.vcf", seqs)
        for sfx in ["dp20", "dp30", "legacy"]:
            tid = f"c2b_{pur}_v200_{sfx}"
            _, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
            if recs or (runs / tid / "metrics.json").exists():
                c2b_res[tid] = evaluate_somatic_paired(
                    recs, f"HCC1395_SPP_{pur}", "HCC1395BL_WGS_N1",
                    {} if pur == "0pct" else c2b_som, None, c2b_hc_bed, c2b_hc_bp, seqs, q0_p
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

    # 5. Cohort 3C (Expanded: matched N=78 Deduped vs PosDeduped, single-spike N=124, and 126-BAM scaling run)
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
            ev = evaluate_cfdna_lbx(recs, mix_sm, "SEQC2_SampleBf_0pct", [s for s in sm_list if s.startswith("LIBIO_")], c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, dinfo["nominal_dilution"], dinfo["empirical_dilution"])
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
            all_bg = libio_bg + p110902_bg
            c_libio = sum(1 for r in recs.values() if not r["inv_ref"] for s in libio_bg if (c := r["samples"].get(s)) and c["tested_pos"] and c["alt_dosage"] in (1, 2) and c["af"] < 0.10)
            c_110902 = sum(1 for r in recs.values() if not r["inv_ref"] for s in p110902_bg if (c := r["samples"].get(s)) and c["tested_pos"] and c["alt_dosage"] in (1, 2) and c["af"] < 0.10)
            c3c_n125_scaling[tid] = {
                "note": "126-BAM scaling exercise co-fitting Ep and Df (shared spike-ins appear as doubletons; use c3c_n124_single_spike for singleton sensitivity).",
                "prjeb45628_76_bg_lowvaf_per_donor": round(c_libio / len(libio_bg), 3) if libio_bg else None,
                "prjeb110902_47_bg_lowvaf_per_donor": round(c_110902 / len(p110902_bg), 3) if p110902_bg else None,
                "dispersion": cfdna_dispersion_stats(recs),
                "runtime": rt.get(tid),
            }

    # 6. Cohort 4 (FFPE WES)
    c4_res = {}
    for tp in ["1h", "2h", "6h", "24h"]:
        for mode in ["default", "q25", "nobaq", "legacy"]:
            tid = f"c4_{tp}_v200_{mode}"
            _, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
            if recs:
                ev = evaluate_somatic_paired(recs, f"HCC1395_FFPE_{tp}_T", f"HCC1395BL_FFPE_{tp}_N", c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs, c2a_q0)
                ev["runtime"] = rt.get(tid)
                c4_res[tid] = ev
    for mode in ["default", "legacy"]:
        tid = f"c4_24h_frozenN_v200_{mode}"
        _, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
        if recs:
            ev = evaluate_somatic_paired(recs, "HCC1395_FFPE_24h_T", "HCC1395BL_WES_N1", c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs, c2a_q0)
            ev["runtime"] = rt.get(tid)
            c4_res[tid] = ev
    for tid in ["c2a_std_v200", "c2a_std_v200_legacy"]:
        _, recs = parse_needlestack_vcf(runs / tid / "calls.vcf", seqs)
        if recs:
            c4_res[f"ref_frozen_{tid}"] = evaluate_somatic_paired(recs, "HCC1395_WES_T1", "HCC1395BL_WES_N1", c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs, c2a_q0)

    v2_summary = {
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
    r3 = evaluate_somatic_paired({("chr1", 13, "C", "T"): mk_rec(("chr1", 13, "C", "T"))}, "T", "N", som_truth, gl_truth, hc_bed, hc_bp, seqs)
    assert r3["ALL"]["tp_somatic"] == 0 and sum(v["tp"] for v in r3["vaf_strata"].values()) == 0
    assert sum(r3["status_on_germline_truth"].values()) == 2 and r3["ALL"]["germline_truth_total"] == 2
    r3_nogl = evaluate_somatic_paired({}, "T", "N", som_truth, None, hc_bed, hc_bp, seqs)
    assert r3_nogl["ALL"]["germline_leaked_as_somatic"] is None and r3_nogl["status_on_germline_truth"] is None

    # M8: verify SampleEp (0.04) < SampleDf (0.20) dilution order and 29 fixed SampleB germline alleles.
    dils = load_seqc2_lbx_dilutions()
    assert dils["SEQC2_SampleEp_lowVAF"]["nominal_dilution"] == 0.04
    assert dils["SEQC2_SampleDf_ultralowVAF"]["nominal_dilution"] == 0.20
    assert len(load_fixed_sampleb_germline({})) == 29
    print("evaluate.py self-test OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--suite", choices=["release", "baseline"], default="release")
    ap.add_argument("--from-json", type=Path, help="Export TSV summary tables directly from an existing validation_summary.json")
    ap.add_argument("--work-dir", type=Path, help="Workspace containing targets, public_data/normalized_truth, and runs / runs_v2_0_0")
    ap.add_argument("--reference", type=Path, help="Indexed GRCh38 FASTA")
    ap.add_argument("--needlestack", "--needlestack-v2", dest="needlestack", type=Path, default=HERE.parents[1] / "build/needlestack")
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

    seqs = load_ref_contigs(args.reference, [f"chr{i}" for i in range(1, 23)])
    if args.suite == "baseline":
        evaluate_baseline_suite(args.work_dir, seqs, args.out_dir)
    else:
        evaluate_release_suite(args.work_dir, seqs, args.out_dir, args.needlestack)


if __name__ == "__main__":
    main()
