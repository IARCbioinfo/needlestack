#!/usr/bin/env python3
"""Evaluate Needlestack v2.0.0 vs v1.1 across multi-sample germline, matched somatic, dilution, and ultra-deep cfDNA cohorts."""

import argparse
import gzip
import json
import math
import random
import subprocess
from collections import Counter, defaultdict
from pathlib import Path


def load_ref_contigs(ref_fasta: Path, chrs):
    seqs = {}
    for c in sorted(chrs):
        fa = subprocess.check_output(["samtools", "faidx", str(ref_fasta), c], text=True)
        seqs[c] = "".join(fa.splitlines()[1:]).upper()
    return seqs


def normalize_allele(chrom, pos, ref, alt, seqs):
    """Exact Tan et al. (2015) / bcftools norm left-alignment and parsimony trimming."""
    ref, alt = ref.upper(), alt.upper()
    if ref == alt or chrom not in seqs or any(b not in "ACGTN" for b in ref + alt):
        return (chrom, pos, ref, alt)
    s = seqs[chrom]
    while ref[-1] == alt[-1]:
        if len(ref) == 1 and len(alt) == 1:
            break
        ref, alt = ref[:-1], alt[:-1]
        if (not ref or not alt) and pos > 1:
            pos -= 1
            base = s[pos - 1]
            ref, alt = base + ref, base + alt
        elif not ref or not alt:
            break
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return (chrom, pos, ref, alt)


def load_bed_intervals(bed_path: Path):
    by_chr = defaultdict(list)
    total_bp = 0
    for line in bed_path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        p = line.split("\t")
        s, e = int(p[1]), int(p[2])
        by_chr[p[0]].append((s, e))
        total_bp += e - s
    for c in by_chr:
        by_chr[c].sort()
    return by_chr, total_bp


def in_bed(chrom, pos_1based, ref_len, bed_by_chr):
    ivs = bed_by_chr.get(chrom)
    if not ivs:
        return False
    p0 = pos_1based - 1
    lo, hi = 0, len(ivs) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        s, e = ivs[mid]
        if p0 < s:
            hi = mid - 1
        elif p0 >= e:
            lo = mid + 1
        else:
            return True
    return False


def wilson_ci(k, n, z=1.959963984540054):
    if n == 0:
        return (0.0, 0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1 - p) / n) + (z * z / (4 * n * n)))
    return (p, max(0.0, center - half), min(1.0, center + half))


def cluster_bootstrap_recall(locus_hits, n_boot=2000, seed=20261213):
    if not locus_hits:
        return (0.0, 0.0)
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
        return (0.0, 0.0)
    vals.sort()
    return (vals[int(0.025 * len(vals))], vals[int(0.975 * len(vals))])


def vtype(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    return "INS" if len(alt) > len(ref) else ("DEL" if len(ref) > len(alt) else "COMPLEX")


def is_homopolymer_context(chrom, pos, seqs, min_run=5):
    s = seqs.get(chrom, "")
    w = s[max(0, pos - 7) : min(len(s), pos + 7)]
    return any(b * min_run in w for b in "ACGT")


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
                d = cell.split(":")[gt_i].replace("|", "/").split("/").count("1")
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


def evaluate_giab_hg001(records, giab_truth, hc_bed_by_chr, hc_bp, seqs, sample_name="NA12878"):
    truth_by_pos = defaultdict(list)
    for k in giab_truth:
        truth_by_pos[(k[0], vtype(k[2], k[3]))].append(k)

    res = {"SNV": Counter(), "INDEL": Counter(), "ALL": Counter(), "dosage": Counter(), "fp_list": [], "fn_list": []}
    locus_bins = defaultdict(lambda: [0, 0])
    called_pos_keys = set()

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
                near = vt == "INDEL" and any(abs(tk[1] - key[1]) <= 5 for tk in truth_by_pos[(key[0], vtype(key[2], key[3]))])
                if near:
                    res[vt]["near_indel_match"] += 1
                    res["ALL"]["near_indel_match"] += 1
                else:
                    res[vt]["fp"] += 1
                    res["ALL"]["fp"] += 1
                    res["fp_list"].append({"site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "vtype": vt, "dp": sm["dp"], "ao": sm["ao"], "qval": sm["qval"], "warns": sorted(rec["warns"]), "sig": rec["sig"]})

    for key, true_d in giab_truth.items():
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        bkey = (key[0], key[1] // 100000)
        locus_bins[bkey][1] += 1
        if key in called_pos_keys:
            locus_bins[bkey][0] += 1
            continue
        near_hit = vt == "INDEL" and any(ck[0] == key[0] and vtype(ck[2], ck[3]) == vtype(key[2], key[3]) and abs(ck[1] - key[1]) <= 5 for ck in called_pos_keys)
        if near_hit:
            res[vt]["tp_within_5bp"] += 1
            res["ALL"]["tp_within_5bp"] += 1
            locus_bins[bkey][0] += 1
            continue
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

    summary = {}
    mb = hc_bp / 1e6
    for grp in ("ALL", "SNV", "INDEL"):
        c = res[grp]
        tp = c["tp"] + c["tp_within_5bp"]
        tot, fp = tp + c["fn_or_abstain"], c["fp"]
        rec_p, rec_lo, rec_hi = wilson_ci(tp, tot)
        prec_p, prec_lo, prec_hi = wilson_ci(tp, tp + fp)
        summary[grp] = {
            "truth_total": tot, "tp_exact": c["tp"], "tp_5bp": c["tp_within_5bp"], "tp": tp,
            "missed_total": c["fn_or_abstain"], "abstain_low_power": c["Abstain_LowPower_or_NoFit"],
            "abstain_model_conflict": c["Abstain_ModelConflict"], "abstain_strand_bias": c["Abstain_StrandBias"],
            "fn_powered_neg": c["FN_PoweredNegative"], "unemitted": c["Unemitted"],
            "fp": fp, "fp_per_mb": round(fp / mb, 3),
            "recall": round(rec_p, 5), "recall_wilson_95": [round(rec_lo, 5), round(rec_hi, 5)],
            "precision": round(prec_p, 5), "precision_wilson_95": [round(prec_lo, 5), round(prec_hi, 5)],
        }
    boot_lo, boot_hi = cluster_bootstrap_recall(list(locus_bins.values()))
    summary["ALL"]["recall_cluster_boot_95"] = [round(boot_lo, 5), round(boot_hi, 5)]
    tot_dos = res["dosage"]["exact_match"] + res["dosage"]["mismatch"]
    dp_p, dp_lo, dp_hi = wilson_ci(res["dosage"]["exact_match"], tot_dos)
    summary["dosage"] = {"evaluated_tp": tot_dos, "exact_concordance": round(dp_p, 5), "concordance_95": [round(dp_lo, 5), round(dp_hi, 5)], "matrix": dict(res["dosage"])}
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
        ac = sum(1 for sm in cohort_samples if dos_map.get(sm, 0) > 0)
        if ac == 0:
            continue
        ac_bin = "singleton_1" if ac == 1 else ("low_rec_2_8pct" if ac <= max(2, int(0.08 * n_samp)) else ("poly_10_48pct" if ac < (n_samp + 1) // 2 else "major_ge50pct"))
        rec = records.get(key)
        q0_rec = q0_records.get(key) if q0_records else rec
        is_inv = bool(rec and rec["inv_ref"])

        for sm in cohort_samples:
            true_d = dos_map.get(sm, 0)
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
            "carrier_recall": round(rec_p, 5), "carrier_recall_95": [round(rec_lo, 5), round(rec_hi, 5)],
            "dosage_concordance": round(dos_p, 5), "het_called_hom": c["het_called_hom"], "hom_called_het": c["hom_called_het"],
            "abstain_lowpower": c["abstain_lowpower"], "abstain_conflict": c["abstain_conflict"], "abstain_sb": c["abstain_sb"],
            "fp_at_panel_sites": c["fp_at_panel_sites"],
        }
    out["inv_ref_minor_allele"] = dict(inv_ref_minor)
    return out


def evaluate_somatic_paired(records, tumor_sample, normal_sample, somatic_truth, germline_truth, hc_bed_by_chr, hc_bp, seqs, q0_records=None):
    truth_by_pos = defaultdict(list)
    for k in somatic_truth:
        truth_by_pos[(k[0], vtype(k[2], k[3]))].append(k)

    counts = {"ALL": Counter(), "SNV": Counter(), "INDEL": Counter(), "homopolymer_INDEL": Counter()}
    status_dist_on_truth, status_dist_on_germline = Counter(), Counter()
    vaf_strata = defaultdict(Counter)
    fp_somatic, somatic_called_keys = [], set()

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

        if key in germline_truth:
            status_dist_on_germline[st if t_pos else f"NEG_{t_cell['ft']}"] += 1
            if is_somatic:
                counts["ALL"]["germline_leaked_as_somatic"] += 1

        if is_somatic:
            somatic_called_keys.add(key)
            if key in somatic_truth:
                counts[vt]["tp_somatic"] += 1
                counts["ALL"]["tp_somatic"] += 1
                if vt == "INDEL" and is_homopolymer_context(key[0], key[1], seqs):
                    counts["homopolymer_INDEL"]["tp_somatic"] += 1
            else:
                near = vt == "INDEL" and any(abs(tk[1] - key[1]) <= 5 for tk in truth_by_pos[(key[0], vtype(key[2], key[3]))])
                if near:
                    counts[vt]["tp_5bp"] += 1
                    counts["ALL"]["tp_5bp"] += 1
                else:
                    counts[vt]["fp_somatic"] += 1
                    counts["ALL"]["fp_somatic"] += 1
                    fp_somatic.append({"site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "vtype": vt, "t_dp": t_cell["dp"], "t_ao": t_cell["ao"], "t_af": round(t_cell["af"], 4), "t_qval": t_cell["qval"], "n_dp": n_cell["dp"] if n_cell else None, "n_ao": n_cell["ao"] if n_cell else None, "n_gt": n_cell["gt"] if n_cell else None, "in_germline_truth": key in germline_truth, "warns": sorted(rec["warns"]), "sig": rec["sig"]})
        elif is_contam and key in somatic_truth:
            counts[vt]["tp_flagged_contam"] += 1
            counts["ALL"]["tp_flagged_contam"] += 1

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
        elif vt == "INDEL" and any(ck[0] == key[0] and abs(ck[1] - key[1]) <= 5 for ck in somatic_called_keys):
            status_dist_on_truth["SOMATIC_5bp"] += 1
            vaf_strata[vbin]["tp_somatic"] += 1
        elif rec and tumor_sample in rec["samples"]:
            tc = rec["samples"][tumor_sample]
            status_dist_on_truth[tc["status"] if tc["tested_pos"] else f"NOT_CALLED_{tc['ft']}"] += 1
        else:
            status_dist_on_truth["UNEMITTED"] += 1

    mb = hc_bp / 1e6
    out = {}
    for grp in ("ALL", "SNV", "INDEL", "homopolymer_INDEL"):
        c = counts[grp]
        tp = c["tp_somatic"] + c["tp_5bp"]
        tot, fp = c["truth_total"], c["fp_somatic"]
        rp, rlo, rhi = wilson_ci(tp, tot)
        pp, plo, phi = wilson_ci(tp, tp + fp)
        out[grp] = {
            "truth_total": tot, "tp_somatic": tp, "tp_exact": c["tp_somatic"], "tp_5bp": c["tp_5bp"],
            "tp_flagged_contam": c["tp_flagged_contam"], "fp_somatic": fp, "fp_per_mb": round(fp / mb, 3),
            "recall": round(rp, 5), "recall_95": [round(rlo, 5), round(rhi, 5)],
            "precision": round(pp, 5), "precision_95": [round(plo, 5), round(phi, 5)],
            "germline_leaked_as_somatic": c["germline_leaked_as_somatic"],
        }
    out["status_on_somatic_truth"] = dict(status_dist_on_truth)
    out["status_on_germline_truth"] = dict(status_dist_on_germline)
    out["vaf_strata"] = {k: {"truth": v["truth_total"], "tp": v["tp_somatic"], "recall": round(v["tp_somatic"] / v["truth_total"], 4) if v["truth_total"] else 0.0} for k, v in sorted(vaf_strata.items())}
    out["fp_examples"] = fp_somatic[:20]
    return out


def evaluate_cfdna_lbx(records, mix_sample, neg_sample, bg_samples, known_pos, ctr_bed_by_chr, known_neg_bed_by_chr, known_neg_bp, dilution_factor, q0_records=None):
    tp, fn = 0, 0
    vaf_bins, abstain_reasons = defaultdict(Counter), Counter()
    bf_germline = set()
    for key, rec in (q0_records or records).items():
        bfc = rec["samples"].get(neg_sample)
        if bfc and bfc["dp"] >= 50 and bfc["af"] >= 0.35:
            bf_germline.add(key)

    for key, info in known_pos.items():
        if key in bf_germline:
            continue
        exp_vaf = float(info.get("VAF", 0.0)) * dilution_factor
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
        if rec["inv_ref"] or key in known_pos or not in_bed(key[0], key[1], len(key[2]), known_neg_bed_by_chr):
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
        "truth_somatic_non_bf": tot, "tp": tp, "fn": fn, "recall": round(rp, 5), "recall_95": [round(rlo, 5), round(rhi, 5)],
        "sample_bf_fp_count": len(fp_bf), "sample_bf_known_neg_bp": known_neg_bp,
        "sample_bf_fp_per_mb": round(len(fp_bf) / (known_neg_bp / 1e6), 3), "sample_bf_fp_examples": fp_bf[:15],
        "bg_lowvaf_calls_per_donor": round(bg_lowvaf_calls / max(1, len(bg_samples)), 3),
        "abstain_reasons": dict(abstain_reasons),
        "vaf_strata": {k: {"truth": v["truth"], "tp": v["tp"], "recall": round(v["tp"] / v["truth"], 4) if v["truth"] else 0.0} for k, v in sorted(vaf_bins.items())},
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


def export_summary_tsvs(report: dict, out_dir: Path):
    """Export compact, human-readable TSV summary tables alongside validation_summary.json."""
    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "summary_cohort1_germline.tsv").open("w") as fh:
        fh.write("run_id\tsnv_recall\tsnv_fp\tindel_recall\tindel_fp\tall_recall\tall_fp_per_mb\tdosage_concordance\tnygc_50donor_carrier_recall\n")
        for arm, val in report.get("cohort1", {}).items():
            if not isinstance(val, dict) or "giab_hg001" not in val:
                continue
            g, n = val["giab_hg001"], val["nygc_50donors"].get("ALL", {})
            fh.write(f"{arm}\t{g['SNV']['recall']}\t{g['SNV']['fp']}\t{g['INDEL']['recall']}\t{g['INDEL']['fp']}\t{g['ALL']['recall']}\t{g['ALL']['fp_per_mb']}\t{g['dosage']['exact_concordance']}\t{n.get('carrier_recall', '')}\n")

    with (out_dir / "summary_cohort2_somatic.tsv").open("w") as fh:
        fh.write("cohort\trun_id\tsnv_recall\tindel_recall\tall_recall\tsomatic_fp\tfp_per_mb\tgermline_leaked_somatic\n")
        for coh_key in ("cohort2a", "cohort2b"):
            for arm, val in report.get(coh_key, {}).items():
                if not isinstance(val, dict) or "ALL" not in val:
                    continue
                fh.write(f"{coh_key}\t{arm}\t{val['SNV']['recall']}\t{val['INDEL']['recall']}\t{val['ALL']['recall']}\t{val['ALL']['fp_somatic']}\t{val['ALL']['fp_per_mb']}\t{val['ALL']['germline_leaked_as_somatic']}\n")

    with (out_dir / "summary_cohort3_cfdna.tsv").open("w") as fh:
        fh.write("run_id\ttruth_variants\ttp\trecall\tsample_bf_fp\tsample_bf_fp_per_mb\tbg_lowvaf_calls_per_donor\n")
        for arm, val in report.get("cohort3", {}).items():
            if not isinstance(val, dict) or "recall" not in val:
                continue
            fh.write(f"{arm}\t{val['truth_somatic_non_bf']}\t{val['tp']}\t{val['recall']}\t{val['sample_bf_fp_count']}\t{val['sample_bf_fp_per_mb']}\t{val['bg_lowvaf_calls_per_donor']}\n")

    with (out_dir / "summary_runtime.tsv").open("w") as fh:
        fh.write("task_id\tengine\tsolver\tthreads\twall_sec\tmax_rss_kb\tn_emitted_records\n")
        for tid, m in sorted(report.get("runtime_and_memory", {}).items()):
            fh.write(f"{tid}\t{m.get('engine')}\t{m.get('solver')}\t{m.get('threads')}\t{m.get('wall_sec')}\t{m.get('max_rss_kb')}\t{m.get('n_emitted_records')}\n")


def self_test():
    seqs = {"chr1": "ACGTAAAAACGT"}
    assert normalize_allele("chr1", 6, "AA", "A", seqs) == ("chr1", 4, "TA", "T")
    p, lo, hi = wilson_ci(95, 100)
    assert 0.88 < lo < p == 0.95 < hi < 0.98
    assert in_bed("chr1", 15, 1, {"chr1": [(10, 20)]}) and not in_bed("chr1", 21, 1, {"chr1": [(10, 20)]})
    print("evaluate.py self-test OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--from-json", type=Path, help="Export TSV summary tables directly from an existing validation_summary.json")
    ap.add_argument("--work-dir", type=Path, help="Workspace containing targets, public_data/normalized_truth, and runs")
    ap.add_argument("--reference", type=Path, help="Indexed GRCh38 FASTA")
    ap.add_argument("--out-dir", type=Path, required=False, default=Path(__file__).resolve().parent / "results")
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
    norm = args.work_dir / "public_data/normalized_truth"
    targets = args.work_dir / "targets"
    runs = args.work_dir / "runs"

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
        del recs
    del c1_q0_compat

    c2a_hc_bed, c2a_hc_bp = load_bed_intervals(targets / "final_c2a_core2000_seqc2_hc_hg38.bed")
    c2a_som_truth = load_somatic_truth(norm / "seqc2_c2a_somatic_norm.vcf.gz", c2a_hc_bed, seqs)
    c2a_gl_truth = {k: v for k, v in load_somatic_truth(norm / "hcc1395bl_c2a_germline_norm.vcf.gz", c2a_hc_bed, seqs).items() if k not in c2a_som_truth}
    _, c2a_q0_compat = parse_needlestack_vcf(runs / "c2a_std_v2_compat_q0/calls.vcf", seqs)
    for arm in ["c2a_std_v1_default", "c2a_std_v1_matched", "c2a_std_v2_compat", "c2a_std_v2_legacy", "c2a_std_v2_profile", "c2a_std_v2_compat_extra", "c2a_shared_v1_matched", "c2a_shared_v2_compat", "c2a_shared_v2_profile", "c2a_lownorm_v1_matched", "c2a_lownorm_v2_compat", "c2a_lownorm_v2_profile", "c2a_strictsb_v1_matched", "c2a_strictsb_v2_compat", "c2a_strictsb_v2_profile"]:
        _, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
        if recs:
            n_sm = "HCC1395BL_WES_N1_15x" if "lownorm" in arm else "HCC1395BL_WES_N1"
            report["cohort2a"][arm] = evaluate_somatic_paired(recs, "HCC1395_WES_T1", n_sm, c2a_som_truth, c2a_gl_truth, c2a_hc_bed, c2a_hc_bp, seqs, c2a_q0_compat)
        del recs
    del c2a_q0_compat

    c2b_hc_bed, c2b_hc_bp = load_bed_intervals(targets / "final_c2b_seqc2_hc_hg38.bed")
    c2b_som_truth = load_somatic_truth(norm / "seqc2_c2b_somatic_norm.vcf.gz", c2b_hc_bed, seqs)
    for pur in ["0pct", "5pct", "10pct", "20pct", "50pct", "100pct"]:
        _, q0_p = parse_needlestack_vcf(runs / f"c2b_{pur}_v2_compat_q0/calls.vcf", seqs)
        for slv in ["v1_default", "v1_matched", "v2_compat", "v2_legacy", "v2_profile"]:
            arm = f"c2b_{pur}_{slv}"
            _, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
            if recs or (runs / arm / "metrics.json").exists():
                report["cohort2b"][arm] = evaluate_somatic_paired(recs, f"HCC1395_SPP_{pur}", "HCC1395BL_WGS_N1", {} if pur == "0pct" else c2b_som_truth, {}, c2b_hc_bed, c2b_hc_bp, seqs, q0_p)

    c3_ctr_bed, _ = load_bed_intervals(targets / "final_c3_avenio_ctr_hg38.bed")
    c3_neg_bed, c3_neg_bp = load_bed_intervals(targets / "final_c3_avenio_known_neg_hg38.bed")
    c3_kp = load_somatic_truth(norm / "seqc2_c3_known_positives_norm.vcf.gz", c3_ctr_bed, seqs)
    for mix_tag, mix_sm, nom_dil in [("Ep", "SEQC2_SampleEp_lowVAF", 0.20), ("Df", "SEQC2_SampleDf_ultralowVAF", 0.04)]:
        _, q0_c3 = parse_needlestack_vcf(runs / f"c3a_{mix_tag}_v2_compat_q0/calls.vcf", seqs)
        slv_list = ["v1_default", "v1_matched", "v2_compat", "v2_legacy", "v2_profile", "v2_compat_extra", "v2_profile_extra"]
        if mix_tag == "Df":
            slv_list += ["rehdr_v1_matched", "rehdr_v2_compat"]
        for slv in slv_list:
            arm = f"c3a_{mix_tag}_{slv}"
            sm_list, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
            if recs:
                report["cohort3"][arm] = evaluate_cfdna_lbx(recs, mix_sm, "SEQC2_SampleBf_0pct", [s for s in sm_list if s.startswith("LIBIO_")], c3_kp, c3_ctr_bed, c3_neg_bed, c3_neg_bp, nom_dil, q0_c3)
            del recs
        del q0_c3

    for label, arm, sm, tkeys, cbed, mode in [
        ("c1_giab_compat", "c1_full_v2_compat", "NA12878", set(giab_truth.keys()), c1_hc_bed, "germline"),
        ("c1_giab_profile", "c1_full_v2_profile", "NA12878", set(giab_truth.keys()), c1_hc_bed, "germline"),
        ("c2a_wes_compat", "c2a_std_v2_compat", "HCC1395_WES_T1", set(c2a_som_truth.keys()), c2a_hc_bed, "somatic"),
        ("c2a_wes_profile", "c2a_std_v2_profile", "HCC1395_WES_T1", set(c2a_som_truth.keys()), c2a_hc_bed, "somatic"),
        ("c2b_100pct_compat", "c2b_100pct_v2_compat", "HCC1395_SPP_100pct", set(c2b_som_truth.keys()), c2b_hc_bed, "somatic"),
        ("c2b_100pct_profile", "c2b_100pct_v2_profile", "HCC1395_SPP_100pct", set(c2b_som_truth.keys()), c2b_hc_bed, "somatic"),
        ("c3a_Ep_compat", "c3a_Ep_v2_compat", "SEQC2_SampleEp_lowVAF", set(c3_kp.keys()), c3_ctr_bed, "cfdna_lowvaf"),
        ("c3a_Ep_profile", "c3a_Ep_v2_profile", "SEQC2_SampleEp_lowVAF", set(c3_kp.keys()), c3_ctr_bed, "cfdna_lowvaf"),
    ]:
        _, recs = parse_needlestack_vcf(runs / arm / "calls.vcf", seqs)
        if recs:
            report["warnings"][label] = evaluate_warning_diagnostics(recs, sm, tkeys, cbed, mode)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    (args.out_dir / "validation_summary.json").write_text(json.dumps(report, indent=2))
    export_summary_tsvs(report, args.out_dir)
    print(f"Wrote validation_summary.json and TSV tables to {args.out_dir}")


if __name__ == "__main__":
    main()
