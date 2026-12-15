#!/usr/bin/env python3
"""Issue #201 independent solver, stratification, matched-FP, abstention, and dosage evaluations (Python 3.10+, stdlib only)."""

import argparse
import bisect
import functools
import gc
import gzip
import json
import math
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent

QVAL_SWEEP = [10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 80.0, 90.0, 100.0, 120.0, 150.0]


# ---------------------------------------------------------------------------
# 1. Exact regularized incomplete beta, NB tail, and Power::score (model.cpp)
# ---------------------------------------------------------------------------

def _betacf(a: float, b: float, x: float) -> float:
    fpmin = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, 401):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-15:
            break
    return h


def ibeta(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta I_x(a, b) matching boost::math::ibeta to ~1e-14."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lbeta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    log_bt = a * math.log(x) + b * math.log1p(-x) - lbeta
    bt = math.exp(log_bt) if log_bt > -740.0 else 0.0
    if bt == 0.0:
        return 0.0 if x < (a + 1.0) / (a + b + 2.0) else 1.0
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def ibetac(a: float, b: float, x: float) -> float:
    """Complement 1 - I_x(a, b) = I_{1-x}(b, a) without catastrophic cancellation."""
    return ibeta(b, a, 1.0 - x)


def nb_tail(y: int, mu: float, sigma: float) -> float:
    """Inclusive NB upper tail P(Y >= y) matching src/model.cpp:tail."""
    if y <= 0:
        return 1.0
    if mu <= 0.0:
        return 0.0
    r = 1.0 / sigma
    if mu > r:
        return ibetac(r, float(y), r / (mu + r))
    return ibeta(float(y), r, mu / (mu + r))


@functools.lru_cache(maxsize=65536)
def _power_quantile_count(dp: int, af: float, sigma_normal: float) -> int:
    """First-percentile hypothetical count under the germline (af < 0) or somatic binomial alternative."""
    lo, hi = 0, dp
    while lo < hi:
        mid = lo + (hi - lo) // 2
        if af < 0.0:
            cdf = ibeta(1.0 / sigma_normal, float(mid + 1), 1.0 / (1.0 + sigma_normal * 0.5 * dp))
        else:
            cdf = ibetac(float(mid + 1), float(dp - mid), af)
        if cdf < 0.01:
            lo = mid + 1
        else:
            hi = mid
    return lo


class PowerCalc:
    """Exact Python mirror of ns::Power (src/model.cpp:532-576)."""

    def __init__(self, error: float, sigma: float, p_adjust: str = "none", sample_depths_and_counts=None):
        self.error = error
        self.sigma = sigma
        self.p_adjust = p_adjust
        self.sorted_p: list[float] = []
        self.prefix: list[float] = []
        if p_adjust == "bh" and sample_depths_and_counts is not None:
            raw_p = [
                1.0 if dp <= 0 else nb_tail(k, dp * error, sigma)
                for dp, k in sample_depths_and_counts
            ]
            raw_p.sort()
            self.sorted_p = raw_p
            self.prefix = [0.0] * (len(raw_p) + 1)
            n = len(raw_p)
            for i, pv in enumerate(raw_p):
                self.prefix[i + 1] = max(self.prefix[i], pv * (n + 1 - i))

    def score(self, dp: int, af: float, sigma_normal: float = 0.1) -> float:
        if dp <= 0 or self.sigma <= 0.0:
            return 0.0
        lo = _power_quantile_count(dp, af, sigma_normal)
        mu = dp * self.error
        if mu <= 0.0:
            return 0.0 if lo == 0 else 3000.0
        p = nb_tail(lo, mu, self.sigma)
        if p < 1e-300:
            r = 1.0 / self.sigma
            y = float(lo)
            logmass = (
                math.lgamma(y + r) - math.lgamma(y + 1.0) - math.lgamma(r)
                - r * math.log1p(mu / r) - y * math.log1p(r / mu)
            )
            s_val, term, ratio = 1.0, 1.0, mu / (mu + r)
            for _ in range(10000):
                if term <= 1e-15 * s_val:
                    break
                term *= ratio * (y + r) / (y + 1.0)
                s_val += term
                y += 1.0
            factor = s_val * (len(self.sorted_p) + 1) if self.p_adjust == "bh" else s_val
            return (-10.0 / math.log(10.0)) * (logmass + math.log(factor))
        if self.p_adjust != "bh":
            return 0.0 if p >= 1.0 else -10.0 * math.log10(p)
        rank = bisect.bisect_left(self.sorted_p, p)
        n = len(self.sorted_p)
        adjusted = min(1.0, max(self.prefix[rank], p * (n + 1 - rank)))
        return 0.0 if adjusted >= 1.0 else -10.0 * math.log10(adjusted)


# ---------------------------------------------------------------------------
# 2. Exact strand bias, genotype dosage, and paired STATUS classifier
# ---------------------------------------------------------------------------

def compute_sor(ref_plus: int, ref_minus: int, alt_plus: int, alt_minus: int) -> float:
    """Exact mirror of Bias::sor in src/variants.cpp:58-73."""
    a, b, c, d = float(ref_plus), float(ref_minus), float(alt_plus), float(alt_minus)
    if a and b and (c or d):
        if c and d:
            odds = (a * d) / (b * c)
            return math.log((odds + 1.0 / odds) * (min(a, b) / max(a, b)) * (max(c, d) / min(c, d)))
        return 99.0
    if (a and d) or (b and c):
        same = c if a else d
        opposite = d if a else c
        return 2.0 * math.log(max(1.0, opposite / same)) if same else 99.0
    return -1.0


def _esc_donor_name(sm: str) -> str:
    return sm.replace("%", "%25").replace("=", "%3D")


def _load_q0_sb_lookup(q0_sb_vcf: Path | None) -> dict[tuple[str, int, str, str], list[tuple[int, int, int, int]]]:
    sb_lookup: dict[tuple[str, int, str, str], list[tuple[int, int, int, int]]] = {}
    if q0_sb_vcf and q0_sb_vcf.exists():
        op_q0 = gzip.open if q0_sb_vcf.suffix == ".gz" else open
        with op_q0(q0_sb_vcf, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                fmt = p[8].split(":")
                if "SB" not in fmt:
                    break
                i_sb = fmt.index("SB")
                sbs = []
                for cell in p[9:]:
                    toks = cell.split(":")
                    raw_sb = toks[i_sb] if i_sb < len(toks) else "0,0,0,0"
                    sp = raw_sb.split(",")
                    sbs.append(tuple(int(x) if x.lstrip("-").isdigit() else 0 for x in sp[:4]) if len(sp) == 4 else (0, 0, 0, 0))
                sb_lookup[(p[0], int(p[1]), p[3], p[4])] = sbs
    return sb_lookup


def parse_raw_annotated_vcf(
    ann_vcf: Path,
    q0_sb_vcf: Path | None,
    seqs: dict,
    normalize_fn,
    preloaded_sb_lookup: dict | None = None,
) -> tuple[list[str], dict]:
    """Load an `annotate` or `q0` VCF preserving raw counts, strand tuples, fit parameters, and QVAL bounds."""
    if not ann_vcf.exists():
        return [], {}
    ann_has_sb = False
    opener_chk = gzip.open if ann_vcf.suffix == ".gz" else open
    with opener_chk(ann_vcf, "rt") as fh_chk:
        for ln in fh_chk:
            if not ln.startswith("#") and ln.strip():
                p_chk = ln.split("\t", 9)
                ann_has_sb = len(p_chk) >= 9 and ("SB" in p_chk[8].split(":"))
                break

    if ann_has_sb:
        sb_lookup: dict[tuple[str, int, str, str], list[tuple[int, int, int, int]]] = {}
    elif preloaded_sb_lookup is not None:
        sb_lookup = preloaded_sb_lookup
    else:
        sb_lookup = _load_q0_sb_lookup(q0_sb_vcf)

    samples: list[str] = []
    raw_sites: dict = {}
    opener = gzip.open if ann_vcf.suffix == ".gz" else open
    with opener(ann_vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            chrom, pos_s, _, ref, alt, _, _, info_s, fmt_s = p[:9]
            pos_i = int(pos_s)
            norm_key = normalize_fn(chrom, pos_i, ref, alt, seqs)
            info = {}
            for kv in info_s.split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    info[k] = v
                elif kv and kv != ".":
                    info[kv] = True
            warns = set(str(info.get("WARN", "")).replace(",", "/").split("/")) - {"", "."}
            inv_ref = "INV_REF" in warns
            fit_status = str(info.get("FIT", ".")).split(",")[0]
            err_s = str(info.get("ERR", ".")).split(",")[0]
            sig_s = str(info.get("SIG", ".")).split(",")[0]
            err = float(err_s) if err_s not in (".", "NA", "NaN") else None
            sig = float(sig_s) if sig_s not in (".", "NA", "NaN") else None
            has_fit = err is not None and sig is not None and sig > 0.0

            alt_fits: list[tuple[float, float]] = []
            of_str = str(info.get("OTHER_FITS", ".")).split(",")[0]
            if of_str not in ("", "."):
                for item in of_str.split("/"):
                    sep = "|" if "|" in item else (":" if ":" in item else None)
                    if sep is not None:
                        es, ss = item.split(sep, 1)
                        try:
                            alt_fits.append((float(es), float(ss)))
                        except ValueError:
                            pass

            fmt = fmt_s.split(":")
            f_idx = {k: i for i, k in enumerate(fmt)}
            q_tag = "QVAL_INV" if inv_ref and "QVAL_INV" in f_idx else ("QVAL" if "QVAL" in f_idx else "QVAL_INV")
            has_ad = "AD" in f_idx
            has_ro_ao = "RO" in f_idx and "AO" in f_idx
            has_sb = "SB" in f_idx
            fallback_sbs = sb_lookup.get((chrom, pos_i, ref, alt))

            obs_cells = []
            for idx_s, cell_s in enumerate(p[9:]):
                vals = cell_s.split(":")

                def gf(tag, d="."):
                    ii = f_idx.get(tag)
                    return vals[ii] if ii is not None and ii < len(vals) else d

                dp_s = gf("DP", "0")
                dp = int(dp_s) if dp_s.isdigit() else 0
                if has_ro_ao:
                    ro_s, ao_s = gf("RO", "0"), gf("AO", "0")
                    ro = int(ro_s) if ro_s.isdigit() else 0
                    ao = int(ao_s) if ao_s.isdigit() else 0
                elif has_ad:
                    adp = gf("AD", "0,0").split(",")
                    ro = int(adp[0]) if len(adp) >= 2 and adp[0].isdigit() else 0
                    ao = int(adp[1]) if len(adp) >= 2 and adp[1].isdigit() else 0
                    dp = max(dp, ro + ao) if dp > 0 or (ro + ao) > 0 else 0
                else:
                    ro, ao = 0, 0

                if has_sb:
                    sp = gf("SB", "0,0,0,0").split(",")
                    sb_t = tuple(int(x) if x.lstrip("-").isdigit() else 0 for x in sp[:4]) if len(sp) == 4 else (0, 0, 0, 0)
                elif fallback_sbs and idx_s < len(fallback_sbs):
                    sb_t = fallback_sbs[idx_s]
                else:
                    sb_t = (0, 0, 0, 0)

                def tf(s_val, d=0.0):
                    try:
                        return float(s_val) if s_val not in (".", "NA", "NaN") else d
                    except ValueError:
                        return d

                qv = tf(gf(q_tag, "0"), 0.0)
                qlo = tf(gf("QVAL_LO", "."), qv) if gf("QVAL_LO", ".") not in (".", "NA", "NaN") else qv
                qhi = tf(gf("QVAL_HI", "."), qv) if gf("QVAL_HI", ".") not in (".", "NA", "NaN") else qv
                cell_sor = compute_sor(sb_t[2], sb_t[3], sb_t[0], sb_t[1]) if inv_ref else compute_sor(sb_t[0], sb_t[1], sb_t[2], sb_t[3])
                obs_cells.append({
                    "dp": dp, "ro": ro, "ao": ao, "sb": sb_t, "sor": cell_sor,
                    "qval": qv, "q_lo": qlo, "q_hi": qhi,
                })

            raw_sites[norm_key] = {
                "raw_pos": pos_i,
                "raw_ref": ref,
                "raw_alt": alt,
                "is_snv": len(ref) == 1 and len(alt) == 1,
                "info": info,
                "warns": warns,
                "inv_ref": inv_ref,
                "fit_status": fit_status,
                "has_fit": has_fit,
                "err": err,
                "sig": sig,
                "alt_fits": alt_fits,
                "max_q": max((c["qval"] for c in obs_cells), default=0.0) if has_fit else 0.0,
                "max_q_hi": max((c["q_hi"] for c in obs_cells), default=0.0) if has_fit else 0.0,
                "cells": obs_cells,
            }
    return samples, raw_sites


def classify_raw_sites(
    samples: list[str],
    raw_sites: dict,
    threshold: float = 65.0,
    sb_snv: float = 4.0,
    sb_indel: float = 10.0,
    legacy_gt: bool = False,
    p_adjust: str = "none",
    pairs: list[tuple[str, str]] | None = None,
    power_af: float = -1.0,
    normal_sigma: float = 0.1,
    emit_all_candidates: bool = False,
    skip_power: bool = False,
    only_samples: set[str] | None = None,
) -> dict:
    """Exact Python mirror of src/variants.cpp:variant() + classify() returning evaluate.py-compatible records."""
    sm_to_idx = {sm: i for i, sm in enumerate(samples)}
    idx_pairs: list[tuple[int, int]] = []
    for t_sm, n_sm in (pairs or []):
        ti = sm_to_idx.get(t_sm, -1)
        ni = sm_to_idx.get(n_sm, -1)
        if ti >= 0 or ni >= 0:
            idx_pairs.append((ti, ni))

    n_samp = len(samples)
    out_records = {}
    failed_statuses = {"UNRESOLVED", "NO_BACKGROUND"}

    for key, site in raw_sites.items():
        has_fit = site["has_fit"]
        fit_failed = site["fit_status"] in failed_statuses
        inv_ref = site["inv_ref"]
        cells = site["cells"]
        if not has_fit and not emit_all_candidates and not fit_failed:
            continue
        best = site["max_q"]
        if not emit_all_candidates and has_fit and site["max_q_hi"] < threshold:
            continue

        sb_limit = sb_snv if site["is_snv"] else sb_indel
        states = []
        sors = []
        called = 0
        covered = 0
        conflicts = False
        strand_rejected = False
        best_call = 0.0

        for c in cells:
            dp = c["dp"]
            sor = c.get("sor")
            if sor is None:
                rf, rr, af_c, ar_c = c["sb"]
                sor = compute_sor(af_c, ar_c, rf, rr) if inv_ref else compute_sor(rf, rr, af_c, ar_c)
            sors.append(sor)
            lo, hi = (c["q_lo"], c["q_hi"]) if has_fit else (0.0, 0.0)
            p_ok = has_fit and dp > 0 and lo >= threshold
            c_ok = p_ok and (sor <= sb_limit)
            if dp == 0:
                st = "NoDepth"
            elif not has_fit:
                st = "NoFit"
            elif p_ok:
                st = "Positive" if c_ok else "StrandBias"
                if not c_ok:
                    strand_rejected = True
            elif hi >= threshold:
                st = "ModelConflict"
                conflicts = True
            else:
                st = "Negative"
            states.append(st)
            covered += dp > 0
            if c_ok:
                called += 1
                best_call = max(best_call, lo)

        if not called and not emit_all_candidates and not conflicts and not fit_failed:
            continue

        statuses = ["."] * n_samp
        powers_out = [0.0] * n_samp
        if has_fit and (not skip_power or idx_pairs):
            dp_k = [(c["dp"], c["ro"] if inv_ref else c["ao"]) for c in cells] if p_adjust == "bh" else None
            p_models = [PowerCalc(site["err"], site["sig"], p_adjust, dp_k)]
            for ae, asig in site["alt_fits"]:
                p_models.append(PowerCalc(ae, asig, p_adjust, dp_k))

            af_target = [power_af] * n_samp
            matched_norm = [-1] * n_samp
            for ti, ni in idx_pairs:
                if ni >= 0:
                    af_target[ni] = -1.0
                if ti >= 0:
                    matched_norm[ti] = ni
                    af_target[ti] = -1.0 if (ni >= 0 and states[ni] == "Positive") else (0.01 if power_af < 0.0 else power_af)

            p_cache: dict[tuple[int, float], float] = {}
            for i, c in enumerate(cells):
                ck = (c["dp"], af_target[i])
                p_sc = p_cache.get(ck)
                if p_sc is None:
                    p_sc = min(pm.score(c["dp"], af_target[i], normal_sigma) for pm in p_models)
                    p_cache[ck] = p_sc
                powers_out[i] = p_sc
                if states[i] == "Negative" and p_sc < threshold:
                    states[i] = "LowPower"

            for ti, ni in idx_pairs:
                t_pos = ti >= 0 and states[ti] == "Positive"
                n_pos = ni >= 0 and states[ni] == "Positive"
                if not t_pos and not n_pos:
                    continue
                if n_pos:
                    t_neg = ti >= 0 and states[ti] == "Negative"
                    st_str = "GERMLINE_CONFIRMED" if t_pos else ("GERMLINE_UNCONFIRMED" if t_neg else "GERMLINE_UNCONFIRMABLE")
                    if ti >= 0:
                        statuses[ti] = st_str
                    if t_pos or statuses[ni] == "." or (t_neg and statuses[ni] == "GERMLINE_UNCONFIRMABLE"):
                        statuses[ni] = st_str
                elif ni >= 0 and states[ni] == "Negative":
                    statuses[ti] = "SOMATIC"
                else:
                    if ti >= 0:
                        statuses[ti] = "UNKNOWN"
                    if ni >= 0:
                        statuses[ni] = "UNKNOWN"

            donors = [
                i for i in range(n_samp)
                if states[i] in ("StrandBias", "ModelConflict") or (states[i] == "Positive" and statuses[i] != "SOMATIC")
            ]
            for ti, ni in idx_pairs:
                if ti < 0 or statuses[ti] != "SOMATIC":
                    continue
                others = "".join(f"_{_esc_donor_name(samples[i])}" for i in donors if matched_norm[i] != ni)
                if others:
                    statuses[ti] = "POSSIBLE_CONTAMINATION_FROM" + others

        if called:
            rec_flt = "PASS"
        elif not has_fit:
            rec_flt = "NoFit"
        elif not conflicts and not strand_rejected:
            rec_flt = "LowQVAL"
        else:
            flts = []
            if conflicts:
                flts.append("ModelConflict")
            if strand_rejected:
                flts.append("StrandBias")
            rec_flt = ";".join(flts)

        per_sample = {}
        err_clamped = min(0.05, max(1e-3, site["err"])) if has_fit else 1e-3
        log_hom = math.log(2.0 * (1.0 - err_clamped))
        log_err = math.log(2.0 * err_clamped)

        for i, sm in enumerate(samples):
            if only_samples is not None and sm not in only_samples:
                continue
            c = cells[i]
            st = states[i]
            ft = "PASS" if st in ("Positive", "Negative") else st
            copies = 2 if inv_ref else 0
            if st == "Positive":
                k_cnt = c["ro"] if inv_ref else c["ao"]
                if legacy_gt:
                    copies = 1 if k_cnt < 0.75 * c["dp"] else (2 - copies)
                else:
                    llr = k_cnt * log_hom + (c["dp"] - k_cnt) * log_err
                    copies = (2 - copies) if llr >= 0.0 else 1
            if st not in ("Positive", "Negative"):
                gt = "./."
                alt_dosage = None
            else:
                gt = "0/0" if copies == 0 else ("0/1" if copies == 1 else "1/1")
                alt_dosage = copies
            tested_pos = ft == "PASS" and ((not inv_ref and alt_dosage in (1, 2)) or (inv_ref and alt_dosage in (0, 1)))
            rf, rr, af_c, ar_c = c["sb"]
            per_sample[sm] = {
                "gt": gt,
                "ft": ft,
                "alt_dosage": alt_dosage,
                "tested_pos": tested_pos,
                "qval": c["qval"],
                "q_lo": c["q_lo"],
                "q_hi": c["q_hi"],
                "dp": c["dp"],
                "ro": c["ro"],
                "ao": c["ao"],
                "af": (c["ao"] / c["dp"]) if c["dp"] > 0 else 0.0,
                "sor": sors[i],
                "qmin": powers_out[i],
                "status": statuses[i],
                "sb": f"{rf},{rr},{af_c},{ar_c}",
            }

        out_records[key] = {
            "raw_pos": site["raw_pos"],
            "raw_ref": site["raw_ref"],
            "raw_alt": site["raw_alt"],
            "qual": (best_call if called else best) if has_fit else None,
            "filter": rec_flt,
            "info": site["info"],
            "warns": site["warns"],
            "inv_ref": inv_ref,
            "fit_status": site["fit_status"],
            "sig": site["sig"],
            "err": site["err"],
            "samples": per_sample,
        }
    return out_records


# ---------------------------------------------------------------------------
# 3. Direct-call vs annotate-reconstruction parity verifier (Section 4.1)
# ---------------------------------------------------------------------------

def verify_reconstruction_parity(direct_recs: dict, recon_recs: dict) -> dict:
    """Compare sample-level positive calls, GT, FT, and paired STATUS across all alleles."""
    all_keys = sorted(set(direct_recs.keys()) | set(recon_recs.keys()))
    c = Counter()
    mismatch_examples = []
    for key in all_keys:
        rd = direct_recs.get(key)
        rr = recon_recs.get(key)
        if rd is None or rr is None:
            c["record_presence_diff"] += 1
            if len(mismatch_examples) < 10:
                mismatch_examples.append({"site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}", "direct_present": rd is not None, "recon_present": rr is not None})
            continue
        c["shared_records"] += 1
        for sm, cd in rd["samples"].items():
            cr = rr["samples"][sm]
            c["total_sample_cells"] += 1
            if cd["tested_pos"] == cr["tested_pos"]:
                c["pos_decision_match"] += 1
            else:
                c["pos_decision_diff"] += 1
            if cd["gt"] == cr["gt"]:
                c["gt_match"] += 1
            else:
                c["gt_diff"] += 1
            if cd["ft"] == cr["ft"]:
                c["ft_match"] += 1
            else:
                c["ft_diff"] += 1
            if cd["status"] == cr["status"]:
                c["status_match"] += 1
            else:
                c["status_diff"] += 1
            if (cd["tested_pos"], cd["gt"], cd["ft"], cd["status"]) != (cr["tested_pos"], cr["gt"], cr["ft"], cr["status"]):
                if len(mismatch_examples) < 10:
                    mismatch_examples.append({
                        "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}",
                        "sample": sm,
                        "direct": [cd["gt"], cd["ft"], cd["status"], round(cd["qval"], 3), round(cd["qmin"], 3)],
                        "recon": [cr["gt"], cr["ft"], cr["status"], round(cr["qval"], 3), round(cr["qmin"], 3)],
                    })
    tot = c["total_sample_cells"]
    return {
        "shared_records": c["shared_records"],
        "record_presence_diff": c["record_presence_diff"],
        "total_sample_cells": tot,
        "pos_decision_concordance": round(c["pos_decision_match"] / tot, 7) if tot else None,
        "gt_concordance": round(c["gt_match"] / tot, 7) if tot else None,
        "ft_concordance": round(c["ft_match"] / tot, 7) if tot else None,
        "status_concordance": round(c["status_match"] / tot, 7) if tot else None,
        "counts": dict(c),
        "mismatch_examples": mismatch_examples,
    }


# ---------------------------------------------------------------------------
# 4. Site-level extra-robust, sparse-support, and dispersion helpers (4.2)
# ---------------------------------------------------------------------------

def site_covariates_from_raw(site: dict | None, min_dp: int = 30, extra_af: float = 0.20, extra_max: float = 0.50, extra_enabled: bool = True) -> dict:
    """Compute common-denominator site covariates accounting for INV_REF and extra-robust eligibility vs actual exclusion."""
    if site is None:
        return {
            "emitted": False,
            "sig_regime": "unemitted",
            "eligible_excl_frac": None,
            "actual_excl_bin": "unemitted",
            "bg_support_bin": "unemitted",
        }
    sig = site["sig"]
    if not site["has_fit"] or sig is None:
        sig_reg = f"no_fit_{site['fit_status']}"
    elif sig <= 0.00105:
        sig_reg = "1_lower_bound_0.001"
    elif sig >= 9.9:
        sig_reg = "3_upper_bound_ge9.9"
    else:
        sig_reg = "2_interior"

    inv = site["inv_ref"]
    dp_elig = [c for c in site["cells"] if c["dp"] > min_dp]
    n_elig = len(dp_elig)
    if n_elig == 0:
        return {
            "emitted": True,
            "sig_regime": sig_reg,
            "eligible_excl_frac": 0.0,
            "actual_excl_bin": "0_none_excluded",
            "bg_support_bin": "0_zero_background",
        }

    # Rare-allele count is RO under INV_REF, AO otherwise (matching model.cpp inversion and strict > thresholds).
    hi_af = [c for c in dp_elig if ((c["ro"] if inv else c["ao"]) / c["dp"]) > extra_af]
    elig_frac = len(hi_af) / n_elig
    actually_excluded = extra_enabled and ("EXTRA_ROBUST_GL" in site["warns"])
    if not actually_excluded or len(hi_af) == 0:
        excl_bin = "4_above_extra_max_not_excluded" if (extra_enabled and elig_frac > extra_max) else "0_none_excluded"
        bg_cells = dp_elig
    else:
        if elig_frac <= 0.10:
            excl_bin = "1_excluded_le10pct"
        elif elig_frac <= 0.25:
            excl_bin = "2_excluded_10_25pct"
        else:
            excl_bin = "3_excluded_25_50pct"
        hi_ids = {id(c) for c in hi_af}
        bg_cells = [c for c in dp_elig if id(c) not in hi_ids]

    # Among retained background samples, count how many carry >=1 rare-allele read (excluding the top carrier when not excluded).
    rare_counts = sorted((c["ro"] if inv else c["ao"]) for c in bg_cells)
    if not actually_excluded and rare_counts:
        # When extra-robust did not exclude carriers, background support outside the primary putative carrier excludes the top sample.
        bg_nonzero = sum(1 for x in rare_counts[:-1] if x > 0)
    else:
        bg_nonzero = sum(1 for x in rare_counts if x > 0)
    if bg_nonzero == 0:
        bg_bin = "0_zero_background"
    elif bg_nonzero == 1:
        bg_bin = "1_single_support"
    elif bg_nonzero <= 3:
        bg_bin = "2_low_support_2_3"
    else:
        bg_bin = "3_dense_support_ge4"

    return {
        "emitted": True,
        "sig_regime": sig_reg,
        "eligible_excl_frac": round(elig_frac, 4),
        "actual_excl_bin": excl_bin,
        "bg_support_bin": bg_bin,
    }


def classify_truth_outcome_germline(rec: dict | None, raw_site: dict | None, sample: str, true_dosage: int) -> str:
    """Mutually exclusive outcome partition for a true germline carrier (Section 4.4)."""
    if rec is None and raw_site is None:
        return "Unemitted"
    if rec is None and raw_site is not None:
        if not raw_site["has_fit"]:
            return f"NoFit_{raw_site['fit_status']}"
        return "PoweredNegative_or_LowPower_UnemittedAtThreshold"
    cell = rec["samples"].get(sample)
    if cell is None:
        return "Unemitted"
    inv = rec["inv_ref"]
    called_alt = (not inv and cell["tested_pos"] and cell["alt_dosage"] in (1, 2)) or (
        inv and cell["alt_dosage"] in (1, 2) and rec["filter"] in ("PASS", ".")
    )
    if called_alt:
        return "CorrectPositive_ExactDosage" if cell["alt_dosage"] == true_dosage else "CorrectPositive_DosageError"
    ft = cell["ft"]
    if ft == "NoFit" or rec["filter"] == "NoFit":
        fs = rec.get("fit_status") or str(rec["info"].get("FIT", "UNKNOWN")).split(",")[0]
        return f"NoFit_{fs}"
    if "ModelConflict" in ft:
        return "ModelConflict"
    if "StrandBias" in ft:
        return "StrandBias"
    if "LowPower" in ft or cell["gt"] == "./.":
        return "LowPower"
    if ft == "NoDepth" or cell["dp"] == 0:
        return "NoDepth"
    return "PoweredNegative"


def classify_truth_outcome_somatic(rec: dict | None, raw_site: dict | None, tumor_sm: str, normal_sm: str | None) -> str:
    """Mutually exclusive outcome partition for a true somatic variant (Section 4.4)."""
    if rec is None and raw_site is None:
        return "Unemitted"
    if rec is None and raw_site is not None:
        if not raw_site["has_fit"]:
            return f"NoFit_{raw_site['fit_status']}"
        return "BelowThreshold_NotEmitted"
    tc = rec["samples"].get(tumor_sm)
    nc = rec["samples"].get(normal_sm) if normal_sm else None
    if tc is None:
        return "Unemitted"
    if tc["ft"] == "NoFit" or rec["filter"] == "NoFit":
        fs = rec.get("fit_status") or str(rec["info"].get("FIT", "UNKNOWN")).split(",")[0]
        return f"NoFit_{fs}"
    t_pos = tc["tested_pos"] and not rec["inv_ref"]
    if t_pos:
        st = tc["status"]
        if st == "SOMATIC" or (normal_sm is None and tc["alt_dosage"] in (1, 2)):
            return "CorrectPositive"
        if st.startswith("POSSIBLE_CONTAMINATION"):
            return "FlaggedContamination"
        if st == "UNKNOWN":
            n_ft = nc["ft"] if nc else "MissingNormal"
            return f"PairedUnknown_Normal_{n_ft}"
        if st.startswith("GERMLINE"):
            return f"PairedMisclassified_{st}"
        return f"PositiveOther_{st}"
    ft = tc["ft"]
    if "ModelConflict" in ft:
        return "ModelConflict"
    if "StrandBias" in ft:
        return "StrandBias"
    if "LowPower" in ft:
        return "LowPower"
    if ft == "NoDepth" or tc["dp"] == 0:
        return "NoDepth"
    return "PoweredNegative"


# ---------------------------------------------------------------------------
# 5. SVG Figure Generator: Matched-FP Curves & Abstention Partition
# ---------------------------------------------------------------------------

def write_issue201_svg(summary_201: dict, out_svg: Path):
    """Render publication-quality vector SVG of matched-FP curves (top) and 6-way abstention partitions (bottom)."""
    w, h = 1140, 760
    colors = {
        "compat_default": "#1b6ca8",
        "compat_noextra": "#5aa9e6",
        "profile_default": "#d1495b",
        "profile_noextra": "#edae49",
        "solver_legacy_matched": "#6a4c93",
        "legacy_model": "#555555",
    }
    labels = {
        "compat_default": "v2 default (compat, extra-robust)",
        "compat_noextra": "compat (--no-extra-robust)",
        "profile_default": "profile (extra-robust)",
        "profile_noextra": "profile (--no-extra-robust)",
        "solver_legacy_matched": "legacy solver (v2 settings)",
        "legacy_model": "historical model (BH, Q50, SOR 100)",
    }

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" style="max-width:100%;height:auto;" font-family="Helvetica, Arial, sans-serif">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="32" y="34" font-size="18" font-weight="bold" fill="#111111">Needlestack v2.0.0 (#201): Sensitivity vs Empirical False-Positive Burden and Abstention Causes</text>',
        '<text x="32" y="54" font-size="11.5" fill="#444444">Top: QVAL sweeps (10 to 150; circles mark Q65 / historical Q50; Panel C recomputes paired T-N power and cohort contamination at each threshold). Bottom: Truth-allele outcomes.</text>',
    ]

    sweeps = summary_201.get("matched_fp_sweeps", {})
    panels = [
        ("c1_giab_hg001", "A. Cohort 1 GIAB HG001 Germline (4.06 Mb)", "fp_per_mb", "recall", 20.0, 0.0, 0.32),
        ("c3a_Ep_q13", "B. Cohort 3A cfDNA SampleEp (-Q 13, 0.1-0.5% VAF)", "fp", "recall", 40.0, 0.0, 0.55),
        ("c4_24h_ffpe", "C. Cohort 4 24h FFPE Matched WES (0.79 Mb)", "fp_per_mb", "recall", 24.0, 0.0, 0.50),
    ]
    x_titles = {
        "c1_giab_hg001": "Empirical false positives / callable Mb",
        "c3a_Ep_q13": "SampleBf false positives (20.6 kb KnownNegatives)",
        "c4_24h_ffpe": "Empirical false positives / callable Mb",
    }

    lines.append("<defs>")
    for idx in range(len(panels)):
        px_c = 58 + idx * 365
        lines.append(f'<clipPath id="panelClip{idx}"><rect x="{px_c}" y="88" width="300" height="225"/></clipPath>')
    lines.append("</defs>")

    for idx, (pkey, title, xk, yk, xmax, ymin, ymax) in enumerate(panels):
        px = 58 + idx * 365
        py = 88
        pw, ph = 300, 225
        lines.append(f'<text x="{px}" y="{py - 10}" font-size="12.5" font-weight="bold" fill="#111111">{title}</text>')
        lines.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#fafafa" stroke="#cccccc" stroke-width="1"/>')

        p_data = sweeps.get(pkey, {})

        for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
            yv = ymin + frac * (ymax - ymin)
            yy = py + ph - frac * ph
            lines.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" stroke="#e6e6e6" stroke-width="1"/>')
            lines.append(f'<text x="{px-6}" y="{yy+4:.1f}" font-size="10" fill="#555555" text-anchor="end">{yv*100:.0f}%</text>')
            xv = frac * xmax
            xx = px + frac * pw
            lines.append(f'<line x1="{xx:.1f}" y1="{py}" x2="{xx:.1f}" y2="{py+ph}" stroke="#e6e6e6" stroke-width="1"/>')
            x_fmt = f"{xv:.0f}" if xmax >= 20 else f"{xv:.1f}"
            lines.append(f'<text x="{xx:.1f}" y="{py+ph+14}" font-size="10" fill="#555555" text-anchor="middle">{x_fmt}</text>')

        lines.append(f'<text x="{px + pw/2:.1f}" y="{py+ph+30}" font-size="10.5" fill="#333333" text-anchor="middle">{x_titles[pkey]}</text>')
        if idx == 0:
            lines.append(f'<text x="{px-40}" y="{py+ph/2:.1f}" font-size="11" fill="#333333" text-anchor="middle" transform="rotate(-90 {px-40} {py+ph/2:.1f})">Sensitivity (Recall)</text>')

        lines.append(f'<g clip-path="url(#panelClip{idx})">')
        for m_key in ("legacy_model", "solver_legacy_matched", "compat_noextra", "profile_noextra", "profile_default", "compat_default"):
            pts = p_data.get(m_key)
            if not isinstance(pts, list) or not pts:
                continue
            coords = []
            def_q = 50.0 if m_key == "legacy_model" else 65.0
            marker = None
            for pt in pts:
                xv, yv = pt.get(xk), pt.get(yk)
                if xv is None or yv is None:
                    continue
                cx = px + (xv / xmax) * pw
                cy = py + ph - ((yv - ymin) / max(1e-9, ymax - ymin)) * ph
                coords.append(f"{cx:.1f},{cy:.1f}")
                if abs(pt.get("qval", -1) - def_q) < 1e-6:
                    marker = (cx, cy)
            if len(coords) >= 2:
                dash = ' stroke-dasharray="4,3"' if "noextra" in m_key else ""
                lines.append(f'<polyline fill="none" stroke="{colors[m_key]}" stroke-width="2"{dash} points="{" ".join(coords)}"/>')
            if marker:
                lines.append(f'<circle cx="{marker[0]:.1f}" cy="{marker[1]:.1f}" r="4.2" fill="{colors[m_key]}" stroke="#ffffff" stroke-width="1.2"/>')
        lines.append("</g>")

    # Legend for top row
    lx = 58
    ly = 358
    for idx_m, m_key in enumerate(("compat_default", "compat_noextra", "profile_default", "profile_noextra", "solver_legacy_matched", "legacy_model")):
        ox = lx + (idx_m % 3) * 365
        oy = ly + (idx_m // 3) * 18
        dash = ' stroke-dasharray="4,3"' if "noextra" in m_key else ""
        lines.append(f'<line x1="{ox}" y1="{oy-4}" x2="{ox+22}" y2="{oy-4}" stroke="{colors[m_key]}" stroke-width="2.5"{dash}/>')
        lines.append(f'<circle cx="{ox+11}" cy="{oy-4}" r="3.5" fill="{colors[m_key]}"/>')
        lines.append(f'<text x="{ox+28}" y="{oy}" font-size="11" fill="#222222">{labels[m_key]}</text>')

    # Bottom row: Stacked horizontal bars of missed/abstained truth alleles across 4 cohorts
    ab_data = summary_201.get("abstention_partitions", {})
    bar_cohorts = [
        ("c1_nygc_carriers", "D. Cohort 1 NYGC Carriers", "true"),
        ("c2a_std_somatic", "E. Cohort 2A Matched WES", "somatic"),
        ("c3a_Ep_q25", "F. Cohort 3A cfDNA Ep -Q 25", "somatic"),
        ("c4_24h_ffpe", "G. Cohort 4 24h FFPE WES", "somatic"),
    ]
    cat_order = [
        ("CorrectPositive", "#2a9d8f", "Detected TP"),
        ("FlaggedContamination", "#8ab17d", "Contam. flag"),
        ("StrandBias", "#f4a261", "StrandBias"),
        ("ModelConflict", "#e76f51", "ModelConflict"),
        ("NoFit", "#9b2226", "NoFit (NO_BG)"),
        ("LowPower_or_Unknown", "#e9c46a", "LowPower / Unk"),
        ("PoweredNegative_or_BelowQ", "#adb5bd", "Powered Neg"),
        ("Unemitted", "#dee2e6", "Unemitted (&lt;3 AO)"),
    ]

    for c_idx, (ckey, cbase, cunit) in enumerate(bar_cohorts):
        bx = 135 + (c_idx % 2) * 535
        by = 425 + (c_idx // 2) * 150
        bw, bh_row = 395, 14
        c_modes = ab_data.get(ckey, {})
        ref_tot = sum(c_modes.get("compat_default", {}).values())
        ctitle = f"{cbase} ({ref_tot:,} {cunit})" if ref_tot else cbase
        lines.append(f'<text x="{bx - 77}" y="{by - 8}" font-size="12" font-weight="bold" fill="#111111">{ctitle}</text>')
        for r_i, (m_key, short_lbl) in enumerate([
            ("compat_default", "compat"),
            ("compat_noextra", "compat-noEx"),
            ("profile_default", "profile"),
            ("profile_noextra", "profile-noEx"),
            ("solver_legacy_matched", "leg-solver"),
            ("legacy_model", "legacy-BH"),
        ]):
            ry = by + r_i * (bh_row + 4)
            lines.append(f'<text x="{bx - 6}" y="{ry + 11}" font-size="10" fill="#333333" text-anchor="end">{short_lbl}</text>')
            dist = c_modes.get(m_key, {})
            tot = sum(dist.values())
            if tot <= 0:
                continue
            binned = Counter()
            for k_raw, cnt in dist.items():
                if k_raw.startswith("CorrectPositive"):
                    binned["CorrectPositive"] += cnt
                elif k_raw == "FlaggedContamination":
                    binned["FlaggedContamination"] += cnt
                elif k_raw == "StrandBias":
                    binned["StrandBias"] += cnt
                elif k_raw == "ModelConflict":
                    binned["ModelConflict"] += cnt
                elif k_raw.startswith("NoFit"):
                    binned["NoFit"] += cnt
                elif "LowPower" in k_raw or k_raw.startswith("PairedUnknown"):
                    binned["LowPower_or_Unknown"] += cnt
                elif k_raw == "Unemitted":
                    binned["Unemitted"] += cnt
                else:
                    binned["PoweredNegative_or_BelowQ"] += cnt
            cur_x = float(bx)
            for cat_k, col, _ in cat_order:
                seg_n = binned[cat_k]
                if seg_n <= 0:
                    continue
                seg_w = (seg_n / tot) * bw
                lines.append(f'<rect x="{cur_x:.1f}" y="{ry}" width="{seg_w:.1f}" height="{bh_row}" fill="{col}"/>')
                cur_x += seg_w
            lines.append(f'<rect x="{bx}" y="{ry}" width="{bw}" height="{bh_row}" fill="none" stroke="#888888" stroke-width="0.6"/>')

    # Bottom category legend
    clx = 58
    cly = 735
    for i_c, (_, col, lbl) in enumerate(cat_order):
        ox = clx + i_c * 134
        lines.append(f'<rect x="{ox}" y="{cly-10}" width="11" height="11" fill="{col}" stroke="#666666" stroke-width="0.5"/>')
        lines.append(f'<text x="{ox+15}" y="{cly}" font-size="10.5" fill="#222222">{lbl}</text>')

    lines.append("</svg>\n")
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    out_svg.write_text("\n".join(lines))


# ---------------------------------------------------------------------------
# 6. Complete Issue #201 Multi-Cohort Evaluation Suite (Sections 4.1 - 4.6)
# ---------------------------------------------------------------------------

SOLVER_MODES = [
    ("compat_default", {"threshold": 65.0, "sb_snv": 4.0, "sb_indel": 10.0, "legacy_gt": False, "p_adjust": "none", "extra_enabled": True}),
    ("compat_noextra", {"threshold": 65.0, "sb_snv": 4.0, "sb_indel": 10.0, "legacy_gt": False, "p_adjust": "none", "extra_enabled": False}),
    ("profile_default", {"threshold": 65.0, "sb_snv": 4.0, "sb_indel": 10.0, "legacy_gt": False, "p_adjust": "none", "extra_enabled": True}),
    ("profile_noextra", {"threshold": 65.0, "sb_snv": 4.0, "sb_indel": 10.0, "legacy_gt": False, "p_adjust": "none", "extra_enabled": False}),
    ("solver_legacy_matched", {"threshold": 65.0, "sb_snv": 4.0, "sb_indel": 10.0, "legacy_gt": False, "p_adjust": "none", "extra_enabled": True}),
    ("legacy_model", {"threshold": 50.0, "sb_snv": 100.0, "sb_indel": 100.0, "legacy_gt": True, "p_adjust": "bh", "extra_enabled": False}),
]


def _fmt_ratio(num: int, den: int) -> dict:
    from evaluate import fmt_ci, fmt_prop, wilson_ci
    p, lo, hi = wilson_ci(num, den)
    return {"numerator": num, "denominator": den, "rate": fmt_prop(p), "wilson_95": fmt_ci(lo, hi)}


def _fast_cfdna_sweep_point(
    samples: list[str],
    raw_sites: dict,
    threshold: float,
    sb_snv: float,
    sb_indel: float,
    mix_sample: str,
    neg_sample: str,
    bg_samples: list[str],
    known_pos: dict,
    sampleb_germline: set,
    known_neg_bed_by_chr: dict,
    known_neg_bp: int,
) -> dict:
    """Fast dict-free equivalent of classify_raw_sites + evaluate_cfdna_lbx for unpaired cfDNA QVAL sweeps."""
    from evaluate import fmt_prop, in_bed

    sm_idx = {sm: i for i, sm in enumerate(samples)}
    mix_i = sm_idx.get(mix_sample, -1)
    neg_i = sm_idx.get(neg_sample, -1)
    bg_idxs = [sm_idx[s] for s in bg_samples if s in sm_idx]

    truth_total = 0
    tp = 0
    for key in known_pos:
        if key in sampleb_germline:
            continue
        truth_total += 1
        site = raw_sites.get(key)
        if not site or not site["has_fit"] or site["inv_ref"] or mix_i < 0:
            continue
        sb_lim = sb_snv if site["is_snv"] else sb_indel
        mc = site["cells"][mix_i]
        if mc["dp"] > 0 and mc["q_lo"] >= threshold and mc["sor"] <= sb_lim:
            tp += 1

    fp_bf = 0
    bg_lowvaf = 0
    for key, site in raw_sites.items():
        if not site["has_fit"] or site["inv_ref"] or site["max_q_hi"] < threshold:
            continue
        sb_lim = sb_snv if site["is_snv"] else sb_indel
        cells = site["cells"]
        if neg_i >= 0 and key not in known_pos and key not in sampleb_germline and in_bed(key[0], key[1], len(key[2]), known_neg_bed_by_chr):
            bfc = cells[neg_i]
            if bfc["dp"] > 0 and bfc["q_lo"] >= threshold and bfc["sor"] <= sb_lim and (bfc["ao"] / bfc["dp"]) < 0.35:
                fp_bf += 1
        for bi in bg_idxs:
            bc = cells[bi]
            if bc["dp"] > 0 and bc["q_lo"] >= threshold and bc["sor"] <= sb_lim and (bc["ao"] / bc["dp"]) < 0.10:
                bg_lowvaf += 1

    return {
        "qval": threshold,
        "tp": tp,
        "truth_total": truth_total,
        "recall": fmt_prop(tp / truth_total if truth_total else None),
        "fp": fp_bf,
        "fp_per_mb": round(fp_bf / (known_neg_bp / 1e6), 3) if known_neg_bp > 0 else None,
        "bg_lowvaf_calls_per_donor": round(bg_lowvaf / len(bg_samples), 3) if bg_samples else None,
    }


def _matched_fp_operating_points(sweep_by_mode: dict[str, list[dict]], target_fps: list[int]) -> dict:
    """Find empirical threshold points whose FP count is <= target_fp (exact step function without fake interpolation)."""
    out = {}
    for target in target_fps:
        row = {}
        for m_key, pts in sweep_by_mode.items():
            eligible = [pt for pt in pts if pt.get("fp") is not None and pt["fp"] <= target]
            if not eligible:
                row[m_key] = {"achievable_on_grid": False, "min_grid_fp": min((pt["fp"] for pt in pts if pt.get("fp") is not None), default=None)}
            else:
                best = max(eligible, key=lambda pt: (pt.get("tp", -1), -pt["qval"]))
                row[m_key] = {
                    "achievable_on_grid": True,
                    "qval_threshold": best["qval"],
                    "actual_fp": best["fp"],
                    "fp_per_mb": best.get("fp_per_mb"),
                    "tp": best.get("tp"),
                    "truth_total": best.get("truth_total"),
                    "recall": best.get("recall"),
                }
        out[f"fp_le_{target}"] = row
    return out


def _stratify_germline_nygc_6way(
    mode_recs: dict[str, dict],
    mode_raw: dict[str, dict],
    cohort_samples: list[str],
    nygc_truth: dict,
    min_dp: int = 30,
) -> tuple[dict, dict, dict]:
    """Compute common-denominator 4.2 stratifications, 4.4 abstention partitions, and compat-vs-profile disagreements on Cohort 1 NYGC."""
    from evaluate import vtype

    compat_raw = mode_raw.get("compat_default", {})
    n_samp = len(cohort_samples)
    sm_index = {s: i for i, s in enumerate(cohort_samples)}

    strat_counts: dict[str, dict[str, Counter]] = {m: defaultdict(Counter) for m, _ in SOLVER_MODES}
    abstentions: dict[str, Counter] = {m: Counter() for m, _ in SOLVER_MODES}
    transitions_vs_profile = Counter()
    transitions_vs_profile_noextra = Counter()
    conflict_examples = []

    for key, tinfo in nygc_truth.items():
        vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
        dos_map = tinfo["dosages"]
        ac = sum(1 for sm in cohort_samples if (dos_map.get(sm) or 0) > 0)
        if ac == 0:
            continue
        ac_bin = (
            "1_singleton_1" if ac == 1 else
            ("2_low_rec_2_4" if ac <= 4 else
             ("3_mod_rec_5_14" if ac <= 14 else
              ("4_common_15_24" if ac < (n_samp + 1) // 2 else "5_major_ge25")))
        )
        base_raw = compat_raw.get(key)
        base_cov = site_covariates_from_raw(base_raw, min_dp=min_dp, extra_enabled=True)

        for sm in cohort_samples:
            true_d = dos_map.get(sm)
            if true_d is None:
                continue
            s_i = sm_index[sm]
            base_dp = base_raw["cells"][s_i]["dp"] if base_raw else None
            dp_bin = (
                "0_unemitted_q0" if base_dp is None else
                ("1_dp_0" if base_dp == 0 else
                 ("2_dp_1_19" if base_dp < 20 else
                  ("3_dp_20_29" if base_dp < 30 else
                   ("4_dp_30_49" if base_dp < 50 else
                    ("5_dp_50_99" if base_dp < 100 else "6_dp_ge100")))))
            )

            outcomes_here = {}
            for m_key, m_cfg in SOLVER_MODES:
                rec = mode_recs.get(m_key, {}).get(key)
                r_site = mode_raw.get(m_key, {}).get(key)
                own_cov = site_covariates_from_raw(r_site, min_dp=min_dp, extra_enabled=m_cfg["extra_enabled"])
                cell = rec["samples"].get(sm) if rec else None
                called_alt = bool(
                    cell and (
                        (not rec["inv_ref"] and cell["tested_pos"] and cell["alt_dosage"] in (1, 2))
                        or (rec["inv_ref"] and cell["alt_dosage"] in (1, 2) and rec["filter"] in ("PASS", "."))
                    )
                )
                if true_d > 0:
                    out_cat = classify_truth_outcome_germline(rec, r_site, sm, true_d)
                    outcomes_here[m_key] = out_cat
                    abstentions[m_key][out_cat] += 1
                    tags = [
                        "ALL",
                        f"vtype__{vt}",
                        f"depth__{dp_bin}",
                        f"recurrence__{ac_bin}",
                        f"common_sig__{base_cov['sig_regime']}",
                        f"own_sig__{own_cov['sig_regime']}",
                        f"extra_excl__{own_cov['actual_excl_bin']}",
                        f"bg_support__{base_cov['bg_support_bin']}",
                    ]
                    if true_d == 1 and dp_bin == "2_dp_1_19":
                        tags.append("low_depth_het_dp_lt20")
                    for tg in tags:
                        sc = strat_counts[m_key][tg]
                        sc["truth_carriers"] += 1
                        if called_alt:
                            sc["detected"] += 1
                            if cell["alt_dosage"] == true_d:
                                sc["dosage_exact"] += 1
                            else:
                                sc["dosage_err"] += 1
                        elif out_cat == "ModelConflict":
                            sc["abstain_conflict"] += 1
                        elif out_cat.startswith("NoFit"):
                            sc["abstain_nofit"] += 1
                        elif out_cat == "LowPower":
                            sc["abstain_lowpower"] += 1
                        elif out_cat == "StrandBias":
                            sc["abstain_sb"] += 1
                else:
                    outcomes_here[m_key] = "FP_Positive" if called_alt else "TrueNegative_or_Abstain"
                    if called_alt:
                        for tg in ("ALL", f"vtype__{vt}", f"depth__{dp_bin}", f"common_sig__{base_cov['sig_regime']}", f"bg_support__{base_cov['bg_support_bin']}"):
                            strat_counts[m_key][tg]["panel_noncarrier_fp"] += 1

            c_out = outcomes_here.get("compat_default")
            p_out = outcomes_here.get("profile_default")
            pn_out = outcomes_here.get("profile_noextra")
            if true_d > 0:
                c_ok = c_out and c_out.startswith("CorrectPositive")
                p_ok = p_out and p_out.startswith("CorrectPositive")
                pn_ok = pn_out and pn_out.startswith("CorrectPositive")
                if c_ok != p_ok:
                    transitions_vs_profile[f"true_carrier:{c_out}->{p_out}"] += 1
                    if len(conflict_examples) < 25:
                        ps = mode_raw.get("profile_default", {}).get(key)
                        cs = compat_raw.get(key)
                        conflict_examples.append({
                            "kind": "true_carrier",
                            "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}",
                            "sample": sm,
                            "true_dosage": true_d,
                            "ac_in_50": ac,
                            "dp": base_dp,
                            "ao": cs["cells"][s_i]["ao"] if cs else None,
                            "compat_outcome": c_out,
                            "profile_outcome": p_out,
                            "profile_noextra_outcome": pn_out,
                            "compat_fit": [cs["fit_status"], cs["err"], cs["sig"], sorted(cs["warns"])] if cs else None,
                            "profile_fit": [ps["fit_status"], ps["err"], ps["sig"], ps["alt_fits"], sorted(ps["warns"])] if ps else None,
                        })
                if c_ok != pn_ok:
                    transitions_vs_profile_noextra[f"true_carrier:{c_out}->{pn_out}"] += 1
            elif c_out != p_out:
                transitions_vs_profile[f"non_carrier:{c_out}->{p_out}"] += 1
                if len(conflict_examples) < 35:
                    ps = mode_raw.get("profile_default", {}).get(key)
                    cs = compat_raw.get(key)
                    conflict_examples.append({
                        "kind": "non_carrier_fp_change",
                        "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}",
                        "sample": sm,
                        "dp": base_dp,
                        "ao": cs["cells"][s_i]["ao"] if cs else None,
                        "compat_outcome": c_out,
                        "profile_outcome": p_out,
                        "compat_fit": [cs["fit_status"], cs["err"], cs["sig"], sorted(cs["warns"])] if cs else None,
                        "profile_fit": [ps["fit_status"], ps["err"], ps["sig"], ps["alt_fits"], sorted(ps["warns"])] if ps else None,
                    })

    formatted_strata = {}
    for m_key, by_tag in strat_counts.items():
        formatted_strata[m_key] = {}
        for tg, sc in sorted(by_tag.items()):
            tc, dc = sc["truth_carriers"], sc["detected"]
            formatted_strata[m_key][tg] = {
                "recall": _fmt_ratio(dc, tc),
                "dosage_concordance": _fmt_ratio(sc["dosage_exact"], dc),
                "abstain_lowpower": sc["abstain_lowpower"],
                "abstain_conflict": sc["abstain_conflict"],
                "abstain_nofit": sc["abstain_nofit"],
                "abstain_sb": sc["abstain_sb"],
                "panel_noncarrier_fp": sc["panel_noncarrier_fp"],
            }
    disagreements = {
        "compat_vs_profile_default": dict(sorted(transitions_vs_profile.items())),
        "compat_vs_profile_noextra": dict(sorted(transitions_vs_profile_noextra.items())),
        "representative_examples": conflict_examples,
    }
    return formatted_strata, {m: dict(c) for m, c in abstentions.items()}, disagreements


def _stratify_somatic_6way(
    mode_recs: dict[str, dict],
    mode_raw: dict[str, dict],
    tumor_sm: str,
    normal_sm: str | None,
    somatic_truth: dict,
    hc_bed_by_chr: dict,
    seqs: dict,
    unbiased_counts_recs: dict | None = None,
    unbiased_samples: set[str] | None = None,
    nominal_purity: float = 1.0,
    min_dp: int = 30,
    is_cfdna_truth: bool = False,
) -> tuple[dict, dict, dict]:
    """Common-denominator 4.2 stratifications + 4.4 abstentions + compat-vs-profile disagreements on a somatic/cfDNA cohort."""
    from evaluate import in_bed, is_homopolymer_context, vtype

    compat_raw = mode_raw.get("compat_default", {})
    compat_recs = mode_recs.get("compat_default", {})
    strat_counts: dict[str, dict[str, Counter]] = {m: defaultdict(Counter) for m, _ in SOLVER_MODES}
    abstentions: dict[str, Counter] = {m: Counter() for m, _ in SOLVER_MODES}
    transitions_vs_profile = Counter()
    examples = []

    # Map sample indices in raw sites
    sample_idx: dict[str, int] = {}
    any_recs = next((r for r in mode_recs.values() if r), {})
    if any_recs:
        first_rec = next(iter(any_recs.values()))
        sample_idx = {sm: i for i, sm in enumerate(first_rec["samples"].keys())}

    for key, tinfo in somatic_truth.items():
        vt_raw = vtype(key[2], key[3])
        vt = "SNV" if vt_raw == "SNV" else "INDEL"
        vt_sub = "SNV" if vt == "SNV" else ("homopolymer_INDEL" if is_homopolymer_context(key[0], key[1], seqs) else "non_homopolymer_INDEL")

        tvaf_str = tinfo.get("VAF") if is_cfdna_truth else tinfo.get("TVAF")
        exp_vaf = (float(tvaf_str) * nominal_purity) if tvaf_str is not None else None
        if exp_vaf is None:
            ev_bin = "exp_vaf_NA"
        elif is_cfdna_truth:
            ev_bin = "1_lt0.25pct" if exp_vaf < 0.0025 else ("2_0.25_0.5pct" if exp_vaf < 0.005 else ("3_0.5_1.0pct" if exp_vaf < 0.01 else ("4_1.0_2.5pct" if exp_vaf < 0.025 else "5_ge2.5pct")))
        else:
            ev_bin = "1_lt1.5pct" if exp_vaf < 0.015 else ("2_1.5_3pct" if exp_vaf < 0.03 else ("3_3_6pct" if exp_vaf < 0.06 else ("4_6_15pct" if exp_vaf < 0.15 else "5_ge15pct")))

        obs_dp, obs_af = None, None
        if unbiased_counts_recs is not None and unbiased_samples and tumor_sm in unbiased_samples:
            urec = unbiased_counts_recs.get(key)
            if urec and tumor_sm in urec["samples"]:
                uc = urec["samples"][tumor_sm]
                obs_dp = uc["dp"]
                obs_af = uc["af"] if obs_dp > 0 else None
        elif key in compat_raw and tumor_sm in sample_idx:
            cc = compat_raw[key]["cells"][sample_idx[tumor_sm]]
            obs_dp = cc["dp"]
            obs_af = (cc["ao"] / cc["dp"]) if cc["dp"] > 0 else None

        dp_bin = (
            "0_unobserved" if obs_dp is None else
            ("1_dp_lt20" if obs_dp < 20 else
             ("2_dp_20_49" if obs_dp < 50 else
              ("3_dp_50_99" if obs_dp < 100 else
               ("4_dp_100_499" if obs_dp < 500 else "5_dp_ge500"))))
        )

        base_raw = compat_raw.get(key)
        base_cov = site_covariates_from_raw(base_raw, min_dp=min_dp, extra_enabled=True)

        # Common paired-normal power stratum from compat_default (powered vs underpowered normal).
        norm_pow_bin = "unpaired"
        if normal_sm is not None:
            crec = compat_recs.get(key)
            nc = crec["samples"].get(normal_sm) if crec else None
            if nc is None:
                norm_pow_bin = "normal_unemitted_at_q0"
            elif nc["qmin"] < 65.0:
                norm_pow_bin = "normal_underpowered_qmin_lt65"
            else:
                norm_pow_bin = "normal_powered_qmin_ge65"

        outcomes_here = {}
        for m_key, m_cfg in SOLVER_MODES:
            rec = mode_recs.get(m_key, {}).get(key)
            r_site = mode_raw.get(m_key, {}).get(key)
            own_cov = site_covariates_from_raw(r_site, min_dp=min_dp, extra_enabled=m_cfg["extra_enabled"])
            out_cat = classify_truth_outcome_somatic(rec, r_site, tumor_sm, normal_sm)
            outcomes_here[m_key] = out_cat
            abstentions[m_key][out_cat] += 1
            is_tp = out_cat == "CorrectPositive"
            for tg in (
                "ALL",
                f"vtype__{vt}",
                f"vtype_sub__{vt_sub}",
                f"expected_vaf__{ev_bin}",
                f"depth__{dp_bin}",
                f"common_sig__{base_cov['sig_regime']}",
                f"own_sig__{own_cov['sig_regime']}",
                f"extra_excl__{own_cov['actual_excl_bin']}",
                f"bg_support__{base_cov['bg_support_bin']}",
                f"normal_power__{norm_pow_bin}",
            ):
                sc = strat_counts[m_key][tg]
                sc["truth_total"] += 1
                if is_tp:
                    sc["tp"] += 1
                elif out_cat == "ModelConflict":
                    sc["abstain_conflict"] += 1
                elif out_cat.startswith("NoFit"):
                    sc["abstain_nofit"] += 1
                elif "LowPower" in out_cat:
                    sc["abstain_lowpower"] += 1
                elif out_cat == "StrandBias":
                    sc["abstain_sb"] += 1
                elif out_cat == "FlaggedContamination":
                    sc["flagged_contam"] += 1

        c_out = outcomes_here.get("compat_default")
        p_out = outcomes_here.get("profile_default")
        if c_out != p_out:
            transitions_vs_profile[f"truth:{c_out}->{p_out}"] += 1
            if len(examples) < 20:
                cs = compat_raw.get(key)
                ps = mode_raw.get("profile_default", {}).get(key)
                t_i = sample_idx.get(tumor_sm)
                examples.append({
                    "kind": "somatic_truth_disagreement",
                    "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}",
                    "expected_vaf": round(exp_vaf, 5) if exp_vaf is not None else None,
                    "tumor_dp": cs["cells"][t_i]["dp"] if (cs and t_i is not None) else obs_dp,
                    "tumor_ao": cs["cells"][t_i]["ao"] if (cs and t_i is not None) else None,
                    "compat_outcome": c_out,
                    "profile_outcome": p_out,
                    "profile_noextra_outcome": outcomes_here.get("profile_noextra"),
                    "compat_fit": [cs["fit_status"], cs["err"], cs["sig"], sorted(cs["warns"])] if cs else None,
                    "profile_fit": [ps["fit_status"], ps["err"], ps["sig"], ps["alt_fits"], sorted(ps["warns"])] if ps else None,
                })

    # Also track FP differences between compat_default and profile_default inside hc_bed_by_chr
    fp_keys_by_mode: dict[str, set] = {}
    for m_key, _ in SOLVER_MODES:
        fps = set()
        for key, rec in mode_recs.get(m_key, {}).items():
            if key in somatic_truth or not in_bed(key[0], key[1], len(key[2]), hc_bed_by_chr):
                continue
            tc = rec["samples"].get(tumor_sm)
            if not tc or rec["inv_ref"] or not tc["tested_pos"]:
                continue
            if (normal_sm is not None and tc["status"] == "SOMATIC") or (normal_sm is None and tc["alt_dosage"] in (1, 2) and tc["af"] < 0.35):
                fps.add(key)
                vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
                strat_counts[m_key]["ALL"]["fp"] += 1
                strat_counts[m_key][f"vtype__{vt}"]["fp"] += 1
        fp_keys_by_mode[m_key] = fps

    c_fps = fp_keys_by_mode.get("compat_default", set())
    p_fps = fp_keys_by_mode.get("profile_default", set())
    transitions_vs_profile["fp:compat_only_removed_by_profile"] = len(c_fps - p_fps)
    transitions_vs_profile["fp:profile_only_added_over_compat"] = len(p_fps - c_fps)
    transitions_vs_profile["fp:shared_both"] = len(c_fps & p_fps)
    for fk in sorted(c_fps ^ p_fps)[:10]:
        cs = compat_raw.get(fk)
        ps = mode_raw.get("profile_default", {}).get(fk)
        t_i = sample_idx.get(tumor_sm)
        examples.append({
            "kind": "fp_disagreement_compat_only" if fk in c_fps else "fp_disagreement_profile_only",
            "site": f"{fk[0]}:{fk[1]}:{fk[2]}>{fk[3]}",
            "tumor_dp": cs["cells"][t_i]["dp"] if (cs and t_i is not None) else None,
            "tumor_ao": cs["cells"][t_i]["ao"] if (cs and t_i is not None) else None,
            "compat_fit": [cs["fit_status"], cs["err"], cs["sig"], sorted(cs["warns"])] if cs else None,
            "profile_fit": [ps["fit_status"], ps["err"], ps["sig"], ps["alt_fits"], sorted(ps["warns"])] if ps else None,
        })

    formatted_strata = {}
    for m_key, by_tag in strat_counts.items():
        formatted_strata[m_key] = {}
        for tg, sc in sorted(by_tag.items()):
            tot, tp, fp = sc["truth_total"], sc["tp"], sc["fp"]
            formatted_strata[m_key][tg] = {
                "recall": _fmt_ratio(tp, tot),
                "fp": fp,
                "precision": _fmt_ratio(tp, tp + fp) if (tp + fp) > 0 and tg in ("ALL", "vtype__SNV", "vtype__INDEL") else None,
                "abstain_lowpower": sc["abstain_lowpower"],
                "abstain_conflict": sc["abstain_conflict"],
                "abstain_nofit": sc["abstain_nofit"],
                "abstain_sb": sc["abstain_sb"],
                "flagged_contam": sc["flagged_contam"],
            }
    return formatted_strata, {m: dict(c) for m, c in abstentions.items()}, {"transitions": dict(sorted(transitions_vs_profile.items())), "examples": examples}


def evaluate_issue201_suite(work_dir: Path, seqs: dict, out_dir: Path) -> dict:
    """Execute the full Section 4.1-4.6 Issue #201 evaluation from runs_v2_0_0/, runs/, and runs_issue201/."""
    from evaluate import (
        compare_dosage_same_carriers,
        evaluate_cfdna_lbx,
        evaluate_giab_hg001,
        evaluate_nygc_multisample,
        evaluate_somatic_paired,
        load_bed_intervals,
        load_fixed_sampleb_germline,
        load_giab_truth,
        load_nygc_truth,
        load_seqc2_lbx_dilutions,
        load_somatic_truth,
        normalize_allele,
        parse_needlestack_vcf,
    )

    norm = work_dir / "public_data/normalized_truth"
    targets = work_dir / "targets"
    runs_v2 = work_dir / "runs_v2_0_0"
    runs_base = work_dir / "runs"
    runs_201 = work_dir / "runs_issue201"

    c1_hc_bed, c1_hc_bp = load_bed_intervals(targets / "final_c1_giab_hc_hg38.bed")
    c2a_hc_bed, c2a_hc_bp = load_bed_intervals(targets / "final_c2a_core2000_seqc2_hc_hg38.bed")
    c2b_hc_bed, c2b_hc_bp = load_bed_intervals(targets / "final_c2b_seqc2_hc_hg38.bed")
    c3_ctr_bed, _ = load_bed_intervals(targets / "final_c3_avenio_ctr_hg38.bed")
    c3_neg_bed, c3_neg_bp = load_bed_intervals(targets / "final_c3_avenio_known_neg_hg38.bed")

    giab_full = load_giab_truth(norm / "giab_hg001_c1_norm.vcf.gz", c1_hc_bed, seqs)
    _, nygc_full = load_nygc_truth(norm / "nygc_50donors_c1_norm.vcf.gz", c1_hc_bed, seqs)
    c2a_som = load_somatic_truth(norm / "seqc2_c2a_somatic_norm.vcf.gz", c2a_hc_bed, seqs)
    c2a_gl = {k: v for k, v in load_somatic_truth(norm / "hcc1395bl_c2a_germline_norm.vcf.gz", c2a_hc_bed, seqs).items() if k not in c2a_som}
    c2b_som = load_somatic_truth(norm / "seqc2_c2b_somatic_norm.vcf.gz", c2b_hc_bed, seqs)
    c3_kp = load_somatic_truth(norm / "seqc2_c3_known_positives_norm.vcf.gz", c3_ctr_bed, seqs)
    sampleb_gl = load_fixed_sampleb_germline(seqs)
    c3_kp_nonbf = {k: v for k, v in c3_kp.items() if k not in sampleb_gl}
    lbx_dil = load_seqc2_lbx_dilutions()

    # Load unbiased sample-specific truth-locus counts (Finding C).
    tc_def_sm, tc_def_recs = parse_needlestack_vcf(runs_201 / "i201_truth_counts_c2a_c4_default/calls.vcf", seqs)
    tc_wgs_sm, tc_wgs_recs = parse_needlestack_vcf(runs_201 / "i201_truth_counts_c2b_wgs/calls.vcf", seqs)
    tc_def_set = set(tc_def_sm)
    tc_wgs_set = set(tc_wgs_sm)

    def load_6way(coh_tag: str, q0_vcf: Path, pairs=None, emit_q0: bool = False):
        sm_out: list[str] = []
        raw_by_m: dict[str, dict] = {}
        recs_by_m: dict[str, dict] = {}
        shared_sb: dict | None = None
        for m_key, m_cfg in SOLVER_MODES:
            ann_vcf = runs_201 / f"i201_ann_{coh_tag}__{m_key}/calls.vcf"
            if not ann_vcf.exists():
                continue
            if shared_sb is None:
                # Only parse q0_vcf for SB if the annotated VCF does not already carry FORMAT/SB.
                ann_has_sb = False
                op_c = gzip.open if ann_vcf.suffix == ".gz" else open
                with op_c(ann_vcf, "rt") as fhc:
                    for ln in fhc:
                        if not ln.startswith("#") and ln.strip():
                            pc = ln.split("\t", 9)
                            ann_has_sb = len(pc) >= 9 and ("SB" in pc[8].split(":"))
                            break
                shared_sb = {} if ann_has_sb else _load_q0_sb_lookup(q0_vcf)
            sm_l, r_sites = parse_raw_annotated_vcf(ann_vcf, q0_vcf, seqs, normalize_allele, preloaded_sb_lookup=shared_sb)
            if sm_l:
                sm_out = sm_l
            raw_by_m[m_key] = r_sites
            recs_by_m[m_key] = classify_raw_sites(
                sm_l, r_sites,
                threshold=(0.0 if emit_q0 else m_cfg["threshold"]),
                sb_snv=m_cfg["sb_snv"], sb_indel=m_cfg["sb_indel"],
                legacy_gt=m_cfg["legacy_gt"], p_adjust=m_cfg["p_adjust"],
                pairs=pairs, emit_all_candidates=emit_q0,
            )
        return sm_out, raw_by_m, recs_by_m

    # -----------------------------------------------------------------------
    # A. Direct `call` vs `q0 + annotate` parity verification (Section 4.1)
    # -----------------------------------------------------------------------
    parity_checks = {}
    parity_specs = [
        ("c1_full__compat_default", runs_v2 / "c1_full_v200/calls.vcf", "c1_full", runs_v2 / "c1_full_v200_q0/calls.vcf", "compat_default", None),
        ("c1_full__profile_default", runs_201 / "i201_direct_c1_full_profile/calls.vcf", "c1_full", runs_v2 / "c1_full_v200_q0/calls.vcf", "profile_default", None),
        ("c1_full__compat_noextra", runs_201 / "i201_direct_c1_full_noextra/calls.vcf", "c1_full", runs_v2 / "c1_full_v200_q0/calls.vcf", "compat_noextra", None),
        ("c2a_std__compat_default", runs_v2 / "c2a_std_v200/calls.vcf", "c2a_std", runs_v2 / "c2a_std_v200_q0/calls.vcf", "compat_default", [("HCC1395_WES_T1", "HCC1395BL_WES_N1")]),
        ("c2a_std__profile_default", runs_201 / "i201_direct_c2a_std_profile/calls.vcf", "c2a_std", runs_v2 / "c2a_std_v200_q0/calls.vcf", "profile_default", [("HCC1395_WES_T1", "HCC1395BL_WES_N1")]),
        ("c2a_std__compat_noextra", runs_201 / "i201_direct_c2a_std_noextra/calls.vcf", "c2a_std", runs_v2 / "c2a_std_v200_q0/calls.vcf", "compat_noextra", [("HCC1395_WES_T1", "HCC1395BL_WES_N1")]),
        ("c2a_std__legacy_model", runs_v2 / "c2a_std_v200_legacy/calls.vcf", "c2a_std", runs_v2 / "c2a_std_v200_q0/calls.vcf", "legacy_model", [("HCC1395_WES_T1", "HCC1395BL_WES_N1")]),
        ("c2a_lownorm__profile_default", runs_201 / "i201_direct_c2a_lownorm_profile/calls.vcf", "c2a_lownorm", runs_201 / "i201_c2a_lownorm_v200_q0/calls.vcf", "profile_default", [("HCC1395_WES_T1", "HCC1395BL_WES_N1_15x")]),
        ("c2b_20pct_dp20__compat_default", runs_v2 / "c2b_20pct_v200_dp20/calls.vcf", "c2b_20pct_dp20", runs_v2 / "c2b_20pct_v200_dp20_q0/calls.vcf", "compat_default", [("HCC1395_SPP_20pct", "HCC1395BL_WGS_N1")]),
        ("c2b_20pct_dp20__profile_default", runs_201 / "i201_direct_c2b_20pct_dp20_profile/calls.vcf", "c2b_20pct_dp20", runs_v2 / "c2b_20pct_v200_dp20_q0/calls.vcf", "profile_default", [("HCC1395_SPP_20pct", "HCC1395BL_WGS_N1")]),
        ("c3a_Ep_q25__compat_default", runs_v2 / "c3a_Ep_v200_q25/calls.vcf", "c3a_Ep_q25", runs_201 / "i201_c3a_Ep_v200_q25_q0/calls.vcf", "compat_default", None),
        ("c3a_Ep_q25__profile_default", runs_201 / "i201_direct_c3a_Ep_q25_profile/calls.vcf", "c3a_Ep_q25", runs_201 / "i201_c3a_Ep_v200_q25_q0/calls.vcf", "profile_default", None),
        ("c4_24h__compat_default", runs_v2 / "c4_24h_v200_default/calls.vcf", "c4_24h_default", runs_201 / "i201_c4_24h_v200_default_q0/calls.vcf", "compat_default", [("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")]),
        ("c4_24h__profile_default", runs_201 / "i201_direct_c4_24h_profile/calls.vcf", "c4_24h_default", runs_201 / "i201_c4_24h_v200_default_q0/calls.vcf", "profile_default", [("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")]),
        ("c4_24h__legacy_model", runs_v2 / "c4_24h_v200_legacy/calls.vcf", "c4_24h_default", runs_201 / "i201_c4_24h_v200_default_q0/calls.vcf", "legacy_model", [("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")]),
    ]
    m_cfg_map = dict(SOLVER_MODES)
    for p_label, direct_vcf, coh_tag, q0_vcf, m_key, pairs in parity_specs:
        ann_vcf = runs_201 / f"i201_ann_{coh_tag}__{m_key}/calls.vcf"
        if direct_vcf.exists() and ann_vcf.exists():
            _, d_recs = parse_needlestack_vcf(direct_vcf, seqs)
            sm_l, r_sites = parse_raw_annotated_vcf(ann_vcf, q0_vcf, seqs, normalize_allele)
            cfg = m_cfg_map[m_key]
            r_recs = classify_raw_sites(
                sm_l, r_sites, threshold=cfg["threshold"], sb_snv=cfg["sb_snv"],
                sb_indel=cfg["sb_indel"], legacy_gt=cfg["legacy_gt"], p_adjust=cfg["p_adjust"], pairs=pairs,
            )
            parity_checks[p_label] = verify_reconstruction_parity(d_recs, r_recs)
            del d_recs, r_sites, r_recs
            gc.collect()

    # -----------------------------------------------------------------------
    # B. 6-way solver matrix + 4.2 stratifications + 4.3 matched-FP + 4.4 abstentions
    # -----------------------------------------------------------------------
    solver_matrix: dict = {}
    stratifications: dict = {}
    abstention_partitions: dict = {}
    disagreements: dict = {}
    matched_fp_sweeps: dict = {}
    matched_fp_tables: dict = {}

    # 1. Cohort 1 full exome (N=50)
    c1_q0_path = runs_v2 / "c1_full_v200_q0/calls.vcf"
    c1_sm, c1_raw, c1_recs = load_6way("c1_full", c1_q0_path)
    if c1_recs:
        c1_q0_compat = c1_recs.get("compat_default", {})
        _, c1_q0_for_dp = parse_needlestack_vcf(c1_q0_path, seqs)
        solver_matrix["c1_full"] = {}
        for m_key, r_m in c1_recs.items():
            solver_matrix["c1_full"][m_key] = {
                "giab_hg001": evaluate_giab_hg001(r_m, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878"),
                "nygc_50donors": evaluate_nygc_multisample(r_m, c1_sm, nygc_full, c1_q0_for_dp),
            }
        # Include historical v1.1 matched comparator alongside the 6 native configurations
        v1_c1_sm, v1_c1_recs = parse_needlestack_vcf(runs_base / "c1_full_v1_matched/calls.vcf", seqs)
        if v1_c1_recs:
            solver_matrix["c1_full"]["v1_1_historical_matched"] = {
                "giab_hg001": evaluate_giab_hg001(v1_c1_recs, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878"),
                "nygc_50donors": evaluate_nygc_multisample(v1_c1_recs, v1_c1_sm, nygc_full, c1_q0_for_dp),
            }

        st_c1, ab_c1, dis_c1 = _stratify_germline_nygc_6way(c1_recs, c1_raw, c1_sm, nygc_full, min_dp=30)
        stratifications["c1_nygc_50donors"] = st_c1
        abstention_partitions["c1_nygc_carriers"] = ab_c1
        disagreements["c1_nygc_50donors"] = dis_c1
        del c1_q0_for_dp, v1_c1_recs, c1_recs
        gc.collect()

        # Matched-FP sweep on GIAB HG001 across QVAL_SWEEP
        c1_sweep = {}
        for m_key, m_cfg in SOLVER_MODES:
            if m_key not in c1_raw:
                continue
            pts = []
            for qthr in QVAL_SWEEP:
                r_q = classify_raw_sites(
                    c1_sm, c1_raw[m_key], threshold=qthr, sb_snv=m_cfg["sb_snv"],
                    sb_indel=m_cfg["sb_indel"], legacy_gt=m_cfg["legacy_gt"], p_adjust=m_cfg["p_adjust"],
                    skip_power=True, only_samples={"NA12878"},
                )
                ev_q = evaluate_giab_hg001(r_q, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878", skip_bootstrap=True)["ALL"]
                pts.append({
                    "qval": qthr, "tp": ev_q["tp"], "truth_total": ev_q["truth_total"],
                    "recall": ev_q["recall"], "fp": ev_q["fp"], "fp_per_mb": ev_q["fp_per_mb"],
                    "precision": ev_q["precision"],
                })
            c1_sweep[m_key] = pts
        matched_fp_sweeps["c1_giab_hg001"] = c1_sweep
        matched_fp_tables["c1_giab_hg001"] = _matched_fp_operating_points(c1_sweep, [1, 3, 5, 10, 15, 25])
    del c1_raw
    gc.collect()

    # 2. Cohort 2A matched WES (std T1/N1, shared T1+T2/N1, lownorm T1/N1_15x)
    for c2_tag, q0_p, pairs_2a, tum_list in [
        ("c2a_std", runs_v2 / "c2a_std_v200_q0/calls.vcf", [("HCC1395_WES_T1", "HCC1395BL_WES_N1")], [("T1", "HCC1395_WES_T1", "HCC1395BL_WES_N1")]),
        ("c2a_shared", runs_201 / "i201_c2a_shared_v200_q0/calls.vcf", [("HCC1395_WES_T1", "HCC1395BL_WES_N1"), ("HCC1395_WES_T2", "HCC1395BL_WES_N1")], [("T1", "HCC1395_WES_T1", "HCC1395BL_WES_N1"), ("T2", "HCC1395_WES_T2", "HCC1395BL_WES_N1")]),
        ("c2a_lownorm", runs_201 / "i201_c2a_lownorm_v200_q0/calls.vcf", [("HCC1395_WES_T1", "HCC1395BL_WES_N1_15x")], [("T1", "HCC1395_WES_T1", "HCC1395BL_WES_N1_15x")]),
    ]:
        sm_2, raw_2, recs_2 = load_6way(c2_tag, q0_p, pairs=pairs_2a)
        if not recs_2:
            continue
        solver_matrix[c2_tag] = {}
        for sub_lbl, t_sm, n_sm in tum_list:
            key_lbl = c2_tag if len(tum_list) == 1 else f"{c2_tag}_{sub_lbl}"
            solver_matrix[key_lbl] = {}
            for m_key, r_m in recs_2.items():
                solver_matrix[key_lbl][m_key] = evaluate_somatic_paired(
                    r_m, t_sm, n_sm, c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs,
                    count_records=tc_def_recs, count_samples=tc_def_set, count_has_all_snvs=True, nominal_purity=1.0,
                )
            if c2_tag == "c2a_std":
                _, v1_2a = parse_needlestack_vcf(runs_base / "c2a_std_v1_matched/calls.vcf", seqs)
                if v1_2a:
                    solver_matrix[key_lbl]["v1_1_historical_matched_artpairs"] = evaluate_somatic_paired(
                        v1_2a, t_sm, n_sm, c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs,
                        count_records=tc_def_recs, count_samples=tc_def_set, count_has_all_snvs=True, nominal_purity=1.0,
                    )
            st_2, ab_2, dis_2 = _stratify_somatic_6way(
                recs_2, raw_2, t_sm, n_sm, c2a_som, c2a_hc_bed, seqs,
                unbiased_counts_recs=tc_def_recs, unbiased_samples=tc_def_set, nominal_purity=1.0, min_dp=30,
            )
            stratifications[key_lbl] = st_2
            abstention_partitions[f"{key_lbl}_somatic"] = ab_2
            disagreements[key_lbl] = dis_2

        if c2_tag == "c2a_std":
            c2a_sweep = {}
            for m_key, m_cfg in SOLVER_MODES:
                if m_key not in raw_2:
                    continue
                pts = []
                for qthr in QVAL_SWEEP:
                    r_q = classify_raw_sites(
                        sm_2, raw_2[m_key], threshold=qthr, sb_snv=m_cfg["sb_snv"],
                        sb_indel=m_cfg["sb_indel"], legacy_gt=m_cfg["legacy_gt"], p_adjust=m_cfg["p_adjust"],
                        pairs=pairs_2a, only_samples={"HCC1395_WES_T1", "HCC1395BL_WES_N1"},
                    )
                    ev_q = evaluate_somatic_paired(r_q, "HCC1395_WES_T1", "HCC1395BL_WES_N1", c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]
                    pts.append({
                        "qval": qthr, "tp": ev_q["tp_somatic"], "truth_total": ev_q["truth_total"],
                        "recall": ev_q["recall"], "fp": ev_q["fp_somatic"], "fp_per_mb": ev_q["fp_per_mb"],
                        "precision": ev_q["precision"], "germline_leaked": ev_q["germline_leaked_as_somatic"],
                    })
                c2a_sweep[m_key] = pts
            matched_fp_sweeps["c2a_std_wes"] = c2a_sweep
            matched_fp_tables["c2a_std_wes"] = _matched_fp_operating_points(c2a_sweep, [0, 1, 2, 3, 5])
        del raw_2, recs_2
        gc.collect()

    # 3. Cohort 2B 200x WGS purity dilutions (0%, 5%, 20%, 100% at dp20 + 100% at dp30)
    c2b_0pct_raw = {}
    c2b_0pct_sm = []
    for pur, pur_frac, dp_tag, min_dp_val, q0_p in [
        ("0pct", 0.0, "dp20", 20, runs_v2 / "c2b_0pct_v200_dp20_q0/calls.vcf"),
        ("5pct", 0.05, "dp20", 20, runs_v2 / "c2b_5pct_v200_dp20_q0/calls.vcf"),
        ("20pct", 0.20, "dp20", 20, runs_v2 / "c2b_20pct_v200_dp20_q0/calls.vcf"),
        ("100pct", 1.0, "dp20", 20, runs_v2 / "c2b_100pct_v200_dp20_q0/calls.vcf"),
        ("100pct", 1.0, "dp30", 30, runs_201 / "i201_c2b_100pct_v200_dp30_q0/calls.vcf"),
    ]:
        coh_k = f"c2b_{pur}_{dp_tag}"
        t_sm = f"HCC1395_SPP_{pur}"
        pair_b = [(t_sm, "HCC1395BL_WGS_N1")]
        sm_b, raw_b, recs_b = load_6way(coh_k, q0_p, pairs=pair_b)
        if not recs_b:
            continue
        if pur == "0pct":
            c2b_0pct_raw = raw_b
            c2b_0pct_sm = sm_b
        solver_matrix[coh_k] = {}
        for m_key, r_m in recs_b.items():
            solver_matrix[coh_k][m_key] = evaluate_somatic_paired(
                r_m, t_sm, "HCC1395BL_WGS_N1", {} if pur == "0pct" else c2b_som, None, c2b_hc_bed, c2b_hc_bp, seqs,
                count_records=(None if pur == "0pct" else tc_wgs_recs),
                count_samples=(None if pur == "0pct" else tc_wgs_set),
                count_has_all_snvs=True, nominal_purity=pur_frac,
            )
        if pur != "0pct":
            st_b, ab_b, dis_b = _stratify_somatic_6way(
                recs_b, raw_b, t_sm, "HCC1395BL_WGS_N1", c2b_som, c2b_hc_bed, seqs,
                unbiased_counts_recs=tc_wgs_recs, unbiased_samples=tc_wgs_set,
                nominal_purity=pur_frac, min_dp=min_dp_val,
            )
            stratifications[coh_k] = st_b
            abstention_partitions[coh_k] = ab_b
            disagreements[coh_k] = dis_b

        if pur == "20pct" and dp_tag == "dp20":
            c2b_sweep = {}
            for m_key, m_cfg in SOLVER_MODES:
                if m_key not in raw_b:
                    continue
                pts = []
                for qthr in QVAL_SWEEP:
                    r_q = classify_raw_sites(
                        sm_b, raw_b[m_key], threshold=qthr, sb_snv=m_cfg["sb_snv"],
                        sb_indel=m_cfg["sb_indel"], legacy_gt=m_cfg["legacy_gt"], p_adjust=m_cfg["p_adjust"],
                        pairs=pair_b, only_samples={t_sm, "HCC1395BL_WGS_N1"},
                    )
                    ev_q = evaluate_somatic_paired(r_q, t_sm, "HCC1395BL_WGS_N1", c2b_som, None, c2b_hc_bed, c2b_hc_bp, seqs)["ALL"]
                    neg0_fp = None
                    if m_key in c2b_0pct_raw:
                        r0_q = classify_raw_sites(
                            c2b_0pct_sm, c2b_0pct_raw[m_key], threshold=qthr, sb_snv=m_cfg["sb_snv"],
                            sb_indel=m_cfg["sb_indel"], legacy_gt=m_cfg["legacy_gt"], p_adjust=m_cfg["p_adjust"],
                            pairs=[("HCC1395_SPP_0pct", "HCC1395BL_WGS_N1")],
                            only_samples={"HCC1395_SPP_0pct", "HCC1395BL_WGS_N1"},
                        )
                        neg0_fp = evaluate_somatic_paired(r0_q, "HCC1395_SPP_0pct", "HCC1395BL_WGS_N1", {}, None, c2b_hc_bed, c2b_hc_bp, seqs)["ALL"]["fp_somatic"]
                    pts.append({
                        "qval": qthr, "tp": ev_q["tp_somatic"], "truth_total": ev_q["truth_total"],
                        "recall": ev_q["recall"], "fp": ev_q["fp_somatic"], "fp_per_mb": ev_q["fp_per_mb"],
                        "neg_control_0pct_fp": neg0_fp,
                    })
                c2b_sweep[m_key] = pts
            matched_fp_sweeps["c2b_20pct_dp20"] = c2b_sweep
            matched_fp_tables["c2b_20pct_dp20"] = _matched_fp_operating_points(c2b_sweep, [0, 1, 2, 5])
        if pur != "0pct":
            del raw_b, recs_b
            gc.collect()
        else:
            del recs_b
            gc.collect()
    del c2b_0pct_raw
    gc.collect()

    # 4. Cohort 3A & 3C cfDNA spike-ins
    for c3_tag, mix_sm, q0_p in [
        ("c3a_Ep_q13", "SEQC2_SampleEp_lowVAF", runs_201 / "i201_c3a_Ep_v200_q13_q0/calls.vcf"),
        ("c3a_Ep_q25", "SEQC2_SampleEp_lowVAF", runs_201 / "i201_c3a_Ep_v200_q25_q0/calls.vcf"),
        ("c3a_Df_q25", "SEQC2_SampleDf_ultralowVAF", runs_201 / "i201_c3a_Df_v200_q25_q0/calls.vcf"),
        ("c3_n78_Ep_q25", "SEQC2_SampleEp_lowVAF", runs_v2 / "c3_n78_Ep_v200_q25_q0/calls.vcf"),
        ("c3c_n78_dedup_Ep_q25", "SEQC2_SampleEp_lowVAF", runs_201 / "i201_c3c_n78_dedup_Ep_v200_q25_q0/calls.vcf"),
    ]:
        sm_3, raw_3, recs_3 = load_6way(c3_tag, q0_p)
        if not recs_3:
            continue
        dinfo = lbx_dil[mix_sm]
        bg_sms = [s for s in sm_3 if s.startswith(("LIBIO_", "PRJEB110902_"))]
        solver_matrix[c3_tag] = {}
        for m_key, r_m in recs_3.items():
            solver_matrix[c3_tag][m_key] = evaluate_cfdna_lbx(
                r_m, mix_sm, "SEQC2_SampleBf_0pct", bg_sms, c3_kp, sampleb_gl,
                c3_neg_bed, c3_neg_bp, dinfo["nominal_dilution"], dinfo["empirical_dilution"],
            )
        if c3_tag == "c3a_Ep_q13":
            v1_3_sm, v1_3_recs = parse_needlestack_vcf(runs_base / "c3a_Ep_v1_matched/calls.vcf", seqs)
            if v1_3_recs:
                solver_matrix[c3_tag]["v1_1_historical_matched"] = evaluate_cfdna_lbx(
                    v1_3_recs, mix_sm, "SEQC2_SampleBf_0pct", [s for s in v1_3_sm if s.startswith("LIBIO_")],
                    c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, dinfo["nominal_dilution"], dinfo["empirical_dilution"],
                )

        st_3, ab_3, dis_3 = _stratify_somatic_6way(
            recs_3, raw_3, mix_sm, None, c3_kp_nonbf, c3_neg_bed, seqs,
            nominal_purity=dinfo["nominal_dilution"], min_dp=30, is_cfdna_truth=True,
        )
        stratifications[c3_tag] = st_3
        abstention_partitions[c3_tag] = ab_3
        disagreements[c3_tag] = dis_3

        if c3_tag in ("c3a_Ep_q13", "c3a_Ep_q25", "c3c_n78_dedup_Ep_q25"):
            c3_sweep = {}
            for m_key, m_cfg in SOLVER_MODES:
                if m_key not in raw_3:
                    continue
                pts = [
                    _fast_cfdna_sweep_point(
                        sm_3, raw_3[m_key], qthr, m_cfg["sb_snv"], m_cfg["sb_indel"],
                        mix_sm, "SEQC2_SampleBf_0pct", bg_sms, c3_kp, sampleb_gl,
                        c3_neg_bed, c3_neg_bp,
                    )
                    for qthr in QVAL_SWEEP
                ]
                c3_sweep[m_key] = pts
            matched_fp_sweeps[c3_tag] = c3_sweep
            matched_fp_tables[c3_tag] = _matched_fp_operating_points(c3_sweep, [0, 1, 2, 5, 10, 20])
        del raw_3, recs_3
        gc.collect()

    # 5. Cohort 4 24h FFPE WES
    c4_q0_p = runs_201 / "i201_c4_24h_v200_default_q0/calls.vcf"
    pair_4 = [("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")]
    sm_4, raw_4, recs_4 = load_6way("c4_24h_default", c4_q0_p, pairs=pair_4)
    if recs_4:
        solver_matrix["c4_24h_ffpe"] = {}
        for m_key, r_m in recs_4.items():
            solver_matrix["c4_24h_ffpe"][m_key] = evaluate_somatic_paired(
                r_m, "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs,
                count_records=tc_def_recs, count_samples=tc_def_set, count_has_all_snvs=True, nominal_purity=1.0,
            )
        st_4, ab_4, dis_4 = _stratify_somatic_6way(
            recs_4, raw_4, "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", c2a_som, c2a_hc_bed, seqs,
            unbiased_counts_recs=tc_def_recs, unbiased_samples=tc_def_set, nominal_purity=1.0, min_dp=30,
        )
        stratifications["c4_24h_ffpe"] = st_4
        abstention_partitions["c4_24h_ffpe"] = ab_4
        disagreements["c4_24h_ffpe"] = dis_4

        c4_sweep = {}
        for m_key, m_cfg in SOLVER_MODES:
            if m_key not in raw_4:
                continue
            pts = []
            for qthr in QVAL_SWEEP:
                r_q = classify_raw_sites(
                    sm_4, raw_4[m_key], threshold=qthr, sb_snv=m_cfg["sb_snv"],
                    sb_indel=m_cfg["sb_indel"], legacy_gt=m_cfg["legacy_gt"], p_adjust=m_cfg["p_adjust"],
                    pairs=pair_4, only_samples={"HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N"},
                )
                ev_q = evaluate_somatic_paired(
                    r_q, "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs
                )["ALL"]
                pts.append({
                    "qval": qthr, "tp": ev_q["tp_somatic"], "truth_total": ev_q["truth_total"],
                    "recall": ev_q["recall"], "fp": ev_q["fp_somatic"], "fp_per_mb": ev_q["fp_per_mb"],
                    "precision": ev_q["precision"], "germline_leaked": ev_q["germline_leaked_as_somatic"],
                })
            c4_sweep[m_key] = pts
        matched_fp_sweeps["c4_24h_ffpe"] = c4_sweep
        matched_fp_tables["c4_24h_ffpe"] = _matched_fp_operating_points(c4_sweep, [2, 5, 10, 20, 30])
    del raw_4, recs_4
    gc.collect()

    # 6. Section 4.5: Detailed dosage subgroup breakdown on Cohort 1 same carriers (39,182 shared true carriers)
    dosage_forensics = None
    sm_c1_d, recs_llr = parse_needlestack_vcf(runs_v2 / "c1_full_v200/calls.vcf", seqs)
    _, recs_lgt = parse_needlestack_vcf(runs_v2 / "c1_full_v200_legacy_gt/calls.vcf", seqs)
    if recs_llr and recs_lgt:
        dosage_forensics = compare_dosage_same_carriers(recs_llr, recs_lgt, sm_c1_d, nygc_full)

    # 7. Verify read-count identity between targeted truth-loci VCF and full core2000 q0 VCF on HCC1395_WES_T1
    t1_count_check = Counter()
    _, c2a_std_q0 = parse_needlestack_vcf(runs_v2 / "c2a_std_v200_q0/calls.vcf", seqs)
    if tc_def_recs and c2a_std_q0:
        for k in c2a_som:
            if k in tc_def_recs and k in c2a_std_q0:
                c_a = tc_def_recs[k]["samples"].get("HCC1395_WES_T1")
                c_b = c2a_std_q0[k]["samples"].get("HCC1395_WES_T1")
                if c_a and c_b:
                    t1_count_check["compared"] += 1
                    if (c_a["dp"], c_a["ro"], c_a["ao"]) == (c_b["dp"], c_b["ro"], c_b["ao"]):
                        t1_count_check["exact_match"] += 1
                    else:
                        t1_count_check["mismatch"] += 1

    # 8. Runtime & compute inventory for runs_issue201
    i201_runtime = {}
    for mf in sorted(runs_201.glob("*/metrics.json")):
        m = json.loads(mf.read_text())
        i201_runtime[m["task_id"]] = {
            "engine": m.get("engine"),
            "solver": m.get("solver"),
            "threads": m.get("threads"),
            "wall_sec": m.get("wall_sec"),
            "user_sec": m.get("user_sec"),
            "sys_sec": m.get("sys_sec"),
            "max_rss_kb": m.get("max_rss_kb"),
            "n_emitted_records": m.get("n_emitted_records"),
        }

    summary = {
        "issue": "#201",
        "targeted_truth_count_t1_parity": dict(t1_count_check),
        "direct_vs_reconstructed_parity": parity_checks,
        "solver_6way_matrix": solver_matrix,
        "common_denominator_stratifications": stratifications,
        "matched_fp_sweeps": matched_fp_sweeps,
        "matched_fp_operating_points": matched_fp_tables,
        "abstention_partitions": abstention_partitions,
        "compat_vs_profile_disagreements": disagreements,
        "dosage_forensics_same_carriers": dosage_forensics,
        "issue201_runtime_and_memory": i201_runtime,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "issue201_validation_summary.json").write_text(json.dumps(summary, indent=2))
    write_issue201_svg(summary, out_dir / "fig5_issue201_matched_fp_and_abstentions.svg")
    print(f"Wrote issue201_validation_summary.json and fig5_issue201_matched_fp_and_abstentions.svg to {out_dir}")
    return summary


# ---------------------------------------------------------------------------
# 6. Self-test verifying exact parity against native C++ `needlestack call`
# ---------------------------------------------------------------------------

def self_test():
    # 1. Incomplete beta & NB tail mathematical checks against exact closed forms.
    # For r=1 (sigma=1), NB(r=1, mu) is geometric with P(Y >= y) = (mu / (mu + 1))^y.
    for y in (0, 1, 5, 25):
        for mu in (0.05, 0.8, 4.2):
            expected = 1.0 if y == 0 else (mu / (mu + 1.0)) ** y
            got = nb_tail(y, mu, 1.0)
            assert abs(got - expected) < 1e-13, (y, mu, got, expected)

    # For binomial tail P(Bin(n=10, p=0.2) >= 3) = I_0.2(3, 8) = 1 - (0.8^10 + 10*0.2*0.8^9 + 45*0.04*0.8^8).
    exact_bin = 1.0 - (0.8**10 + 10 * 0.2 * (0.8**9) + 45 * (0.2**2) * (0.8**8))
    assert abs(ibeta(3.0, 8.0, 0.2) - exact_bin) < 1e-14
    assert abs(ibetac(8.0, 3.0, 0.8) - exact_bin) < 1e-14

    # 2. Direct `needlestack call` vs `q0 -> annotate -> classify_raw_sites` end-to-end parity across
    # compat, profile (with ModelConflict / NO_BACKGROUND), --legacy-model, INV_REF, and paired contamination.
    ns_bin = HERE.parents[1] / "build/needlestack"
    sam_bin = shutil.which("samtools")
    bgzip_bin = shutil.which("bgzip")
    if ns_bin.exists() and sam_bin and bgzip_bin:
        from evaluate import normalize_allele, parse_needlestack_vcf
        from run import export_count_only_vcf

        with tempfile.TemporaryDirectory(prefix="ns i201 test ") as folder:
            root = Path(folder)
            seq = "ACGTACGTAA" * 30
            ref_fa = root / "ref.fa"
            ref_fa.write_text(f">chr1\n{seq}\n")
            subprocess.run([sam_bin, "faidx", str(ref_fa)], check=True)
            bed = root / "t.bed"
            bed.write_text("chr1\t0\t120\n")

            bams = []
            for i in range(14):
                sm = f"S{i:02d}"
                sam_lines = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len(seq)}\n@RG\tID:r\tSM:{sm}\n"]
                # Depth: S01 (normal for S00) has low depth 12x to trigger LowPower/UNKNOWN at some thresholds; others 60x.
                dp = 14 if i == 1 else 60
                for j in range(dp):
                    rd = list(seq[:50])
                    # Pos 11 (idx 10, ref 'A'): somatic-like variant in S00 (22/60) + unrelated carrier S05 (25/60 -> triggers POSSIBLE_CONTAMINATION!)
                    if (i == 0 and j < 22) or (i == 5 and j < 25):
                        rd[10] = "G"
                    # Pos 21 (idx 20, ref 'A'): common INV_REF variant in S02..S13 (homozygous 'C' in 11 samples, het in S02, ref in S00/S01)
                    if i >= 3 or (i == 2 and j < 30):
                        rd[20] = "C"
                    # Pos 31 (idx 30, ref 'A'): strand-biased artifact in S03 (all forward reads while ref has both strands)
                    if i == 3 and j < 18:
                        rd[30] = "T"
                        flag = 0
                    else:
                        flag = 16 if (j % 2 == 1) else 0
                    # Pos 41 (idx 40, ref 'A'): S00 has 22/60, S01 has 0/14, S02..S06 have 4/60 (producing 3 profile roots:
                    # SIG_MIN + 2 OTHER_FITS `ERR1|SIG1/ERR2|SIG2`, exercising both `/` and `|` separators and multi-root min power!)
                    if (i == 0 and j < 22) or (2 <= i < 7 and j < 4):
                        rd[40] = "G"
                    sam_lines.append(f"r_{i}_{j}\t{flag}\tchr1\t1\t60\t50M\t*\t0\t0\t{''.join(rd)}\t{'I'*50}\tRG:Z:r\n")
                bp = root / f"{sm}.bam"
                subprocess.run([sam_bin, "view", "-b", "-o", str(bp), "-"], input="".join(sam_lines).encode(), check=True)
                subprocess.run([sam_bin, "index", str(bp)], check=True)
                bams.append(str(bp))

            pairs = [("S00", "S01")]
            pairs_f = root / "pairs.tsv"
            pairs_f.write_text("TUMOR\tNORMAL\nS00\tS01\n")
            q0_vcf = root / "q0.vcf"
            subprocess.run([
                str(ns_bin), "call", "-B", "--min-dp", "10", "--min-qval", "0",
                "--sb-snv", "1000", "--sb-indel", "1000", "--pairs", str(pairs_f),
                "-f", str(ref_fa), "-L", str(bed), "-o", str(q0_vcf), *bams,
            ], check=True)
            cnt_gz = root / "cnt.vcf.gz"
            export_count_only_vcf(q0_vcf, cnt_gz)

            seqs_map = {"chr1": seq}
            for tag, call_flags, ann_flags, thr, sb_s, lgt, padj in [
                ("compat_q65", ["--solver", "compat"], ["--solver", "compat"], 65.0, 4.0, False, "none"),
                ("profile_q65", ["--solver", "profile"], ["--solver", "profile"], 65.0, 4.0, False, "none"),
                ("legacy_q50", ["--legacy-model"], ["--legacy-model"], 50.0, 100.0, True, "bh"),
            ]:
                direct_vcf = root / f"direct_{tag}.vcf"
                ann_vcf = root / f"ann_{tag}.vcf"
                subprocess.run([
                    str(ns_bin), "call", "-B", "--min-dp", "10", "--pairs", str(pairs_f),
                    *call_flags, "-f", str(ref_fa), "-L", str(bed), "-o", str(direct_vcf), *bams,
                ], check=True)
                subprocess.run([
                    str(ns_bin), "annotate", "--min-dp", "10", *ann_flags, "-o", str(ann_vcf), str(cnt_gz),
                ], check=True)
                _, d_recs = parse_needlestack_vcf(direct_vcf, seqs_map)
                sm_list, raw_sites = parse_raw_annotated_vcf(ann_vcf, q0_vcf, seqs_map, normalize_allele)
                r_recs = classify_raw_sites(
                    sm_list, raw_sites, threshold=thr, sb_snv=sb_s, sb_indel=10.0 if sb_s < 50 else 100.0,
                    legacy_gt=lgt, p_adjust=padj, pairs=pairs,
                )
                r_sub = classify_raw_sites(
                    sm_list, raw_sites, threshold=thr, sb_snv=sb_s, sb_indel=10.0 if sb_s < 50 else 100.0,
                    legacy_gt=lgt, p_adjust=padj, pairs=pairs, only_samples={"S00", "S01"},
                )
                assert set(r_sub.keys()) == set(r_recs.keys())
                for rk in r_recs:
                    assert r_sub[rk]["samples"]["S00"] == r_recs[rk]["samples"]["S00"]
                    assert r_sub[rk]["samples"]["S01"] == r_recs[rk]["samples"]["S01"]
                if tag == "profile_q65":
                    # Confirm Pos 41 genuinely exercised OTHER_FITS (`ERR|SIG`) multi-root PowerCalc min()!
                    assert any(rs["alt_fits"] for rs in raw_sites.values()), "expected MULTIPLE_FITS OTHER_FITS in profile self-test"
                    from evaluate import evaluate_cfdna_lbx
                    kp = {("chr1", 11, "A", "G"): {"VAF": "0.5"}}
                    neg_bed = {"chr1": [(0, 120)]}
                    for qt in (20.0, 65.0):
                        rq_full = classify_raw_sites(sm_list, raw_sites, threshold=qt, sb_snv=4.0, sb_indel=10.0, skip_power=True)
                        ev_full = evaluate_cfdna_lbx(rq_full, "S00", "S01", sm_list[2:], kp, set(), neg_bed, 120, 1.0, 1.0)
                        ev_fast = _fast_cfdna_sweep_point(sm_list, raw_sites, qt, 4.0, 10.0, "S00", "S01", sm_list[2:], kp, set(), neg_bed, 120)
                        assert (ev_fast["tp"], ev_fast["fp"], ev_fast["bg_lowvaf_calls_per_donor"]) == (
                            ev_full["tp"], ev_full["sample_bf_fp_count"], ev_full["bg_lowvaf_calls_per_donor"]
                        ), (ev_fast, ev_full)
                parity = verify_reconstruction_parity(d_recs, r_recs)
                assert parity["record_presence_diff"] == 0, (tag, parity)
                assert parity["pos_decision_concordance"] == 1.0, (tag, parity)
                assert parity["gt_concordance"] == 1.0, (tag, parity)
                assert parity["ft_concordance"] == 1.0, (tag, parity)
                assert parity["status_concordance"] == 1.0, (tag, parity)
    print("issue201.py self-test OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        self_test()


if __name__ == "__main__":
    main()
