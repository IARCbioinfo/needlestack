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
    only_samples: set[str] | None = None,
) -> dict:
    """Exact Python mirror of src/variants.cpp:variant() + classify() returning evaluate.py-compatible records.

    Finding 2.A: power is ALWAYS evaluated for all output samples (and paired partners), so underpowered
    samples at INV_REF sites receive GT=./., FT=LowPower rather than passing 1/1 genotypes.
    """
    sm_to_idx = {sm: i for i, sm in enumerate(samples)}
    idx_pairs: list[tuple[int, int]] = []
    for t_sm, n_sm in (pairs or []):
        ti = sm_to_idx.get(t_sm, -1)
        ni = sm_to_idx.get(n_sm, -1)
        if ti >= 0 or ni >= 0:
            idx_pairs.append((ti, ni))

    n_samp = len(samples)
    if only_samples is not None and not idx_pairs:
        power_indices = [sm_to_idx[sm] for sm in samples if sm in only_samples]
    else:
        power_indices = list(range(n_samp))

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
        if has_fit and power_indices:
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
            for i in power_indices:
                c = cells[i]
                ck = (c["dp"], af_target[i])
                p_sc = p_cache.get(ck)
                if p_sc is None:
                    p_sc = min(pm.score(c["dp"], af_target[i], normal_sigma) for pm in p_models)
                    p_cache[ck] = p_sc
                powers_out[i] = p_sc
                if states[i] == "Negative" and p_sc < threshold:
                    states[i] = "LowPower"

            if idx_pairs:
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

        for i in power_indices if (only_samples is not None and not idx_pairs) else range(n_samp):
            sm = samples[i]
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
# 3. Direct-call vs annotate-reconstruction parity verifier (Finding 2.D)
# ---------------------------------------------------------------------------

def verify_reconstruction_parity(direct_recs: dict, recon_recs: dict, endpoint_fn=None) -> dict:
    """Compare sample-level calls across both shared records and the full union, plus any scientific endpoint delta."""
    all_keys = sorted(set(direct_recs.keys()) | set(recon_recs.keys()))
    any_rec = next(iter(direct_recs.values()), None) or next(iter(recon_recs.values()), None)
    n_samples = len(any_rec["samples"]) if any_rec else 0

    c = Counter()
    mismatch_examples = []
    for key in all_keys:
        rd = direct_recs.get(key)
        rr = recon_recs.get(key)
        if rd is None or rr is None:
            c["record_presence_diff"] += 1
            if rd is not None:
                c["direct_only_records"] += 1
                present = rd
            else:
                c["recon_only_records"] += 1
                present = rr
            for sm, cp in present["samples"].items():
                c["union_sample_cells"] += 1
                if cp["tested_pos"]:
                    c["union_pos_decision_diff"] += 1
                else:
                    c["union_pos_decision_match"] += 1
                c["union_gt_diff"] += 1
                c["union_ft_diff"] += 1
                if cp["status"] != ".":
                    c["union_status_diff"] += 1
                else:
                    c["union_status_match"] += 1
            if len(mismatch_examples) < 10:
                mismatch_examples.append({
                    "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}",
                    "direct_present": rd is not None,
                    "recon_present": rr is not None,
                })
            continue
        c["shared_records"] += 1
        for sm, cd in rd["samples"].items():
            cr = rr["samples"][sm]
            c["shared_sample_cells"] += 1
            c["union_sample_cells"] += 1
            for field, metric in (("tested_pos", "pos_decision"), ("gt", "gt"), ("ft", "ft"), ("status", "status")):
                if cd[field] == cr[field]:
                    c[f"{metric}_match"] += 1
                    c[f"union_{metric}_match"] += 1
                else:
                    c[f"{metric}_diff"] += 1
                    c[f"union_{metric}_diff"] += 1
            if (cd["tested_pos"], cd["gt"], cd["ft"], cd["status"]) != (cr["tested_pos"], cr["gt"], cr["ft"], cr["status"]):
                if len(mismatch_examples) < 10:
                    mismatch_examples.append({
                        "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}",
                        "sample": sm,
                        "direct": [cd["gt"], cd["ft"], cd["status"], round(cd["qval"], 3), round(cd["qmin"], 3)],
                        "recon": [cr["gt"], cr["ft"], cr["status"], round(cr["qval"], 3), round(cr["qmin"], 3)],
                    })

    sh_tot = c["shared_sample_cells"]
    un_tot = c["union_sample_cells"]
    endpoint_delta = None
    if endpoint_fn is not None:
        d_ep = endpoint_fn(direct_recs)
        r_ep = endpoint_fn(recon_recs)
        endpoint_delta = {
            "direct": d_ep,
            "reconstructed": r_ep,
            "tp_diff_recon_minus_direct": (r_ep["tp"] - d_ep["tp"]) if (d_ep.get("tp") is not None and r_ep.get("tp") is not None) else None,
            "fp_diff_recon_minus_direct": (r_ep["fp"] - d_ep["fp"]) if (d_ep.get("fp") is not None and r_ep.get("fp") is not None) else None,
        }

    return {
        "n_samples": n_samples,
        "union_records": len(all_keys),
        "shared_records": c["shared_records"],
        "record_presence_diff": c["record_presence_diff"],
        "direct_only_records": c["direct_only_records"],
        "recon_only_records": c["recon_only_records"],
        "total_sample_cells": sh_tot,
        "union_sample_cells": un_tot,
        "pos_decision_concordance": round(c["pos_decision_match"] / sh_tot, 7) if sh_tot else None,
        "gt_concordance": round(c["gt_match"] / sh_tot, 7) if sh_tot else None,
        "ft_concordance": round(c["ft_match"] / sh_tot, 7) if sh_tot else None,
        "status_concordance": round(c["status_match"] / sh_tot, 7) if sh_tot else None,
        "union_pos_decision_concordance": round(c["union_pos_decision_match"] / un_tot, 7) if un_tot else None,
        "union_gt_concordance": round(c["union_gt_match"] / un_tot, 7) if un_tot else None,
        "union_ft_concordance": round(c["union_ft_match"] / un_tot, 7) if un_tot else None,
        "union_status_concordance": round(c["union_status_match"] / un_tot, 7) if un_tot else None,
        "endpoint_comparison": endpoint_delta,
        "counts": dict(c),
        "mismatch_examples": mismatch_examples,
    }


# ---------------------------------------------------------------------------
# 4. Native-exact exclusion, fitted-background support, and abstentions (2.B)
# ---------------------------------------------------------------------------

def site_covariates_from_raw(
    site: dict | None,
    min_dp: int = 30,
    min_ao: int = 3,
    min_af: float = 0.0,
    extra_af: float = 0.20,
    extra_min: float = 0.0,
    extra_max: float = 0.50,
    extra_enabled: bool = True,
) -> dict:
    """Exact Python mirror of src/model.cpp:410-447 pre-fit eligibility, exclusion rules, INV_REF orientation, and fitted background support."""
    if site is None:
        return {
            "emitted": False,
            "candidate_state": "absent_from_q0_union",
            "prefit_eligible": False,
            "sig_regime": "absent_from_q0_union",
            "eligible_excl_count": None,
            "eligible_excl_frac": None,
            "actually_excluded": False,
            "actual_excl_bin": "absent_from_q0_union",
            "fitted_bg_support": None,
            "fitted_bg_support_bin": "absent_from_q0_union",
            "exploratory_non_top_support_bin": "absent_from_q0_union",
        }

    cells = site["cells"]
    n = len(cells)
    if n == 0:
        return {
            "emitted": True,
            "candidate_state": "skipped_prefit_gate",
            "prefit_eligible": False,
            "sig_regime": "skipped_prefit_gate",
            "eligible_excl_count": 0,
            "eligible_excl_frac": 0.0,
            "actually_excluded": False,
            "actual_excl_bin": "0_none_eligible",
            "fitted_bg_support": None,
            "fitted_bg_support_bin": "skipped_prefit_gate",
            "exploratory_non_top_support_bin": "0_none_outside_top",
        }

    # Match src/model.cpp:404-411: gate on original ALT before inversion or exclusion, then orient INV_REF.
    peak_ao = max(c["ao"] for c in cells)
    peak_af = max((c["ao"] / c["dp"] for c in cells if c["dp"] > 0), default=0.0)
    high = sum(1 for c in cells if c["ao"] > 0.8 * c["dp"])
    inv = site["inv_ref"] if (site["has_fit"] or "INV_REF" in site["warns"]) else (high > (n // 2))

    def tested_count(c: dict) -> int:
        return c["ro"] if inv else c["ao"]

    # Match src/model.cpp:415-417 across the ENTIRE cohort `n` (including 0 < dp <= min_dp samples).
    excluded = sum(1 for c in cells if c["dp"] > 0 and (tested_count(c) / c["dp"]) > extra_af)
    elig_frac = excluded / n
    rule_extra = bool(extra_enabled and (excluded > extra_min * n) and (excluded < extra_max * n) and (n - excluded > 10))
    if site["has_fit"] or site["fit_status"] in ("NO_BACKGROUND", "UNRESOLVED"):
        actually_excluded = "EXTRA_ROBUST_GL" in site["warns"]
    else:
        actually_excluded = rule_extra

    if excluded == 0:
        excl_bin = "0_none_eligible"
    elif actually_excluded:
        if elig_frac <= 0.10:
            excl_bin = "1_excluded_le10pct"
        elif elig_frac <= 0.25:
            excl_bin = "2_excluded_10_25pct"
        else:
            excl_bin = "3_excluded_25_50pct"
    else:
        if not extra_enabled:
            excl_bin = "4a_not_excluded_disabled"
        elif excluded <= extra_min * n:
            excl_bin = "4b_not_excluded_le_extra_min"
        elif excluded >= extra_max * n:
            excl_bin = "4c_not_excluded_ge_extra_max"
        else:
            excl_bin = "4d_not_excluded_retained_le10"

    # Match src/model.cpp:423-439 pre-fitting coverage and count eligibility across retained samples (including dp == 0 for median DP).
    retained_all = [
        c for c in cells
        if not (actually_excluded and c["dp"] > 0 and (tested_count(c) / c["dp"]) > extra_af)
    ]
    k_ret = len(retained_all)
    enough = sum(1 for c in retained_all if c["dp"] > min_dp)
    ret_max_ao = max((tested_count(c) for c in retained_all), default=0)
    ret_max_af = max((tested_count(c) / c["dp"] for c in retained_all if c["dp"] > 0), default=0.0)
    ret_dps = sorted(c["dp"] for c in retained_all)
    median_dp = 0.5 * (ret_dps[(k_ret - 1) // 2] + ret_dps[k_ret // 2]) if k_ret > 0 else 0.0
    prefit_eligible = bool(
        peak_ao >= min_ao
        and peak_af >= min_af
        and k_ret > 0
        and enough >= 10
        and (actually_excluded or (ret_max_ao > 0 and ret_max_ao >= min_ao and ret_max_af >= min_af))
        and median_dp >= min_dp
    )

    fs_raw = site.get("fit_status")
    if fs_raw == "SKIPPED" or (not site.get("has_fit") and fs_raw not in ("NO_BACKGROUND", "UNRESOLVED") and not prefit_eligible):
        is_skipped_prefit = True
    else:
        is_skipped_prefit = False

    # Keep exploratory non-top-carrier support strictly separate from actual fitted-background support.
    pos_dp_cells = [c for c in cells if c["dp"] > 0]
    if len(pos_dp_cells) <= 1:
        non_top_nonzero = 0
    else:
        ranked = sorted(pos_dp_cells, key=lambda c: (tested_count(c) / c["dp"], tested_count(c)))
        non_top_nonzero = sum(1 for c in ranked[:-1] if tested_count(c) > 0)
    if non_top_nonzero == 0:
        non_top_bin = "0_none_outside_top"
    elif non_top_nonzero == 1:
        non_top_bin = "1_one_outside_top"
    elif non_top_nonzero <= 3:
        non_top_bin = "2_two_to_three_outside_top"
    else:
        non_top_bin = "3_ge4_outside_top"

    if is_skipped_prefit:
        return {
            "emitted": True,
            "candidate_state": "skipped_prefit_gate",
            "prefit_eligible": False,
            "sig_regime": "skipped_prefit_gate",
            "eligible_excl_count": excluded,
            "eligible_excl_frac": round(elig_frac, 4),
            "actually_excluded": actually_excluded,
            "actual_excl_bin": excl_bin,
            "fitted_bg_support": None,
            "fitted_bg_support_bin": "skipped_prefit_gate",
            "exploratory_non_top_support_bin": non_top_bin,
        }

    # Match src/model.cpp:440-446: among pre-fit eligible candidates, positive-depth retained samples form the fitted background `data`.
    fitted_cells = [c for c in retained_all if c["dp"] > 0]
    fitted_support = sum(1 for c in fitted_cells if tested_count(c) > 0)
    if fitted_support == 0:
        fitted_bg_bin = "0_zero_background"
        cand_state = "eligible_zero_background"
    elif fitted_support == 1:
        fitted_bg_bin = "1_single_support"
        cand_state = "eligible_positive_background"
    elif fitted_support <= 3:
        fitted_bg_bin = "2_low_support_2_3"
        cand_state = "eligible_positive_background"
    else:
        fitted_bg_bin = "3_dense_support_ge4"
        cand_state = "eligible_positive_background"

    sig = site["sig"]
    if not site["has_fit"] or sig is None:
        if fs_raw == "NO_BACKGROUND":
            sig_reg = "no_fit_NO_BACKGROUND"
        else:
            sig_reg = f"other_fit_failure_{fs_raw or 'UNKNOWN'}"
    elif sig <= 0.00105:
        sig_reg = "1_lower_bound_0.001"
    elif sig >= 9.9:
        sig_reg = "3_upper_bound_ge9.9"
    else:
        sig_reg = "2_interior"

    return {
        "emitted": True,
        "candidate_state": cand_state,
        "prefit_eligible": prefit_eligible,
        "sig_regime": sig_reg,
        "eligible_excl_count": excluded,
        "eligible_excl_frac": round(elig_frac, 4),
        "actually_excluded": actually_excluded,
        "actual_excl_bin": excl_bin,
        "fitted_bg_support": fitted_support,
        "fitted_bg_support_bin": fitted_bg_bin,
        "exploratory_non_top_support_bin": non_top_bin,
    }


def unthresholded_normal_power_bin(
    raw_site: dict | None,
    normal_idx: int | None,
    unbiased_normal_dp: int | None = None,
    power_threshold: float = 65.0,
    p_adjust: str = "none",
    normal_sigma: float = 0.1,
) -> str:
    """Compute paired-normal power stratum strictly from unthresholded evidence (Finding 2.B.4)."""
    if normal_idx is None or normal_idx < 0:
        return "unpaired"
    if raw_site is None:
        if unbiased_normal_dp is not None and unbiased_normal_dp == 0:
            return "normal_unfitted_dp0"
        return "normal_unfitted_candidate_skipped"
    cells = raw_site["cells"]
    n_dp = cells[normal_idx]["dp"]
    if not raw_site["has_fit"]:
        return f"normal_nofit_{raw_site['fit_status']}"
    if n_dp <= 0:
        return "normal_nodepth_dp0"
    inv_ref = raw_site["inv_ref"]
    dp_k = [(c["dp"], c["ro"] if inv_ref else c["ao"]) for c in cells] if p_adjust == "bh" else None
    p_models = [PowerCalc(raw_site["err"], raw_site["sig"], p_adjust, dp_k)]
    for ae, asig in raw_site["alt_fits"]:
        p_models.append(PowerCalc(ae, asig, p_adjust, dp_k))
    n_qmin = min(pm.score(n_dp, -1.0, normal_sigma) for pm in p_models)
    return "normal_underpowered_qmin_lt65" if n_qmin < power_threshold else "normal_powered_qmin_ge65"


def _sample_state_on_unemitted_fitted_site(
    raw_site: dict,
    sample_idx: int,
    threshold: float,
    sb_snv: float,
    sb_indel: float,
    p_adjust: str = "none",
    power_af: float = -1.0,
    normal_sigma: float = 0.1,
) -> str:
    """Determine exact sample state on a fitted site that was below site emission at `threshold` (Finding 2.B.5)."""
    cells = raw_site["cells"]
    c = cells[sample_idx]
    if c["dp"] <= 0:
        return "BelowThreshold_NoDepth"
    sb_lim = sb_snv if raw_site["is_snv"] else sb_indel
    if c["q_lo"] >= threshold and c["sor"] > sb_lim:
        return "StrandBias"
    if c["q_hi"] >= threshold > c["q_lo"]:
        return "ModelConflict"
    inv_ref = raw_site["inv_ref"]
    dp_k = [(x["dp"], x["ro"] if inv_ref else x["ao"]) for x in cells] if p_adjust == "bh" else None
    p_models = [PowerCalc(raw_site["err"], raw_site["sig"], p_adjust, dp_k)]
    for ae, asig in raw_site["alt_fits"]:
        p_models.append(PowerCalc(ae, asig, p_adjust, dp_k))
    pwr = min(pm.score(c["dp"], power_af, normal_sigma) for pm in p_models)
    return "BelowThreshold_LowPower" if pwr < threshold else "BelowThreshold_PoweredNegative"


def classify_truth_outcome_germline(
    rec: dict | None,
    raw_site: dict | None,
    sample: str,
    sample_idx: int | None,
    true_dosage: int,
    mode_cfg: dict,
) -> str:
    """Mutually exclusive outcome partition for a true germline carrier (Findings 2.B.3 & 2.B.5)."""
    if rec is None:
        if raw_site is None:
            return "CandidateSkipped_UnemittedAtQ0"
        if not raw_site["has_fit"]:
            fs = raw_site["fit_status"]
            return "SkippedFit_CoverageOrCountGate" if fs == "SKIPPED" else f"NoFit_{fs}"
        if sample_idx is None:
            return "CandidateSkipped_UnemittedAtQ0"
        return _sample_state_on_unemitted_fitted_site(
            raw_site, sample_idx,
            threshold=mode_cfg["threshold"],
            sb_snv=mode_cfg["sb_snv"],
            sb_indel=mode_cfg["sb_indel"],
            p_adjust=mode_cfg["p_adjust"],
            power_af=-1.0,
        )

    cell = rec["samples"].get(sample)
    if cell is None:
        return "CandidateSkipped_UnemittedAtQ0"
    inv = rec["inv_ref"]
    called_alt = (not inv and cell["tested_pos"] and cell["alt_dosage"] in (1, 2)) or (
        inv and cell["alt_dosage"] in (1, 2) and rec["filter"] in ("PASS", ".")
    )
    if called_alt:
        return "CorrectPositive_ExactDosage" if cell["alt_dosage"] == true_dosage else "CorrectPositive_DosageError"
    ft = cell["ft"]
    if ft == "NoFit" or rec["filter"] == "NoFit":
        fs = rec.get("fit_status") or str(rec["info"].get("FIT", "UNKNOWN")).split(",")[0]
        return "SkippedFit_CoverageOrCountGate" if fs == "SKIPPED" else f"NoFit_{fs}"
    # Finding 2.B.3: check NoDepth / dp == 0 BEFORE LowPower or generic missing GT!
    if ft == "NoDepth" or cell["dp"] == 0:
        return "NoDepth"
    if "ModelConflict" in ft:
        return "ModelConflict"
    if "StrandBias" in ft:
        return "StrandBias"
    if "LowPower" in ft or cell["gt"] == "./.":
        return "LowPower"
    return "PoweredNegative"


def classify_truth_outcome_somatic(
    rec: dict | None,
    raw_site: dict | None,
    tumor_sm: str,
    tumor_idx: int | None,
    normal_sm: str | None,
    mode_cfg: dict,
    unbiased_tumor_cell: dict | None = None,
) -> str:
    """Mutually exclusive outcome partition for a true somatic variant (Findings 2.B.3 & 2.B.5)."""
    if rec is None:
        if raw_site is None:
            if unbiased_tumor_cell is not None:
                if unbiased_tumor_cell["dp"] <= 0:
                    return "CandidateSkipped_NoDepth"
                if unbiased_tumor_cell["ao"] == 0:
                    return "CandidateSkipped_ZeroAlt"
                return "CandidateSkipped_BelowGate"
            return "CandidateSkipped_UnemittedAtQ0"
        if not raw_site["has_fit"]:
            fs = raw_site["fit_status"]
            return "SkippedFit_CoverageOrCountGate" if fs == "SKIPPED" else f"NoFit_{fs}"
        if tumor_idx is None:
            return "CandidateSkipped_UnemittedAtQ0"
        return _sample_state_on_unemitted_fitted_site(
            raw_site, tumor_idx,
            threshold=mode_cfg["threshold"],
            sb_snv=mode_cfg["sb_snv"],
            sb_indel=mode_cfg["sb_indel"],
            p_adjust=mode_cfg["p_adjust"],
            power_af=(0.01 if normal_sm is not None else -1.0),
        )

    tc = rec["samples"].get(tumor_sm)
    nc = rec["samples"].get(normal_sm) if normal_sm else None
    if tc is None:
        return "CandidateSkipped_UnemittedAtQ0"
    if tc["ft"] == "NoFit" or rec["filter"] == "NoFit":
        fs = rec.get("fit_status") or str(rec["info"].get("FIT", "UNKNOWN")).split(",")[0]
        return "SkippedFit_CoverageOrCountGate" if fs == "SKIPPED" else f"NoFit_{fs}"
    if tc["ft"] == "NoDepth" or tc["dp"] == 0:
        return "NoDepth"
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
    if "LowPower" in ft or tc["gt"] == "./.":
        return "LowPower"
    return "PoweredNegative"


# ---------------------------------------------------------------------------
# 5. Streaming historical v1.1 QVAL-sweep evaluator (Section 4)
# ---------------------------------------------------------------------------

def sweep_historical_v1_q0_vcf(
    v1_q0_vcf: Path,
    thresholds: list[float],
    seqs: dict,
    normalize_fn,
    mode: str,
    target_sample: str,
    truth_dict: dict,
    callable_bed_by_chr: dict,
    callable_bp: int,
    pairs: list[tuple[str, str]] | None = None,
    neg_sample: str | None = None,
    bg_samples: list[str] | None = None,
    sampleb_germline: set | None = None,
    germline_truth: dict | None = None,
    sb_snv: float = 100.0,
    sb_indel: float = 100.0,
    q50_Out: dict | None = None,
) -> list[dict]:
    """Single-pass streaming QVAL sweep over genuine Needlestack v1.1 `--min_qval 0` VCFs (bin/needlestack.r rules)."""
    from evaluate import fmt_prop, in_bed, wilson_ci

    if not v1_q0_vcf.exists():
        return []
    n_thr = len(thresholds)
    tp_acc = [0] * n_thr
    fp_acc = [0] * n_thr
    bg_acc = [0] * n_thr
    gl_leak_acc = [0] * n_thr if germline_truth is not None else None
    q50_idx = next((i for i, t in enumerate(thresholds) if abs(t - 50.0) < 1e-6), -1)
    q50_emitted_keys: set[tuple[str, int, str, str]] = set()
    q50_tp_keys: set[tuple[str, int, str, str]] = set()
    q50_fp_keys: set[tuple[str, int, str, str]] = set()

    if mode == "cfdna":
        eff_truth = {k for k in truth_dict if not sampleb_germline or k not in sampleb_germline}
    else:
        eff_truth = set(truth_dict.keys())
    truth_total = len(eff_truth)

    samples: list[str] = []
    sm_i: dict[str, int] = {}
    ti = -1
    bi = -1
    bg_idxs: list[int] = []
    idx_pairs: list[tuple[int, int]] = []

    opener = gzip.open if v1_q0_vcf.suffix == ".gz" else open
    with opener(v1_q0_vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM\t"):
                samples = line.rstrip("\n").split("\t")[9:]
                sm_i = {s: i for i, s in enumerate(samples)}
                ti = sm_i.get(target_sample, -1)
                bi = sm_i.get(neg_sample, -1) if neg_sample else -1
                bg_idxs = [sm_i[s] for s in (bg_samples or []) if s in sm_i]
                idx_pairs = [(sm_i[t], sm_i[n]) for t, n in (pairs or []) if t in sm_i and n in sm_i]
                continue
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            key = normalize_fn(p[0], int(p[1]), p[3], p[4], seqs)
            inv = "INV_REF" in p[7]
            is_snv = len(p[3]) == 1 and len(p[4]) == 1
            sb_lim = sb_snv if is_snv else sb_indel
            fi = {k: i for i, k in enumerate(p[8].split(":"))}
            iq = fi["QVAL_INV"] if "QVAL_INV" in fi else fi["QVAL"]
            idp, iro, iao, isor, iqmin = fi["DP"], fi["RO"], fi["AO"], fi["SOR"], fi["QVAL_minAF"]

            qvals, dps, aos, ks, sors, qmins = [], [], [], [], [], []
            max_q = 0.0
            max_q_sb = 0.0
            for cs in p[9:]:
                v = cs.split(":")
                qv = float(v[iq]) if v[iq] not in (".", "NA", "NaN") else 0.0
                sr = float(v[isor]) if v[isor] not in (".", "NA", "NaN") else -1.0
                dp = int(v[idp]) if v[idp].isdigit() else 0
                ao = int(v[iao]) if v[iao].isdigit() else 0
                ro = int(v[iro]) if v[iro].isdigit() else 0
                kv = ro if inv else ao
                qm = float("inf") if v[iqmin] == "Inf" else (float(v[iqmin]) if v[iqmin] not in (".", "NA", "NaN") else 0.0)
                if qv > max_q:
                    max_q = qv
                if sr <= sb_lim and qv > max_q_sb:
                    max_q_sb = qv
                qvals.append(qv)
                dps.append(dp)
                aos.append(ao)
                ks.append(kv)
                sors.append(sr)
                qmins.append(qm)

            in_callable = in_bed(key[0], key[1], len(key[2]), callable_bed_by_chr)
            is_true = key in eff_truth

            for th_i, T in enumerate(thresholds):
                if max_q < T or max_q_sb < T:
                    continue
                if th_i == q50_idx:
                    q50_emitted_keys.add(key)
                if mode == "giab":
                    if not in_callable or ti < 0:
                        continue
                    # Exact v1.1 genotype rule (bin/needlestack.r:403-410 & 555-562)
                    alt_dos = 2 if inv else 0
                    if qvals[ti] >= T and sors[ti] <= sb_lim:
                        if dps[ti] > 0 and (ks[ti] / dps[ti]) < 0.75:
                            alt_dos = 1
                        else:
                            alt_dos = 0 if inv else 2
                    if qvals[ti] < T and qmins[ti] < T:
                        alt_dos = -1
                    tested_pos = (not inv and alt_dos in (1, 2)) or (inv and alt_dos in (0, 1))
                    is_alt_call = (not inv and tested_pos and alt_dos in (1, 2)) or (inv and alt_dos in (1, 2))
                    if is_alt_call:
                        if is_true:
                            tp_acc[th_i] += 1
                            if th_i == q50_idx:
                                q50_tp_keys.add(key)
                        else:
                            fp_acc[th_i] += 1
                            if th_i == q50_idx:
                                q50_fp_keys.add(key)
                elif mode == "somatic_paired":
                    if not in_callable or ti < 0 or inv:
                        continue
                    # Exact v1.1 paired status rule (bin/needlestack.r:356-373)
                    t_gt_pos = qvals[ti] >= T and sors[ti] <= sb_lim
                    if not t_gt_pos:
                        continue
                    any_germ_or_unk = False
                    t_is_som = False
                    for t_idx, n_idx in idx_pairs:
                        qt, qn, qmn = qvals[t_idx], qvals[n_idx], qmins[n_idx]
                        if (qt < T and qn > T) or (qt > T and qn < T and qmn < T) or (qt > T and qn > T):
                            any_germ_or_unk = True
                            break
                        if t_idx == ti and qt > T and qn < T and qmn > T:
                            t_is_som = True
                    if t_is_som and not any_germ_or_unk:
                        if is_true:
                            tp_acc[th_i] += 1
                            if th_i == q50_idx:
                                q50_tp_keys.add(key)
                        else:
                            fp_acc[th_i] += 1
                            if th_i == q50_idx:
                                q50_fp_keys.add(key)
                            if gl_leak_acc is not None and germline_truth and key in germline_truth:
                                gl_leak_acc[th_i] += 1
                elif mode == "cfdna":
                    if inv:
                        continue
                    if is_true and ti >= 0 and qvals[ti] >= T and sors[ti] <= sb_lim:
                        tp_acc[th_i] += 1
                        if th_i == q50_idx:
                            q50_tp_keys.add(key)
                    if (
                        bi >= 0
                        and in_callable
                        and key not in truth_dict
                        and (not sampleb_germline or key not in sampleb_germline)
                        and dps[bi] > 0
                        and qvals[bi] >= T
                        and sors[bi] <= sb_lim
                        and (aos[bi] / dps[bi]) < 0.35
                    ):
                        fp_acc[th_i] += 1
                        if th_i == q50_idx:
                            q50_fp_keys.add(key)
                    for bg_i in bg_idxs:
                        if dps[bg_i] > 0 and qvals[bg_i] >= T and sors[bg_i] <= sb_lim and (aos[bg_i] / dps[bg_i]) < 0.10:
                            bg_acc[th_i] += 1

    if q50_Out is not None:
        q50_Out["emitted_keys"] = q50_emitted_keys
        q50_Out["tp_keys"] = q50_tp_keys
        q50_Out["fp_keys"] = q50_fp_keys

    mb = callable_bp / 1e6
    pts = []
    for th_i, T in enumerate(thresholds):
        tp, fp = tp_acc[th_i], fp_acc[th_i]
        row = {
            "qval": T,
            "tp": tp,
            "truth_total": truth_total,
            "recall": fmt_prop(tp / truth_total if truth_total else None),
            "fp": fp,
            "fp_per_mb": round(fp / mb, 3) if mb > 0 else None,
        }
        if mode in ("giab", "somatic_paired"):
            pp, _, _ = wilson_ci(tp, tp + fp)
            row["precision"] = fmt_prop(pp)
        if mode == "somatic_paired" and gl_leak_acc is not None:
            row["germline_leaked"] = gl_leak_acc[th_i]
        if mode == "cfdna":
            row["bg_lowvaf_calls_per_donor"] = round(bg_acc[th_i] / len(bg_samples), 3) if bg_samples else None
        pts.append(row)
    return pts


def _compare_direct_v1_vs_q50_sweep(
    direct_recs: dict,
    q50_details: dict,
    mode: str,
    target_sample: str,
    truth_dict: dict,
    callable_bed_by_chr: dict,
    neg_sample: str | None = None,
    sampleb_germline: set | None = None,
) -> dict:
    """Compare direct historical v1.1 Q50 VCF against swept v1.1 `--min_qval 0` VCF at both aggregate and exact allele levels."""
    from evaluate import in_bed

    d_emitted = set(direct_recs.keys())
    d_tp: set[tuple[str, int, str, str]] = set()
    d_fp: set[tuple[str, int, str, str]] = set()
    eff_truth = {k for k in truth_dict if not sampleb_germline or k not in sampleb_germline} if mode == "cfdna" else set(truth_dict.keys())

    for key, rec in direct_recs.items():
        if mode == "giab":
            if not in_bed(key[0], key[1], len(key[2]), callable_bed_by_chr):
                continue
            c = rec["samples"].get(target_sample)
            if c and ((not rec["inv_ref"] and c["tested_pos"] and c["alt_dosage"] in (1, 2)) or (rec["inv_ref"] and c["alt_dosage"] in (1, 2) and rec["filter"] in ("PASS", "."))):
                (d_tp if key in eff_truth else d_fp).add(key)
        elif mode == "somatic_paired":
            if rec["inv_ref"] or not in_bed(key[0], key[1], len(key[2]), callable_bed_by_chr):
                continue
            c = rec["samples"].get(target_sample)
            if c and c["tested_pos"] and c["status"] == "SOMATIC":
                (d_tp if key in eff_truth else d_fp).add(key)
        elif mode == "cfdna":
            if rec["inv_ref"]:
                continue
            mc = rec["samples"].get(target_sample)
            if key in eff_truth and mc and mc["tested_pos"] and mc["alt_dosage"] in (1, 2):
                d_tp.add(key)
            if (
                neg_sample
                and key not in truth_dict
                and (not sampleb_germline or key not in sampleb_germline)
                and in_bed(key[0], key[1], len(key[2]), callable_bed_by_chr)
            ):
                bfc = rec["samples"].get(neg_sample)
                if bfc and bfc["tested_pos"] and bfc["alt_dosage"] in (1, 2) and bfc["af"] < 0.35:
                    d_fp.add(key)

    s_emitted = q50_details.get("emitted_keys", set())
    s_tp = q50_details.get("tp_keys", set())
    s_fp = q50_details.get("fp_keys", set())
    em_sym = sorted(d_emitted ^ s_emitted)
    tp_sym = sorted(d_tp ^ s_tp)
    fp_sym = sorted(d_fp ^ s_fp)
    return {
        "direct_q50": [len(d_tp), len(d_fp)],
        "sweep_q50": [len(s_tp), len(s_fp)],
        "exact_match": [len(d_tp), len(d_fp)] == [len(s_tp), len(s_fp)],
        "direct_emitted_records": len(d_emitted),
        "sweep_q50_emitted_records": len(s_emitted),
        "emitted_record_sym_diff_count": len(em_sym),
        "tp_allele_sym_diff_count": len(tp_sym),
        "fp_allele_sym_diff_count": len(fp_sym),
        "exact_allele_level_match": len(tp_sym) == 0 and len(fp_sym) == 0 and len(em_sym) == 0,
        "discordant_examples": [f"{c}:{p}:{r}>{a}" for c, p, r, a in (tp_sym + fp_sym + em_sym)[:10]],
    }


# ---------------------------------------------------------------------------
# 6. SVG Figure Generator: Matched-FP Curves & Abstention Partition
# ---------------------------------------------------------------------------

def write_issue201_svg(summary_201: dict, out_svg: Path):
    """Render publication-quality vector SVG of exploratory QVAL sweeps (top) and 6-way abstention partitions (bottom)."""
    w, h = 1140, 795
    colors = {
        "compat_default": "#1b6ca8",
        "compat_noextra": "#5aa9e6",
        "profile_default": "#d1495b",
        "profile_noextra": "#edae49",
        "solver_legacy_matched": "#6a4c93",
        "legacy_model": "#666666",
        "v1_1_historical_matched": "#111111",
    }
    labels = {
        "compat_default": "v2 default (compat, extra-robust)",
        "compat_noextra": "compat (--no-extra-robust)",
        "profile_default": "profile (extra-robust)",
        "profile_noextra": "profile (--no-extra-robust)",
        "solver_legacy_matched": "legacy solver (v2 settings)",
        "legacy_model": "native --legacy-model (BH, Q50, SOR 100)",
        "v1_1_historical_matched": "historical v1.1 pipeline (Nextflow/R, Q50 diamond)",
    }

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" style="max-width:100%;height:auto;" font-family="Helvetica, Arial, sans-serif">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="32" y="34" font-size="18" font-weight="bold" fill="#111111">Needlestack v2.0.0 (#201): Exploratory QVAL Sweeps vs Empirical False-Positive Burden and Abstentions</text>',
        '<text x="32" y="54" font-size="11.5" fill="#444444">Top: QVAL sweeps (10 to 150; circles mark default Q65 / historical Q50; black dashed curve and diamonds show genuine v1.1 Nextflow/R). Bottom: Mutually exclusive truth outcomes.</text>',
    ]

    sweeps = summary_201.get("matched_fp_sweeps", {})
    s_mat = summary_201.get("solver_6way_matrix", {})
    panels = [
        ("c1_giab_hg001", "A. Cohort 1 GIAB HG001 Germline (4.06 Mb)", "fp_per_mb", "recall", 20.0, 0.0, 0.32),
        ("c3a_Ep_q13", "B. Cohort 3A cfDNA SampleEp (-Q 13, 4% Sample A)", "fp", "recall", 40.0, 0.0, 0.55),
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
        # Draw historical v1.1 AFTER legacy_model so overlapping BH curves never obscure the genuine v1.1 reference line or Q50 diamond.
        draw_order = ("legacy_model", "solver_legacy_matched", "compat_noextra", "profile_noextra", "profile_default", "compat_default", "v1_1_historical_matched")
        markers_to_draw = []
        for m_key in draw_order:
            pts = p_data.get(m_key)
            if not isinstance(pts, list) or not pts:
                continue
            coords = []
            def_q = 50.0 if m_key in ("legacy_model", "v1_1_historical_matched") else 65.0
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
                dash = ' stroke-dasharray="4,2"' if m_key == "v1_1_historical_matched" else (' stroke-dasharray="4,3"' if "noextra" in m_key else "")
                sw_val = "2.2" if m_key in ("compat_default", "v1_1_historical_matched") else "2"
                lines.append(f'<polyline fill="none" stroke="{colors[m_key]}" stroke-width="{sw_val}"{dash} points="{" ".join(coords)}"/>')
            if marker:
                markers_to_draw.append((m_key, marker))

        for m_key, marker in markers_to_draw:
            if m_key == "v1_1_historical_matched":
                mx, my = marker
                lines.append(f'<polygon points="{mx:.1f},{my-5.3:.1f} {mx+5.3:.1f},{my:.1f} {mx:.1f},{my+5.3:.1f} {mx-5.3:.1f},{my:.1f}" fill="#111111" stroke="#ffffff" stroke-width="1.2"/>')
            else:
                lines.append(f'<circle cx="{marker[0]:.1f}" cy="{marker[1]:.1f}" r="4.2" fill="{colors[m_key]}" stroke="#ffffff" stroke-width="1.2"/>')

        # On Panel A (c1_full GIAB), plot the direct v1.1 Q50 operating point if no full-exome v1.1 q0 curve exists.
        if pkey == "c1_giab_hg001" and "v1_1_historical_matched" not in p_data:
            v1_c1 = s_mat.get("c1_full", {}).get("v1_1_historical_matched", {}).get("giab_hg001", {}).get("ALL", {})
            if v1_c1.get("fp_per_mb") is not None and v1_c1.get("recall") is not None:
                mx = px + (v1_c1["fp_per_mb"] / xmax) * pw
                my = py + ph - ((v1_c1["recall"] - ymin) / max(1e-9, ymax - ymin)) * ph
                lines.append(f'<polygon points="{mx:.1f},{my-5.3:.1f} {mx+5.3:.1f},{my:.1f} {mx:.1f},{my+5.3:.1f} {mx-5.3:.1f},{my:.1f}" fill="#111111" stroke="#ffffff" stroke-width="1.2"/>')
        lines.append("</g>")

    # Legend for top row
    lx = 58
    ly = 356
    legend_keys = ("compat_default", "compat_noextra", "profile_default", "profile_noextra", "solver_legacy_matched", "legacy_model", "v1_1_historical_matched")
    for idx_m, m_key in enumerate(legend_keys):
        ox = lx + (idx_m % 3) * 365
        oy = ly + (idx_m // 3) * 16
        dash = ' stroke-dasharray="4,2"' if m_key == "v1_1_historical_matched" else (' stroke-dasharray="4,3"' if "noextra" in m_key else "")
        lines.append(f'<line x1="{ox}" y1="{oy-4}" x2="{ox+22}" y2="{oy-4}" stroke="{colors[m_key]}" stroke-width="2.3"{dash}/>')
        if m_key == "v1_1_historical_matched":
            lines.append(f'<polygon points="{ox+11},{oy-8.5} {ox+15.5},{oy-4} {ox+11},{oy+0.5} {ox+6.5},{oy-4}" fill="#111111"/>')
        else:
            lines.append(f'<circle cx="{ox+11}" cy="{oy-4}" r="3.4" fill="{colors[m_key]}"/>')
        lines.append(f'<text x="{ox+28}" y="{oy}" font-size="10.5" fill="#222222">{labels[m_key]}</text>')

    # Bottom row: Stacked horizontal bars of mutually exclusive truth outcomes across 4 cohorts
    ab_data = summary_201.get("abstention_partitions", {})
    bar_cohorts = [
        ("c1_nygc_carriers", "D. Cohort 1 NYGC Carriers", "true"),
        ("c2a_std_somatic", "E. Cohort 2A Matched WES", "somatic"),
        ("c3a_Ep_q25", "F. Cohort 3A cfDNA Ep -Q 25", "somatic"),
        ("c4_24h_ffpe", "G. Cohort 4 24h FFPE WES", "somatic"),
    ]
    cat_order = [
        ("CorrectPositive", "#2a9d8f", "Detected TP"),
        ("Contam_or_PairedMisclass", "#8ab17d", "Contam. / Germ."),
        ("StrandBias", "#f4a261", "StrandBias"),
        ("ModelConflict", "#e76f51", "ModelConflict"),
        ("NoFit_only", "#9b2226", "NoFit (NO_BG/num)"),
        ("SkippedPrefit", "#b56576", "Skipped pre-fit"),
        ("LowPower_or_Unknown", "#e9c46a", "LowPower / Unk"),
        ("NoDepth", "#6c757d", "NoDepth (DP=0)"),
        ("PoweredNegative_or_BelowQ", "#adb5bd", "Powered Neg"),
        ("CandidateSkipped", "#dee2e6", "Not emitted at Q0"),
    ]

    for c_idx, (ckey, cbase, cunit) in enumerate(bar_cohorts):
        bx = 135 + (c_idx % 2) * 535
        by = 438 + (c_idx // 2) * 148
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
                elif k_raw == "FlaggedContamination" or k_raw.startswith("PairedMisclassified") or k_raw.startswith("PositiveOther"):
                    binned["Contam_or_PairedMisclass"] += cnt
                elif "StrandBias" in k_raw:
                    binned["StrandBias"] += cnt
                elif "ModelConflict" in k_raw:
                    binned["ModelConflict"] += cnt
                elif k_raw.startswith("SkippedFit"):
                    binned["SkippedPrefit"] += cnt
                elif k_raw.startswith("NoFit"):
                    binned["NoFit_only"] += cnt
                elif "NoDepth" in k_raw:
                    binned["NoDepth"] += cnt
                elif "LowPower" in k_raw or k_raw.startswith("PairedUnknown"):
                    binned["LowPower_or_Unknown"] += cnt
                elif k_raw.startswith("CandidateSkipped"):
                    binned["CandidateSkipped"] += cnt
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

    # Bottom category legend (2 rows x 5 columns for generous spacing and zero clipping)
    clx = 58
    cly = 748
    for i_c, (_, col, lbl) in enumerate(cat_order):
        ox = clx + (i_c % 5) * 212
        oy = cly + (i_c // 5) * 20
        lines.append(f'<rect x="{ox}" y="{oy-10}" width="10" height="10" fill="{col}" stroke="#666666" stroke-width="0.5"/>')
        lines.append(f'<text x="{ox+14}" y="{oy-1}" font-size="10" fill="#222222">{lbl}</text>')

    lines.append("</svg>\n")
    out_svg.parent.mkdir(parents=True, exist_ok=True)
    out_svg.write_text("\n".join(lines))


# ---------------------------------------------------------------------------
# 7. Complete Issue #201 Multi-Cohort Evaluation Suite (Sections 4.1 - 4.6)
# ---------------------------------------------------------------------------

SOLVER_MODES = [
    ("compat_default", {"threshold": 65.0, "sb_snv": 4.0, "sb_indel": 10.0, "legacy_gt": False, "p_adjust": "none", "extra_enabled": True, "extra_min": 0.0}),
    ("compat_noextra", {"threshold": 65.0, "sb_snv": 4.0, "sb_indel": 10.0, "legacy_gt": False, "p_adjust": "none", "extra_enabled": False, "extra_min": 0.0}),
    ("profile_default", {"threshold": 65.0, "sb_snv": 4.0, "sb_indel": 10.0, "legacy_gt": False, "p_adjust": "none", "extra_enabled": True, "extra_min": 0.0}),
    ("profile_noextra", {"threshold": 65.0, "sb_snv": 4.0, "sb_indel": 10.0, "legacy_gt": False, "p_adjust": "none", "extra_enabled": False, "extra_min": 0.0}),
    ("solver_legacy_matched", {"threshold": 65.0, "sb_snv": 4.0, "sb_indel": 10.0, "legacy_gt": False, "p_adjust": "none", "extra_enabled": True, "extra_min": 0.0}),
    ("legacy_model", {"threshold": 50.0, "sb_snv": 100.0, "sb_indel": 100.0, "legacy_gt": True, "p_adjust": "bh", "extra_enabled": False, "extra_min": 0.1}),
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
    """Exploratory threshold comparisons distinguishing common FP ceilings (FP <= K) from exact equal observed FP counts."""
    ceilings = {}
    exact_equal = {}
    for target in target_fps:
        row_le = {}
        row_eq = {}
        for m_key, pts in sweep_by_mode.items():
            eligible_le = [pt for pt in pts if pt.get("fp") is not None and pt["fp"] <= target]
            if not eligible_le:
                row_le[m_key] = {
                    "achievable_on_grid": False,
                    "min_grid_fp": min((pt["fp"] for pt in pts if pt.get("fp") is not None), default=None),
                }
            else:
                best = max(eligible_le, key=lambda pt: (pt.get("tp", -1), -pt["qval"]))
                row_le[m_key] = {
                    "achievable_on_grid": True,
                    "exact_fp_match": best["fp"] == target,
                    "qval_threshold": best["qval"],
                    "actual_fp": best["fp"],
                    "fp_per_mb": best.get("fp_per_mb"),
                    "tp": best.get("tp"),
                    "truth_total": best.get("truth_total"),
                    "recall": best.get("recall"),
                }

            eligible_eq = [pt for pt in pts if pt.get("fp") == target]
            if not eligible_eq:
                row_eq[m_key] = {"exact_fp_observed_on_grid": False}
            else:
                best_eq = max(eligible_eq, key=lambda pt: (pt.get("tp", -1), -pt["qval"]))
                row_eq[m_key] = {
                    "exact_fp_observed_on_grid": True,
                    "qval_threshold": best_eq["qval"],
                    "actual_fp": best_eq["fp"],
                    "fp_per_mb": best_eq.get("fp_per_mb"),
                    "tp": best_eq.get("tp"),
                    "truth_total": best_eq.get("truth_total"),
                    "recall": best_eq.get("recall"),
                }
        ceilings[f"fp_le_{target}"] = row_le
        exact_equal[f"fp_eq_{target}"] = row_eq
    return {
        "note": "Exploratory post-hoc QVAL grid (10..150) operating points on evaluation data; common_fp_ceilings enforce FP <= target without interpolation, while exact_equal_fp requires exact observed FP == target on the discrete grid.",
        "common_fp_ceilings": ceilings,
        "exact_equal_fp": exact_equal,
        **ceilings,
    }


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

    carrier_only_tags = {"low_depth_het_dp_lt20"}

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
        base_cov = site_covariates_from_raw(base_raw, min_dp=min_dp, extra_min=0.0, extra_enabled=True)
        own_cov_by_m = {
            m_key: site_covariates_from_raw(
                mode_raw.get(m_key, {}).get(key),
                min_dp=min_dp,
                extra_min=m_cfg["extra_min"],
                extra_enabled=m_cfg["extra_enabled"],
            )
            for m_key, m_cfg in SOLVER_MODES
        }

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
                own_cov = own_cov_by_m[m_key]
                cell = rec["samples"].get(sm) if rec else None
                called_alt = bool(
                    cell and (
                        (not rec["inv_ref"] and cell["tested_pos"] and cell["alt_dosage"] in (1, 2))
                        or (rec["inv_ref"] and cell["alt_dosage"] in (1, 2) and rec["filter"] in ("PASS", "."))
                    )
                )
                common_tags = (
                    "ALL",
                    f"vtype__{vt}",
                    f"depth__{dp_bin}",
                    f"recurrence__{ac_bin}",
                    f"common_sig__{base_cov['sig_regime']}",
                    f"own_sig__{own_cov['sig_regime']}",
                    f"extra_excl__{own_cov['actual_excl_bin']}",
                    f"fitted_bg_support__{base_cov['fitted_bg_support_bin']}",
                    f"own_fitted_bg_support__{own_cov['fitted_bg_support_bin']}",
                    f"exploratory_non_top_bg__{base_cov['exploratory_non_top_support_bin']}",
                )
                if true_d > 0:
                    out_cat = classify_truth_outcome_germline(rec, r_site, sm, s_i, true_d, m_cfg)
                    outcomes_here[m_key] = out_cat
                    abstentions[m_key][out_cat] += 1
                    tags = list(common_tags)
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
                        elif "ModelConflict" in out_cat:
                            sc["abstain_conflict"] += 1
                        elif out_cat.startswith("SkippedFit"):
                            sc["abstain_skipped_prefit"] += 1
                        elif out_cat == "NoFit_NO_BACKGROUND":
                            sc["abstain_no_background"] += 1
                            sc["abstain_nofit"] += 1
                        elif out_cat.startswith("NoFit"):
                            sc["abstain_other_fit_failure"] += 1
                            sc["abstain_nofit"] += 1
                        elif out_cat.startswith("CandidateSkipped"):
                            sc["abstain_absent_q0"] += 1
                        elif "NoDepth" in out_cat:
                            sc["abstain_nodepth"] += 1
                        elif "LowPower" in out_cat:
                            sc["abstain_lowpower"] += 1
                        elif "StrandBias" in out_cat:
                            sc["abstain_sb"] += 1
                        else:
                            sc["abstain_powered_negative"] += 1
                else:
                    outcomes_here[m_key] = "FP_Positive" if called_alt else "TrueNegative_or_Abstain"
                    for tg in common_tags:
                        strat_counts[m_key][tg]["panel_noncarrier_total"] += 1
                        if called_alt:
                            strat_counts[m_key][tg]["panel_noncarrier_fp"] += 1

            c_out = outcomes_here.get("compat_default")
            p_out = outcomes_here.get("profile_default")
            pn_out = outcomes_here.get("profile_noextra")
            if true_d > 0:
                c_ok = bool(c_out and c_out.startswith("CorrectPositive"))
                p_ok = bool(p_out and p_out.startswith("CorrectPositive"))
                pn_ok = bool(pn_out and pn_out.startswith("CorrectPositive"))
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

    common_ny_tags = {
        tg
        for by_t in strat_counts.values()
        for tg in by_t
        if tg == "ALL" or tg.split("__", 1)[0] in {"vtype", "depth", "recurrence", "common_sig", "fitted_bg_support", "exploratory_non_top_bg"}
    }
    formatted_strata = {}
    for m_key, by_tag in strat_counts.items():
        formatted_strata[m_key] = {}
        for tg in sorted(set(by_tag.keys()) | common_ny_tags):
            sc = by_tag[tg]
            tc, dc = sc["truth_carriers"], sc["detected"]
            is_carrier_only = tg in carrier_only_tags
            formatted_strata[m_key][tg] = {
                "recall": _fmt_ratio(dc, tc),
                "dosage_concordance": _fmt_ratio(sc["dosage_exact"], dc),
                "abstain_absent_q0": sc["abstain_absent_q0"],
                "abstain_skipped_prefit": sc["abstain_skipped_prefit"],
                "abstain_no_background": sc["abstain_no_background"],
                "abstain_other_fit_failure": sc["abstain_other_fit_failure"],
                "abstain_nofit": sc["abstain_nofit"],
                "abstain_lowpower": sc["abstain_lowpower"],
                "abstain_nodepth": sc["abstain_nodepth"],
                "abstain_conflict": sc["abstain_conflict"],
                "abstain_sb": sc["abstain_sb"],
                "abstain_powered_negative": sc["abstain_powered_negative"],
                "panel_noncarrier_total": None if is_carrier_only else sc["panel_noncarrier_total"],
                "panel_noncarrier_fp": None if is_carrier_only else sc["panel_noncarrier_fp"],
            }
    disagreements = {
        "compat_vs_profile_default": dict(sorted(transitions_vs_profile.items())),
        "compat_vs_profile_noextra": dict(sorted(transitions_vs_profile_noextra.items())),
        "representative_examples": conflict_examples,
    }
    return formatted_strata, {m: dict(c) for m, c in abstentions.items()}, disagreements


def _somatic_dp_bin(dp: int | None) -> str:
    if dp is None:
        return "0_unobserved"
    if dp == 0:
        return "0b_dp_0"
    if dp < 20:
        return "1_dp_1_19"
    if dp < 50:
        return "2_dp_20_49"
    if dp < 100:
        return "3_dp_50_99"
    if dp < 500:
        return "4_dp_100_499"
    return "5_dp_ge500"


def _stratify_somatic_6way(
    mode_recs: dict[str, dict],
    mode_raw: dict[str, dict],
    cohort_samples: list[str],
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
    cfdna_neg_sample: str | None = None,
    cfdna_bg_samples: list[str] | None = None,
    cfdna_all_known_pos: dict | None = None,
    cfdna_sampleb_germline: set | None = None,
) -> tuple[dict, dict, dict]:
    """Common-denominator 4.2 stratifications + 4.4 abstentions + compat-vs-profile disagreements (Findings 2.B & 2.C)."""
    from evaluate import in_bed, is_homopolymer_context, vtype

    compat_raw = mode_raw.get("compat_default", {})
    strat_counts: dict[str, dict[str, Counter]] = {m: defaultdict(Counter) for m, _ in SOLVER_MODES}
    abstentions: dict[str, Counter] = {m: Counter() for m, _ in SOLVER_MODES}
    transitions_vs_profile = Counter()
    examples = []

    sample_idx = {sm: i for i, sm in enumerate(cohort_samples)}
    t_idx = sample_idx.get(tumor_sm)
    n_idx = sample_idx.get(normal_sm) if normal_sm else None
    has_unbiased_t = bool(unbiased_counts_recs is not None and unbiased_samples and tumor_sm in unbiased_samples)
    has_unbiased_n = bool(unbiased_counts_recs is not None and unbiased_samples and normal_sm and normal_sm in unbiased_samples)

    # Pre-build position depth lookup from --all-snvs targeted counts when available so unemitted truth SNVs/indels
    # with AO=0 get exact tumor/normal depths.
    unbiased_pos_dp_t: dict[tuple[str, int], int] = {}
    unbiased_pos_dp_n: dict[tuple[str, int], int] = {}
    if unbiased_counts_recs is not None:
        for uk, urec in unbiased_counts_recs.items():
            if len(uk[2]) == 1 and len(uk[3]) == 1:
                if has_unbiased_t and tumor_sm in urec["samples"]:
                    unbiased_pos_dp_t[(uk[0], uk[1])] = urec["samples"][tumor_sm]["dp"]
                if has_unbiased_n and normal_sm in urec["samples"]:
                    unbiased_pos_dp_n[(uk[0], uk[1])] = urec["samples"][normal_sm]["dp"]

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

        unbiased_tc = None
        obs_dp = None
        if has_unbiased_t:
            urec = unbiased_counts_recs.get(key)
            if urec and tumor_sm in urec["samples"]:
                unbiased_tc = urec["samples"][tumor_sm]
                obs_dp = unbiased_tc["dp"]
            elif (key[0], key[1]) in unbiased_pos_dp_t:
                obs_dp = unbiased_pos_dp_t[(key[0], key[1])]
                unbiased_tc = {"dp": obs_dp, "ao": 0}
        if obs_dp is None and key in compat_raw and t_idx is not None:
            obs_dp = compat_raw[key]["cells"][t_idx]["dp"]

        dp_bin = _somatic_dp_bin(obs_dp)
        base_raw = compat_raw.get(key)
        base_cov = site_covariates_from_raw(base_raw, min_dp=min_dp, extra_min=0.0, extra_enabled=True)

        # Finding 2.B.4: paired-normal power stratum computed strictly from unthresholded compat_raw!
        unbiased_n_dp = None
        if has_unbiased_n:
            urec_n = unbiased_counts_recs.get(key)
            if urec_n and normal_sm in urec_n["samples"]:
                unbiased_n_dp = urec_n["samples"][normal_sm]["dp"]
            elif (key[0], key[1]) in unbiased_pos_dp_n:
                unbiased_n_dp = unbiased_pos_dp_n[(key[0], key[1])]
        norm_pow_bin = unthresholded_normal_power_bin(base_raw, n_idx, unbiased_normal_dp=unbiased_n_dp)

        outcomes_here = {}
        for m_key, m_cfg in SOLVER_MODES:
            rec = mode_recs.get(m_key, {}).get(key)
            r_site = mode_raw.get(m_key, {}).get(key)
            own_cov = site_covariates_from_raw(r_site, min_dp=min_dp, extra_min=m_cfg["extra_min"], extra_enabled=m_cfg["extra_enabled"])
            out_cat = classify_truth_outcome_somatic(rec, r_site, tumor_sm, t_idx, normal_sm, m_cfg, unbiased_tumor_cell=unbiased_tc)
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
                f"fitted_bg_support__{base_cov['fitted_bg_support_bin']}",
                f"own_fitted_bg_support__{own_cov['fitted_bg_support_bin']}",
                f"exploratory_non_top_bg__{base_cov['exploratory_non_top_support_bin']}",
                f"normal_power__{norm_pow_bin}",
            ):
                sc = strat_counts[m_key][tg]
                sc["truth_total"] += 1
                if is_tp:
                    sc["tp"] += 1
                elif "ModelConflict" in out_cat:
                    sc["abstain_conflict"] += 1
                elif out_cat.startswith("SkippedFit"):
                    sc["abstain_skipped_prefit"] += 1
                elif out_cat == "NoFit_NO_BACKGROUND":
                    sc["abstain_no_background"] += 1
                    sc["abstain_nofit"] += 1
                elif out_cat.startswith("NoFit"):
                    sc["abstain_other_fit_failure"] += 1
                    sc["abstain_nofit"] += 1
                elif out_cat.startswith("CandidateSkipped"):
                    if "NoDepth" in out_cat:
                        sc["abstain_nodepth"] += 1
                    else:
                        sc["abstain_absent_q0"] += 1
                elif "NoDepth" in out_cat:
                    sc["abstain_nodepth"] += 1
                elif "LowPower" in out_cat or out_cat.startswith("PairedUnknown_Normal_LowPower"):
                    sc["abstain_lowpower"] += 1
                elif "StrandBias" in out_cat:
                    sc["abstain_sb"] += 1
                elif out_cat == "FlaggedContamination":
                    sc["flagged_contam"] += 1
                else:
                    sc["abstain_other_or_powered_neg"] += 1

        c_out = outcomes_here.get("compat_default")
        p_out = outcomes_here.get("profile_default")
        if c_out != p_out:
            transitions_vs_profile[f"truth:{c_out}->{p_out}"] += 1
            if len(examples) < 20:
                cs = compat_raw.get(key)
                ps = mode_raw.get("profile_default", {}).get(key)
                examples.append({
                    "kind": "somatic_truth_disagreement",
                    "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}",
                    "expected_vaf": round(exp_vaf, 5) if exp_vaf is not None else None,
                    "tumor_dp": cs["cells"][t_idx]["dp"] if (cs and t_idx is not None) else obs_dp,
                    "tumor_ao": cs["cells"][t_idx]["ao"] if (cs and t_idx is not None) else None,
                    "compat_outcome": c_out,
                    "profile_outcome": p_out,
                    "profile_noextra_outcome": outcomes_here.get("profile_noextra"),
                    "compat_fit": [cs["fit_status"], cs["err"], cs["sig"], sorted(cs["warns"])] if cs else None,
                    "profile_fit": [ps["fit_status"], ps["err"], ps["sig"], ps["alt_fits"], sorted(ps["warns"])] if ps else None,
                })

    # Finding 2.C: False-positive stratification using exact cohort-specific negative-control definitions.
    fp_keys_by_mode: dict[str, set] = {}
    if is_cfdna_truth:
        # cfDNA FP endpoint is SEQC2_SampleBf_0pct in KnownNegatives excluding ALL KnownPositives and SampleB germline;
        # background donor low-VAF call burden (<10% AF) is tracked separately; conventional precision is undefined (None).
        neg_sm = cfdna_neg_sample or "SEQC2_SampleBf_0pct"
        all_kp = cfdna_all_known_pos if cfdna_all_known_pos is not None else somatic_truth
        sb_gl = cfdna_sampleb_germline or set()
        bg_sms = list(cfdna_bg_samples or [])
        cfdna_fp_axes = {"ALL", "vtype", "vtype_sub", "common_sig", "own_sig", "extra_excl", "fitted_bg_support", "own_fitted_bg_support", "exploratory_non_top_bg", "normal_power"}
        cfdna_bg_axes = {"ALL", "vtype", "vtype_sub", "own_sig"}

        for m_key, m_cfg in SOLVER_MODES:
            fps = set()
            for key, rec in mode_recs.get(m_key, {}).items():
                if rec["inv_ref"]:
                    continue
                vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
                vt_sub = "SNV" if vt == "SNV" else ("homopolymer_INDEL" if is_homopolymer_context(key[0], key[1], seqs) else "non_homopolymer_INDEL")
                r_site = mode_raw.get(m_key, {}).get(key)
                own_cov = site_covariates_from_raw(r_site, min_dp=min_dp, extra_min=m_cfg["extra_min"], extra_enabled=m_cfg["extra_enabled"])

                # Background donor call count (<10% AF across full shared panel, matching evaluate_cfdna_lbx)
                bg_hits = sum(
                    1 for s in bg_sms
                    if (bc := rec["samples"].get(s)) and bc["tested_pos"] and bc["alt_dosage"] in (1, 2) and bc["af"] < 0.10
                )
                if bg_hits:
                    for b_tg in ("ALL", f"vtype__{vt}", f"vtype_sub__{vt_sub}", f"own_sig__{own_cov['sig_regime']}"):
                        strat_counts[m_key][b_tg]["bg_lowvaf_calls"] += bg_hits

                # SampleBf false-positive endpoint inside KnownNegatives
                if key in all_kp or key in sb_gl or not in_bed(key[0], key[1], len(key[2]), hc_bed_by_chr):
                    continue
                bfc = rec["samples"].get(neg_sm)
                if bfc and bfc["tested_pos"] and bfc["alt_dosage"] in (1, 2) and bfc["af"] < 0.35:
                    fps.add(key)
                    base_cov = site_covariates_from_raw(compat_raw.get(key), min_dp=min_dp, extra_min=0.0, extra_enabled=True)
                    for f_tg in (
                        "ALL",
                        f"vtype__{vt}",
                        f"vtype_sub__{vt_sub}",
                        f"common_sig__{base_cov['sig_regime']}",
                        f"own_sig__{own_cov['sig_regime']}",
                        f"extra_excl__{own_cov['actual_excl_bin']}",
                        f"fitted_bg_support__{base_cov['fitted_bg_support_bin']}",
                        f"own_fitted_bg_support__{own_cov['fitted_bg_support_bin']}",
                        f"exploratory_non_top_bg__{base_cov['exploratory_non_top_support_bin']}",
                        "normal_power__unpaired",
                    ):
                        strat_counts[m_key][f_tg]["sample_bf_fp"] += 1
            fp_keys_by_mode[m_key] = fps
    else:
        somatic_fp_axes = {"ALL", "vtype", "vtype_sub", "depth", "common_sig", "own_sig", "extra_excl", "fitted_bg_support", "own_fitted_bg_support", "exploratory_non_top_bg", "normal_power"}
        for m_key, m_cfg in SOLVER_MODES:
            fps = set()
            for key, rec in mode_recs.get(m_key, {}).items():
                if key in somatic_truth or not in_bed(key[0], key[1], len(key[2]), hc_bed_by_chr):
                    continue
                tc = rec["samples"].get(tumor_sm)
                if not tc or rec["inv_ref"] or not tc["tested_pos"] or tc["status"] != "SOMATIC":
                    continue
                fps.add(key)
                vt = "SNV" if vtype(key[2], key[3]) == "SNV" else "INDEL"
                vt_sub = "SNV" if vt == "SNV" else ("homopolymer_INDEL" if is_homopolymer_context(key[0], key[1], seqs) else "non_homopolymer_INDEL")
                base_raw = compat_raw.get(key)
                base_cov = site_covariates_from_raw(base_raw, min_dp=min_dp, extra_min=0.0, extra_enabled=True)
                own_cov = site_covariates_from_raw(mode_raw.get(m_key, {}).get(key), min_dp=min_dp, extra_min=m_cfg["extra_min"], extra_enabled=m_cfg["extra_enabled"])
                fp_dp_bin = _somatic_dp_bin(tc["dp"])
                fp_npow = unthresholded_normal_power_bin(base_raw, n_idx)
                for f_tg in (
                    "ALL",
                    f"vtype__{vt}",
                    f"vtype_sub__{vt_sub}",
                    f"depth__{fp_dp_bin}",
                    f"common_sig__{base_cov['sig_regime']}",
                    f"own_sig__{own_cov['sig_regime']}",
                    f"extra_excl__{own_cov['actual_excl_bin']}",
                    f"fitted_bg_support__{base_cov['fitted_bg_support_bin']}",
                    f"own_fitted_bg_support__{own_cov['fitted_bg_support_bin']}",
                    f"exploratory_non_top_bg__{base_cov['exploratory_non_top_support_bin']}",
                    f"normal_power__{fp_npow}",
                ):
                    strat_counts[m_key][f_tg]["fp"] += 1
            fp_keys_by_mode[m_key] = fps

    c_fps = fp_keys_by_mode.get("compat_default", set())
    p_fps = fp_keys_by_mode.get("profile_default", set())
    fp_sm_for_ex = (cfdna_neg_sample or "SEQC2_SampleBf_0pct") if is_cfdna_truth else tumor_sm
    fp_i_for_ex = sample_idx.get(fp_sm_for_ex)
    transitions_vs_profile["fp:compat_only_removed_by_profile"] = len(c_fps - p_fps)
    transitions_vs_profile["fp:profile_only_added_over_compat"] = len(p_fps - c_fps)
    transitions_vs_profile["fp:shared_both"] = len(c_fps & p_fps)
    for fk in sorted(c_fps ^ p_fps)[:10]:
        cs = compat_raw.get(fk)
        ps = mode_raw.get("profile_default", {}).get(fk)
        examples.append({
            "kind": "fp_disagreement_compat_only" if fk in c_fps else "fp_disagreement_profile_only",
            "eval_sample": fp_sm_for_ex,
            "site": f"{fk[0]}:{fk[1]}:{fk[2]}>{fk[3]}",
            "dp": cs["cells"][fp_i_for_ex]["dp"] if (cs and fp_i_for_ex is not None) else None,
            "ao": cs["cells"][fp_i_for_ex]["ao"] if (cs and fp_i_for_ex is not None) else None,
            "compat_fit": [cs["fit_status"], cs["err"], cs["sig"], sorted(cs["warns"])] if cs else None,
            "profile_fit": [ps["fit_status"], ps["err"], ps["sig"], ps["alt_fits"], sorted(ps["warns"])] if ps else None,
        })

    common_som_tags = {
        tg
        for by_t in strat_counts.values()
        for tg in by_t
        if tg == "ALL" or tg.split("__", 1)[0] in {"vtype", "vtype_sub", "expected_vaf", "depth", "common_sig", "fitted_bg_support", "exploratory_non_top_bg", "normal_power"}
    }
    n_bg_donors = len(cfdna_bg_samples or [])
    formatted_strata = {}
    for m_key, by_tag in strat_counts.items():
        formatted_strata[m_key] = {}
        for tg in sorted(set(by_tag.keys()) | common_som_tags):
            sc = by_tag[tg]
            axis = tg.split("__", 1)[0]
            tot, tp = sc["truth_total"], sc["tp"]
            if is_cfdna_truth:
                bf_fp = sc["sample_bf_fp"] if axis in cfdna_fp_axes else None
                bg_per = (round(sc["bg_lowvaf_calls"] / n_bg_donors, 3) if n_bg_donors else None) if axis in cfdna_bg_axes else None
                formatted_strata[m_key][tg] = {
                    "recall": _fmt_ratio(tp, tot),
                    "fp": None,
                    "sample_bf_fp": bf_fp,
                    "bg_lowvaf_calls_per_donor": bg_per,
                    "precision": None,
                    "abstain_absent_q0": sc["abstain_absent_q0"],
                    "abstain_skipped_prefit": sc["abstain_skipped_prefit"],
                    "abstain_no_background": sc["abstain_no_background"],
                    "abstain_other_fit_failure": sc["abstain_other_fit_failure"],
                    "abstain_nofit": sc["abstain_nofit"],
                    "abstain_lowpower": sc["abstain_lowpower"],
                    "abstain_nodepth": sc["abstain_nodepth"],
                    "abstain_conflict": sc["abstain_conflict"],
                    "abstain_sb": sc["abstain_sb"],
                    "abstain_other_or_powered_neg": sc["abstain_other_or_powered_neg"],
                }
            else:
                fp_val = sc["fp"] if axis in somatic_fp_axes else None
                prec_val = (
                    _fmt_ratio(tp, tp + fp_val)
                    if (fp_val is not None and (tp + fp_val) > 0 and axis in ("ALL", "vtype", "vtype_sub"))
                    else None
                )
                formatted_strata[m_key][tg] = {
                    "recall": _fmt_ratio(tp, tot),
                    "fp": fp_val,
                    "precision": prec_val,
                    "abstain_absent_q0": sc["abstain_absent_q0"],
                    "abstain_skipped_prefit": sc["abstain_skipped_prefit"],
                    "abstain_no_background": sc["abstain_no_background"],
                    "abstain_other_fit_failure": sc["abstain_other_fit_failure"],
                    "abstain_nofit": sc["abstain_nofit"],
                    "abstain_lowpower": sc["abstain_lowpower"],
                    "abstain_nodepth": sc["abstain_nodepth"],
                    "abstain_conflict": sc["abstain_conflict"],
                    "abstain_sb": sc["abstain_sb"],
                    "flagged_contam": sc["flagged_contam"],
                    "abstain_other_or_powered_neg": sc["abstain_other_or_powered_neg"],
                }
    return formatted_strata, {m: dict(c) for m, c in abstentions.items()}, {"transitions": dict(sorted(transitions_vs_profile.items())), "examples": examples}


def analyze_paired_threshold_transitions(
    samples: list[str],
    raw_sites: dict,
    mode_cfg: dict,
    tumor_sm: str,
    normal_sm: str,
    pairs: list[tuple[str, str]],
    somatic_truth: dict,
    thresholds: tuple[float, float, float] = (10.0, 65.0, 150.0),
) -> dict:
    """Verify per-variant status transitions across QVAL thresholds on paired FFPE somatic truth (Section 4.5)."""
    sm_idx = {s: i for i, s in enumerate(samples)}
    t_i, n_i = sm_idx[tumor_sm], sm_idx[normal_sm]
    recs_by_t = {
        qt: classify_raw_sites(
            samples, raw_sites, threshold=qt,
            sb_snv=mode_cfg["sb_snv"], sb_indel=mode_cfg["sb_indel"],
            legacy_gt=mode_cfg["legacy_gt"], p_adjust=mode_cfg["p_adjust"], pairs=pairs,
        )
        for qt in thresholds
    }
    t0, t1, t2 = thresholds
    trans_0_1 = Counter()
    trans_1_2 = Counter()
    examples_0_1 = []
    examples_1_2 = []

    for key in sorted(somatic_truth.keys()):
        r_site = raw_sites.get(key)
        c0 = classify_truth_outcome_somatic(recs_by_t[t0].get(key), r_site, tumor_sm, t_i, normal_sm, {**mode_cfg, "threshold": t0})
        c1 = classify_truth_outcome_somatic(recs_by_t[t1].get(key), r_site, tumor_sm, t_i, normal_sm, {**mode_cfg, "threshold": t1})
        c2 = classify_truth_outcome_somatic(recs_by_t[t2].get(key), r_site, tumor_sm, t_i, normal_sm, {**mode_cfg, "threshold": t2})
        trans_0_1[f"{c0}->{c1}"] += 1
        trans_1_2[f"{c1}->{c2}"] += 1

        if c0 != c1 and (c0 == "CorrectPositive" or c1 == "CorrectPositive") and len(examples_0_1) < 12:
            rec0, rec1 = recs_by_t[t0].get(key), recs_by_t[t1].get(key)
            tc = r_site["cells"][t_i] if r_site else None
            nc = r_site["cells"][n_i] if r_site else None
            examples_0_1.append({
                "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}",
                "transition": f"{c0}->{c1}",
                "tumor_dp_ao_qval": [tc["dp"], tc["ao"], round(tc["qval"], 2)] if tc else None,
                "normal_dp_ao_qval": [nc["dp"], nc["ao"], round(nc["qval"], 2)] if nc else None,
                "status_at_t0": rec0["samples"][tumor_sm]["status"] if rec0 else "UNEMITTED",
                "status_at_t1": rec1["samples"][tumor_sm]["status"] if rec1 else "UNEMITTED",
                "normal_qmin_at_t1": round(rec1["samples"][normal_sm]["qmin"], 2) if rec1 else None,
            })
        if c1 != c2 and (c1 == "CorrectPositive" or c2 == "CorrectPositive") and len(examples_1_2) < 12:
            rec1, rec2 = recs_by_t[t1].get(key), recs_by_t[t2].get(key)
            tc = r_site["cells"][t_i] if r_site else None
            nc = r_site["cells"][n_i] if r_site else None
            examples_1_2.append({
                "site": f"{key[0]}:{key[1]}:{key[2]}>{key[3]}",
                "transition": f"{c1}->{c2}",
                "tumor_dp_ao_qval": [tc["dp"], tc["ao"], round(tc["qval"], 2)] if tc else None,
                "normal_dp_ao_qval": [nc["dp"], nc["ao"], round(nc["qval"], 2)] if nc else None,
                "status_at_t1": rec1["samples"][tumor_sm]["status"] if rec1 else "UNEMITTED",
                "status_at_t2": rec2["samples"][tumor_sm]["status"] if rec2 else "UNEMITTED",
                "normal_qmin_at_t2": round(rec2["samples"][normal_sm]["qmin"], 2) if rec2 else None,
            })

    return {
        "thresholds": list(thresholds),
        "truth_total": len(somatic_truth),
        "tp_at_thresholds": {
            f"Q{int(qt)}": sum(
                1 for k in somatic_truth
                if classify_truth_outcome_somatic(recs_by_t[qt].get(k), raw_sites.get(k), tumor_sm, t_i, normal_sm, {**mode_cfg, "threshold": qt}) == "CorrectPositive"
            )
            for qt in thresholds
        },
        f"transitions_Q{int(t0)}_to_Q{int(t1)}": dict(sorted(trans_0_1.items())),
        f"transitions_Q{int(t1)}_to_Q{int(t2)}": dict(sorted(trans_1_2.items())),
        f"examples_Q{int(t0)}_to_Q{int(t1)}": examples_0_1,
        f"examples_Q{int(t1)}_to_Q{int(t2)}": examples_1_2,
    }


def _paired_recall_boot_vs_compat(
    mode_recs: dict[str, dict],
    truth_keys,
    hit_fn,
    comparators: tuple[str, ...] = ("profile_default", "compat_noextra", "solver_legacy_matched", "legacy_model", "v1_1_historical_matched"),
) -> dict:
    """Compute B=2,000 100-kb locus-cluster bootstrap 95% CIs for (compat_default recall - comparator recall)."""
    from evaluate import BOOTSTRAP_REPLICATES, BOOTSTRAP_SEED, fmt_ci, fmt_prop, ordered_cluster_values, paired_cluster_bootstrap_diff

    if "compat_default" not in mode_recs:
        return {}
    c_recs = mode_recs["compat_default"]
    out = {}
    for comp in comparators:
        if comp not in mode_recs:
            continue
        b_recs = mode_recs[comp]
        clusters = defaultdict(lambda: [0, 0, 0, 0])
        for item in truth_keys:
            key = item[0] if isinstance(item, tuple) and len(item) == 2 and isinstance(item[0], tuple) else item
            ckey = (key[0], key[1] // 100000)
            cl = clusters[ckey]
            cl[0] += int(hit_fn(c_recs, item))
            cl[1] += 1
            cl[2] += int(hit_fn(b_recs, item))
            cl[3] += 1
        ord_cl = ordered_cluster_values(clusters)
        pt, lo, hi = paired_cluster_bootstrap_diff(ord_cl, n_boot=BOOTSTRAP_REPLICATES, seed=BOOTSTRAP_SEED)
        out[f"compat_minus_{comp}"] = {
            "n_locus_clusters_100kb": len(ord_cl),
            "truth_denominator": len(truth_keys),
            "recall_diff": fmt_prop(pt),
            "cluster_boot_95": fmt_ci(lo, hi),
            "recall_diff_pct_points": round(pt * 100.0, 3) if pt is not None else None,
            "cluster_boot_95_pct_points": [round(lo * 100.0, 3), round(hi * 100.0, 3)] if (lo is not None and hi is not None) else None,
        }
    return out


NATIVE_6_MODES = (
    "compat_default",
    "compat_noextra",
    "profile_default",
    "profile_noextra",
    "solver_legacy_matched",
    "legacy_model",
)

EXPECTED_SWEEP_SPECS = (
    ("c1_giab_hg001", "c1_full", "giab", NATIVE_6_MODES, (1, 3, 5, 10, 15, 25, 40)),
    ("c1_core_giab_hg001", "c1_core", "giab", (*NATIVE_6_MODES, "v1_1_historical_matched"), (0, 1, 2, 5, 10)),
    ("c2a_std_wes", "c2a_std", "somatic", (*NATIVE_6_MODES, "v1_1_historical_matched"), (0, 1, 2, 3, 5)),
    ("c2b_20pct_dp20", "c2b_20pct_dp20", "somatic", NATIVE_6_MODES, (0, 1, 2, 3, 5)),
    ("c3a_Ep_q13", "c3a_Ep_q13", "cfdna", (*NATIVE_6_MODES, "v1_1_historical_matched"), (0, 1, 2, 5, 9, 10, 18, 19, 20)),
    ("c3a_Ep_q25", "c3a_Ep_q25", "cfdna", NATIVE_6_MODES, (0, 1, 2, 5, 9, 10, 18, 19, 20)),
    ("c3c_n78_dedup_Ep_q25", "c3c_n78_dedup_Ep_q25", "cfdna", NATIVE_6_MODES, (0, 1, 2, 5, 9, 10, 18, 19, 20)),
    ("c3a_Df_q13", "c3a_Df_q13", "cfdna", ("v1_1_historical_matched",), (5, 10, 12, 19, 20)),
    ("c4_24h_ffpe", "c4_24h_ffpe", "somatic", NATIVE_6_MODES, (2, 5, 10, 13, 20, 30)),
)

EXPECTED_STRAT_COHORTS = (
    "c1_nygc_50donors",
    "c2a_std",
    "c2a_shared_T1",
    "c2a_shared_T2",
    "c2a_lownorm",
    "c2b_5pct_dp20",
    "c2b_20pct_dp20",
    "c2b_100pct_dp20",
    "c2b_100pct_dp30",
    "c3a_Ep_q13",
    "c3a_Ep_q25",
    "c3a_Df_q25",
    "c3_n78_Ep_q25",
    "c3c_n78_dedup_Ep_q25",
    "c4_24h_ffpe",
)

EXPECTED_15_PARITY_SPECS = (
    ("c1_full__compat_default", "c1_full", "compat_default", "giab"),
    ("c1_full__profile_default", "c1_full", "profile_default", "giab"),
    ("c1_full__compat_noextra", "c1_full", "compat_noextra", "giab"),
    ("c2a_std__compat_default", "c2a_std", "compat_default", "somatic"),
    ("c2a_std__profile_default", "c2a_std", "profile_default", "somatic"),
    ("c2a_std__compat_noextra", "c2a_std", "compat_noextra", "somatic"),
    ("c2a_std__legacy_model", "c2a_std", "legacy_model", "somatic"),
    ("c2a_lownorm__profile_default", "c2a_lownorm", "profile_default", "somatic"),
    ("c2b_20pct_dp20__compat_default", "c2b_20pct_dp20", "compat_default", "somatic"),
    ("c2b_20pct_dp20__profile_default", "c2b_20pct_dp20", "profile_default", "somatic"),
    ("c3a_Ep_q25__compat_default", "c3a_Ep_q25", "compat_default", "cfdna"),
    ("c3a_Ep_q25__profile_default", "c3a_Ep_q25", "profile_default", "cfdna"),
    ("c4_24h__compat_default", "c4_24h_ffpe", "compat_default", "somatic"),
    ("c4_24h__profile_default", "c4_24h_ffpe", "profile_default", "somatic"),
    ("c4_24h__legacy_model", "c4_24h_ffpe", "legacy_model", "somatic"),
)

EXPECTED_4_V1_SWEEP_SPECS = (
    ("c1_core_giab_hg001", "c1_core", "giab"),
    ("c2a_std_wes", "c2a_std", "somatic"),
    ("c3a_Ep_q13", "c3a_Ep_q13", "cfdna"),
    ("c3a_Df_q13", "c3a_Df_q13", "cfdna"),
)


def _extract_primary_endpoint_tuple(prim: dict, kind: str) -> tuple[int, int, int]:
    if kind == "giab":
        p_all = prim["giab_hg001"]["ALL"]
        return (p_all["tp"], p_all["fp"], p_all["truth_total"])
    if kind == "somatic":
        p_all = prim["ALL"]
        return (p_all["tp_somatic"], p_all["fp_somatic"], p_all["truth_total"])
    return (prim["tp"], prim["sample_bf_fp_count"], prim["truth_somatic_non_bf"])


def _assert_all_invariants(summary: dict):
    """Fail-closed validation of all 52 sweeps, 15 stratifications, abstention partitions, 15 parity checks, and 4 historical v1.1 sweeps."""
    s_mat = summary["solver_6way_matrix"]
    strats = summary["common_denominator_stratifications"]
    absts = summary["abstention_partitions"]
    sweeps = summary["matched_fp_sweeps"]
    op_tables = summary["matched_fp_operating_points"]
    parity = summary["direct_vs_reconstructed_parity"]
    v1_q50 = summary["historical_v1_q0_sweep_q50_parity"]

    exp_grid = [float(q) for q in QVAL_SWEEP]

    # 1. Enforce all 52 expected sweep/default comparisons, complete QVAL grids, valid count bounds, and operating-point tables.
    assert set(op_tables.keys()) == {x[0] for x in EXPECTED_SWEEP_SPECS}, (
        f"Operating-point cohort keys mismatch: {sorted(op_tables.keys())}"
    )
    checked_sweeps = 0
    for sw_key, mat_key, kind, req_modes, req_fp_targets in EXPECTED_SWEEP_SPECS:
        assert sw_key in sweeps, f"Missing required sweep cohort: {sw_key}"
        assert mat_key in s_mat, f"Missing required primary matrix cohort: {mat_key}"
        assert sw_key in op_tables, f"Missing matched-FP operating-point table: {sw_key}"
        assert set(sweeps[sw_key].keys()) == set(req_modes), (
            f"Unexpected mode set in sweeps[{sw_key}]: {sorted(sweeps[sw_key].keys())} != {sorted(req_modes)}"
        )
        for m_key in req_modes:
            assert m_key in s_mat[mat_key], f"Missing required mode {m_key} in solver_6way_matrix[{mat_key}]"
            pts = sweeps[sw_key][m_key]
            assert isinstance(pts, list) and [float(p["qval"]) for p in pts] == exp_grid, (
                f"Incomplete or out-of-order QVAL grid in {sw_key}/{m_key}"
            )
            exp_tuple = _extract_primary_endpoint_tuple(s_mat[mat_key][m_key], kind)
            exp_tp, exp_fp, exp_tot = exp_tuple
            assert isinstance(exp_tot, int) and exp_tot >= 0
            assert isinstance(exp_tp, int) and 0 <= exp_tp <= exp_tot
            assert isinstance(exp_fp, int) and exp_fp >= 0

            for p in pts:
                tp_v, fp_v, tot_v = p.get("tp"), p.get("fp"), p.get("truth_total")
                assert isinstance(tot_v, int) and tot_v == exp_tot, (sw_key, m_key, p)
                assert isinstance(tp_v, int) and 0 <= tp_v <= tot_v, f"Invalid TP in {sw_key}/{m_key}: {p}"
                assert isinstance(fp_v, int) and fp_v >= 0, f"Invalid FP in {sw_key}/{m_key}: {p}"
                if tot_v > 0:
                    assert p.get("recall") is not None and abs(float(p["recall"]) - round(tp_v / tot_v, 5)) <= 1e-6, (sw_key, m_key, p)

            def_q = 50.0 if m_key in ("legacy_model", "v1_1_historical_matched") else 65.0
            pt = next((p for p in pts if abs(p["qval"] - def_q) < 1e-6), None)
            assert pt is not None, f"Missing default Q={def_q} point in {sw_key}/{m_key}"
            got_tuple = (pt["tp"], pt["fp"], pt["truth_total"])
            assert got_tuple == exp_tuple, f"Sweep mismatch on {sw_key}/{m_key} at Q={def_q}: sweep={got_tuple} != primary={exp_tuple}"
            checked_sweeps += 1

        # Verify required operating-point table keys and entries against the sweep grid.
        ceil_tbl = op_tables[sw_key].get("common_fp_ceilings")
        eq_tbl = op_tables[sw_key].get("exact_equal_fp")
        exp_le_keys = {f"fp_le_{t}" for t in req_fp_targets}
        exp_eq_keys = {f"fp_eq_{t}" for t in req_fp_targets}
        assert isinstance(ceil_tbl, dict) and set(ceil_tbl.keys()) == exp_le_keys, (
            f"Operating-point ceiling keys mismatch on {sw_key}: {sorted(ceil_tbl.keys()) if isinstance(ceil_tbl, dict) else ceil_tbl!r} != {sorted(exp_le_keys)}"
        )
        assert isinstance(eq_tbl, dict) and set(eq_tbl.keys()) == exp_eq_keys, (
            f"Operating-point exact-FP keys mismatch on {sw_key}: {sorted(eq_tbl.keys()) if isinstance(eq_tbl, dict) else eq_tbl!r} != {sorted(exp_eq_keys)}"
        )
        for k_le, row_le in ceil_tbl.items():
            assert op_tables[sw_key].get(k_le) == row_le, (sw_key, k_le)
            target_fp = int(k_le.split("_")[-1])
            assert set(row_le.keys()) == set(req_modes), (sw_key, k_le)
            for m_key, cell_le in row_le.items():
                el_pts = [p for p in sweeps[sw_key][m_key] if p["fp"] <= target_fp]
                if not el_pts:
                    assert cell_le["achievable_on_grid"] is False
                else:
                    best_p = max(el_pts, key=lambda p: (p["tp"], -p["qval"]))
                    assert cell_le["achievable_on_grid"] is True
                    assert (cell_le["tp"], cell_le["actual_fp"], cell_le["qval_threshold"]) == (best_p["tp"], best_p["fp"], best_p["qval"])
        for k_eq, row_eq in eq_tbl.items():
            target_fp = int(k_eq.split("_")[-1])
            assert set(row_eq.keys()) == set(req_modes), (sw_key, k_eq)
            for m_key, cell_eq in row_eq.items():
                eq_pts = [p for p in sweeps[sw_key][m_key] if p["fp"] == target_fp]
                if not eq_pts:
                    assert cell_eq["exact_fp_observed_on_grid"] is False
                else:
                    best_eq = max(eq_pts, key=lambda p: (p["tp"], -p["qval"]))
                    assert cell_eq["exact_fp_observed_on_grid"] is True
                    assert (cell_eq["tp"], cell_eq["actual_fp"], cell_eq["qval_threshold"]) == (best_eq["tp"], best_eq["fp"], best_eq["qval"])

    assert checked_sweeps == 52, f"Expected exactly 52 sweep/default comparisons, checked {checked_sweeps}"

    # 2. Enforce all 15 stratified cohorts, common truth denominators across solvers, mutually exclusive abstentions, and FP parity.
    assert set(strats.keys()) == set(EXPECTED_STRAT_COHORTS), (
        f"Stratified cohort set mismatch: {sorted(strats.keys())} != {sorted(EXPECTED_STRAT_COHORTS)}"
    )

    # 2a. Cohort 1 NYGC germline 50-donor stratification & abstentions
    assert "c1_full" in s_mat and "c1_nygc_carriers" in absts
    c1_by_mode = strats["c1_nygc_50donors"]
    assert set(c1_by_mode.keys()) == set(NATIVE_6_MODES)
    assert set(absts["c1_nygc_carriers"].keys()) == set(NATIVE_6_MODES)
    for m_key in NATIVE_6_MODES:
        by_tag = c1_by_mode[m_key]
        prim_ny = s_mat["c1_full"][m_key]["nygc_50donors"]["ALL"]
        s_all = by_tag["ALL"]
        num_all, den_all = s_all["recall"]["numerator"], s_all["recall"]["denominator"]
        assert 0 <= num_all <= den_all and s_all["panel_noncarrier_fp"] >= 0
        assert num_all == prim_ny["detected_carriers"], (m_key, s_all, prim_ny)
        assert den_all == prim_ny["true_carriers"], (m_key, s_all, prim_ny)
        assert s_all["panel_noncarrier_fp"] == prim_ny["fp_at_panel_sites"], (m_key, s_all, prim_ny)
        ab_dist = absts["c1_nygc_carriers"][m_key]
        assert all(isinstance(v, int) and v >= 0 for v in ab_dist.values()), (m_key, ab_dist)
        assert sum(ab_dist.values()) == prim_ny["true_carriers"], (m_key, sum(ab_dist.values()), prim_ny["true_carriers"])
        assert sum(v for k, v in ab_dist.items() if k.startswith("CorrectPositive")) == prim_ny["detected_carriers"]
        ny_ab_keys = (
            "abstain_absent_q0",
            "abstain_skipped_prefit",
            "abstain_no_background",
            "abstain_other_fit_failure",
            "abstain_nofit",
            "abstain_nodepth",
            "abstain_lowpower",
            "abstain_conflict",
            "abstain_sb",
            "abstain_powered_negative",
        )
        for tg_k, b_ny in by_tag.items():
            b_num, b_den = b_ny["recall"]["numerator"], b_ny["recall"]["denominator"]
            assert isinstance(b_num, int) and not isinstance(b_num, bool) and isinstance(b_den, int) and not isinstance(b_den, bool)
            assert 0 <= b_num <= b_den, (m_key, tg_k, b_ny["recall"])
            for ak in ny_ab_keys:
                av = b_ny.get(ak)
                assert isinstance(av, int) and not isinstance(av, bool) and av >= 0, (m_key, tg_k, ak, av)
            assert b_ny["abstain_nofit"] == b_ny["abstain_no_background"] + b_ny["abstain_other_fit_failure"], (m_key, tg_k, b_ny)
            b_ab_sum = (
                b_num + b_ny["abstain_absent_q0"] + b_ny["abstain_skipped_prefit"]
                + b_ny["abstain_nofit"] + b_ny["abstain_nodepth"] + b_ny["abstain_lowpower"]
                + b_ny["abstain_conflict"] + b_ny["abstain_sb"] + b_ny["abstain_powered_negative"]
            )
            assert b_ab_sum == b_den, (m_key, tg_k, b_ab_sum, b_den)

        # Ensure skipped_prefit_gate and eligible fitted-background bins are strictly disjoint:
        # - On own_fitted_bg_support (each mode's own extra_robust/extra_min gate), across ALL 6 modes.
        # - On fitted_bg_support (common denominator defined under default extra_robust/extra_min=0), across all modes sharing that gate.
        for fb_sfx in ("0_zero_background", "1_single_support", "2_low_support_2_3", "3_dense_support_ge4"):
            own_tg = f"own_fitted_bg_support__{fb_sfx}"
            if own_tg in by_tag:
                assert by_tag[own_tg]["abstain_skipped_prefit"] == 0, (m_key, own_tg, by_tag[own_tg])
            com_tg = f"fitted_bg_support__{fb_sfx}"
            if m_key in ("compat_default", "profile_default", "solver_legacy_matched") and com_tg in by_tag:
                assert by_tag[com_tg]["abstain_skipped_prefit"] == 0, (m_key, com_tg, by_tag[com_tg])
        if "own_fitted_bg_support__skipped_prefit_gate" in by_tag:
            sk_b = by_tag["own_fitted_bg_support__skipped_prefit_gate"]
            assert sk_b["recall"]["numerator"] == 0 and sk_b["abstain_skipped_prefit"] == sk_b["recall"]["denominator"], (m_key, sk_b)
        if m_key in ("compat_default", "profile_default", "solver_legacy_matched") and "fitted_bg_support__skipped_prefit_gate" in by_tag:
            sk_c = by_tag["fitted_bg_support__skipped_prefit_gate"]
            assert sk_c["recall"]["numerator"] == 0 and sk_c["abstain_skipped_prefit"] == sk_c["recall"]["denominator"], (m_key, sk_c)
        if m_key == "profile_default" and "fitted_bg_support__0_zero_background" in by_tag:
            zb_p = by_tag["fitted_bg_support__0_zero_background"]
            assert zb_p["recall"]["numerator"] == 0 and zb_p["abstain_no_background"] == zb_p["recall"]["denominator"], zb_p
        for axis in ("vtype", "depth", "recurrence", "common_sig", "own_sig", "extra_excl", "fitted_bg_support", "own_fitted_bg_support", "exploratory_non_top_bg"):
            bins = [v for k, v in by_tag.items() if k.startswith(f"{axis}__")]
            assert bins, f"Empty axis {axis} in c1_nygc_50donors/{m_key}"
            assert all(0 <= b["recall"]["numerator"] <= b["recall"]["denominator"] and b["panel_noncarrier_fp"] >= 0 for b in bins)
            assert sum(b["recall"]["denominator"] for b in bins) == den_all, (m_key, axis)
            assert sum(b["recall"]["numerator"] for b in bins) == num_all, (m_key, axis)
            assert sum(b["panel_noncarrier_fp"] for b in bins) == s_all["panel_noncarrier_fp"], (m_key, axis)
            for ak in ny_ab_keys:
                assert sum(b[ak] for b in bins) == s_all[ak], (m_key, axis, ak)

    # Common-denominator invariance across all 6 solver modes on NYGC common axes:
    for common_axis in ("vtype", "depth", "recurrence", "common_sig", "fitted_bg_support", "exploratory_non_top_bg"):
        ref_tags = sorted(k for k in c1_by_mode["compat_default"] if k.startswith(f"{common_axis}__"))
        for m_key in NATIVE_6_MODES[1:]:
            got_tags = sorted(k for k in c1_by_mode[m_key] if k.startswith(f"{common_axis}__"))
            assert got_tags == ref_tags, (common_axis, m_key, got_tags, ref_tags)
            for tg in ref_tags:
                assert c1_by_mode[m_key][tg]["recall"]["denominator"] == c1_by_mode["compat_default"][tg]["recall"]["denominator"], (common_axis, m_key, tg)

    # 2b. Somatic and cfDNA stratifications & abstentions
    for coh_k in EXPECTED_STRAT_COHORTS:
        if coh_k == "c1_nygc_50donors":
            continue
        by_mode = strats[coh_k]
        assert coh_k in s_mat, f"Missing {coh_k} in solver_6way_matrix"
        assert set(by_mode.keys()) == set(NATIVE_6_MODES), (coh_k, sorted(by_mode.keys()))
        ab_key = f"{coh_k}_somatic" if f"{coh_k}_somatic" in absts else coh_k
        assert ab_key in absts and set(absts[ab_key].keys()) == set(NATIVE_6_MODES), (coh_k, ab_key)
        is_cfdna = coh_k.startswith("c3")
        for m_key in NATIVE_6_MODES:
            by_tag = by_mode[m_key]
            assert m_key in s_mat[coh_k], (coh_k, m_key)
            prim = s_mat[coh_k][m_key]
            s_all = by_tag["ALL"]
            num_all, den_all = s_all["recall"]["numerator"], s_all["recall"]["denominator"]
            assert 0 <= num_all <= den_all
            if is_cfdna:
                assert num_all == prim["tp"], (coh_k, m_key, s_all, prim)
                assert den_all == prim["truth_somatic_non_bf"], (coh_k, m_key)
                assert isinstance(s_all["sample_bf_fp"], int) and s_all["sample_bf_fp"] >= 0
                assert s_all["sample_bf_fp"] == prim["sample_bf_fp_count"], (coh_k, m_key, s_all["sample_bf_fp"], prim["sample_bf_fp_count"])
                assert s_all["fp"] is None and s_all["precision"] is None, (coh_k, m_key, s_all)
                fp_axes = ("vtype", "vtype_sub", "common_sig", "own_sig", "extra_excl", "fitted_bg_support", "own_fitted_bg_support", "exploratory_non_top_bg", "normal_power")
                fp_field = "sample_bf_fp"
                null_fp_axes = ("expected_vaf", "depth")
                contam_cnt = 0
            else:
                p_all = prim["ALL"]
                assert num_all == p_all["tp_somatic"], (coh_k, m_key)
                assert den_all == p_all["truth_total"], (coh_k, m_key)
                assert isinstance(s_all["fp"], int) and s_all["fp"] >= 0
                assert s_all["fp"] == p_all["fp_somatic"], (coh_k, m_key, s_all["fp"], p_all["fp_somatic"])
                for sub_k in ("SNV", "INDEL", "homopolymer_INDEL", "non_homopolymer_INDEL"):
                    tag_k = f"vtype__{sub_k}" if sub_k in ("SNV", "INDEL") else f"vtype_sub__{sub_k}"
                    if tag_k in by_tag:
                        assert by_tag[tag_k]["recall"]["numerator"] == prim[sub_k]["tp_somatic"], (coh_k, m_key, tag_k)
                        assert by_tag[tag_k]["fp"] == prim[sub_k]["fp_somatic"], (coh_k, m_key, tag_k, by_tag[tag_k]["fp"], prim[sub_k]["fp_somatic"])
                fp_axes = ("vtype", "vtype_sub", "depth", "common_sig", "own_sig", "extra_excl", "fitted_bg_support", "own_fitted_bg_support", "exploratory_non_top_bg", "normal_power")
                fp_field = "fp"
                null_fp_axes = ("expected_vaf",)
                contam_cnt = s_all["flagged_contam"]

            ab_dist = absts[ab_key][m_key]
            assert all(isinstance(v, int) and v >= 0 for v in ab_dist.values()), (coh_k, m_key, ab_dist)
            assert sum(ab_dist.values()) == den_all, (coh_k, m_key)
            assert ab_dist.get("CorrectPositive", 0) == num_all, (coh_k, m_key)
            som_ab_keys = (
                "abstain_absent_q0",
                "abstain_skipped_prefit",
                "abstain_no_background",
                "abstain_other_fit_failure",
                "abstain_nofit",
                "abstain_nodepth",
                "abstain_lowpower",
                "abstain_conflict",
                "abstain_sb",
                "abstain_other_or_powered_neg",
            ) + (() if is_cfdna else ("flagged_contam",))
            for tg_k, b_sm in by_tag.items():
                b_num, b_den = b_sm["recall"]["numerator"], b_sm["recall"]["denominator"]
                assert isinstance(b_num, int) and not isinstance(b_num, bool) and isinstance(b_den, int) and not isinstance(b_den, bool)
                assert 0 <= b_num <= b_den, (coh_k, m_key, tg_k)
                for ak in som_ab_keys:
                    av = b_sm.get(ak)
                    assert isinstance(av, int) and not isinstance(av, bool) and av >= 0, (coh_k, m_key, tg_k, ak, av)
                assert b_sm["abstain_nofit"] == b_sm["abstain_no_background"] + b_sm["abstain_other_fit_failure"], (coh_k, m_key, tg_k)
                b_contam = 0 if is_cfdna else b_sm["flagged_contam"]
                b_ab_sum = (
                    b_num + b_contam + b_sm["abstain_absent_q0"] + b_sm["abstain_skipped_prefit"]
                    + b_sm["abstain_nofit"] + b_sm["abstain_nodepth"] + b_sm["abstain_lowpower"]
                    + b_sm["abstain_conflict"] + b_sm["abstain_sb"] + b_sm["abstain_other_or_powered_neg"]
                )
                assert b_ab_sum == b_den, (coh_k, m_key, tg_k, b_ab_sum, b_den)
            for fb_sfx in ("0_zero_background", "1_single_support", "2_low_support_2_3", "3_dense_support_ge4"):
                own_tg = f"own_fitted_bg_support__{fb_sfx}"
                if own_tg in by_tag:
                    assert by_tag[own_tg]["abstain_skipped_prefit"] == 0, (coh_k, m_key, own_tg, by_tag[own_tg])
                com_tg = f"fitted_bg_support__{fb_sfx}"
                if m_key in ("compat_default", "profile_default", "solver_legacy_matched") and com_tg in by_tag:
                    assert by_tag[com_tg]["abstain_skipped_prefit"] == 0, (coh_k, m_key, com_tg, by_tag[com_tg])
            if "own_fitted_bg_support__skipped_prefit_gate" in by_tag:
                sk_b = by_tag["own_fitted_bg_support__skipped_prefit_gate"]
                assert sk_b["recall"]["numerator"] == 0 and sk_b["abstain_skipped_prefit"] == sk_b["recall"]["denominator"], (coh_k, m_key, sk_b)
            if m_key in ("compat_default", "profile_default", "solver_legacy_matched") and "fitted_bg_support__skipped_prefit_gate" in by_tag:
                sk_c = by_tag["fitted_bg_support__skipped_prefit_gate"]
                assert sk_c["recall"]["numerator"] == 0 and sk_c["abstain_skipped_prefit"] == sk_c["recall"]["denominator"], (coh_k, m_key, sk_c)
            if m_key == "profile_default" and "fitted_bg_support__0_zero_background" in by_tag:
                zb_p = by_tag["fitted_bg_support__0_zero_background"]
                assert zb_p["recall"]["numerator"] == 0 and zb_p["abstain_no_background"] == zb_p["recall"]["denominator"], (coh_k, zb_p)

            for axis in ("vtype", "vtype_sub", "expected_vaf", "depth", "common_sig", "own_sig", "extra_excl", "fitted_bg_support", "own_fitted_bg_support", "exploratory_non_top_bg", "normal_power"):
                bins = [v for k, v in by_tag.items() if k.startswith(f"{axis}__")]
                assert bins, f"Empty axis {axis} in {coh_k}/{m_key}"
                assert all(0 <= b["recall"]["numerator"] <= b["recall"]["denominator"] for b in bins), (coh_k, m_key, axis)
                assert sum(b["recall"]["denominator"] for b in bins) == den_all, (coh_k, m_key, axis)
                assert sum(b["recall"]["numerator"] for b in bins) == num_all, (coh_k, m_key, axis)
                for ak in som_ab_keys:
                    assert sum(b[ak] for b in bins) == s_all[ak], (coh_k, m_key, axis, ak)
                if axis in fp_axes:
                    assert all(isinstance(b[fp_field], int) and b[fp_field] >= 0 for b in bins), (coh_k, m_key, axis)
                    assert sum(b[fp_field] for b in bins) == s_all[fp_field], (coh_k, m_key, axis)
                elif axis in null_fp_axes:
                    assert all(b.get(fp_field) is None for b in bins), (coh_k, m_key, axis)

        for common_axis in ("vtype", "vtype_sub", "expected_vaf", "depth", "common_sig", "fitted_bg_support", "exploratory_non_top_bg", "normal_power"):
            ref_tags = sorted(k for k in by_mode["compat_default"] if k.startswith(f"{common_axis}__"))
            for m_key in NATIVE_6_MODES[1:]:
                got_tags = sorted(k for k in by_mode[m_key] if k.startswith(f"{common_axis}__"))
                assert got_tags == ref_tags, (coh_k, common_axis, m_key)
                for tg in ref_tags:
                    assert by_mode[m_key][tg]["recall"]["denominator"] == by_mode["compat_default"][tg]["recall"]["denominator"], (coh_k, common_axis, m_key, tg)

    # 3. Enforce all 15 direct-vs-reconstructed comparisons (candidate presence, complete cell counts, positive decisions, STATUS, GT/FT, endpoint totals).
    assert set(parity.keys()) == {p[0] for p in EXPECTED_15_PARITY_SPECS}, (
        f"Direct-vs-reconstructed parity keys mismatch: {sorted(parity.keys())}"
    )
    for p_key, mat_k, m_k, kind in EXPECTED_15_PARITY_SPECS:
        pv = parity[p_key]
        assert pv["record_presence_diff"] == 0 and pv["direct_only_records"] == 0 and pv["recon_only_records"] == 0, (p_key, pv)
        n_samp = pv.get("n_samples")
        sh_rec = pv.get("shared_records")
        un_rec = pv.get("union_records")
        tot_cells = pv.get("total_sample_cells")
        un_cells = pv.get("union_sample_cells")
        for iv in (n_samp, sh_rec, un_rec, tot_cells, un_cells):
            assert isinstance(iv, int) and not isinstance(iv, bool) and iv > 0, (p_key, pv)
        assert sh_rec == un_rec and tot_cells == un_cells == sh_rec * n_samp, (p_key, pv)

        cnts = pv.get("counts")
        assert isinstance(cnts, dict), (p_key, cnts)
        assert cnts.get("shared_records") == sh_rec and not isinstance(cnts.get("shared_records"), bool), (p_key, cnts)
        assert cnts.get("shared_sample_cells") == tot_cells and not isinstance(cnts.get("shared_sample_cells"), bool), (p_key, cnts)
        assert cnts.get("union_sample_cells") == un_cells and not isinstance(cnts.get("union_sample_cells"), bool), (p_key, cnts)

        for m_lbl, mk, umk, dk, udk, ck, uck in (
            ("pos_decision", "pos_decision_match", "union_pos_decision_match", "pos_decision_diff", "union_pos_decision_diff", "pos_decision_concordance", "union_pos_decision_concordance"),
            ("status", "status_match", "union_status_match", "status_diff", "union_status_diff", "status_concordance", "union_status_concordance"),
            ("gt", "gt_match", "union_gt_match", "gt_diff", "union_gt_diff", "gt_concordance", "union_gt_concordance"),
            ("ft", "ft_match", "union_ft_match", "ft_diff", "union_ft_diff", "ft_concordance", "union_ft_concordance"),
        ):
            assert mk in cnts and umk in cnts, (p_key, m_lbl, cnts)
            mv, umv = cnts[mk], cnts[umk]
            assert isinstance(mv, int) and not isinstance(mv, bool) and 0 <= mv <= tot_cells, (p_key, mk, mv)
            assert isinstance(umv, int) and not isinstance(umv, bool) and umv == mv, (p_key, umk, umv, mv)
            dv = cnts.get(dk, 0)
            udv = cnts.get(udk, 0)
            assert isinstance(dv, int) and not isinstance(dv, bool) and dv >= 0, (p_key, dk, dv)
            assert isinstance(udv, int) and not isinstance(udv, bool) and udv == dv, (p_key, udk, udv, dv)
            assert mv + dv == tot_cells and umv + udv == un_cells, (p_key, m_lbl, mv, dv, tot_cells)
            assert ck in pv and uck in pv and pv[ck] is not None and pv[uck] is not None, (p_key, m_lbl)
            assert abs(float(pv[ck]) - round(mv / tot_cells, 7)) <= 1e-7, (p_key, ck, pv[ck], round(mv / tot_cells, 7))
            assert abs(float(pv[uck]) - round(umv / un_cells, 7)) <= 1e-7, (p_key, uck, pv[uck], round(umv / un_cells, 7))
            if m_lbl in ("pos_decision", "status") or p_key != "c1_full__compat_default":
                assert dv == 0 and pv[ck] == 1.0 and pv[uck] == 1.0, (p_key, m_lbl, dv, pv[ck])
            else:
                assert dv in (0, 1), (p_key, m_lbl, dv)

        exs = pv.get("mismatch_examples")
        assert isinstance(exs, list), (p_key, exs)
        if cnts.get("gt_diff", 0) == 0 and cnts.get("ft_diff", 0) == 0:
            assert exs == [], (p_key, exs)
        else:
            assert p_key == "c1_full__compat_default" and cnts.get("gt_diff") == 1 and cnts.get("ft_diff") == 1, (p_key, cnts)
            assert len(exs) == 1 and exs[0].get("site") == "chr19:49895896:C>G" and exs[0].get("sample") == "NA07056", (p_key, exs)
            assert exs[0].get("direct", [])[:3] == ["0/0", "PASS", "."] and exs[0].get("recon", [])[:3] == ["./.", "LowPower", "."], (p_key, exs)

        ep = pv["endpoint_comparison"]
        assert isinstance(ep, dict), (p_key, ep)
        assert ep["tp_diff_recon_minus_direct"] == 0 and ep["fp_diff_recon_minus_direct"] == 0, (p_key, ep)
        assert ep["direct"] == ep["reconstructed"], (p_key, ep)
        exp_tp, exp_fp, _ = _extract_primary_endpoint_tuple(s_mat[mat_k][m_k], kind)
        assert (ep["direct"]["tp"], ep["direct"]["fp"]) == (exp_tp, exp_fp), (p_key, ep["direct"], (exp_tp, exp_fp))

    # 4. Enforce all 4 historical v1.1 Q50 sweep comparisons (aggregate TP/FP, emitted record counts, and exact allele-level agreement).
    assert set(v1_q50.keys()) == {x[0] for x in EXPECTED_4_V1_SWEEP_SPECS}, (
        f"Historical v1.1 Q50 parity keys mismatch: {sorted(v1_q50.keys())}"
    )
    for sw_k, mat_k, kind in EXPECTED_4_V1_SWEEP_SPECS:
        vp = v1_q50[sw_k]
        assert vp["exact_match"] is True and vp["direct_q50"] == vp["sweep_q50"], (sw_k, vp)
        assert vp["exact_allele_level_match"] is True, (sw_k, vp)
        d_em = vp.get("direct_emitted_records")
        s_em = vp.get("sweep_q50_emitted_records")
        assert isinstance(d_em, int) and not isinstance(d_em, bool) and d_em > 0, (sw_k, vp)
        assert isinstance(s_em, int) and not isinstance(s_em, bool) and s_em == d_em, (sw_k, d_em, s_em)
        assert vp["tp_allele_sym_diff_count"] == 0 and vp["fp_allele_sym_diff_count"] == 0 and vp["emitted_record_sym_diff_count"] == 0, (sw_k, vp)
        exp_tp, exp_fp, _ = _extract_primary_endpoint_tuple(s_mat[mat_k]["v1_1_historical_matched"], kind)
        assert vp["direct_q50"] == [exp_tp, exp_fp], (sw_k, vp["direct_q50"], [exp_tp, exp_fp])
        sw_pt50 = next(p for p in sweeps[sw_k]["v1_1_historical_matched"] if abs(p["qval"] - 50.0) < 1e-6)
        assert vp["sweep_q50"] == [sw_pt50["tp"], sw_pt50["fp"]], (sw_k, vp["sweep_q50"], sw_pt50)


def evaluate_issue201_suite(work_dir: Path, seqs: dict, out_dir: Path, issue201_subdir: str = "runs_issue201") -> dict:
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
        sanitize_portable_metrics,
    )

    norm = work_dir / "public_data/normalized_truth"
    targets = work_dir / "targets"
    runs_v2 = work_dir / "runs_v2_0_0"
    runs_base = work_dir / "runs"
    runs_201 = work_dir / issue201_subdir

    c1_hc_bed, c1_hc_bp = load_bed_intervals(targets / "final_c1_giab_hc_hg38.bed")
    c1_core_bed, c1_core_bp = load_bed_intervals(targets / "final_c1_core2000_giab_hc_hg38.bed")
    c2a_hc_bed, c2a_hc_bp = load_bed_intervals(targets / "final_c2a_core2000_seqc2_hc_hg38.bed")
    c2b_hc_bed, c2b_hc_bp = load_bed_intervals(targets / "final_c2b_seqc2_hc_hg38.bed")
    c3_ctr_bed, _ = load_bed_intervals(targets / "final_c3_avenio_ctr_hg38.bed")
    c3_neg_bed, c3_neg_bp = load_bed_intervals(targets / "final_c3_avenio_known_neg_hg38.bed")

    giab_full = load_giab_truth(norm / "giab_hg001_c1_norm.vcf.gz", c1_hc_bed, seqs)
    giab_core = load_giab_truth(norm / "giab_hg001_c1_norm.vcf.gz", c1_core_bed, seqs)
    _, nygc_full = load_nygc_truth(norm / "nygc_50donors_c1_norm.vcf.gz", c1_hc_bed, seqs)
    c2a_som = load_somatic_truth(norm / "seqc2_c2a_somatic_norm.vcf.gz", c2a_hc_bed, seqs)
    c2a_gl = {k: v for k, v in load_somatic_truth(norm / "hcc1395bl_c2a_germline_norm.vcf.gz", c2a_hc_bed, seqs).items() if k not in c2a_som}
    c2b_som = load_somatic_truth(norm / "seqc2_c2b_somatic_norm.vcf.gz", c2b_hc_bed, seqs)
    c3_kp = load_somatic_truth(norm / "seqc2_c3_known_positives_norm.vcf.gz", c3_ctr_bed, seqs)
    sampleb_gl = load_fixed_sampleb_germline(seqs)
    c3_kp_nonbf = {k: v for k, v in c3_kp.items() if k not in sampleb_gl}
    lbx_dil = load_seqc2_lbx_dilutions()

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
    # A. Direct `call` vs `union(q0_extra, q0_noextra) + annotate` parity (2.D)
    # -----------------------------------------------------------------------
    parity_checks = {}
    parity_specs = [
        ("c1_full__compat_default", runs_v2 / "c1_full_v200/calls.vcf", "c1_full", runs_v2 / "c1_full_v200_q0/calls.vcf", "compat_default", None,
         lambda r: {"tp": evaluate_giab_hg001(r, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878", skip_bootstrap=True)["ALL"]["tp"],
                    "fp": evaluate_giab_hg001(r, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878", skip_bootstrap=True)["ALL"]["fp"]}),
        ("c1_full__profile_default", runs_201 / "i201_direct_c1_full_profile/calls.vcf", "c1_full", runs_v2 / "c1_full_v200_q0/calls.vcf", "profile_default", None,
         lambda r: {"tp": evaluate_giab_hg001(r, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878", skip_bootstrap=True)["ALL"]["tp"],
                    "fp": evaluate_giab_hg001(r, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878", skip_bootstrap=True)["ALL"]["fp"]}),
        ("c1_full__compat_noextra", runs_201 / "i201_direct_c1_full_noextra/calls.vcf", "c1_full", runs_v2 / "c1_full_v200_q0/calls.vcf", "compat_noextra", None,
         lambda r: {"tp": evaluate_giab_hg001(r, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878", skip_bootstrap=True)["ALL"]["tp"],
                    "fp": evaluate_giab_hg001(r, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878", skip_bootstrap=True)["ALL"]["fp"]}),
        ("c2a_std__compat_default", runs_v2 / "c2a_std_v200/calls.vcf", "c2a_std", runs_v2 / "c2a_std_v200_q0/calls.vcf", "compat_default", [("HCC1395_WES_T1", "HCC1395BL_WES_N1")],
         lambda r: {"tp": evaluate_somatic_paired(r, "HCC1395_WES_T1", "HCC1395BL_WES_N1", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["tp_somatic"],
                    "fp": evaluate_somatic_paired(r, "HCC1395_WES_T1", "HCC1395BL_WES_N1", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["fp_somatic"]}),
        ("c2a_std__profile_default", runs_201 / "i201_direct_c2a_std_profile/calls.vcf", "c2a_std", runs_v2 / "c2a_std_v200_q0/calls.vcf", "profile_default", [("HCC1395_WES_T1", "HCC1395BL_WES_N1")],
         lambda r: {"tp": evaluate_somatic_paired(r, "HCC1395_WES_T1", "HCC1395BL_WES_N1", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["tp_somatic"],
                    "fp": evaluate_somatic_paired(r, "HCC1395_WES_T1", "HCC1395BL_WES_N1", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["fp_somatic"]}),
        ("c2a_std__compat_noextra", runs_201 / "i201_direct_c2a_std_noextra/calls.vcf", "c2a_std", runs_v2 / "c2a_std_v200_q0/calls.vcf", "compat_noextra", [("HCC1395_WES_T1", "HCC1395BL_WES_N1")],
         lambda r: {"tp": evaluate_somatic_paired(r, "HCC1395_WES_T1", "HCC1395BL_WES_N1", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["tp_somatic"],
                    "fp": evaluate_somatic_paired(r, "HCC1395_WES_T1", "HCC1395BL_WES_N1", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["fp_somatic"]}),
        ("c2a_std__legacy_model", runs_v2 / "c2a_std_v200_legacy/calls.vcf", "c2a_std", runs_v2 / "c2a_std_v200_q0/calls.vcf", "legacy_model", [("HCC1395_WES_T1", "HCC1395BL_WES_N1")],
         lambda r: {"tp": evaluate_somatic_paired(r, "HCC1395_WES_T1", "HCC1395BL_WES_N1", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["tp_somatic"],
                    "fp": evaluate_somatic_paired(r, "HCC1395_WES_T1", "HCC1395BL_WES_N1", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["fp_somatic"]}),
        ("c2a_lownorm__profile_default", runs_201 / "i201_direct_c2a_lownorm_profile/calls.vcf", "c2a_lownorm", runs_201 / "i201_c2a_lownorm_v200_q0/calls.vcf", "profile_default", [("HCC1395_WES_T1", "HCC1395BL_WES_N1_15x")],
         lambda r: {"tp": evaluate_somatic_paired(r, "HCC1395_WES_T1", "HCC1395BL_WES_N1_15x", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["tp_somatic"],
                    "fp": evaluate_somatic_paired(r, "HCC1395_WES_T1", "HCC1395BL_WES_N1_15x", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["fp_somatic"]}),
        ("c2b_20pct_dp20__compat_default", runs_v2 / "c2b_20pct_v200_dp20/calls.vcf", "c2b_20pct_dp20", runs_v2 / "c2b_20pct_v200_dp20_q0/calls.vcf", "compat_default", [("HCC1395_SPP_20pct", "HCC1395BL_WGS_N1")],
         lambda r: {"tp": evaluate_somatic_paired(r, "HCC1395_SPP_20pct", "HCC1395BL_WGS_N1", c2b_som, None, c2b_hc_bed, c2b_hc_bp, seqs)["ALL"]["tp_somatic"],
                    "fp": evaluate_somatic_paired(r, "HCC1395_SPP_20pct", "HCC1395BL_WGS_N1", c2b_som, None, c2b_hc_bed, c2b_hc_bp, seqs)["ALL"]["fp_somatic"]}),
        ("c2b_20pct_dp20__profile_default", runs_201 / "i201_direct_c2b_20pct_dp20_profile/calls.vcf", "c2b_20pct_dp20", runs_v2 / "c2b_20pct_v200_dp20_q0/calls.vcf", "profile_default", [("HCC1395_SPP_20pct", "HCC1395BL_WGS_N1")],
         lambda r: {"tp": evaluate_somatic_paired(r, "HCC1395_SPP_20pct", "HCC1395BL_WGS_N1", c2b_som, None, c2b_hc_bed, c2b_hc_bp, seqs)["ALL"]["tp_somatic"],
                    "fp": evaluate_somatic_paired(r, "HCC1395_SPP_20pct", "HCC1395BL_WGS_N1", c2b_som, None, c2b_hc_bed, c2b_hc_bp, seqs)["ALL"]["fp_somatic"]}),
        ("c3a_Ep_q25__compat_default", runs_v2 / "c3a_Ep_v200_q25/calls.vcf", "c3a_Ep_q25", runs_201 / "i201_c3a_Ep_v200_q25_q0/calls.vcf", "compat_default", None,
         lambda r: {"tp": evaluate_cfdna_lbx(r, "SEQC2_SampleEp_lowVAF", "SEQC2_SampleBf_0pct", [], c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, 0.04, 0.05)["tp"],
                    "fp": evaluate_cfdna_lbx(r, "SEQC2_SampleEp_lowVAF", "SEQC2_SampleBf_0pct", [], c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, 0.04, 0.05)["sample_bf_fp_count"]}),
        ("c3a_Ep_q25__profile_default", runs_201 / "i201_direct_c3a_Ep_q25_profile/calls.vcf", "c3a_Ep_q25", runs_201 / "i201_c3a_Ep_v200_q25_q0/calls.vcf", "profile_default", None,
         lambda r: {"tp": evaluate_cfdna_lbx(r, "SEQC2_SampleEp_lowVAF", "SEQC2_SampleBf_0pct", [], c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, 0.04, 0.05)["tp"],
                    "fp": evaluate_cfdna_lbx(r, "SEQC2_SampleEp_lowVAF", "SEQC2_SampleBf_0pct", [], c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, 0.04, 0.05)["sample_bf_fp_count"]}),
        ("c4_24h__compat_default", runs_v2 / "c4_24h_v200_default/calls.vcf", "c4_24h_default", runs_201 / "i201_c4_24h_v200_default_q0/calls.vcf", "compat_default", [("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")],
         lambda r: {"tp": evaluate_somatic_paired(r, "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["tp_somatic"],
                    "fp": evaluate_somatic_paired(r, "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["fp_somatic"]}),
        ("c4_24h__profile_default", runs_201 / "i201_direct_c4_24h_profile/calls.vcf", "c4_24h_default", runs_201 / "i201_c4_24h_v200_default_q0/calls.vcf", "profile_default", [("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")],
         lambda r: {"tp": evaluate_somatic_paired(r, "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["tp_somatic"],
                    "fp": evaluate_somatic_paired(r, "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["fp_somatic"]}),
        ("c4_24h__legacy_model", runs_v2 / "c4_24h_v200_legacy/calls.vcf", "c4_24h_default", runs_201 / "i201_c4_24h_v200_default_q0/calls.vcf", "legacy_model", [("HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N")],
         lambda r: {"tp": evaluate_somatic_paired(r, "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["tp_somatic"],
                    "fp": evaluate_somatic_paired(r, "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", c2a_som, None, c2a_hc_bed, c2a_hc_bp, seqs)["ALL"]["fp_somatic"]}),
    ]
    m_cfg_map = dict(SOLVER_MODES)
    for p_label, direct_vcf, coh_tag, q0_vcf, m_key, pairs, ep_fn in parity_specs:
        ann_vcf = runs_201 / f"i201_ann_{coh_tag}__{m_key}/calls.vcf"
        if direct_vcf.exists() and ann_vcf.exists():
            _, d_recs = parse_needlestack_vcf(direct_vcf, seqs)
            sm_l, r_sites = parse_raw_annotated_vcf(ann_vcf, q0_vcf, seqs, normalize_allele)
            cfg = m_cfg_map[m_key]
            r_recs = classify_raw_sites(
                sm_l, r_sites, threshold=cfg["threshold"], sb_snv=cfg["sb_snv"],
                sb_indel=cfg["sb_indel"], legacy_gt=cfg["legacy_gt"], p_adjust=cfg["p_adjust"], pairs=pairs,
            )
            parity_checks[p_label] = verify_reconstruction_parity(d_recs, r_recs, endpoint_fn=ep_fn)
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
    paired_bootstrap_diffs: dict = {}
    ffpe_threshold_transitions: dict = {}
    v1_sweep_q50_parity: dict = {}

    # 1. Cohort 1 full exome (N=50) + core2000 v1.1 QVAL sweep comparison
    c1_q0_path = runs_v2 / "c1_full_v200_q0/calls.vcf"
    c1_sm, c1_raw, c1_recs = load_6way("c1_full", c1_q0_path)
    if c1_recs:
        _, c1_q0_for_dp = parse_needlestack_vcf(c1_q0_path, seqs)
        solver_matrix["c1_full"] = {}
        solver_matrix["c1_core"] = {}
        for m_key, r_m in c1_recs.items():
            solver_matrix["c1_full"][m_key] = {
                "giab_hg001": evaluate_giab_hg001(r_m, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878"),
                "nygc_50donors": evaluate_nygc_multisample(r_m, c1_sm, nygc_full, c1_q0_for_dp),
            }
            solver_matrix["c1_core"][m_key] = {
                "giab_hg001": evaluate_giab_hg001(r_m, giab_core, c1_core_bed, c1_core_bp, seqs, "NA12878"),
            }
        v1_c1_sm, v1_c1_recs = parse_needlestack_vcf(runs_base / "c1_full_v1_matched/calls.vcf", seqs)
        if v1_c1_recs:
            c1_recs_with_v1 = {**c1_recs, "v1_1_historical_matched": v1_c1_recs}
            solver_matrix["c1_full"]["v1_1_historical_matched"] = {
                "giab_hg001": evaluate_giab_hg001(v1_c1_recs, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878"),
                "nygc_50donors": evaluate_nygc_multisample(v1_c1_recs, v1_c1_sm, nygc_full, c1_q0_for_dp),
            }
        else:
            c1_recs_with_v1 = c1_recs

        def _giab_hit(recs_map, key):
            r = recs_map.get(key)
            if not r:
                return False
            sm_c = r["samples"].get("NA12878")
            return bool(sm_c and ((not r["inv_ref"] and sm_c["tested_pos"] and sm_c["alt_dosage"] in (1, 2)) or (r["inv_ref"] and sm_c["alt_dosage"] in (1, 2) and r["filter"] in ("PASS", "."))))

        def _nygc_hit(recs_map, item):
            key, sm = item
            r = recs_map.get(key)
            if not r:
                return False
            sm_c = r["samples"].get(sm)
            return bool(sm_c and ((not r["inv_ref"] and sm_c["tested_pos"] and sm_c["alt_dosage"] in (1, 2)) or (r["inv_ref"] and sm_c["alt_dosage"] in (1, 2) and r["filter"] in ("PASS", "."))))

        nygc_carrier_items = [
            (key, sm)
            for key, tinfo in nygc_full.items()
            for sm in c1_sm
            if (tinfo["dosages"].get(sm) or 0) > 0
        ]
        paired_bootstrap_diffs["c1_giab_hg001"] = _paired_recall_boot_vs_compat(c1_recs_with_v1, list(giab_full.keys()), _giab_hit)
        paired_bootstrap_diffs["c1_nygc_50donors"] = _paired_recall_boot_vs_compat(c1_recs_with_v1, nygc_carrier_items, _nygc_hit)

        st_c1, ab_c1, dis_c1 = _stratify_germline_nygc_6way(c1_recs, c1_raw, c1_sm, nygc_full, min_dp=30)
        stratifications["c1_nygc_50donors"] = st_c1
        abstention_partitions["c1_nygc_carriers"] = ab_c1
        disagreements["c1_nygc_50donors"] = dis_c1
        del c1_q0_for_dp, v1_c1_recs, c1_recs_with_v1, c1_recs
        gc.collect()

        # Matched-FP sweep on GIAB HG001 across QVAL_SWEEP (Finding 2.A: exact power preserved at INV_REF!)
        c1_sweep = {}
        for m_key, m_cfg in SOLVER_MODES:
            if m_key not in c1_raw:
                continue
            pts = []
            for qthr in QVAL_SWEEP:
                r_q = classify_raw_sites(
                    c1_sm, c1_raw[m_key], threshold=qthr, sb_snv=m_cfg["sb_snv"],
                    sb_indel=m_cfg["sb_indel"], legacy_gt=m_cfg["legacy_gt"], p_adjust=m_cfg["p_adjust"],
                    only_samples={"NA12878"},
                )
                ev_q = evaluate_giab_hg001(r_q, giab_full, c1_hc_bed, c1_hc_bp, seqs, "NA12878", skip_bootstrap=True)["ALL"]
                pts.append({
                    "qval": qthr, "tp": ev_q["tp"], "truth_total": ev_q["truth_total"],
                    "recall": ev_q["recall"], "fp": ev_q["fp"], "fp_per_mb": ev_q["fp_per_mb"],
                    "precision": ev_q["precision"],
                })
            c1_sweep[m_key] = pts
        matched_fp_sweeps["c1_giab_hg001"] = c1_sweep
        matched_fp_tables["c1_giab_hg001"] = _matched_fp_operating_points(c1_sweep, [1, 3, 5, 10, 15, 25, 40])

        # Also evaluate genuine historical v1.1 Q10..150 sweep on Cohort 1 core2000 (where c1_core_v1_matched_q0 exists!)
        v1_c1_core_q0 = runs_base / "c1_core_v1_matched_q0/calls.vcf"
        if v1_c1_core_q0.exists():
            c1_core_sw = {}
            for m_key, m_cfg in SOLVER_MODES:
                if m_key not in c1_raw:
                    continue
                pts_core = []
                for qthr in QVAL_SWEEP:
                    r_q = classify_raw_sites(
                        c1_sm, c1_raw[m_key], threshold=qthr, sb_snv=m_cfg["sb_snv"],
                        sb_indel=m_cfg["sb_indel"], legacy_gt=m_cfg["legacy_gt"], p_adjust=m_cfg["p_adjust"],
                        only_samples={"NA12878"},
                    )
                    ev_c = evaluate_giab_hg001(r_q, giab_core, c1_core_bed, c1_core_bp, seqs, "NA12878", skip_bootstrap=True)["ALL"]
                    pts_core.append({
                        "qval": qthr, "tp": ev_c["tp"], "truth_total": ev_c["truth_total"],
                        "recall": ev_c["recall"], "fp": ev_c["fp"], "fp_per_mb": ev_c["fp_per_mb"],
                        "precision": ev_c["precision"],
                    })
                c1_core_sw[m_key] = pts_core
            v1_core_q50_det: dict = {}
            v1_core_pts = sweep_historical_v1_q0_vcf(
                v1_c1_core_q0, QVAL_SWEEP, seqs, normalize_allele, "giab",
                "NA12878", giab_core, c1_core_bed, c1_core_bp, q50_Out=v1_core_q50_det,
            )
            c1_core_sw["v1_1_historical_matched"] = v1_core_pts
            matched_fp_sweeps["c1_core_giab_hg001"] = c1_core_sw
            matched_fp_tables["c1_core_giab_hg001"] = _matched_fp_operating_points(c1_core_sw, [0, 1, 2, 5, 10])
            _, d_v1_core = parse_needlestack_vcf(runs_base / "c1_core_v1_matched/calls.vcf", seqs)
            if d_v1_core:
                ev_d_v1_core = evaluate_giab_hg001(d_v1_core, giab_core, c1_core_bed, c1_core_bp, seqs, "NA12878")
                solver_matrix.setdefault("c1_core", {})["v1_1_historical_matched"] = {"giab_hg001": ev_d_v1_core}
                v1_sweep_q50_parity["c1_core_giab_hg001"] = _compare_direct_v1_vs_q50_sweep(
                    d_v1_core, v1_core_q50_det, "giab", "NA12878", giab_core, c1_core_bed
                )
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
        for sub_lbl, t_sm, n_sm in tum_list:
            key_lbl = c2_tag if len(tum_list) == 1 else f"{c2_tag}_{sub_lbl}"
            solver_matrix[key_lbl] = {}
            for m_key, r_m in recs_2.items():
                solver_matrix[key_lbl][m_key] = evaluate_somatic_paired(
                    r_m, t_sm, n_sm, c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs,
                    count_records=tc_def_recs, count_samples=tc_def_set, count_has_all_snvs=True, nominal_purity=1.0,
                )
            recs_for_boot = dict(recs_2)
            if c2_tag == "c2a_std":
                _, v1_2a = parse_needlestack_vcf(runs_base / "c2a_std_v1_matched/calls.vcf", seqs)
                if v1_2a:
                    solver_matrix[key_lbl]["v1_1_historical_matched"] = evaluate_somatic_paired(
                        v1_2a, t_sm, n_sm, c2a_som, c2a_gl, c2a_hc_bed, c2a_hc_bp, seqs,
                        count_records=tc_def_recs, count_samples=tc_def_set, count_has_all_snvs=True, nominal_purity=1.0,
                    )
                    recs_for_boot["v1_1_historical_matched"] = v1_2a
            paired_bootstrap_diffs[key_lbl] = _paired_recall_boot_vs_compat(
                recs_for_boot, list(c2a_som.keys()),
                lambda rmap, k, ts=t_sm: bool((r := rmap.get(k)) and not r["inv_ref"] and (c := r["samples"].get(ts)) and c["tested_pos"] and c["status"] == "SOMATIC"),
            )
            st_2, ab_2, dis_2 = _stratify_somatic_6way(
                recs_2, raw_2, sm_2, t_sm, n_sm, c2a_som, c2a_hc_bed, seqs,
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
            v1_2a_q0 = runs_base / "c2a_std_v1_matched_q0/calls.vcf"
            art_meta = runs_v2 / "c2a_std_v200_artpairs/metrics.json"
            if v1_2a_q0.exists() and art_meta.exists():
                v1_pairs_2a = [tuple(x) for x in json.loads(art_meta.read_text())["pairs"]]
                v1_2a_q50_det: dict = {}
                v1_2a_pts = sweep_historical_v1_q0_vcf(
                    v1_2a_q0, QVAL_SWEEP, seqs, normalize_allele, "somatic_paired",
                    "HCC1395_WES_T1", c2a_som, c2a_hc_bed, c2a_hc_bp,
                    pairs=v1_pairs_2a, germline_truth=c2a_gl, q50_Out=v1_2a_q50_det,
                )
                c2a_sweep["v1_1_historical_matched"] = v1_2a_pts
                _, d_v1_2a = parse_needlestack_vcf(runs_base / "c2a_std_v1_matched/calls.vcf", seqs)
                if d_v1_2a and "v1_1_historical_matched" in solver_matrix["c2a_std"]:
                    v1_sweep_q50_parity["c2a_std_wes"] = _compare_direct_v1_vs_q50_sweep(
                        d_v1_2a, v1_2a_q50_det, "somatic_paired", "HCC1395_WES_T1", c2a_som, c2a_hc_bed
                    )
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
        recs_b_boot = dict(recs_b)
        if dp_tag == "dp30" or pur == "0pct":
            v1_2b_path = runs_base / f"c2b_{pur}_v1_matched/calls.vcf"
            if v1_2b_path.exists():
                _, v1_2b_recs = parse_needlestack_vcf(v1_2b_path, seqs)
                if v1_2b_recs or (runs_base / f"c2b_{pur}_v1_matched/metrics.json").exists():
                    solver_matrix[coh_k]["v1_1_historical_matched"] = evaluate_somatic_paired(
                        v1_2b_recs, t_sm, "HCC1395BL_WGS_N1", {} if pur == "0pct" else c2b_som, None, c2b_hc_bed, c2b_hc_bp, seqs,
                        count_records=(None if pur == "0pct" else tc_wgs_recs),
                        count_samples=(None if pur == "0pct" else tc_wgs_set),
                        count_has_all_snvs=True, nominal_purity=pur_frac,
                    )
                    recs_b_boot["v1_1_historical_matched"] = v1_2b_recs
        if pur != "0pct":
            paired_bootstrap_diffs[coh_k] = _paired_recall_boot_vs_compat(
                recs_b_boot, list(c2b_som.keys()),
                lambda rmap, k, ts=t_sm: bool((r := rmap.get(k)) and not r["inv_ref"] and (c := r["samples"].get(ts)) and c["tested_pos"] and c["status"] == "SOMATIC"),
            )
            st_b, ab_b, dis_b = _stratify_somatic_6way(
                recs_b, raw_b, sm_b, t_sm, "HCC1395BL_WGS_N1", c2b_som, c2b_hc_bed, seqs,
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
                        "precision": ev_q["precision"], "neg_control_0pct_fp": neg0_fp,
                    })
                c2b_sweep[m_key] = pts
            matched_fp_sweeps["c2b_20pct_dp20"] = c2b_sweep
            matched_fp_tables["c2b_20pct_dp20"] = _matched_fp_operating_points(c2b_sweep, [0, 1, 2, 3, 5])
        if pur != "0pct":
            del raw_b, recs_b, recs_b_boot
            gc.collect()
        else:
            del recs_b, recs_b_boot
            gc.collect()
    del c2b_0pct_raw
    gc.collect()

    # 4. Cohort 3A & 3C cfDNA spike-ins (with genuine v1.1 Q10..150 sweeps on c3a_Ep_q13 and c3a_Df_q13!)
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
        recs_3_boot = dict(recs_3)
        if c3_tag == "c3a_Ep_q13":
            v1_3_sm, v1_3_recs = parse_needlestack_vcf(runs_base / "c3a_Ep_v1_matched/calls.vcf", seqs)
            if v1_3_recs:
                solver_matrix[c3_tag]["v1_1_historical_matched"] = evaluate_cfdna_lbx(
                    v1_3_recs, mix_sm, "SEQC2_SampleBf_0pct", [s for s in v1_3_sm if s.startswith("LIBIO_")],
                    c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, dinfo["nominal_dilution"], dinfo["empirical_dilution"],
                )
                recs_3_boot["v1_1_historical_matched"] = v1_3_recs
        paired_bootstrap_diffs[c3_tag] = _paired_recall_boot_vs_compat(
            recs_3_boot, list(c3_kp_nonbf.keys()),
            lambda rmap, k, ms=mix_sm: bool((r := rmap.get(k)) and not r["inv_ref"] and (c := r["samples"].get(ms)) and c["tested_pos"] and c["alt_dosage"] in (1, 2)),
        )

        st_3, ab_3, dis_3 = _stratify_somatic_6way(
            recs_3, raw_3, sm_3, mix_sm, None, c3_kp_nonbf, c3_neg_bed, seqs,
            nominal_purity=dinfo["nominal_dilution"], min_dp=30, is_cfdna_truth=True,
            cfdna_neg_sample="SEQC2_SampleBf_0pct", cfdna_bg_samples=bg_sms,
            cfdna_all_known_pos=c3_kp, cfdna_sampleb_germline=sampleb_gl,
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
            if c3_tag == "c3a_Ep_q13" and (runs_base / "c3a_Ep_v1_matched_q0/calls.vcf").exists():
                v1_ep_q50_det: dict = {}
                v1_ep_pts = sweep_historical_v1_q0_vcf(
                    runs_base / "c3a_Ep_v1_matched_q0/calls.vcf", QVAL_SWEEP, seqs, normalize_allele, "cfdna",
                    mix_sm, c3_kp, c3_neg_bed, c3_neg_bp,
                    neg_sample="SEQC2_SampleBf_0pct", bg_samples=bg_sms, sampleb_germline=sampleb_gl,
                    q50_Out=v1_ep_q50_det,
                )
                c3_sweep["v1_1_historical_matched"] = v1_ep_pts
                _, d_v1_ep = parse_needlestack_vcf(runs_base / "c3a_Ep_v1_matched/calls.vcf", seqs)
                if d_v1_ep and "v1_1_historical_matched" in solver_matrix[c3_tag]:
                    v1_sweep_q50_parity["c3a_Ep_q13"] = _compare_direct_v1_vs_q50_sweep(
                        d_v1_ep, v1_ep_q50_det, "cfdna", mix_sm, c3_kp, c3_neg_bed,
                        neg_sample="SEQC2_SampleBf_0pct", sampleb_germline=sampleb_gl,
                    )
            matched_fp_sweeps[c3_tag] = c3_sweep
            matched_fp_tables[c3_tag] = _matched_fp_operating_points(c3_sweep, [0, 1, 2, 5, 9, 10, 18, 19, 20])
        del raw_3, recs_3, recs_3_boot
        gc.collect()

    # Also evaluate genuine historical v1.1 Q10..150 sweep on Cohort 3A SampleDf (-Q 13)
    v1_df_q0 = runs_base / "c3a_Df_v1_matched_q0/calls.vcf"
    if v1_df_q0.exists():
        df_dinfo = lbx_dil["SEQC2_SampleDf_ultralowVAF"]
        v1_df_sm, v1_df_recs = parse_needlestack_vcf(runs_base / "c3a_Df_v1_matched/calls.vcf", seqs)
        df_bg_sms = [s for s in v1_df_sm if s.startswith("LIBIO_")]
        v1_df_q50_det: dict = {}
        v1_df_pts = sweep_historical_v1_q0_vcf(
            v1_df_q0, QVAL_SWEEP, seqs, normalize_allele, "cfdna",
            "SEQC2_SampleDf_ultralowVAF", c3_kp, c3_neg_bed, c3_neg_bp,
            neg_sample="SEQC2_SampleBf_0pct", bg_samples=df_bg_sms, sampleb_germline=sampleb_gl,
            q50_Out=v1_df_q50_det,
        )
        matched_fp_sweeps["c3a_Df_q13"] = {"v1_1_historical_matched": v1_df_pts}
        matched_fp_tables["c3a_Df_q13"] = _matched_fp_operating_points(matched_fp_sweeps["c3a_Df_q13"], [5, 10, 12, 19, 20])
        if v1_df_recs:
            ev_df_v1 = evaluate_cfdna_lbx(
                v1_df_recs, "SEQC2_SampleDf_ultralowVAF", "SEQC2_SampleBf_0pct", df_bg_sms,
                c3_kp, sampleb_gl, c3_neg_bed, c3_neg_bp, df_dinfo["nominal_dilution"], df_dinfo["empirical_dilution"],
            )
            solver_matrix["c3a_Df_q13"] = {"v1_1_historical_matched": ev_df_v1}
            v1_sweep_q50_parity["c3a_Df_q13"] = _compare_direct_v1_vs_q50_sweep(
                v1_df_recs, v1_df_q50_det, "cfdna", "SEQC2_SampleDf_ultralowVAF", c3_kp, c3_neg_bed,
                neg_sample="SEQC2_SampleBf_0pct", sampleb_germline=sampleb_gl,
            )

    # 5. Cohort 4 24h FFPE WES (including exact Q10 -> Q65 -> Q150 per-variant status transitions)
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
        paired_bootstrap_diffs["c4_24h_ffpe"] = _paired_recall_boot_vs_compat(
            recs_4, list(c2a_som.keys()),
            lambda rmap, k: bool((r := rmap.get(k)) and not r["inv_ref"] and (c := r["samples"].get("HCC1395_FFPE_24h_T")) and c["tested_pos"] and c["status"] == "SOMATIC"),
        )
        st_4, ab_4, dis_4 = _stratify_somatic_6way(
            recs_4, raw_4, sm_4, "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", c2a_som, c2a_hc_bed, seqs,
            unbiased_counts_recs=tc_def_recs, unbiased_samples=tc_def_set, nominal_purity=1.0, min_dp=30,
        )
        stratifications["c4_24h_ffpe"] = st_4
        abstention_partitions["c4_24h_ffpe"] = ab_4
        disagreements["c4_24h_ffpe"] = dis_4

        if "compat_default" in raw_4:
            ffpe_threshold_transitions = analyze_paired_threshold_transitions(
                sm_4, raw_4["compat_default"], dict(SOLVER_MODES)["compat_default"],
                "HCC1395_FFPE_24h_T", "HCC1395BL_FFPE_24h_N", pair_4, c2a_som, (10.0, 65.0, 150.0),
            )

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
        matched_fp_tables["c4_24h_ffpe"] = _matched_fp_operating_points(c4_sweep, [2, 5, 10, 13, 20, 30])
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
        m = sanitize_portable_metrics(json.loads(mf.read_text()), work_dir)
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

    from evaluate import BOOTSTRAP_REPLICATES, BOOTSTRAP_SEED

    summary = {
        "issue": "#201",
        "bootstrap_specification": {
            "unit": "100kb_genomic_locus_cluster (chrom, pos_1based // 100000)",
            "cluster_ordering": "canonical_chromosome_then_100kb_bin",
            "n_replicates": BOOTSTRAP_REPLICATES,
            "seed": BOOTSTRAP_SEED,
            "quantiles_95": f"empirical_sorted_indices_[{int(0.025 * BOOTSTRAP_REPLICATES)}, {int(0.975 * BOOTSTRAP_REPLICATES)}]_of_{BOOTSTRAP_REPLICATES} (2.5%, 97.5%)",
            "paired_recall_estimand": "(compat_default_recall - comparator_recall) across identical truth alleles/carriers",
        },
        "targeted_truth_count_t1_parity": dict(t1_count_check),
        "historical_v1_q0_sweep_q50_parity": v1_sweep_q50_parity,
        "direct_vs_reconstructed_parity": parity_checks,
        "solver_6way_matrix": solver_matrix,
        "paired_recall_differences_cluster_boot_95": paired_bootstrap_diffs,
        "common_denominator_stratifications": stratifications,
        "matched_fp_sweeps": matched_fp_sweeps,
        "matched_fp_operating_points": matched_fp_tables,
        "abstention_partitions": abstention_partitions,
        "compat_vs_profile_disagreements": disagreements,
        "ffpe_24h_threshold_transitions": ffpe_threshold_transitions,
        "dosage_forensics_same_carriers": dosage_forensics,
        "issue201_runtime_and_memory": i201_runtime,
    }
    _assert_all_invariants(summary)

    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "issue201_validation_summary.json").write_text(json.dumps(summary, indent=2))
    write_issue201_svg(summary, out_dir / "fig5_issue201_matched_fp_and_abstentions.svg")
    print(f"Wrote issue201_validation_summary.json and fig5_issue201_matched_fp_and_abstentions.svg to {out_dir}")
    return summary


# ---------------------------------------------------------------------------
# 8. Self-test verifying exact parity and all reviewer counterexamples
# ---------------------------------------------------------------------------

def self_test():
    from evaluate import evaluate_cfdna_lbx, evaluate_giab_hg001, evaluate_nygc_multisample, evaluate_somatic_paired, normalize_allele, parse_needlestack_vcf
    from run import export_count_only_vcf

    # 1. Incomplete beta & NB tail mathematical checks against exact closed forms.
    for y in (0, 1, 5, 25):
        for mu in (0.05, 0.8, 4.2):
            expected = 1.0 if y == 0 else (mu / (mu + 1.0)) ** y
            got = nb_tail(y, mu, 1.0)
            assert abs(got - expected) < 1e-13, (y, mu, got, expected)

    exact_bin = 1.0 - (0.8**10 + 10 * 0.2 * (0.8**9) + 45 * (0.2**2) * (0.8**8))
    assert abs(ibeta(3.0, 8.0, 0.2) - exact_bin) < 1e-14
    assert abs(ibetac(8.0, 3.0, 0.8) - exact_bin) < 1e-14

    # 2. Reviewer 2.B & 3.B unit checks on both 12-sample counterexamples:
    # (a) 10 samples DP=100 AO=0, 1 sample DP=10 AO=5, 1 sample DP=10 AO=1 -> eligible, EXTRA_ROBUST_GL + SINGLE_SUPPORT.
    cells_12 = (
        [{"dp": 100, "ro": 100, "ao": 0}] * 10
        + [{"dp": 10, "ro": 5, "ao": 5}, {"dp": 10, "ro": 9, "ao": 1}]
    )
    fake_site_12 = {
        "has_fit": True, "fit_status": "COMPAT", "sig": 0.001, "inv_ref": False,
        "warns": {"EXTRA_ROBUST_GL", "SINGLE_SUPPORT"}, "cells": cells_12,
    }
    cov_12 = site_covariates_from_raw(fake_site_12, min_dp=30, extra_min=0.0, extra_enabled=True)
    assert cov_12["prefit_eligible"] is True and cov_12["actually_excluded"] is True
    assert cov_12["eligible_excl_count"] == 1 and cov_12["eligible_excl_frac"] == round(1 / 12, 4)
    assert cov_12["actual_excl_bin"] == "1_excluded_le10pct"
    assert cov_12["fitted_bg_support"] == 1 and cov_12["fitted_bg_support_bin"] == "1_single_support", cov_12

    # (b) Reviewer 3.B counterexample: 12 samples (1 x AO=48, DP=100; 9 x AO=0, DP=100; 2 x AO=0, DP=10).
    #     After excluding the AO=48 carrier, only 9 < 10 retained samples have DP > 30 -> FIT=SKIPPED (NEVER 0_zero_background!).
    cells_12_skip = (
        [{"dp": 100, "ro": 52, "ao": 48}]
        + [{"dp": 100, "ro": 100, "ao": 0}] * 9
        + [{"dp": 10, "ro": 10, "ao": 0}] * 2
    )
    fake_site_12_skip = {
        "has_fit": False, "fit_status": "SKIPPED", "sig": None, "inv_ref": False,
        "warns": set(), "cells": cells_12_skip,
    }
    cov_12_skip = site_covariates_from_raw(fake_site_12_skip, min_dp=30, extra_min=0.0, extra_enabled=True)
    assert cov_12_skip["prefit_eligible"] is False and cov_12_skip["candidate_state"] == "skipped_prefit_gate", cov_12_skip
    assert cov_12_skip["fitted_bg_support"] is None and cov_12_skip["fitted_bg_support_bin"] == "skipped_prefit_gate", cov_12_skip
    assert cov_12_skip["exploratory_non_top_support_bin"] == "0_none_outside_top"
    cov_unemitted = site_covariates_from_raw(None, min_dp=30, extra_min=0.0, extra_enabled=True)
    assert cov_unemitted["fitted_bg_support_bin"] == "absent_from_q0_union" and cov_unemitted["fitted_bg_support"] is None

    # 2c. Reviewer 3.D mutation tests on _assert_all_invariants():
    #     Build a valid complete summary covering all 52 sweeps, 15 stratifications, 15 parity pairs, and 4 historical v1.1 sweeps,
    #     then prove every single adversarial mutation fails closed!
    import copy

    def _build_valid_invariant_fixture() -> dict:
        s_mat_f: dict = {}
        strats_f: dict = {}
        absts_f: dict = {}
        sweeps_f: dict = {}
        op_f: dict = {}
        parity_f: dict = {}
        v1_f: dict = {}

        def _giab_prim(tp=8, fp=2, tot=10):
            return {"giab_hg001": {"ALL": {"tp": tp, "fp": fp, "truth_total": tot}}, "nygc_50donors": {"ALL": {"detected_carriers": 8, "true_carriers": 10, "fp_at_panel_sites": 1}}}

        def _som_prim(tp=6, fp=1, tot=10):
            sub = {"tp_somatic": tp, "fp_somatic": fp, "truth_total": tot}
            z = {"tp_somatic": 0, "fp_somatic": 0, "truth_total": 0}
            return {"ALL": sub, "SNV": sub, "INDEL": z, "homopolymer_INDEL": z, "non_homopolymer_INDEL": z}

        def _cfdna_prim(tp=5, fp=2, tot=10):
            return {"tp": tp, "sample_bf_fp_count": fp, "truth_somatic_non_bf": tot}

        s_mat_f["c1_full"] = {m: _giab_prim() for m in (*NATIVE_6_MODES, "v1_1_historical_matched")}
        s_mat_f["c1_core"] = {m: _giab_prim(7, 1, 10) for m in (*NATIVE_6_MODES, "v1_1_historical_matched")}
        for ck in ("c2a_std", "c2a_shared_T1", "c2a_shared_T2", "c2a_lownorm", "c2b_5pct_dp20", "c2b_20pct_dp20", "c2b_100pct_dp20", "c2b_100pct_dp30", "c4_24h_ffpe"):
            s_mat_f[ck] = {m: _som_prim() for m in NATIVE_6_MODES}
        s_mat_f["c2a_std"]["v1_1_historical_matched"] = _som_prim()
        for ck in ("c3a_Ep_q13", "c3a_Ep_q25", "c3a_Df_q25", "c3_n78_Ep_q25", "c3c_n78_dedup_Ep_q25"):
            s_mat_f[ck] = {m: _cfdna_prim() for m in NATIVE_6_MODES}
        s_mat_f["c3a_Ep_q13"]["v1_1_historical_matched"] = _cfdna_prim()
        s_mat_f["c3a_Df_q13"] = {"v1_1_historical_matched": _cfdna_prim(4, 3, 10)}

        for sw_k, mat_k, kind, req_m, req_fp_targets in EXPECTED_SWEEP_SPECS:
            sweeps_f[sw_k] = {}
            for m in req_m:
                tp_0, fp_0, tot_0 = _extract_primary_endpoint_tuple(s_mat_f[mat_k][m], kind)
                sweeps_f[sw_k][m] = [
                    {"qval": float(q), "tp": tp_0, "fp": fp_0, "truth_total": tot_0, "recall": round(tp_0 / tot_0, 5)}
                    for q in QVAL_SWEEP
                ]
            op_f[sw_k] = _matched_fp_operating_points(sweeps_f[sw_k], list(req_fp_targets))

        # NYGC stratification & abstentions
        ny_axes = ("vtype__SNV", "depth__5_dp_50_99", "recurrence__1_singleton_1", "common_sig__2_interior", "own_sig__2_interior", "extra_excl__1_excluded_le10pct", "fitted_bg_support__1_single_support", "own_fitted_bg_support__1_single_support", "exploratory_non_top_bg__0_none_outside_top")
        ny_row = {
            "recall": {"numerator": 8, "denominator": 10, "rate": 0.8, "wilson_95": [0.49, 0.94]},
            "dosage_concordance": {"numerator": 8, "denominator": 8, "rate": 1.0, "wilson_95": [0.68, 1.0]},
            "abstain_absent_q0": 0, "abstain_skipped_prefit": 0, "abstain_no_background": 0, "abstain_other_fit_failure": 0,
            "abstain_nofit": 0, "abstain_lowpower": 2, "abstain_nodepth": 0, "abstain_conflict": 0, "abstain_sb": 0,
            "abstain_powered_negative": 0, "panel_noncarrier_total": 40, "panel_noncarrier_fp": 1,
        }
        ny_zero_empty = {
            "recall": {"numerator": 0, "denominator": 0, "rate": None, "wilson_95": None},
            "dosage_concordance": {"numerator": 0, "denominator": 0, "rate": None, "wilson_95": None},
            "abstain_absent_q0": 0, "abstain_skipped_prefit": 0, "abstain_no_background": 0, "abstain_other_fit_failure": 0,
            "abstain_nofit": 0, "abstain_lowpower": 0, "abstain_nodepth": 0, "abstain_conflict": 0, "abstain_sb": 0,
            "abstain_powered_negative": 0, "panel_noncarrier_total": 0, "panel_noncarrier_fp": 0,
        }
        strats_f["c1_nygc_50donors"] = {
            m: {
                "ALL": copy.deepcopy(ny_row),
                "fitted_bg_support__0_zero_background": copy.deepcopy(ny_zero_empty),
                "own_fitted_bg_support__0_zero_background": copy.deepcopy(ny_zero_empty),
                **{ax: copy.deepcopy(ny_row) for ax in ny_axes},
            }
            for m in NATIVE_6_MODES
        }
        absts_f["c1_nygc_carriers"] = {m: {"CorrectPositive_ExactDosage": 8, "LowPower": 2} for m in NATIVE_6_MODES}

        for ck in EXPECTED_STRAT_COHORTS:
            if ck == "c1_nygc_50donors":
                continue
            is_cf = ck.startswith("c3")
            num_v = 5 if is_cf else 6
            fp_v = 2 if is_cf else 1
            base_row = {
                "recall": {"numerator": num_v, "denominator": 10, "rate": num_v / 10.0, "wilson_95": [0.2, 0.8]},
                "fp": None if is_cf else fp_v,
                "sample_bf_fp": fp_v if is_cf else None,
                "precision": None if is_cf else {"numerator": num_v, "denominator": num_v + fp_v, "rate": round(num_v / (num_v + fp_v), 5), "wilson_95": [0.4, 0.99]},
                "abstain_absent_q0": 0, "abstain_skipped_prefit": 0, "abstain_no_background": 0, "abstain_other_fit_failure": 0,
                "abstain_nofit": 0, "abstain_lowpower": 10 - num_v, "abstain_nodepth": 0, "abstain_conflict": 0, "abstain_sb": 0,
                "flagged_contam": 0, "abstain_other_or_powered_neg": 0,
            }
            som_axes = ("vtype__SNV", "vtype_sub__SNV", "expected_vaf__3_3_6pct", "depth__4_dp_100_499", "common_sig__2_interior", "own_sig__2_interior", "extra_excl__0_none_eligible", "fitted_bg_support__1_single_support", "own_fitted_bg_support__1_single_support", "exploratory_non_top_bg__1_one_outside_top", "normal_power__normal_powered_qmin_ge65")
            by_t = {"ALL": copy.deepcopy(base_row)}
            for ax in som_axes:
                r_ax = copy.deepcopy(base_row)
                axis_n = ax.split("__", 1)[0]
                if is_cf and axis_n in ("expected_vaf", "depth"):
                    r_ax["sample_bf_fp"] = None
                elif not is_cf and axis_n == "expected_vaf":
                    r_ax["fp"] = None
                by_t[ax] = r_ax
            strats_f[ck] = {m: copy.deepcopy(by_t) for m in NATIVE_6_MODES}
            ab_k = f"{ck}_somatic" if ck.startswith("c2a") else ck
            absts_f[ab_k] = {m: {"CorrectPositive": num_v, "LowPower": 10 - num_v} for m in NATIVE_6_MODES}

        for p_k, mat_k, m_k, kind in EXPECTED_15_PARITY_SPECS:
            tp_p, fp_p, _ = _extract_primary_endpoint_tuple(s_mat_f[mat_k][m_k], kind)
            parity_f[p_k] = {
                "n_samples": 10,
                "union_records": 10, "shared_records": 10, "record_presence_diff": 0, "direct_only_records": 0, "recon_only_records": 0,
                "total_sample_cells": 100, "union_sample_cells": 100,
                "pos_decision_concordance": 1.0, "union_pos_decision_concordance": 1.0,
                "gt_concordance": 1.0, "union_gt_concordance": 1.0,
                "ft_concordance": 1.0, "union_ft_concordance": 1.0,
                "status_concordance": 1.0, "union_status_concordance": 1.0,
                "counts": {
                    "shared_records": 10,
                    "shared_sample_cells": 100,
                    "union_sample_cells": 100,
                    "pos_decision_match": 100,
                    "union_pos_decision_match": 100,
                    "gt_match": 100,
                    "union_gt_match": 100,
                    "ft_match": 100,
                    "union_ft_match": 100,
                    "status_match": 100,
                    "union_status_match": 100,
                },
                "mismatch_examples": [],
                "endpoint_comparison": {"direct": {"tp": tp_p, "fp": fp_p}, "reconstructed": {"tp": tp_p, "fp": fp_p}, "tp_diff_recon_minus_direct": 0, "fp_diff_recon_minus_direct": 0},
            }

        for sw_k, mat_k, kind in EXPECTED_4_V1_SWEEP_SPECS:
            tp_v, fp_v, _ = _extract_primary_endpoint_tuple(s_mat_f[mat_k]["v1_1_historical_matched"], kind)
            v1_f[sw_k] = {
                "direct_q50": [tp_v, fp_v], "sweep_q50": [tp_v, fp_v], "exact_match": True,
                "direct_emitted_records": 20, "sweep_q50_emitted_records": 20,
                "emitted_record_sym_diff_count": 0, "tp_allele_sym_diff_count": 0, "fp_allele_sym_diff_count": 0,
                "exact_allele_level_match": True,
            }

        return {
            "solver_6way_matrix": s_mat_f,
            "common_denominator_stratifications": strats_f,
            "abstention_partitions": absts_f,
            "matched_fp_sweeps": sweeps_f,
            "matched_fp_operating_points": op_f,
            "direct_vs_reconstructed_parity": parity_f,
            "historical_v1_q0_sweep_q50_parity": v1_f,
        }

    base_fix = _build_valid_invariant_fixture()
    _assert_all_invariants(base_fix)

    def _expect_invariant_failure(mutator_fn, label: str):
        bad = copy.deepcopy(base_fix)
        mutator_fn(bad)
        try:
            _assert_all_invariants(bad)
            raise AssertionError(f"Expected _assert_all_invariants to fail on mutation: {label}")
        except AssertionError as exc:
            if "Expected _assert_all_invariants to fail" in str(exc):
                raise

    # Exact reviewer 3.D counterexample: set tp=-1 at QVAL=65 on c1_core_giab_hg001/compat_default!
    _expect_invariant_failure(
        lambda b: next(p for p in b["matched_fp_sweeps"]["c1_core_giab_hg001"]["compat_default"] if p["qval"] == 65.0).__setitem__("tp", -1),
        "c1_core_giab_hg001 compat_default Q65 tp=-1",
    )
    _expect_invariant_failure(
        lambda b: next(p for p in b["matched_fp_sweeps"]["c1_giab_hg001"]["profile_default"] if p["qval"] == 120.0).__setitem__("tp", 99),
        "non-default Q120 tp > truth_total",
    )
    _expect_invariant_failure(
        lambda b: next(p for p in b["matched_fp_sweeps"]["c3a_Ep_q25"]["compat_default"] if p["qval"] == 100.0).__setitem__("fp", -1),
        "non-default Q100 fp < 0",
    )
    _expect_invariant_failure(
        lambda b: b["solver_6way_matrix"]["c1_core"].pop("compat_default"),
        "missing native mode in solver_6way_matrix[c1_core]",
    )
    _expect_invariant_failure(
        lambda b: b["matched_fp_sweeps"]["c1_core_giab_hg001"].pop("compat_noextra"),
        "missing mode in matched_fp_sweeps[c1_core_giab_hg001]",
    )
    _expect_invariant_failure(
        lambda b: b["matched_fp_sweeps"]["c2a_std_wes"]["compat_default"].pop(),
        "incomplete QVAL_SWEEP grid",
    )
    _expect_invariant_failure(
        lambda b: b["abstention_partitions"]["c1_nygc_carriers"]["compat_default"].__setitem__("LowPower", 999),
        "broken abstention partition sum",
    )
    _expect_invariant_failure(
        lambda b: b["common_denominator_stratifications"]["c3c_n78_dedup_Ep_q25"]["compat_default"]["ALL"].__setitem__("sample_bf_fp", 99),
        "secondary cfDNA SampleBf FP mismatch against primary endpoint",
    )
    _expect_invariant_failure(
        lambda b: b["common_denominator_stratifications"]["c1_nygc_50donors"]["profile_default"]["fitted_bg_support__1_single_support"]["recall"].__setitem__("denominator", 9),
        "solver-conditioned common denominator drift",
    )
    _expect_invariant_failure(
        lambda b: b["common_denominator_stratifications"]["c1_nygc_50donors"]["compat_default"]["fitted_bg_support__0_zero_background"].__setitem__("abstain_skipped_prefit", 1),
        "skipped_prefit mixed into 0_zero_background under compat_default",
    )
    _expect_invariant_failure(
        lambda b: b["common_denominator_stratifications"]["c1_nygc_50donors"]["compat_noextra"]["own_fitted_bg_support__0_zero_background"].__setitem__("abstain_skipped_prefit", 1),
        "skipped_prefit mixed into own_fitted_bg_support 0_zero_background under compat_noextra",
    )
    _expect_invariant_failure(
        lambda b: b["direct_vs_reconstructed_parity"]["c4_24h__legacy_model"].__setitem__("record_presence_diff", 1),
        "nonzero record_presence_diff in parity check",
    )
    _expect_invariant_failure(
        lambda b: b["direct_vs_reconstructed_parity"].pop("c1_full__compat_noextra"),
        "missing 1 of 15 direct-vs-reconstructed comparisons",
    )
    _expect_invariant_failure(
        lambda b: b["historical_v1_q0_sweep_q50_parity"]["c1_core_giab_hg001"].__setitem__("tp_allele_sym_diff_count", 2),
        "historical v1.1 Q50 allele-level discordance",
    )

    # Section 4 targeted mutation tests (1-4) on both synthetic fixture and committed issue201_validation_summary.json:
    _expect_invariant_failure(
        lambda b: b["matched_fp_operating_points"]["c1_giab_hg001"].pop("common_fp_ceilings"),
        "deleted common_fp_ceilings table",
    )
    _expect_invariant_failure(
        lambda b: b["matched_fp_operating_points"]["c1_giab_hg001"]["common_fp_ceilings"].clear(),
        "emptied common_fp_ceilings table",
    )
    _expect_invariant_failure(
        lambda b: b["common_denominator_stratifications"]["c1_nygc_50donors"]["compat_default"]["fitted_bg_support__1_single_support"].__setitem__(
            "abstain_lowpower",
            b["common_denominator_stratifications"]["c1_nygc_50donors"]["compat_default"]["fitted_bg_support__1_single_support"]["abstain_lowpower"] + 10,
        ),
        "added +10 LowPower abstentions to NYGC single-support subgroup",
    )
    _expect_invariant_failure(
        lambda b: b["direct_vs_reconstructed_parity"]["c1_full__compat_default"]["counts"].clear(),
        "cleared direct_vs_reconstructed_parity counts",
    )
    def _flip_all_gt_ft(b):
        pv = b["direct_vs_reconstructed_parity"]["c1_full__compat_default"]
        tot = pv["total_sample_cells"]
        pv["gt_concordance"] = 0.0
        pv["union_gt_concordance"] = 0.0
        pv["ft_concordance"] = 0.0
        pv["union_ft_concordance"] = 0.0
        pv["counts"]["gt_match"] = 0
        pv["counts"]["union_gt_match"] = 0
        pv["counts"]["gt_diff"] = tot
        pv["counts"]["union_gt_diff"] = tot
        pv["counts"]["ft_match"] = 0
        pv["counts"]["union_ft_match"] = 0
        pv["counts"]["ft_diff"] = tot
        pv["counts"]["union_ft_diff"] = tot
    _expect_invariant_failure(_flip_all_gt_ft, "flipped all GT/FT comparisons in c1_full__compat_default to disagreements")
    _expect_invariant_failure(
        lambda b: b["historical_v1_q0_sweep_q50_parity"]["c3a_Df_q13"].__setitem__("sweep_q50_emitted_records", 0),
        "historical SampleDf swept emitted-record count changed to zero",
    )

    committed_i201_json = HERE / "results/issue201_validation_summary.json"
    if committed_i201_json.exists():
        real_i201 = json.loads(committed_i201_json.read_text())
        _assert_all_invariants(real_i201)
        for mut_fn, mut_lbl in (
            (lambda b: b["matched_fp_operating_points"]["c3a_Ep_q25"].pop("common_fp_ceilings"), "real JSON deleted common_fp_ceilings"),
            (lambda b: b["common_denominator_stratifications"]["c1_nygc_50donors"]["compat_default"]["fitted_bg_support__1_single_support"].__setitem__(
                "abstain_lowpower",
                b["common_denominator_stratifications"]["c1_nygc_50donors"]["compat_default"]["fitted_bg_support__1_single_support"]["abstain_lowpower"] + 10,
            ), "real JSON NYGC single-support +10 LowPower"),
            (lambda b: b["direct_vs_reconstructed_parity"]["c1_full__compat_default"]["counts"].clear(), "real JSON cleared parity counts"),
            (_flip_all_gt_ft, "real JSON flipped all 370,650 GT/FT comparisons"),
            (lambda b: b["historical_v1_q0_sweep_q50_parity"]["c3a_Df_q13"].__setitem__("sweep_q50_emitted_records", 0), "real JSON SampleDf sweep emitted 382 -> 0"),
        ):
            bad_real = copy.deepcopy(real_i201)
            mut_fn(bad_real)
            try:
                _assert_all_invariants(bad_real)
                raise AssertionError(f"Expected committed summary mutation to fail: {mut_lbl}")
            except AssertionError as exc:
                if "Expected committed summary mutation to fail" in str(exc):
                    raise

    # 3. Reviewer 2.B.3 unit check: FT=NoDepth (DP=0) MUST be classified as NoDepth, NEVER LowPower!
    rec_nodepth = {
        "inv_ref": False, "filter": "PASS", "fit_status": "COMPAT", "info": {"FIT": "COMPAT"},
        "samples": {"S0": {"gt": "./.", "ft": "NoDepth", "dp": 0, "alt_dosage": None, "tested_pos": False, "status": "."}},
    }
    assert classify_truth_outcome_germline(rec_nodepth, None, "S0", 0, 1, dict(SOLVER_MODES)["compat_default"]) == "NoDepth"
    assert classify_truth_outcome_somatic(rec_nodepth, None, "S0", 0, None, dict(SOLVER_MODES)["compat_default"]) == "NoDepth"

    # 4. Reviewer 2.C unit check: cfDNA secondary stratification counts FPs on SampleBf (never on spike sample),
    # sets precision=None, and symmetric homopolymer FPs match primary evaluation across _assert_all_invariants.
    seqs_c = {"chr1": "A" * 60 + "CGTACGT" * 20}
    c3_samples = ["SEQC2_SampleEp_lowVAF", "SEQC2_SampleBf_0pct", "LIBIO_1", "LIBIO_2"]
    # Spike has a true call at pos 70 and an uncharacterized call inside KnownNegatives at pos 80; SampleBf has 1 FP at pos 90.
    def _mk_c3_cell(pos_flag, ao, dp=1000):
        return {
            "gt": "0/1" if pos_flag else "0/0", "ft": "PASS", "alt_dosage": 1 if pos_flag else 0,
            "tested_pos": pos_flag, "qval": 90.0 if pos_flag else 0.0, "q_lo": 90.0 if pos_flag else 0.0,
            "q_hi": 90.0 if pos_flag else 0.0, "dp": dp, "ro": dp - ao, "ao": ao, "af": ao / dp,
            "sor": 0.2, "qmin": 150.0, "status": ".", "sb": "500,500,0,0",
        }
    c3_rec_map = {
        ("chr1", 70, seqs_c["chr1"][69], "T"): {
            "raw_pos": 70, "raw_ref": seqs_c["chr1"][69], "raw_alt": "T", "qual": 90.0, "filter": "PASS",
            "info": {}, "warns": set(), "inv_ref": False, "fit_status": "COMPAT", "sig": 0.01, "err": 1e-4,
            "samples": {"SEQC2_SampleEp_lowVAF": _mk_c3_cell(True, 20), "SEQC2_SampleBf_0pct": _mk_c3_cell(False, 0), "LIBIO_1": _mk_c3_cell(False, 0), "LIBIO_2": _mk_c3_cell(False, 0)},
        },
        ("chr1", 80, seqs_c["chr1"][79], "T"): {
            "raw_pos": 80, "raw_ref": seqs_c["chr1"][79], "raw_alt": "T", "qual": 90.0, "filter": "PASS",
            "info": {}, "warns": set(), "inv_ref": False, "fit_status": "COMPAT", "sig": 0.01, "err": 1e-4,
            "samples": {"SEQC2_SampleEp_lowVAF": _mk_c3_cell(True, 25), "SEQC2_SampleBf_0pct": _mk_c3_cell(False, 0), "LIBIO_1": _mk_c3_cell(False, 0), "LIBIO_2": _mk_c3_cell(False, 0)},
        },
        ("chr1", 90, seqs_c["chr1"][89], "T"): {
            "raw_pos": 90, "raw_ref": seqs_c["chr1"][89], "raw_alt": "T", "qual": 90.0, "filter": "PASS",
            "info": {}, "warns": set(), "inv_ref": False, "fit_status": "COMPAT", "sig": 0.01, "err": 1e-4,
            "samples": {"SEQC2_SampleEp_lowVAF": _mk_c3_cell(False, 0), "SEQC2_SampleBf_0pct": _mk_c3_cell(True, 15), "LIBIO_1": _mk_c3_cell(True, 10), "LIBIO_2": _mk_c3_cell(False, 0)},
        },
    }
    c3_raw_map = {
        k: {
            "has_fit": True, "fit_status": "COMPAT", "sig": 0.01, "err": 1e-4, "alt_fits": [],
            "inv_ref": False, "is_snv": True, "warns": set(), "max_q": 90.0, "max_q_hi": 90.0,
            "cells": [{"dp": r["samples"][s]["dp"], "ro": r["samples"][s]["ro"], "ao": r["samples"][s]["ao"], "sb": (500, 500, 0, 0), "sor": 0.2, "qval": r["samples"][s]["qval"], "q_lo": r["samples"][s]["q_lo"], "q_hi": r["samples"][s]["q_hi"]} for s in c3_samples],
        }
        for k, r in c3_rec_map.items()
    }
    c3_kp_test = {("chr1", 70, seqs_c["chr1"][69], "T"): {"VAF": "0.10"}}
    c3_neg_bed = {"chr1": [(0, 120)]}
    prim_c3 = evaluate_cfdna_lbx(c3_rec_map, "SEQC2_SampleEp_lowVAF", "SEQC2_SampleBf_0pct", ["LIBIO_1", "LIBIO_2"], c3_kp_test, set(), c3_neg_bed, 120, 0.04, 0.05)
    st_c3, ab_c3, _ = _stratify_somatic_6way(
        {m: c3_rec_map for m, _ in SOLVER_MODES}, {m: c3_raw_map for m, _ in SOLVER_MODES},
        c3_samples, "SEQC2_SampleEp_lowVAF", None, c3_kp_test, c3_neg_bed, seqs_c,
        nominal_purity=0.04, min_dp=30, is_cfdna_truth=True,
        cfdna_neg_sample="SEQC2_SampleBf_0pct", cfdna_bg_samples=["LIBIO_1", "LIBIO_2"],
        cfdna_all_known_pos=c3_kp_test, cfdna_sampleb_germline=set(),
    )
    assert prim_c3["sample_bf_fp_count"] == 1
    assert st_c3["compat_default"]["ALL"]["sample_bf_fp"] == 1
    assert st_c3["compat_default"]["ALL"]["precision"] is None
    assert st_c3["compat_default"]["expected_vaf__2_0.25_0.5pct"]["sample_bf_fp"] is None
    assert st_c3["compat_default"]["ALL"]["bg_lowvaf_calls_per_donor"] == 0.5

    # 5. End-to-end native C++ binary tests covering:
    # - Direct `call` vs `union(q0_extra, q0_noextra) + annotate` parity (including 2.D extra-robust coverage-gate drop!),
    # - 2.A underpowered DP=1 sample at an INV_REF site (GT=./., FT=LowPower in native call AND QVAL sweep!),
    # - 2.B 12-sample exclusion + SINGLE_SUPPORT counterexample through native `needlestack annotate`.
    ns_bin = HERE.parents[1] / "build/needlestack"
    sam_bin = shutil.which("samtools")
    bgzip_bin = shutil.which("bgzip")
    if ns_bin.exists() and sam_bin and bgzip_bin:
        with tempfile.TemporaryDirectory(prefix="ns i201 test ") as folder:
            root = Path(folder)

            # 5a. Verify BOTH 12-sample counterexamples (2.B SINGLE_SUPPORT and 3.B FIT=SKIPPED) directly through native `needlestack annotate`!
            v12_in = root / "c12_in.vcf"
            s12_names = [f"D{i:02d}" for i in range(12)]
            c12_cells = ["0/0:100:100,0"] * 10 + ["0/1:10:5,5", "0/0:10:9,1"]
            c12_skip_cells = ["0/1:100:52,48"] + ["0/0:100:100,0"] * 9 + ["0/0:10:10,0"] * 2
            v12_in.write_text(
                "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=200>\n"
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
                '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
                f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(s12_names) + "\n"
                "chr1\t10\t.\tA\tG\t.\t.\t.\tGT:DP:AD\t" + "\t".join(c12_cells) + "\n"
                "chr1\t20\t.\tC\tT\t.\t.\t.\tGT:DP:AD\t" + "\t".join(c12_skip_cells) + "\n"
            )
            v12_out = root / "c12_ann.vcf"
            subprocess.run([str(ns_bin), "annotate", "-o", str(v12_out), str(v12_in)], check=True)
            _, r12_raw = parse_raw_annotated_vcf(v12_out, None, {"chr1": "A" * 19 + "C" + "A" * 180}, normalize_allele)
            site12 = r12_raw[("chr1", 10, "A", "G")]
            assert "EXTRA_ROBUST_GL" in site12["warns"] and "SINGLE_SUPPORT" in site12["warns"], site12["warns"]
            cov12_live = site_covariates_from_raw(site12, min_dp=30, extra_min=0.0, extra_enabled=True)
            assert cov12_live["prefit_eligible"] is True and cov12_live["actually_excluded"] is True
            assert cov12_live["fitted_bg_support_bin"] == "1_single_support", cov12_live

            site12_skip = r12_raw[("chr1", 20, "C", "T")]
            assert site12_skip["has_fit"] is False and site12_skip["fit_status"] == "SKIPPED", site12_skip
            cov12_skip_live = site_covariates_from_raw(site12_skip, min_dp=30, extra_min=0.0, extra_enabled=True)
            assert cov12_skip_live["prefit_eligible"] is False and cov12_skip_live["fitted_bg_support"] is None
            assert cov12_skip_live["fitted_bg_support_bin"] == "skipped_prefit_gate", cov12_skip_live

            # 5b. Synthetic 15-sample BAM fixture testing:
            # - Pos 11: somatic-like variant in S00 + unrelated carrier S05 (POSSIBLE_CONTAMINATION)
            # - Pos 21 (Reviewer 2.A): INV_REF variant where S00 has DP=1 (1 ALT read only!), S02 is 0/1 (30/60), S03..S14 are 1/1 (60/60) -> S00 MUST be GT=./., FT=LowPower!
            # - Pos 31: strand-biased artifact in S03
            # - Pos 41: 3-root profile site (`ERR1|SIG1/ERR2|SIG2`)
            # - Pos 55 (Reviewer 2.D): only 11 samples covered at DP=40 (4 samples DP=0), and 3 of those 11 carry AF=0.50 ->
            #   skipped by `--extra-robust` q0 (`11 - 3 = 8 < 10`), emitted by `--no-extra-robust` / `--legacy-model` (`11 >= 10`)!
            seq = "ACGTACGTAA" * 30
            ref_fa = root / "ref.fa"
            ref_fa.write_text(f">chr1\n{seq}\n")
            subprocess.run([sam_bin, "faidx", str(ref_fa)], check=True)
            bed = root / "t.bed"
            bed.write_text("chr1\t0\t120\n")

            bams = []
            for i in range(15):
                sm = f"S{i:02d}"
                sam_lines = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len(seq)}\n@RG\tID:r\tSM:{sm}\n"]
                dp = 14 if i == 1 else 60
                for j in range(dp):
                    # Segment 1: covers 1..50 (for i == 0, keep only 1 read covering Pos 21? Give S00 60 reads on 1..18, and only 1 read on 19..50!)
                    if i == 0 and j >= 1:
                        rd = list(seq[:18])
                        if j < 22:
                            rd[10] = "G"
                        flag = 16 if (j % 2 == 1) else 0
                        sam_lines.append(f"r_{i}_{j}\t{flag}\tchr1\t1\t60\t18M\t*\t0\t0\t{''.join(rd)}\t{'I'*18}\tRG:Z:r\n")
                        continue
                    rd = list(seq[:50])
                    if (i == 0 and j < 22) or (i == 5 and j < 25):
                        rd[10] = "G"
                    if i == 0 or (i >= 3 and not (i == 14 and j == 0)) or (i == 2 and j < 30):
                        rd[20] = "C"
                    if i == 3 and j < 18:
                        rd[30] = "T"
                        flag = 0
                    else:
                        flag = 16 if (j % 2 == 1) else 0
                    if (i == 0 and j < 1) or (2 <= i < 7 and j < 4) or (i == 8 and j < 22):
                        rd[40] = "G"
                    sam_lines.append(f"r_{i}_{j}\t{flag}\tchr1\t1\t60\t50M\t*\t0\t0\t{''.join(rd)}\t{'I'*50}\tRG:Z:r\n")

                # Segment 2: covers 51..90 in only 11 samples (i = 0..10 at DP=40; i = 11..14 have DP=0),
                # with 3 high-AF carriers (i in {2, 3, 4} at 20/40 = 50% 'T' at pos 55, idx 54, ref 'A') -> tests Finding 2.D!
                if i < 11:
                    for j in range(40):
                        rd2 = list(seq[50:90])
                        if i in (2, 3, 4) and j < 20:
                            rd2[4] = "T"
                        fl2 = 16 if (j % 2 == 1) else 0
                        sam_lines.append(f"r2_{i}_{j}\t{fl2}\tchr1\t51\t60\t40M\t*\t0\t0\t{''.join(rd2)}\t{'I'*40}\tRG:Z:r\n")

                bp = root / f"{sm}.bam"
                subprocess.run([sam_bin, "view", "-b", "-o", str(bp), "-"], input="".join(sam_lines).encode(), check=True)
                subprocess.run([sam_bin, "index", str(bp)], check=True)
                bams.append(str(bp))

            pairs = [("S00", "S01")]
            pairs_f = root / "pairs.tsv"
            pairs_f.write_text("TUMOR\tNORMAL\nS00\tS01\n")
            q0_extra_vcf = root / "q0_extra.vcf"
            q0_noextra_vcf = root / "q0_noextra.vcf"
            subprocess.run([
                str(ns_bin), "call", "-B", "--min-dp", "10", "--min-qval", "0",
                "--sb-snv", "1000", "--sb-indel", "1000", "--pairs", str(pairs_f),
                "-f", str(ref_fa), "-L", str(bed), "-o", str(q0_extra_vcf), *bams,
            ], check=True)
            subprocess.run([
                str(ns_bin), "call", "-B", "--no-extra-robust", "--min-dp", "10", "--min-qval", "0",
                "--sb-snv", "1000", "--sb-indel", "1000", "--pairs", str(pairs_f),
                "-f", str(ref_fa), "-L", str(bed), "-o", str(q0_noextra_vcf), *bams,
            ], check=True)
            cnt_gz = root / "cnt_union.vcf.gz"
            export_count_only_vcf(q0_extra_vcf, cnt_gz, extra_src_vcfs=[q0_noextra_vcf])

            seqs_map = {"chr1": seq}
            # Verify Pos 55 was omitted by q0_extra and present in q0_noextra!
            _, q0e_recs = parse_needlestack_vcf(q0_extra_vcf, seqs_map)
            _, q0n_recs = parse_needlestack_vcf(q0_noextra_vcf, seqs_map)
            assert ("chr1", 55, "A", "T") not in q0e_recs and ("chr1", 55, "A", "T") in q0n_recs

            for tag, call_flags, ann_flags, thr, sb_s, lgt, padj in [
                ("compat_q65", ["--solver", "compat"], ["--solver", "compat"], 65.0, 4.0, False, "none"),
                ("compat_noextra_q65", ["--solver", "compat", "--no-extra-robust"], ["--solver", "compat", "--no-extra-robust"], 65.0, 4.0, False, "none"),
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
                sm_list, raw_sites = parse_raw_annotated_vcf(ann_vcf, q0_extra_vcf, seqs_map, normalize_allele)
                r_recs = classify_raw_sites(
                    sm_list, raw_sites, threshold=thr, sb_snv=sb_s, sb_indel=10.0 if sb_s < 50 else 100.0,
                    legacy_gt=lgt, p_adjust=padj, pairs=pairs,
                )
                # Reviewer 2.A check: run unpaired single-sample sweep on S00 at INV_REF site Pos 21 (DP=1):
                # S00 MUST be GT=./., FT=LowPower (NOT GT=1/1, FT=PASS!) and match unpaired full classify_raw_sites!
                r_unpaired_full = classify_raw_sites(
                    sm_list, raw_sites, threshold=thr, sb_snv=sb_s, sb_indel=10.0 if sb_s < 50 else 100.0,
                    legacy_gt=lgt, p_adjust=padj,
                )
                r_unpaired_s00 = classify_raw_sites(
                    sm_list, raw_sites, threshold=thr, sb_snv=sb_s, sb_indel=10.0 if sb_s < 50 else 100.0,
                    legacy_gt=lgt, p_adjust=padj, only_samples={"S00"},
                )
                inv_key = ("chr1", 21, "A", "C")
                assert inv_key in r_unpaired_full and r_unpaired_full[inv_key]["inv_ref"] is True
                s00_inv = r_unpaired_s00[inv_key]["samples"]["S00"]
                assert s00_inv["dp"] == 1 and s00_inv["gt"] == "./." and s00_inv["ft"] == "LowPower", (tag, s00_inv)
                assert s00_inv == r_unpaired_full[inv_key]["samples"]["S00"]
                giab_synth = {inv_key: 2}
                ev_main = evaluate_giab_hg001(r_unpaired_full, giab_synth, {"chr1": [(0, 120)]}, 120, seqs_map, "S00", skip_bootstrap=True)["ALL"]
                ev_sw = evaluate_giab_hg001(r_unpaired_s00, giab_synth, {"chr1": [(0, 120)]}, 120, seqs_map, "S00", skip_bootstrap=True)["ALL"]
                assert ev_main["tp"] == 0 and ev_sw["tp"] == 0 and ev_main == ev_sw

                if tag == "profile_q65":
                    assert any(rs["alt_fits"] for rs in raw_sites.values()), "expected MULTIPLE_FITS OTHER_FITS in profile self-test"
                    kp = {("chr1", 11, "A", "G"): {"VAF": "0.5"}}
                    neg_bed = {"chr1": [(0, 120)]}
                    for qt in (20.0, 65.0):
                        rq_full = classify_raw_sites(sm_list, raw_sites, threshold=qt, sb_snv=4.0, sb_indel=10.0)
                        ev_full = evaluate_cfdna_lbx(rq_full, "S00", "S01", sm_list[2:], kp, set(), neg_bed, 120, 1.0, 1.0)
                        ev_fast = _fast_cfdna_sweep_point(sm_list, raw_sites, qt, 4.0, 10.0, "S00", "S01", sm_list[2:], kp, set(), neg_bed, 120)
                        assert (ev_fast["tp"], ev_fast["fp"], ev_fast["bg_lowvaf_calls_per_donor"]) == (
                            ev_full["tp"], ev_full["sample_bf_fp_count"], ev_full["bg_lowvaf_calls_per_donor"]
                        ), (ev_fast, ev_full)

                # Reviewer 2.D check: union count VCF achieves ZERO record-presence differences across all 4 modes!
                parity = verify_reconstruction_parity(d_recs, r_recs)
                assert parity["record_presence_diff"] == 0, (tag, parity)
                assert parity["pos_decision_concordance"] == 1.0 and parity["union_pos_decision_concordance"] == 1.0, (tag, parity)
                assert parity["gt_concordance"] == 1.0 and parity["union_gt_concordance"] == 1.0, (tag, parity)
                assert parity["ft_concordance"] == 1.0 and parity["union_ft_concordance"] == 1.0, (tag, parity)
                assert parity["status_concordance"] == 1.0 and parity["union_status_concordance"] == 1.0, (tag, parity)
    print("issue201.py self-test OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        self_test()


if __name__ == "__main__":
    main()
