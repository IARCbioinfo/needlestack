#!/usr/bin/env python3
"""Generate vector SVG (and optional rsvg-convert/Inkscape PNG) validation figures from validation_summary.json."""

import argparse
import json
import shutil
import subprocess
from html import escape
from pathlib import Path


def svg_header(w, h, title):
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="Helvetica, Arial, sans-serif">',
        f"<title>{escape(title)}</title>",
        f'<rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff"/>',
    ]


def save_svg_and_png(lines, out_svg: Path):
    lines.append("</svg>\n")
    out_svg.write_text("\n".join(lines))
    out_png = out_svg.with_suffix(".png")
    if shutil.which("rsvg-convert"):
        subprocess.run(
            ["rsvg-convert", "-d", "180", "-p", "180", "-o", str(out_png), str(out_svg)],
            check=False,
            capture_output=True,
        )
    elif shutil.which("inkscape"):
        subprocess.run(
            ["inkscape", str(out_svg), "--export-type=png", "--export-dpi=180", f"--export-filename={out_png}"],
            check=False,
            capture_output=True,
        )


def fig1_germline(data: dict, out_dir: Path):
    c1 = data.get("cohort1", {})
    arms = [
        ("c1_full_v1_default", "v1.1 default", "#7f8c8d"),
        ("c1_full_v1_matched", "v1.1 matched BED", "#34495e"),
        ("c1_full_v2_legacy", "v2 legacy", "#5dade2"),
        ("c1_full_v2_compat", "v2 compat (default)", "#1f77b4"),
        ("c1_full_v2_compat_extra", "v2 compat + extra-rob", "#2ca02c"),
        ("c1_full_v2_profile", "v2 profile", "#d62728"),
        ("c1_full_v2_profile_extra", "v2 profile + extra-rob", "#ff7f0e"),
    ]
    present = [(a, lbl, col) for a, lbl, col in arms if a in c1]
    if not present:
        return

    w, h = 1220, 560
    svg = svg_header(w, h, "Cohort 1 Germline SNV and Indel Validation")
    svg.append('<text x="30" y="34" font-size="17.5" font-weight="bold" fill="#111827">Cohort 1 (N = 50 1000G Exomes, 4.31 Mb): Germline SNV, Difficult Indel, and Prevalence-Stratified Accuracy</text>')

    px, py, pw, ph = 55, 75, 520, 410
    svg.append('<text x="55" y="62" font-size="13.5" font-weight="bold" fill="#1f2937">A. Unstratified GIAB HG001 Recall Across All 3,804 Exome Sites (95% CI)</text>')
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#cbd5e1"/>')
    x_max = 0.40
    for pct in [0.0, 0.1, 0.2, 0.3, 0.4]:
        x = px + 160 + (pct / x_max) * (pw - 190)
        svg.append(f'<line x1="{x:.1f}" y1="{py}" x2="{x:.1f}" y2="{py+ph}" stroke="#e2e8f0" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{x:.1f}" y="{py+ph+18}" font-size="11" text-anchor="middle" fill="#475569">{int(round(pct*100))}%</text>')
    svg.append(f'<text x="{px+160+(pw-190)/2:.1f}" y="{py+ph+38}" font-size="11.2" text-anchor="middle" fill="#1e293b">Unstratified Recall Across 3,555 SNVs and 249 Difficult Indels (Includes Common Polymorphisms)</text>')

    row_h = (ph - 22) / max(1, len(present))
    for i, (arm, lbl, col) in enumerate(present):
        yc = py + 22 + (i + 0.5) * row_h
        g = c1[arm]["giab_hg001"]
        fp_mb = g["ALL"]["fp_per_mb"]
        svg.append(f'<text x="{px+150}" y="{yc-3:.1f}" font-size="11.5" font-weight="bold" text-anchor="end" fill="#0f172a">{escape(lbl)}</text>')
        svg.append(f'<text x="{px+150}" y="{yc+11:.1f}" font-size="10" text-anchor="end" fill="#64748b">FP/Mb: {fp_mb:.2f}</text>')
        for off, vt, marker_col in [(-8, "SNV", col), (8, "INDEL", "#0f172a")]:
            r = max(0.0, min(x_max, g[vt]["recall"]))
            lo, hi = [max(0.0, min(x_max, v)) for v in g[vt]["recall_wilson_95"]]
            xr = px + 160 + (r / x_max) * (pw - 190)
            xlo = px + 160 + (lo / x_max) * (pw - 190)
            xhi = px + 160 + (hi / x_max) * (pw - 190)
            svg.append(f'<line x1="{xlo:.1f}" y1="{yc+off:.1f}" x2="{xhi:.1f}" y2="{yc+off:.1f}" stroke="{marker_col}" stroke-width="2"/>')
            if vt == "SNV":
                svg.append(f'<circle cx="{xr:.1f}" cy="{yc+off:.1f}" r="4.5" fill="{col}"/>')
            else:
                svg.append(f'<rect x="{xr-4:.1f}" y="{yc+off-4:.1f}" width="8" height="8" fill="#ffffff" stroke="{col}" stroke-width="2.2"/>')
    svg.append(f'<circle cx="{px+175}" cy="{py+14}" r="4.5" fill="#1f77b4"/><text x="{px+185}" y="{py+18}" font-size="11" fill="#1e293b">SNVs (n = 3,555)</text>')
    svg.append(f'<rect x="{px+300}" y="{py+10}" width="8" height="8" fill="#ffffff" stroke="#1f77b4" stroke-width="2.2"/><text x="{px+314}" y="{py+18}" font-size="11" fill="#1e293b">Difficult Indels (n = 249)</text>')

    bx, by, bw, bh = 615, 75, 575, 410
    svg.append('<text x="615" y="62" font-size="13.5" font-weight="bold" fill="#1f2937">B. NYGC 30x Truth (50 Donors): Carrier Recall by Cohort Allele Prevalence</text>')
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    ac_bins = [
        ("ac_singleton_1", "Singleton (1)"),
        ("ac_low_rec_2_8pct", "Low-rec (4-8%)"),
        ("ac_poly_10_48pct", "Poly (10-48%)"),
        ("ac_major_ge50pct", ">=50% ALT"),
        ("inv_ref_minor_allele", "INV_REF minor"),
    ]
    sel_arms = [
        ("c1_full_v1_matched", "v1.1 matched", "#64748b"),
        ("c1_full_v2_compat", "v2 compat", "#1f77b4"),
        ("c1_full_v2_compat_extra", "v2 compat + extra-rob", "#2ca02c"),
        ("c1_full_v2_profile", "v2 profile", "#d62728"),
    ]
    sel_arms = [s for s in sel_arms if s[0] in c1]
    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = by + bh - 35 - yv * (bh - 68)
        svg.append(f'<line x1="{bx+45}" y1="{yy:.1f}" x2="{bx+bw-15}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{bx+38}" y="{yy+4:.1f}" font-size="11" text-anchor="end" fill="#475569">{int(yv*100)}%</text>')

    gw = (bw - 65) / len(ac_bins)
    bar_w = min(19, (gw - 20) / max(1, len(sel_arms)))
    for gi, (akey, albl) in enumerate(ac_bins):
        gx = bx + 52 + gi * gw
        svg.append(f'<text x="{gx + (len(sel_arms)*(bar_w+2.5))/2 - 1:.1f}" y="{by+bh-12}" font-size="10.4" text-anchor="middle" fill="#0f172a">{escape(albl)}</text>')
        for si, (arm, slbl, scol) in enumerate(sel_arms):
            ny = c1[arm]["nygc_50donors"].get(akey, {})
            if akey == "inv_ref_minor_allele":
                tc = ny.get("true_ref_carriers", 0)
                val = (ny.get("detected_ref_carriers", 0) / tc) if tc > 0 else 0.0
            else:
                val = ny.get("carrier_recall", 0.0)
            bar_h = val * (bh - 68)
            xx = gx + si * (bar_w + 2.5)
            yy = by + bh - 35 - bar_h
            svg.append(f'<rect x="{xx:.1f}" y="{yy:.1f}" width="{bar_w:.1f}" height="{bar_h:.1f}" fill="{scol}" opacity="0.9"/>')
    for si, (_, slbl, scol) in enumerate(sel_arms):
        lx = bx + 50 + si * 130
        svg.append(f'<rect x="{lx}" y="{by+10}" width="11" height="11" fill="{scol}"/>')
        svg.append(f'<text x="{lx+15}" y="{by+20}" font-size="10.5" fill="#1e293b">{escape(slbl)}</text>')

    save_svg_and_png(svg, out_dir / "fig1_germline_stratified.svg")


def fig2_somatic_dilution(data: dict, out_dir: Path):
    c2b = data.get("cohort2b", {})
    c2a = data.get("cohort2a", {})
    if not c2b:
        return
    w, h = 1220, 520
    svg = svg_header(w, h, "Somatic Calling and Purity Dilution Validation")
    svg.append('<text x="30" y="34" font-size="17.5" font-weight="bold" fill="#111827">Cohort 2 (SEQC2 HCC1395/HCC1395BL + 28 Independent Controls): Somatic Purity Dilutions and Paired Modes</text>')

    px, py, pw, ph = 55, 75, 500, 385
    svg.append('<text x="55" y="62" font-size="13.5" font-weight="bold" fill="#1f2937">A. 200x WGS Somatic Recall vs Tumour Purity (5% to 100%)</text>')
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#cbd5e1"/>')
    purities = [("5pct", 5), ("10pct", 10), ("20pct", 20), ("50pct", 50), ("100pct", 100)]
    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = py + ph - 40 - yv * (ph - 70)
        svg.append(f'<line x1="{px+45}" y1="{yy:.1f}" x2="{px+pw-20}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{px+38}" y="{yy+4:.1f}" font-size="11" text-anchor="end" fill="#475569">{int(yv*100)}%</text>')

    xs = {ptag: px + 65 + i * ((pw - 105) / 4) for i, (ptag, _) in enumerate(purities)}
    for ptag, pnum in purities:
        svg.append(f'<text x="{xs[ptag]:.1f}" y="{py+ph-16}" font-size="11.5" text-anchor="middle" fill="#0f172a">{pnum}% purity</text>')

    series = [
        ("v1_default", "v1.1 default", "#94a3b8", "4,3"),
        ("v1_matched", "v1.1 matched", "#334155", "none"),
        ("v2_compat", "v2 compat (default)", "#1f77b4", "none"),
        ("v2_profile", "v2 profile", "#d62728", "none"),
    ]
    for slv, lbl, col, dash in series:
        pts = []
        for ptag, _ in purities:
            arm = f"c2b_{ptag}_{slv}"
            if arm in c2b:
                r = c2b[arm]["ALL"]["recall"]
                yy = py + ph - 40 - r * (ph - 70)
                pts.append((xs[ptag], yy))
        if len(pts) >= 2:
            d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
            dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
            svg.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.4"{dash_attr}/>')
            for x, y in pts:
                svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{col}"/>')
    for i, (_, lbl, col, _) in enumerate(series):
        lx = px + 55 + (i % 2) * 205
        ly = py + 16 + (i // 2) * 18
        svg.append(f'<circle cx="{lx}" cy="{ly-4}" r="4" fill="{col}"/><text x="{lx+10}" y="{ly}" font-size="11" fill="#1e293b">{escape(lbl)}</text>')

    bx, by, bw, bh = 585, 75, 605, 385
    svg.append('<text x="585" y="62" font-size="13.5" font-weight="bold" fill="#1f2937">B. WES Paired Tumour-Normal Stress Tests (Recall and Germline Leakage)</text>')
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    rows_2a = [
        ("c2a_std_v1_default", "Standard pair: v1.1 default"),
        ("c2a_std_v1_matched", "Standard pair: v1.1 matched"),
        ("c2a_std_v2_compat", "Standard pair: v2 compat"),
        ("c2a_std_v2_profile", "Standard pair: v2 profile"),
        ("c2a_shared_v1_matched", "Shared normal (#197): v1.1"),
        ("c2a_shared_v2_compat", "Shared normal (#197): v2 compat"),
        ("c2a_lownorm_v1_matched", "15x low-depth normal: v1.1"),
        ("c2a_lownorm_v2_compat", "15x low-depth normal: v2 compat"),
    ]
    rows_2a = [r for r in rows_2a if r[0] in c2a and isinstance(c2a[r[0]], dict) and "ALL" in c2a[r[0]]]
    rh = (bh - 35) / max(1, len(rows_2a))
    for i, (arm, lbl) in enumerate(rows_2a):
        yc = by + 22 + (i + 0.5) * rh
        ev = c2a[arm]
        rec = ev["ALL"]["recall"]
        fp = ev["ALL"]["fp_somatic"]
        gl_leak = ev["ALL"]["germline_leaked_as_somatic"]
        flips = ev.get("audit_#197_lowdp_neg_tumor_called_00", 0)
        bar_len = max(2.0, rec * 165)
        col = "#1f77b4" if "v2_compat" in arm else ("#d62728" if "v2_profile" in arm else "#64748b")
        svg.append(f'<text x="{bx+185}" y="{yc+4:.1f}" font-size="11" text-anchor="end" fill="#0f172a">{escape(lbl)}</text>')
        svg.append(f'<rect x="{bx+193}" y="{yc-7:.1f}" width="{bar_len:.1f}" height="14" fill="{col}"/>')
        svg.append(f'<text x="{bx+198+bar_len:.1f}" y="{yc+4:.1f}" font-size="10.2" fill="#1e293b">{rec*100:.1f}% (FP={fp}, GL-leak={gl_leak}, #197-flips={flips})</text>')

    save_svg_and_png(svg, out_dir / "fig2_somatic_and_dilutions.svg")


def fig3_cfdna_and_warnings(data: dict, out_dir: Path):
    c3 = data.get("cohort3", {})
    warns = data.get("warnings", {})
    if not c3:
        return
    w, h = 1220, 520
    svg = svg_header(w, h, "Ultra-Deep cfDNA Liquid Biopsy and Diagnostic Warning Validation")
    svg.append('<text x="30" y="34" font-size="17.5" font-weight="bold" fill="#111827">Cohort 3 (PRJEB45628 + SEQC2 PRJNA677999 Roche AVENIO cfDNA) and Warning Diagnostics</text>')

    px, py, pw, ph = 55, 75, 550, 385
    svg.append('<text x="55" y="62" font-size="13.5" font-weight="bold" fill="#1f2937">A. SEQC2 ctDNA Recall Across Low-VAF Strata (Sample Ep &amp; Sample Df)</text>')
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#cbd5e1"/>')
    arms_c3 = [
        ("c3a_Ep_v1_matched", "Ep (0.1-0.5% VAF) v1.1", "#94a3b8"),
        ("c3a_Ep_v2_compat", "Ep (0.1-0.5% VAF) v2 compat", "#38bdf8"),
        ("c3a_Ep_v2_compat_extra", "Ep (0.1-0.5% VAF) v2 + extra-rob", "#22c55e"),
        ("c3a_Df_v1_matched", "Df (0.4-2.5% VAF) v1.1 mixed @SQ", "#ef4444"),
        ("c3a_Df_rehdr_v1_matched", "Df (0.4-2.5% VAF) v1.1 harm. @SQ", "#475569"),
        ("c3a_Df_v2_compat", "Df (0.4-2.5% VAF) v2 compat", "#1f77b4"),
        ("c3a_Df_v2_compat_extra", "Df (0.4-2.5% VAF) v2 + extra-rob", "#15803d"),
        ("c3a_Df_v2_profile", "Df (0.4-2.5% VAF) v2 profile", "#d62728"),
    ]
    arms_c3 = [a for a in arms_c3 if a[0] in c3 and "recall" in c3[a[0]]]
    rh = (ph - 35) / max(1, len(arms_c3))
    for i, (arm, lbl, col) in enumerate(arms_c3):
        yc = py + 22 + (i + 0.5) * rh
        ev = c3[arm]
        rec = ev["recall"]
        bf_fp = ev["sample_bf_fp_count"]
        bl = max(2.0, rec * 175)
        svg.append(f'<text x="{px+192}" y="{yc+4:.1f}" font-size="10.8" text-anchor="end" fill="#0f172a">{escape(lbl)}</text>')
        svg.append(f'<rect x="{px+200}" y="{yc-8:.1f}" width="{bl:.1f}" height="16" fill="{col}"/>')
        svg.append(f'<text x="{px+205+bl:.1f}" y="{yc+4:.1f}" font-size="10.2" fill="#1e293b">{rec*100:.1f}% ({ev["tp"]}/{ev["truth_somatic_non_bf"]}), Bf FP={bf_fp}</text>')

    bx, by, bw, bh = 635, 75, 555, 385
    svg.append('<text x="635" y="62" font-size="13.5" font-weight="bold" fill="#1f2937">B. Empirical Precision of Positive Calls by Fit Diagnostic Flag</text>')
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    agg = {}
    for k_coh, wdict in warns.items():
        if "compat" in k_coh:
            for fl in ["CLEAN_NO_WARN", "DISPERSION_RESIDUAL", "SIG_FLOOR_0.001", "DISP_RES_AND_SIG_FLOOR", "SINGLE_SUPPORT", "ZERO_BACKGROUND"]:
                d = wdict.get(fl, {})
                agg.setdefault(fl, [0, 0])
                agg[fl][0] += d.get("tp", 0)
                agg[fl][1] += d.get("fp", 0)
        elif "profile" in k_coh:
            for fl in ["FLAT_PROFILE", "MULTIPLE_FITS", "ModelConflict_withheld"]:
                d = wdict.get(fl, {})
                agg.setdefault(fl, [0, 0])
                agg[fl][0] += d.get("tp", 0)
                agg[fl][1] += d.get("fp", 0)
    fl_order = [
        ("CLEAN_NO_WARN", "No fit warning (clean)"),
        ("SINGLE_SUPPORT", "SINGLE_SUPPORT"),
        ("DISPERSION_RESIDUAL", "DISPERSION_RESIDUAL"),
        ("SIG_FLOOR_0.001", "SIG = 0.001 floor"),
        ("DISP_RES_AND_SIG_FLOOR", "DISP_RES + SIG=0.001"),
        ("ZERO_BACKGROUND", "ZERO_BACKGROUND"),
        ("FLAT_PROFILE", "FLAT_PROFILE (profile)"),
        ("MULTIPLE_FITS", "MULTIPLE_FITS (profile)"),
        ("ModelConflict_withheld", "ModelConflict (withheld)"),
    ]
    rh2 = (bh - 35) / len(fl_order)
    for i, (fl, lbl) in enumerate(fl_order):
        yc = by + 20 + (i + 0.5) * rh2
        tp_c, fp_c = agg.get(fl, [0, 0])
        tot_c = tp_c + fp_c
        prec = (tp_c / tot_c) if tot_c > 0 else 0.0
        bl = max(2.0, prec * 185)
        col = "#16a34a" if prec >= 0.85 else ("#eab308" if prec >= 0.5 else "#dc2626")
        if fl == "ModelConflict_withheld":
            col = "#7c3aed"
        svg.append(f'<text x="{bx+175}" y="{yc+4:.1f}" font-size="10.8" text-anchor="end" fill="#0f172a">{escape(lbl)}</text>')
        if tot_c > 0:
            svg.append(f'<rect x="{bx+183}" y="{yc-7:.1f}" width="{bl:.1f}" height="14" fill="{col}"/>')
            svg.append(f'<text x="{bx+188+bl:.1f}" y="{yc+4:.1f}" font-size="10.2" fill="#1e293b">{prec*100:.1f}% true ({tp_c} TP / {fp_c} FP)</text>')
        else:
            svg.append(f'<text x="{bx+188}" y="{yc+4:.1f}" font-size="10.2" fill="#64748b">0 occurrences</text>')

    save_svg_and_png(svg, out_dir / "fig3_cfdna_ultradeep_and_warnings.svg")


def fig4_runtime_and_memory(data: dict, out_dir: Path):
    rt = data.get("runtime_and_memory", {})
    ep_v2_key = "c3a_Ep_v2_compat_t32" if "c3a_Ep_v2_compat_t32" in rt else "c3a_Ep_v2_compat"
    pairs = [
        ("Cohort 1 Full Exome (50x 4.31Mb)", "c1_full_v1_matched", "c1_full_v2_compat"),
        ("Cohort 1 Core Exome (50x 2k exons)", "c1_core_v1_matched", "c1_core_v2_compat"),
        ("Cohort 2A WES Paired (30 samples)", "c2a_std_v1_matched", "c2a_std_v2_compat"),
        ("Cohort 2B 200x WGS (30x 3.23Mb)", "c2b_100pct_v1_matched", "c2b_100pct_v2_compat"),
        ("Cohort 3A cfDNA Ep (~8,000x)", "c3a_Ep_v1_matched", ep_v2_key),
        ("Cohort 3A cfDNA Df (harm. @SQ)", "c3a_Df_rehdr_v1_matched", "c3a_Df_rehdr_v2_compat"),
        ("Cohort 3B cfDNA Raw (>50,000x)", "c3b_raw_v1_matched", "c3b_raw_v2_compat_d0"),
    ]
    pairs = [p for p in pairs if p[1] in rt and p[2] in rt]
    if not pairs:
        return
    w, h = 1220, 470
    svg = svg_header(w, h, "Runtime and Peak Memory Comparison v1.1 vs v2.0")
    svg.append('<text x="30" y="34" font-size="17.5" font-weight="bold" fill="#111827">Computational Performance Across Real Biological Cohorts (32 Threads: Historical v1.1 vs Native v2.0)</text>')

    px, py, pw, ph = 55, 68, 1130, 365
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#cbd5e1"/>')
    max_t = max(max(rt[a]["wall_sec"], rt[b]["wall_sec"]) for _, a, b in pairs)
    rh = (ph - 34) / len(pairs)
    for i, (lbl, k1, k2) in enumerate(pairs):
        yc = py + 16 + (i + 0.5) * rh
        t1 = rt[k1]["wall_sec"]
        t2 = rt[k2]["wall_sec"]
        m1 = (rt[k1].get("max_rss_kb") or 0) / 1024
        m2 = (rt[k2].get("max_rss_kb") or 0) / 1024
        sp = t1 / max(0.01, t2)
        b1 = (t1 / max_t) * 355
        b2 = max(3.0, (t2 / max_t) * 355
        )
        svg.append(f'<text x="{px+238}" y="{yc+4:.1f}" font-size="11.2" font-weight="bold" text-anchor="end" fill="#0f172a">{escape(lbl)}</text>')
        svg.append(f'<rect x="{px+248}" y="{yc-11:.1f}" width="{b1:.1f}" height="10" fill="#94a3b8"/>')
        svg.append(f'<rect x="{px+248}" y="{yc+1:.1f}" width="{b2:.1f}" height="10" fill="#1f77b4"/>')
        svg.append(
            f'<text x="{px+256+max(b1,b2):.1f}" y="{yc+4:.1f}" font-size="10.6" fill="#0f172a">'
            f'v1.1: {t1:.1f}s ({m1:.0f} MB/proc) | v2: {t2:.1f}s ({m2:.0f} MB) -> {sp:.2f}x speedup</text>'
        )
    svg.append(f'<rect x="{px+248}" y="{py+ph-20}" width="12" height="10" fill="#94a3b8"/><text x="{px+265}" y="{py+ph-11}" font-size="11" fill="#1e293b">Historical v1.1 (Nextflow DSL1 + samtools + converter + R, 32 splits)</text>')
    svg.append(f'<rect x="{px+675}" y="{py+ph-20}" width="12" height="10" fill="#1f77b4"/><text x="{px+692}" y="{py+ph-11}" font-size="11" fill="#1e293b">Native v2.0 (--solver compat, single process, 32 threads)</text>')

    save_svg_and_png(svg, out_dir / "fig4_runtime_and_memory.svg")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--summary", type=Path, required=True, help="Path to validation_summary.json")
    ap.add_argument("--out-dir", type=Path, required=True, help="Output directory for SVG figures")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    data = json.loads(args.summary.read_text())
    fig1_germline(data, args.out_dir)
    fig2_somatic_dilution(data, args.out_dir)
    fig3_cfdna_and_warnings(data, args.out_dir)
    fig4_runtime_and_memory(data, args.out_dir)
    print(f"Generated validation SVG figures in {args.out_dir}")


if __name__ == "__main__":
    main()
