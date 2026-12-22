#!/usr/bin/env python3
"""Verify quantitative benchmark claims, usage thresholds and shell examples in a full checkout."""

from pathlib import Path
import re
import subprocess as sp


def main() -> None:
    repo = Path(__file__).resolve().parent.parent
    readme_md = (repo / "README.md").read_text(encoding="utf-8")
    usage_md = (repo / "USAGE.md").read_text(encoding="utf-8")
    bench_md = (repo / "benchmarks" / "README.md").read_text(encoding="utf-8")
    changelog_md = (repo / "CHANGELOG.md").read_text(encoding="utf-8")

    # 1. SEQC2 Roche AVENIO cfDNA row: verify comparator-bound counts and percentages
    seqc2_lines = [
        line for line in bench_md.splitlines()
        if line.startswith("| SEQC2 Roche AVENIO cfDNA capture (")
    ]
    assert len(seqc2_lines) == 1, "expected exactly one SEQC2 Roche AVENIO cfDNA benchmark row"
    seqc2 = seqc2_lines[0]
    assert "`94,801` panel positions, `284,403` SNV hypotheses" in seqc2
    for num, den, label in (
        (7, 212, "for `compat` (`htslib`)"),
        (16, 212, "for `compat` (`discard-discordant`)"),
        (13, 212, "for `pg-lodo-m2` (`discard-discordant`)"),
        (33, 212, "for adaptive `pg-lodo` (`discard-discordant`, matching the unbinned exact Gamma MLE oracle at `33/212`)"),
    ):
        pct = f"{100.0 * num / den:.1f}%"
        expected = f"`{num}/{den}` (`{pct}`) {label}"
        assert expected in seqc2, f"missing comparator-bound SEQC2 <0.5% claim: {expected}"

    assert (
        "Below `0.25%` VAF, detections were "
        "`2/152` (`1.3%`), `2/152` (`1.3%`), `4/152` (`2.6%`) and `7/152` (`4.6%`)"
    ) in seqc2
    assert (
        "across all SNV VAFs they were "
        "`60/284` (`21.1%`), `73/284` (`25.7%`), `74/284` (`26.1%`) and `98/284` (`34.5%`)"
    ) in seqc2
    assert "`1,221` PG SNVs and `52` `compat` indels" in seqc2
    assert "candidate binary's `--model compat` output across all `86` samples" in seqc2

    # 2. SiMSen-Seq UMI consensus row: verify comparator-bound PG vs UMIErrorCorrect claims
    simsen_lines = [
        line for line in bench_md.splitlines()
        if line.startswith("| SiMSen-Seq UMI consensus amplicon dilution series (")
    ]
    assert len(simsen_lines) == 1, "expected exactly one SiMSen-Seq benchmark row"
    simsen = simsen_lines[0]
    assert "`0.01%`, `0.025%` and `0.10%` expected VAF" in simsen
    assert "`252/372` physically eligible at `AO >= 2, DP >= 30`" in simsen
    assert (
        "Both `pg-lodo` (automatically hard-gated to `s = 1` below 10 background units) and "
        "`pg-lodo-m2` detected `165/372` all-31 trials (`65.5%` of `252` physically eligible trials; "
        "`158/348` on clean-29 excluding `IDH1-R132C` and `IDH2-R172K`) at `<= 4` wild-type "
        "negative-control calls (`AF < 5%`)"
    ) in simsen
    assert "`3,168` replayed sample-allele entries" in simsen
    assert "`0/48` prior-only high-AF calls" in simsen
    assert "`3,048` insufficient-background 3-donor sample-allele cells" in simsen
    assert (
        "`UMIErrorCorrect v0.30.1` emitted `158` total VCF records (all `PASS`), recovering "
        "`40/372` truth trials at `8` wild-type false positives (`AF < 5%`"
    ) in simsen

    # 3. Whole-panel scaling row and banned stale claims across docs
    scale_lines = [
        line for line in bench_md.splitlines()
        if line.startswith("| Whole-panel scaling and determinism (")
    ]
    assert len(scale_lines) == 1, "expected exactly one whole-panel scaling row"
    assert "`284,403` SNV hypotheses across `94,801` positions by `84` cfDNA samples" in scale_lines[0]
    assert "`14` chromosome blocks by `77` exclusion folds" in scale_lines[0]

    for doc_name, text in (
        ("README.md", readme_md),
        ("USAGE.md", usage_md),
        ("benchmarks/README.md", bench_md),
        ("CHANGELOG.md", changelog_md),
    ):
        for banned_tok in ("98/212", "40/212", "50/156", "15` genomic blocks", "15` chromosome blocks",
                           "0.025%` to `2.5%"):
            assert banned_tok not in text, f"stale claim {banned_tok!r} in {doc_name}"

    # 4. Usage sample-count and zero-count heuristic activation rules matching src/model.cpp and src/annotate.cpp
    assert "at least 10 retained samples with depth strictly above `--min-dp`" in usage_md
    assert "more than ten samples remain" in usage_md
    assert "more than 10 samples above the limit" not in usage_md
    assert "`20` for clean cells and SNV alleles; `15` for cohort-wide all-clean positions" in usage_md
    assert "below 20 at extreme sequencing depth" not in usage_md

    # 5. Shell syntax validity of all fenced sh/bash blocks
    for rel in ("README.md", "USAGE.md", "benchmarks/README.md", "RELEASING.md"):
        txt = (repo / rel).read_text(encoding="utf-8")
        blocks = re.findall(r"^[ \t]*```(?:bash|sh)\n(.*?)^[ \t]*```", txt, flags=re.S | re.M)
        for blk in blocks:
            sp.run(["bash", "-n"], input=blk, text=True, check=True)


if __name__ == "__main__":
    main()
