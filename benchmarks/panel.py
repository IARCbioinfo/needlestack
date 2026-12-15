"""Cross-check TP53 calls against the public 30x panel. Print aggregates only."""

import argparse
import hashlib
import re
import subprocess
import tempfile
from collections import Counter
from pathlib import Path
from statistics import median

from compare import ROOT, vcf

# Both 7,148-base intervals have this SHA-256 after uppercasing and joining lines.
DIGEST = "f0b453e5c35b7feb57ab615e370f5b686f82c8b29b7d3384595e2b9aec0e35af"
OFFSET = 7669497 - 7572815


def check_sequence(path, interval):
    fasta = subprocess.check_output(["samtools", "faidx", path, interval])
    seq = b"".join(fasta.splitlines()[1:]).upper()
    if hashlib.sha256(seq).hexdigest() != DIGEST:
        raise ValueError(f"Unexpected reference at {interval}")


def dosage(gt, allele):
    alleles = re.split("[/|]", gt)
    if len(alleles) != 2 or not all(a.isdecimal() for a in alleles):
        raise ValueError("Expected complete diploid genotypes in the reference panel")
    return alleles.count(str(allele))


def load_panel(path, samples):
    panel = {}
    records = 0
    columns = []
    with path.open() as stream:
        for line in stream:
            if line.startswith("##"):
                continue
            fields = line.rstrip().split("\t")
            if fields[0] == "#CHROM":
                names = fields[9:]
                if columns or len(names) != 3202 or len(set(names)) != len(names):
                    raise ValueError("Expected the 3,202-sample phased call set")
                columns = [9 + names.index(name) for name in samples]
                continue
            pos = int(fields[1]) - OFFSET
            if fields[0] != "chr17" or not 7572815 <= pos <= 7579962:
                continue
            if not columns or fields[6] not in (".", "PASS") or len(fields) != 9 + 3202:
                raise ValueError("Incomplete header or unexpected panel record")
            records += 1
            gt = fields[8].split(":").index("GT")
            for j, alt in enumerate(fields[4].split(","), start=1):
                key = ("17", str(pos), fields[3], alt)
                if key in panel:
                    raise ValueError(f"Duplicate allele at {key}")
                panel[key] = [dosage(fields[c].split(":")[gt], j) for c in columns]
    if records != 163:
        raise ValueError(f"Expected 163 records in the April 2022 panel window, got {records}")
    return panel


def panel_sites(panel, samples, cmd, bams, tmp):
    """Choose comparison sites by panel carrier counts and depth, before scoring."""
    snvs = {
        key: value
        for key, value in panel.items()
        if len(key[2]) == len(key[3]) == 1 and key[3] in "ACGT"
    }
    positions = sorted({int(key[1]) for key in snvs})
    bed = tmp / "panel.bed"
    bed.write_text("".join(f"17\t{i - 1}\t{i}\n" for i in positions))
    path = tmp / "depth.vcf"
    subprocess.run([*cmd, "-L", bed, "--all-snvs", "--no-indels", "-o", path, *bams], check=True)
    names, rows = vcf(path)
    if names != samples or not snvs.keys() <= rows.keys():
        raise ValueError("Missing or incompatible sample or SNV in depth comparison")
    minority = {key for key, gt in snvs.items() if 0 < sum(x > 0 for x in gt) <= len(gt) // 2}
    covered = {key for key in minority if median(int(c["DP"]) for c in rows[key][2]) >= 30}
    carriers = sum(sum(x > 0 for x in snvs[k]) for k in minority)
    print(
        f"{len(snvs)} panel SNVs, {len(minority)} with ALT in a minority of samples "
        f"({carriers} carriers), {len(covered)} of these at median depth >= 30"
    )
    return covered


def summarize(rows, covered, sites, panel):
    counts = Counter()
    no_fit_reasons = Counter()
    for site in covered | sites:
        ref = panel.get(site)
        calls = rows.get(site)
        fit_tag = calls[1].get("FIT", ".") if calls else "UNEMITTED"
        for i in range(93):
            sample = calls[2][i] if calls else None
            is_pos = bool(sample and sample["FT"] == "PASS" and dosage(sample["GT"], 1) > 0)
            if site in covered and ref is not None and ref[i]:
                counts["panel_carriers"] += 1
                if is_pos:
                    pass
                elif not sample:
                    counts["unemitted_carriers"] += 1
                elif sample["FT"] == "StrandBias":
                    counts["strand_bias_carriers"] += 1
                elif sample["FT"] == "LowPower":
                    counts["low_power_carriers"] += 1
                elif sample["FT"] == "NoFit":
                    counts["no_fit_carriers"] += 1
                    no_fit_reasons[fit_tag] += 1
                elif sample["FT"] == "ModelConflict":
                    counts["model_conflict_carriers"] += 1
                else:
                    counts["negative_carriers"] += 1
            if not is_pos:
                continue
            n = dosage(sample["GT"], 1)
            counts["positive"] += 1
            if ref is None:
                counts["allele_absent"] += 1
            elif ref[i]:
                counts["supported"] += 1
                counts["dosage_disagrees"] += n != ref[i]
            else:
                counts["panel_reference"] += 1
    accounted = (
        counts["supported"]
        + counts["strand_bias_carriers"]
        + counts["low_power_carriers"]
        + counts["no_fit_carriers"]
        + counts["model_conflict_carriers"]
        + counts["unemitted_carriers"]
        + counts["negative_carriers"]
    )
    if accounted != counts["panel_carriers"]:
        raise ValueError(f"Carrier accounting mismatch: {accounted} != {counts['panel_carriers']}")
    out = {
        "panel_carriers": counts["panel_carriers"],
        "detected": counts["supported"],
        "strand_bias": counts["strand_bias_carriers"],
        "low_power": counts["low_power_carriers"],
        "no_fit": counts["no_fit_carriers"],
        "model_conflict": counts["model_conflict_carriers"],
        "unemitted_or_negative": counts["unemitted_carriers"] + counts["negative_carriers"],
        "dosage_disagrees": counts["dosage_disagrees"],
        "positive": counts["positive"],
        "allele_absent": counts["allele_absent"],
        "panel_reference": counts["panel_reference"],
    }
    if no_fit_reasons:
        out["no_fit_fit_status"] = dict(sorted(no_fit_reasons.items()))
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="1000G_CEU_TP53 fixture directory")
    parser.add_argument("panel", type=Path, help="Plain VCF with the GRCh38 TP53 interval")
    parser.add_argument("--grch38", type=Path, help="Independently check the GRCh38 FASTA")
    parser.add_argument("--binary", type=Path, default=ROOT / "build/needlestack")
    args = parser.parse_args()
    region = "17:7572815-7579962"
    ref = args.data / "17.fasta.gz"
    check_sequence(ref, region)
    if args.grch38:
        check_sequence(args.grch38, "chr17:7669497-7676644")
    bams = sorted((args.data / "BAM").glob("*.bam"))
    if len(bams) != 93:
        raise ValueError("Expected the 93-sample public fixture")
    samples = [bam.stem for bam in bams]
    panel = load_panel(args.panel, samples)
    cmd = [args.binary, "call", "-t", "4", "-f", ref, "--quiet"]
    outputs = {}
    with tempfile.TemporaryDirectory() as tmp:
        covered = panel_sites(panel, samples, cmd, bams, Path(tmp))
        for mode, flags in [
            ("legacy", ["--legacy-model"]),
            ("compat", []),
            ("compat_no_extra", ["--no-extra-robust"]),
            ("profile", ["--solver", "profile"]),
            ("profile_no_extra", ["--solver", "profile", "--no-extra-robust"]),
        ]:
            path = Path(tmp) / (mode + ".vcf")
            subprocess.run([*cmd, "-r", region, "-o", path, *flags, *bams], check=True)
            names, rows = vcf(path)
            if samples != names:
                raise ValueError("Unexpected sample ordering")
            outputs[mode] = rows
    sites = set().union(*outputs.values())
    if any(
        len(ref) != 1 or len(alt) != 1 or "QVAL_INV" in cells[0]
        for rows in outputs.values()
        for (_, _, ref, alt), (_, _, cells) in rows.items()
    ):
        raise ValueError("Comparison only defined for non-inverted SNVs")
    if (sites & panel.keys()) - covered:
        raise ValueError("An emitted panel SNV falls outside the comparison group")
    print(f"{len(sites)} sites in the union, {len(sites & panel.keys())} present in the panel")
    for mode, rows in outputs.items():
        print(mode, summarize(rows, covered, sites, panel))


if __name__ == "__main__":
    main()
