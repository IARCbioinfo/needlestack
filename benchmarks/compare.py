"""Time the published calling path and the native executable on identical inputs."""

import argparse
import math
import os
import statistics
import subprocess
import tempfile
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]


def vcf(path):
    records = {}
    names = []
    with path.open() as stream:
        for line in stream:
            if line.startswith("#CHROM"):
                names = line.rstrip().split("\t")[9:]
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            key = tuple(fields[i] for i in [0, 1, 3, 4])
            if key in records or len(fields) != 9 + len(names):
                raise ValueError(f"Bad or duplicated record at {key}")
            info = dict(item.split("=", 1) for item in fields[7].split(";"))
            samples = [dict(zip(fields[8].split(":"), s.split(":"))) for s in fields[9:]]
            records[key] = (float(fields[5]) if fields[5] != "." else None, info, samples)
    if not records:
        raise ValueError(f"No calls in {path}")
    return names, records


def sor(rf, rr, af, ar):
    # Evaluate the odds expression with small positive entries in zero cells.
    if not (rf * ar or rr * af):
        return -1
    p, q, r, s = (z or 1e-30 for z in (rf, rr, af, ar))
    odds = p * s / (q * r)
    return min(99, math.log((odds + 1 / odds) * min(p, q) / max(p, q) * max(r, s) / min(r, s)))


def rvsb(rf, rr, af, ar):
    if not (rf + af and rr + ar and af + ar):
        return -1
    forward, reverse = af / (rf + af), ar / (rr + ar)
    return max(forward, reverse) / (forward + reverse)


def compare(old, new):
    a, x = vcf(old)
    b, y = vcf(new)
    if a != b or set(x) != set(y):
        raise ValueError(f"Different samples or alleles: {set(x) ^ set(y)}")
    peak = 0
    underflows = 0
    junctions = 0
    strand_limits = 0
    inverted = 0
    for site, (qual, info, samples) in x.items():
        new_qual, new_info, new_samples = y[site]
        if new_qual is None or "AF" in new_info or "NS_QVAL" in new_info:
            raise ValueError(f"{site} missing QUAL or unexpected INFO/AF or INFO/NS_QVAL")
        if site == ("17", "7579643", "CCCCCAGCCCTCCAGGT", "C"):
            # Independently counted in mpileup. The old indel DP and RO overlap ALT.
            if [int(new_info[k]) for k in ("DP", "SRF", "SRR", "SAF", "SAR")] != [
                3935,
                1006,
                1774,
                299,
                856,
            ]:
                raise ValueError(f"{site} unexpected junction counts")
            for sample, l, r in zip(a, samples, new_samples):
                if l["AO"] != r["AO"] or int(r["DP"]) != int(r["RO"]) + int(r["AO"]):
                    raise ValueError(f"{site} {sample} inconsistent indel support")
            junctions += 1
            continue
        if not math.isclose(qual, new_qual, abs_tol=0.01):
            raise ValueError(f"{site} legacy QUAL {qual} vs native QUAL {new_qual}")
        for field in ("ERR", "SIG"):
            if not math.isclose(
                float(info[field]), float(new_info[field]), rel_tol=2e-5, abs_tol=1e-7
            ):
                raise ValueError(f"{site} {field}: {info[field]} vs {new_info[field]}")
        for sample, l, r in zip(a, samples, new_samples):
            for field in ("GT", "DP", "RO", "AO", "SB", "STATUS"):
                if l[field] != r[field]:
                    raise ValueError(f"{site} {sample} {field}: {l[field]} vs {r[field]}")
            q = "QVAL_INV" if "QVAL_INV" in l else "QVAL"
            inverted += q == "QVAL_INV"
            peak = max(peak, abs(float(l[q]) - float(r[q])))
            for field in (q, "SOR", "RVSB", "FS", "QVAL_minAF"):
                u, v = float(l[field]), float(r[field])
                if q == "QVAL_INV" and field in ("SOR", "RVSB"):
                    # Historical values test ALT. Independently test REF against ALT here.
                    rf, rr, af, ar = map(int, l["SB"].split(","))
                    u = (sor if field == "SOR" else rvsb)(af, ar, rf, rr)
                elif field == "SOR" and u == -1:
                    rf, rr, af, ar = map(int, l["SB"].split(","))
                    if (bool(rf) != bool(rr)) and (rf * ar or rr * af):
                        u = sor(rf, rr, af, ar)
                        strand_limits += 1
                if field == "QVAL_minAF" and math.isinf(u) and math.isfinite(v) and v > 3000:
                    underflows += 1
                elif not math.isclose(u, v, rel_tol=1e-5, abs_tol=0.01 if field == q else 1e-5):
                    raise ValueError(f"{site} {sample} {field}: {u} vs {v}")
    print(
        f"{len(a)} samples x {len(x) - junctions} alleles agree. "
        f"{junctions} corrected junctions checked separately. Max |delta QVAL| {peak:.6g}. "
        f"{underflows} infinite legacy power scores now finite. "
        f"{strand_limits} corrected strand limits checked separately. "
        f"{inverted} inverted sample scores checked against raw strands."
    )


def compare_profile(old, new):
    a, x = vcf(old)
    b, y = vcf(new)
    if a != b:
        raise ValueError("Sample order changed")
    for site in x.keys() & y.keys():
        for sample, l, r in zip(a, x[site][2], y[site][2]):
            for key in ("DP", "RO", "AO", "SB"):
                if l[key] != r[key]:
                    raise ValueError(f"{site} {sample} {key} changed with solver")

    def decisions(rows):
        hits, conflicts = set(), set()
        for site, (qual, _, samples) in rows.items():
            if qual is None:
                raise ValueError(f"Unexpected unresolved fit at {site}")
            for sample, cell in zip(a, samples):
                q = cell.get("QVAL", cell.get("QVAL_INV"))
                if float(cell.get("QVAL_LO", q)) >= 50:
                    hits.add((site, sample))
                elif float(cell.get("QVAL_HI", q)) >= 50:
                    conflicts.add((site, sample))
        return hits, conflicts

    legacy, _ = decisions(x)
    profile, conflicts = decisions(y)
    print(
        f"At QVAL 50: {len(legacy)} compat positives, {len(profile)} profile positives, "
        f"{len(conflicts)} conflicts. {len(profile - legacy)} gained, "
        f"{len(legacy - profile - conflicts)} below threshold, "
        f"{len(legacy & conflicts)} withheld after disagreement."
    )
    if x.keys() != y.keys():
        print(
            f"Only compat: {sorted(x.keys() - y.keys())}, only profile: {sorted(y.keys() - x.keys())}"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="1000G_CEU_TP53 directory or output of deep.py")
    parser.add_argument("--binary", type=Path, default=ROOT / "build/needlestack")
    parser.add_argument("--converter", type=Path, required=True, help="compiled mpileup2readcounts")
    parser.add_argument("--redo-baq", action="store_true", help="pass -E to both callers")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument(
        "--all-fits", action="store_true", help="set min QVAL to zero in both tools"
    )
    args = parser.parse_args()
    if min(args.threads, args.repeats) < 1:
        parser.error("threads and repeats must be positive")
    data = args.data.resolve()
    if (data / "BAM").is_dir():
        bams = sorted((data / "BAM").glob("*.bam"))
        ref = data / "17.fasta.gz"
        region = "17:7572815-7579962"
    else:
        bams = sorted(data.glob("*.bam"))
        ref = data / "ref.fa"
        region = "panel"
    threshold = "0" if args.all_fits else "50"
    old = [
        [
            "samtools",
            "mpileup",
            "-f",
            ref,
            "-r",
            region,
            "-Q13",
            "-q0",
            "-d50000",
            "--ignore-RG",
            *bams,
        ],
        [args.converter.resolve(), "0", "-5", "false", "3", "0"],
        [
            "Rscript",
            "--vanilla",
            ROOT / "bin/needlestack.r",
            f"--fasta_ref={ref}",
            "--out_file=legacy.vcf",
            "--min_coverage=30",
            "--min_reads=3",
            "--min_af=0",
            "--do_plots=NONE",
            "--pairs_file=FALSE",
            "--max_prop_extra_rob=0.5",
            f"--GQ_threshold={threshold}",
        ],
    ]
    base_cmd = [args.binary.resolve(), "call", "-f", ref, "-r", region]
    if args.redo_baq:
        old[0].insert(2, "-E")
        base_cmd.append("-E")
    cmd = [*base_cmd, "--legacy-model", "--min-qval", threshold]
    print("BAQ:", "recompute (-E)" if args.redo_baq else "use stored BQ when available", data)
    threads = sorted({1, args.threads})
    times = {t: [] for t in [0, *threads]}
    with tempfile.TemporaryDirectory() as folder:
        d = Path(folder)
        (d / "names.txt").write_text("".join(f"{f.stem}\t{f.stem}\n" for f in bams))
        with (d / "log").open("w") as log:
            kw = {"cwd": d, "stderr": log, "env": {**os.environ, "LC_ALL": "C"}}
            for repeat in range(args.repeats):
                start = perf_counter()
                with (
                    subprocess.Popen(old[0], stdout=subprocess.PIPE, **kw) as pile,
                    subprocess.Popen(
                        old[1], stdin=pile.stdout, stdout=subprocess.PIPE, **kw
                    ) as conv,
                    subprocess.Popen(old[2], stdin=conv.stdout, stdout=log, **kw) as caller,
                ):
                    pile.stdout.close()
                    conv.stdout.close()
                if any(p.returncode for p in (pile, conv, caller)):
                    raise RuntimeError((d / "log").read_text()[-1500:])
                times[0].append(perf_counter() - start)
                for t in threads:
                    path = d / f"{repeat}.{t}.vcf"
                    start = perf_counter()
                    subprocess.run([*cmd, "-t", str(t), "-o", path, *bams], check=True, **kw)
                    times[t].append(perf_counter() - start)
                    if path.read_bytes() != (d / "0.1.vcf").read_bytes():
                        raise ValueError("Native output differed between runs")
            compare(d / "legacy.vcf", d / "0.1.vcf")
            # Keep only the first header when gathering the ordered slices.
            if region.startswith("17:"):
                joined = bytearray()
                for part in range(1, 4):
                    shard = [*cmd, "-t", str(args.threads), "--shard", f"{part}/3", *bams]
                    chunk = subprocess.check_output(shard, **kw)
                    for line in chunk.splitlines(keepends=True):
                        if part == 1 or not line.startswith(b"#"):
                            joined.extend(line)
                if joined != (d / "0.1.vcf").read_bytes():
                    raise ValueError("Reassembled TP53 shards differ from the single-thread VCF")
            # The optional profile comparison and v2.0.0 thread invariance check are outside timings.
            profile = d / "profile.vcf"
            profile_cmd = [
                *base_cmd,
                "--min-qval",
                threshold,
                "--solver",
                "profile",
                "--p-adjust",
                "bh",
                "--no-extra-robust",
                "--extra-min",
                "0.1",
                "--sb-snv",
                "100",
                "--sb-indel",
                "100",
                "--legacy-gt",
            ]
            subprocess.run([*profile_cmd, "-o", profile, *bams], check=True, **kw)
            compare_profile(d / "0.1.vcf", profile)
            v2_threads = max(4, args.threads)
            v2_cmd = [*base_cmd, *(["--min-qval", threshold] if args.all_fits else [])]
            v2_1 = d / "v2.1.vcf"
            v2_t = d / f"v2.{v2_threads}.vcf"
            subprocess.run([*v2_cmd, "-t", "1", "-o", v2_1, *bams], check=True, **kw)
            subprocess.run([*v2_cmd, "-t", str(v2_threads), "-o", v2_t, *bams], check=True, **kw)
            if v2_1.read_bytes() != v2_t.read_bytes():
                raise ValueError(f"v2.0.0 default output differed between -t 1 and -t {v2_threads}")
            v2_count = sum(
                1 for line in v2_1.read_text().splitlines() if line and not line.startswith("#")
            )
            print(f"v2.0.0 default: {v2_count} records, bit-identical across -t 1 and -t {v2_threads}.")
        for t, values in times.items():
            label = {0: "legacy", 1: "1 thread"}.get(t, f"{t} threads")
            median = statistics.median(values)
            print(
                f"{label:>10}  {median:.4f} s median  {statistics.median(times[0]) / median:.1f}x  "
                f"{[round(v, 4) for v in values]}"
            )


if __name__ == "__main__":
    main()
