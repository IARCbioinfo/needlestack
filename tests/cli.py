"""Generate deterministic, non-biological alignments with known counts."""

import os
import random
import re
import shutil
import socket
import subprocess
import sys
import tempfile
from pathlib import Path

ns, sam, bcf = sys.argv[1:]


def run(*args, stdin=None, ok=True):
    r = subprocess.run(args, input=stdin, capture_output=True, check=False)
    assert (r.returncode == 0) == ok, (args, r.returncode, r.stderr.decode())
    return r.stdout


def records(data):
    return [s.split("\t") for s in data.decode().splitlines() if not s.startswith("#")]


def samples(row):
    return [dict(zip(row[8].split(":"), s.split(":"))) for s in row[9:]]


def info(row):
    return dict(x.split("=", 1) for x in row[7].split(";"))


def fixtures(d):
    rng = random.Random(7)
    seq = "".join(rng.choices("ACGT", k=90000))
    ref = d / "ref.fa"
    ref.write_text(">chr1\n" + seq + "\n")
    run(sam, "faidx", ref)
    files = []
    for i in range(20):
        name = f"S{i:02}"
        header = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len(seq)}\n@RG\tID:r\tSM:{name}\n"
        reads = []

        def read(pos, bases, cigar, flag, mapq=60, q="I", paired="*\t0\t0", id_=None, reads=reads):
            rid = id_ or f"r{len(reads)}"
            reads.append(
                f"{rid}\t{flag}\tchr1\t{pos}\t{mapq}\t{cigar}\t{paired}\t{bases}\t{q * len(bases)}\tRG:Z:r\n"
            )

        for j in range(100):
            flag = (j % 2) * 16
            b = list(seq[:80])
            if i == 0 and j < 16:
                b[9] = other(seq[9])
            # Same ALT count in both partners, but only S00 has both strands.
            if (i == 0 and j < 20) or (i == 1 and j < 40 and not flag):
                b[19] = other(seq[19])
            if i == 1 and j < 18:
                b[29] = other(seq[29])
            if i != 0 or j >= 16:
                b[39] = other(seq[39])
            if i == 0 and j < 20:
                read(1, "".join(b[:50]) + "GA" + "".join(b[50:]), "50M2I30M", flag)
            elif i == 2 and j < 18:
                read(1, "".join(b[:50]) + "T" + "".join(b[50:]), "50M1I30M", flag)
            elif i == 0 and j < 40:
                read(1, "".join(b[:60] + b[62:]), "60M2D18M", flag)
            else:
                read(1, "".join(b), "80M", flag)
        for mask in [4, 256, 512, 1024, 1]:
            read(1, seq[:80], "80M", mask)
        read(1, seq[:80], "80M", 0, q="!")
        read(1, seq[:80], "80M", 0, mapq=1)
        read(1, "N" * 80, "80M", 0)
        read(101, seq[100:150], "50M", 99, paired="=\t121\t70", id_="pair")
        read(121, seq[120:170], "50M", 147, paired="=\t101\t-70", id_="pair")
        read(201, "A" + seq[200:220] + seq[230:240], "1S20M10N10M", 0)
        # Proper pairs with unequal lengths. An overlapping right mate can
        # start farther from the left start than its own length.
        read(260, seq[259:329], "70M", 99, paired="=\t310\t70", id_="nested")
        read(310, seq[309:329], "20M", 147, paired="=\t260\t-70", id_="nested")
        read(350, seq[349:369], "20M", 99, paired="=\t370\t40", id_="abutting")
        read(370, seq[369:389], "20M", 147, paired="=\t350\t-40", id_="abutting")
        # Cross the native tile boundary and include the final base.
        read(65520, seq[65519:65590], "71M", 0)
        read(89991, seq[-10:], "10M", 0)
        f = d / f"{name}.bam"
        run(sam, "view", "-b", "-o", f, "-", stdin=(header + "".join(reads)).encode())
        run(sam, "index", f)
        files.append(f)
    return ref, seq, files


def other(base):
    return "ACGT"[("ACGT".index(base) + 1) % 4]


def test_empty_and_capped(d, ref, seq, files):
    header = run(sam, "view", "-H", files[0])
    bam = d / "sparse.bam"
    args = [ns, "call", "-f", ref, "--all-snvs", "-B"]
    bases = seq[400:450]
    alt = other(seq[439])
    good = f"g\t0\tchr1\t401\t60\t50M\t*\t0\t0\t{bases}\t{'I'*50}\n"
    reads = good * 49 + good.replace(bases, bases[:39] + alt + bases[40:])
    empty = "".join(f"e\t0\tchr1\t401\t60\t{c}\t*\t0\t0\t*\t*\n" for c in ("50M", "25M1D25M"))
    run(sam, "view", "-b", "-o", bam, "-", stdin=header + (reads + empty).encode())
    run(sam, "index", bam)
    site = "chr1:440-440"
    mp = run(sam, "mpileup", "-B", "-f", ref, "-r", site, bam).decode().split("\t")
    rows = records(run(*args, "-r", site, bam, *files[1:]))
    s = samples(next(r for r in rows if r[4] == alt))[0]
    assert (int(s["DP"]), int(s["RO"]), int(s["AO"])) == (
        int(mp[3]), mp[4].count("."), mp[4].count(alt)) == (50, 49, 1)

    # After 50 usable bases a skip, deletion or low-quality base cannot trip the cap.
    gap = seq[420:430] + seq[450:460]
    extra = "".join(f"x\t0\tchr1\t421\t60\t10M20{op}10M\t*\t0\t0\t{gap}\t{'I'*20}\n"
                    for op in ("N", "D"))
    extra += f"x\t0\tchr1\t421\t60\t40M\t*\t0\t0\t{seq[420:460]}\t{'!'*40}\n"
    run(sam, "view", "-b", "-o", bam, "-", stdin=header + (reads + extra).encode())
    run(sam, "index", bam)
    for region in (site, "chr1:431-450"):
        result = subprocess.run([*args, "-d", "50", "-r", region, bam, *files[1:]],
                                capture_output=True, check=True)
        assert result.stderr.endswith(b", 0 sample depths capped\n"), result.stderr
        assert [r for r in records(result.stdout) if r[1] == "440"] == rows


def test_tile_boundary(d):
    # The insertion is anchored at the last base of tile one. The SNV is
    # the first base of tile two. Both lie in a paired-end overlap.
    ref = d / "tile.fa"
    ref.write_text(">m\n" + "A" * 131072 + "\n")
    run(sam, "faidx", ref)
    files = []
    for i in range(10):
        bam = d / f"tile{i}.bam"
        lines = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:m\tLN:131072\n@RG\tID:r\tSM:T{i}\n"]
        for j in range(15):
            event = i == 0 and j < 12
            cigar = "21M1I34M" if event else "55M"
            bases = "A"*21 + "GT" + "A"*33 if event else "A"*55
            lines.append(f"s{j}\t0\tm\t65516\t60\t{cigar}\t*\t0\t0\t{bases}\t{'I'*len(bases)}\n")
        for flag, start, mate, span in [(99, 65520, 65528, 59), (147, 65528, 65520, -59)]:
            for j in range(35):
                lines.append(f"p{j}\t{flag}\tm\t{start}\t60\t51M\t=\t{mate}\t{span}\t{'A'*51}\t{'I'*51}\n")
        run(sam, "view", "-b", "-o", bam, "-", stdin="".join(lines).encode())
        run(sam, "index", bam)
        files.append(bam)
    for cap in (0, 40):
        args = [ns, "call", "-f", ref, "-B", "-d", str(cap), "--min-qval", "0"]
        rows = records(run(*args, *files))
        assert [(r[1], r[4]) for r in rows] == [("65536", "AG"), ("65537", "T")]
        for row in rows:
            assert [int(s["DP"]) for s in samples(row)] == [cap or 50]*10
            assert samples(row)[0]["AO"] == "12"
        # Two shards split at the junction, three put both variants in one tile.
        for n in (2, 3):
            assert rows == [r for i in range(1, n+1) for r in records(
                run(*args, "--shard", f"{i}/{n}", *files))]


def test_call(d):
    ref, seq, files = fixtures(d)
    test_empty_and_capped(d, ref, seq, files)
    args = [ns, "call", "-f", ref, "-B", "-q", "10"]
    pairs = d / "pairs.tsv"
    pairs.write_text("normal\ttumour\nS01\tS00\n")
    result = run(*args, "--pairs", pairs, *files)
    rows = records(result)
    assert b'##needlestackModel=<ID=needlestack,minDP="30",' in result
    assert b',solver="compat",p_adjust="none">' in result
    assert b'##needlestackCall=<ID=needlestack,minQVAL="65",' in result
    assert b',dedupOverlap="1",overlapMode="htslib",' in result
    assert b',legacyGT="0">' in result
    assert b"##needlestackQUAL=Phred upper-tail score for ALT (REF at INV_REF)" in result
    assert b"##INFO=<ID=AF," not in result and b"##INFO=<ID=NS_QVAL," not in result
    for kind, key, number, dtype in [
        ("INFO", "NS_CALL_FRAC", "A", "Float"),
        ("INFO", "NS", "1", "Integer"), ("INFO", "DP", "1", "Integer"),
        ("FORMAT", "GT", "1", "String"), ("FORMAT", "FT", "1", "String"),
        ("FORMAT", "AF", "A", "Float"), ("FORMAT", "DP", "1", "Integer"),
        ("FORMAT", "SB", "4", "Integer"),
    ]:
        assert f"##{kind}=<ID={key},Number={number},Type={dtype},".encode() in result
    for row in rows:
        site, cells = info(row), samples(row)
        assert 0 <= float(row[5]) <= 1000 and row[8].startswith("GT:")
        assert "AF" not in site and "NS_QVAL" not in site
        assert int(site["DP"]) == sum(int(s["DP"]) for s in cells)
        assert int(site["NS"]) == sum(int(s["DP"]) > 0 for s in cells)
        for s in cells:
            rf, rr, af, ar = map(int, s["SB"].split(","))
            assert rf + rr == int(s["RO"]) and af + ar == int(s["AO"])
            assert abs(float(s["AF"]) - int(s["AO"]) / int(s["DP"])) < 1e-6
    # REF is the outlier in just one sample, even though all samples carry ALT.
    assert [s["GT"] for s in samples(rows[3])] == ["0/1"] + ["1/1"] * 19
    assert info(rows[3])["NS_CALL_FRAC"] == "0.05"
    assert rows[3][5] == samples(rows[3])[0]["QVAL_INV"]
    assert result == run(*args, "--pairs", pairs, "--solver", "compat", *files)
    for opts in [("--solver", "unknown"), ("--solver", "profile", "--legacy-model")]:
        run(*args, *opts, *files, ok=False)
    assert result == run(*args, "--pairs", pairs, "-t", "4", *files)
    assert [(int(r[1]), r[3], r[4]) for r in rows] == [
        *((p, seq[p - 1], other(seq[p - 1])) for p in (10, 20, 30, 40)),
        (50, seq[49], seq[49] + "GA"),
        (50, seq[49], seq[49] + "T"),
        (60, seq[59:62], seq[59]),
    ], [r[:6] for r in rows]
    assert [samples(r)[0]["STATUS"] for r in rows[:3]] == [
        "SOMATIC",
        "UNKNOWN",
        "GERMLINE_UNCONFIRMED",
    ]
    assert samples(rows[1])[1]["FT"] == "StrandBias"
    bh_rows = records(run(*args, "--p-adjust", "bh", "--pairs", pairs, *files))
    for i, s_idx in ((0, 0), (1, 0), (2, 1), (3, 0)):
        key = "QVAL_INV" if i == 3 else "QVAL"
        assert float(samples(rows[i])[s_idx][key]) > float(samples(bh_rows[i])[s_idx][key])
    permissive = [*args, "--sb-snv", "100"]
    assert [samples(r)[0]["STATUS"] for r in records(run(*permissive, "--pairs", pairs, *files))[:3]] == [
        "SOMATIC",
        "GERMLINE_CONFIRMED",
        "GERMLINE_UNCONFIRMED",
    ]
    # Only a tumour whose own normal was called uses germline power.
    # At DP 100 the binomial first percentile for AF 0.01 is zero.
    pairs.write_text("TUMOR NORMAL\nS00 S01\nS03 S02\n")
    joint = records(run(*args, "--pairs", pairs, *files))
    at30 = samples(joint[2])
    assert float(at30[0]["QVAL_minAF"]) > 65 and at30[0]["GT"] == "0/0"
    assert float(at30[3]["QVAL_minAF"]) == 0 and at30[3]["GT"] == "./."
    assert at30[0]["FT"] == "PASS" and at30[3]["FT"] == "LowPower"
    # A filtered partner is neither a positive observation nor a confident negative.
    restricted = [*args, "--sb-snv", "3", "--pairs", pairs, "-r", "chr1:20-20"]
    for pair, status in [
        ("S00 S01", "UNKNOWN"),
        ("S01 S00", "GERMLINE_UNCONFIRMABLE"),
    ]:
        pairs.write_text(f"TUMOR NORMAL\n{pair}\n")
        observed = samples(records(run(*restricted, *files))[0])
        assert observed[0]["FT"] == "PASS" and observed[0]["GT"] == "0/1"
        assert observed[1]["FT"] == "StrandBias" and observed[1]["GT"] == "./."
        assert observed[0]["STATUS"] == observed[1]["STATUS"] == status
        assert observed[1]["SB"] == "30,50,20,0" and float(observed[1]["QVAL"]) > 65
    pairs.write_text("TUMOR NORMAL\nS00 NA\n")
    assert samples(records(run(*args, "--pairs", pairs, *files))[0])[0]["STATUS"] == "UNKNOWN"
    # A positive sample with no entry in the pairing table is also a possible source.
    pairs.write_text("TUMOR NORMAL\nS00 S02\n")
    at20 = samples(records(run(*permissive, "--pairs", pairs, *files))[1])
    assert at20[1]["FT"] == "PASS" and at20[1]["STATUS"] == "."
    # A donor name in a FORMAT value must survive VCF percent decoding.
    donor = d / "S%3A=1.bam"
    donor.symlink_to(files[1])
    Path(str(donor) + ".bai").symlink_to(str(files[1]) + ".bai")
    encoded = run(*permissive, "--pairs", pairs, "--use-file-name", "-r", "chr1:20-20",
                  files[0], donor, *files[2:])
    assert b"\tS%3A=1\t" in encoded
    assert samples(records(encoded)[0])[0]["STATUS"] == "POSSIBLE_CONTAMINATION_FROM_S%253A%3D1"
    assert at20[0]["STATUS"] == "POSSIBLE_CONTAMINATION_FROM_S01"
    pairs.write_text("TUMOR NORMAL\nS00 S02\nS03 S01\n")
    at20 = samples(records(run(*permissive, "--pairs", pairs, *files))[1])
    # S01 carries the allele. Its negative partner S03 has no ALT evidence.
    assert at20[0]["STATUS"] == "POSSIBLE_CONTAMINATION_FROM_S01"
    assert at20[3]["STATUS"] == "GERMLINE_UNCONFIRMED" and at20[3]["AO"] == "0"
    at20 = samples(records(run(*restricted, *files))[0])
    assert at20[0]["STATUS"] == "POSSIBLE_CONTAMINATION_FROM_S01"
    assert at20[3]["STATUS"] == "."
    # S00 primary and S01 relapse share S02 blood. A filtered relapse is not a foreign donor.
    pairs.write_text("TUMOR NORMAL\nS00 S02\nS01 S02\n")
    shared = samples(records(run(*permissive, "--pairs", pairs, *files))[1])
    assert [s["STATUS"] for s in shared[:3]] == ["SOMATIC", "SOMATIC", "."]
    shared = samples(records(run(*restricted, *files))[0])
    assert shared[1]["FT"] == "StrandBias" and shared[0]["STATUS"] == "SOMATIC"
    for order in ["S00 S01\nS03 S01", "S03 S01\nS00 S01"]:
        pairs.write_text("TUMOR NORMAL\n" + order + "\n")
        s = samples(records(run(*permissive, "--pairs", pairs, *files))[1])
        assert s[0]["STATUS"] == s[1]["STATUS"] == "GERMLINE_CONFIRMED"
        assert s[3]["STATUS"] == "GERMLINE_UNCONFIRMED"
        s = samples(records(run(*restricted, *files))[0])
        assert s[0]["STATUS"] == s[1]["STATUS"] == "UNKNOWN"
    for invalid in ("S00 S01\nS00 S02", "S00 S01\nS01 S02", "S00 S01\nS02 S00",
                    "S00 S00", "NA S01\nNA S01", "S00 S01\nNA S01", "NA S01\nS00 S01"):
        pairs.write_text("TUMOR NORMAL\n" + invalid + "\n")
        run(*args, "--pairs", pairs, *files, ok=False)
    assert samples(rows[0])[0]["SB"] == "42,42,8,8"
    assert samples(rows[0])[0]["DP"] == "100"
    assert samples(rows[3])[0]["RO"] == "16" and "QVAL_INV" in samples(rows[3])[0]
    assert {"INV_REF", "SINGLE_SUPPORT"} <= set(info(rows[3])["WARN"].split("/"))
    for r in rows[4:]:
        assert info(r)["DP"] == "2000"
    assert samples(rows[4])[0]["AO"] == "20" and samples(rows[5])[2]["AO"] == "18"
    assert samples(rows[6])[0]["SB"] == "40,40,10,10"
    assert samples(rows[4])[0]["SB"] == "40,40,10,10"
    assert samples(rows[4])[2]["SB"] == "41,41,0,0"
    assert info(rows[4])["RO"] == info(rows[5])["RO"] == "1962"
    assert info(rows[6])["RO"] == "1980"
    # Ambiguity codes within a deletion affect only the written REF allele.
    for bases, expected in (("ry", "AC"), ("KN", "GN")):
        ambiguous = d / f"{bases}.fa"
        ambiguous.write_text(">chr1\n" + seq[:60] + bases + seq[62:] + "\n")
        run(sam, "faidx", ambiguous)
        deletion = records(run(ns, "call", "-f", ambiguous, "-B", "-q", "10",
                               "-r", "chr1:60-60", *files))[0]
        assert deletion[3:5] == [seq[59] + expected, seq[59]]
        assert deletion[7] == rows[6][7]
    invalid = d / "invalid.fa"
    invalid.write_text(">chr1\n" + seq + "\n>bad[name]\nACGT\n")
    run(sam, "faidx", invalid)
    run(ns, "call", "-f", invalid, "-r", "chr1:60-60", *files, ok=False)
    # The SNV threshold must not override the indel threshold during genotyping.
    indels = records(run(*args, "--sb-snv", "0.1", "--sb-indel", "1", *files))
    assert [(r[1], samples(r)[0]["GT"]) for r in indels if r[1] in ("50", "60")] == [
        ("50", "0/1"),
        ("50", "0/0"),
        ("60", "0/1"),
    ]
    assert len(records(run(*args, "--no-indels", *files))) == 4
    assert len(records(run(*args, "--min-ao", "21", *files))) == 0
    assert len(records(run(*args, "--min-af", ".21", *files))) == 0
    assert len(records(run(*args, "--sb-indel", "0.001", *files))) == 4
    assert len(records(run(*args, "--sb-type", "FS", "--sb-snv", "0.01", *files))) == 7

    bed = d / "targets.bed"
    bed.write_text("chr1\t10\t20\n")
    assert [r[1] for r in records(run(*args, "-L", bed, *files))] == ["20"]
    bed.write_text("track name=example\nchr1\t49\t60\nchr1\t0\t20\nchr1\t9\t50\n")
    manifest = "".join(str(p) + "\n" for p in files).encode()
    full = records(run(*args, "-L", bed, "-b", "-", stdin=manifest))
    pieces = [records(run(*args, "-L", bed, "--shard", f"{i}/7", *files)) for i in range(1, 8)]
    assert [row for part in pieces for row in part] == full == records(run(*args, *files))
    assert [r[1] for r in records(run(*args, "-r", "chr1:20-20", *files))] == ["20"]
    for flag, depth in [([], 1), (["-x"], 2)]:
        overlap = records(run(*args, *flag, "-r", "chr1:130-130", "--all-snvs", *files))
        assert len(overlap) == 3 and samples(overlap[0])[0]["DP"] == str(depth)
        assert info(overlap[0])["WARN"] == "NO_FIT" and samples(overlap[0])[0]["GT"] == "./."
        assert samples(overlap[0])[0]["FT"] == "NoFit"
        zero = records(run(*args, "-Q", "0", *flag, "-r", "chr1:130-130", "--all-snvs", *files))
        assert samples(zero[0])[0]["DP"] == str(depth)
    # A real zero-quality observation outside an overlap must still count.
    qzero = records(run(*args, "--all-snvs", "-Q", "0", "-r", "chr1:1-1", *files))
    assert samples(qzero[0])[0]["DP"] == "101"
    capped = records(run(*args, "--all-snvs", "-d", "40", "-r", "chr1:1-1", *files))
    assert samples(capped[0])[0]["DP"] == "40" and info(capped[0])["CONT"].startswith("NNNx")
    # Crossing the former default limit must retain the last observation.
    deep = d / "deep.bam"
    header = run(sam, "view", "-H", files[0])
    read = f"r\t0\tchr1\t1\t60\t1M\t*\t0\t0\t{seq[0]}\tI\tRG:Z:r\n".encode()
    run(sam, "view", "-b", "-o", deep, "-", stdin=header + read * 50001)
    run(sam, "index", deep)
    site = [*args, "--all-snvs", "-r", "chr1:1-1"]
    uncapped = run(*site, deep, *files[1:])
    assert uncapped == run(*site, "-d", "0", deep, *files[1:])
    assert samples(records(uncapped)[0])[0]["DP"] == "50001"
    # Invalid bases must not consume the cap, even across pileup batches.
    blocked = d / "blocked.bam"
    gapped = f"g\t0\tchr1\t1\t60\t1M1I1M\t*\t0\t0\t{seq[0]}A{seq[1]}\tIII\tRG:Z:r\n".encode()
    failed = gapped.replace(b"\tIII\t", b"\t!!!\t")
    run(sam, "view", "-b", "-o", blocked, "-", stdin=header + failed * 600 + gapped * 501)
    run(sam, "index", blocked)
    pile = records(run(*site, "-d", "200", blocked, *files[1:]))
    assert samples(pile[0])[0]["DP"] == "200"
    assert samples(pile[-1])[0]["AO"] == "200"
    # Mixed simple/indel reads must respect file order when capped.
    limited = records(run(*args, "-d", "40", "-r", "chr1:10-10", *files))
    assert samples(limited[0])[0]["AO"] == "16"
    # Non-overlapping pairs may drain in batches, but the 256th left mate
    # crosses the boundary and still has to meet its overlapping right mate.
    paired = d / "batch.bam"
    left = [f"p{i}\t99\tchr1\t1\t60\t1M1I1M\t=\t4\t5\t{seq[0]}A{seq[1]}\t!!!\n"
            for i in range(255)]
    right = [f"p{i}\t147\tchr1\t4\t60\t2M\t=\t1\t-5\t{seq[3:5]}\tII\n" for i in range(255)]
    crossing = [f"last\t99\tchr1\t1\t60\t2M\t=\t2\t3\t{seq[:2]}\tII\n",
                f"last\t147\tchr1\t2\t60\t2M\t=\t1\t-3\t{seq[1:3]}\tII\n"]
    run(sam, "view", "-b", "-o", paired, "-", stdin=header + "".join(left + crossing + right).encode())
    run(sam, "index", paired)
    batch = records(run(*args, "--all-snvs", "-d", "200", "-r", "chr1:1-5", paired, *files[1:]))
    assert [samples(r)[0]["DP"] for r in batch[::3]] == ["1", "1", "1", "200", "200"]
    # Only the two ends of the interval need replay. Keep the centre untouched,
    # including the uncapped insertion. Shards must preserve read order.
    mixed = d / "mixed.bam"
    gapped = f"a\t0\tchr1\t1\t60\t2M1I2M\t*\t0\t0\t{seq[:2]}A{seq[2:4]}\tIIIII\n"
    direct = f"b\t0\tchr1\t1\t60\t4M\t*\t0\t0\t{seq[:4]}\tIIII\n"
    edges = "".join(f"e{i}\t0\tchr1\t{i}\t60\t1M\t*\t0\t0\t{other(seq[i-1])}\tI\n" for i in [1, 4])
    run(sam, "view", "-b", "-o", mixed, "-", stdin=header + (gapped + direct + edges).encode())
    run(sam, "index", mixed)
    flags = [*args, "-r", "chr1:1-4", "-d", "2", "--all-snvs", "--min-dp", "1", "--min-ao", "1", "--min-qval", "0"]
    small = records(run(*flags, mixed, *files[1:]))
    assert all(samples(r)[0]["DP"] == "2" for r in small)
    assert [samples(r)[0]["AO"] for r in small if len(r[4]) > 1] == ["1"]
    assert small == [r for i in range(1, 5) for r in records(
        run(*flags, "--shard", f"{i}/4", mixed, *files[1:]))]

    # Hard/soft clips and adjacent =/X operations have the same counts as M.
    bases = "A"*5 + seq[:30] + other(seq[30]) + seq[31:71] + "A"*4
    aligned = []
    for cigar in ("2H5S30=1X40=4S3H", "5S71M4S"):
        line = f"x\t0\tchr1\t1\t60\t{cigar}\t*\t0\t0\t{bases}\t{'I'*80}\n"
        bam = d / (cigar + ".bam")
        run(sam, "view", "-b", "-o", bam, "-", stdin=header + line.encode())
        run(sam, "index", bam)
        mp = run(sam, "mpileup", "-B", "-f", ref, "-r", "chr1:31-31", bam).split(b"\t")
        assert mp[3] == b"1" and mp[4] == other(seq[30]).encode()
        aligned.append(run(*args, "-r", "chr1:1-71", "--all-snvs", bam, *files[1:]))
    assert aligned[0] == aligned[1]
    hit = next(r for r in records(aligned[0]) if r[1] == "31" and r[4] == other(seq[30]))
    assert samples(hit)[0]["AO"] == samples(hit)[0]["DP"] == "1"
    # BAQ on reads without cached BQ tags. Validate against samtools at this site.
    mp = (
        run(sam, "mpileup", "-f", ref, "-q", "10", "-r", "chr1:10-10", files[0])
        .decode()
        .split("\t")
    )
    adjustment = [ns, "call", "-f", ref, "-q", "10", "--all-snvs", "-r", "chr1:10-10"]
    serial = run(*adjustment, *files)
    assert serial == run(*adjustment, "-t", "4", *files)
    baq = records(serial)
    alt = next(row for row in baq if row[4] == other(seq[9]))
    assert samples(alt)[0]["DP"] == str(int(mp[3]) - mp[4].upper().count("N"))
    assert samples(alt)[0]["AO"] == str(mp[4].upper().count(alt[4]))
    # A stale BQ tag suppresses evidence until -E. HTSlib applies it even on
    # a spliced read, for which there is no BAQ HMM calculation on recompute.
    tagged = d / "tagged.bam"
    reads = []
    for pos, cigar, bases in [(1, "80M", seq[:80]),
                              (201, "20M70000N20M", seq[200:220] + seq[70220:70240])]:
        reads.append(f"r{pos}\t0\tchr1\t{pos}\t60\t{cigar}\t*\t0\t0\t{bases}\t"
                     + "I"*len(bases) + "\tRG:Z:r\tBQ:Z:" + "h"*len(bases) + "\n")
    run(sam, "view", "-b", "-o", tagged, "-", stdin=header + "".join(reads).encode())
    run(sam, "index", tagged)
    for position in [40, 211]:
        region = f"chr1:{position}-{position}"
        opts = [ns, "call", "-f", ref, "--all-snvs", "-r", region]
        assert samples(records(run(*opts, tagged, *files[1:]))[0])[0]["DP"] == "0"
        fresh = run(*opts, "-E", tagged, *files[1:])
        assert b'redoBAQ="1"' in fresh and fresh == run(*opts, "--redo-baq", tagged, *files[1:])
        assert samples(records(fresh)[0])[0]["DP"] == "1"
        assert run(sam, "mpileup", "-E", "-f", ref, "-r", region, tagged).split(b"\t")[3] == b"1"
    run(*args, "-E", *files, ok=False)
    run(ns, "annotate", "-E", "-", ok=False)
    run(*args, "--ad-depth", *files, ok=False)
    pairsites = records(run(*args, "--all-snvs", "-r", "chr1:260-389", *files))
    assert len(pairsites) == 3 * (70 + 40)
    assert all(samples(r)[0]["DP"] == "1" for r in pairsites)
    tail = records(run(*args, "--all-snvs", "-r", "chr1:90000-90000", *files))
    assert info(tail[0])["CONT"].endswith("xNNN")
    assert not records(run(*args, "--all-snvs", "-r", "chr1:221-230", *files))
    assert len(records(run(*args, "--all-snvs", "-r", "chr1:231-240", *files))) == 30
    crosses = records(run(*args, "--all-snvs", "--no-indels", *files))
    assert len([r for r in crosses if 65520 <= int(r[1]) <= 65590]) == 71 * 3

    for out in (d / "out.bcf", d / "out.vcf.gz"):
        run(*args, "-o", out, *files)
        run(bcf, "index", out)
        assert records(run(bcf, "view", "-H", out)) == full
        before = out.read_bytes()
        run(*args, "-o", out, *files, ok=False)
        assert out.read_bytes() == before
        out.write_bytes(b"old")
        run(*args, "-t", "4", "--io-threads", "1", "--force", "-o", out, *files)
        assert out.read_bytes() == before
    run(*args, "-o", os.devnull, *files)
    null_link = d / "null"
    null_link.symlink_to(os.devnull)
    run(*args, "-o", null_link, *files)
    assert null_link.is_symlink()
    for mask, mode in ((0o022, 0o644), (0o002, 0o664), (0o077, 0o600)):
        output = d / f"mode-{mask}.vcf"
        subprocess.run([*args, "-o", output, *files], umask=mask, check=True, capture_output=True)
        assert output.stat().st_mode & 0o777 == mode
    for target in (ref, files[0], d):
        run(*args, "--force", "-o", target, *files, ok=False)
    link = d / "alias"
    link.symlink_to(ref)
    run(*args, "--force", "-o", link, *files, ok=False)
    assert link.is_symlink()
    fifo = d / "stream"
    os.mkfifo(fifo)
    fifo_link = d / "stream-link"
    fifo_link.symlink_to(fifo)
    sink = d / "sink.vcf"
    for dest in (fifo, fifo_link):
        with sink.open("wb") as stream, subprocess.Popen(["cat", fifo], stdout=stream) as reader:
            try:
                run(*args, "-o", dest, *files)
                assert reader.wait(timeout=10) == 0
            finally:
                reader.kill()
        assert records(sink.read_bytes()) == full
    assert fifo.is_fifo() and fifo_link.is_symlink()
    assert records(run(bcf, "view", "-H", "-", stdin=run(*args, "-Ou", *files))) == full
    cram = d / "S00.cram"
    run(sam, "view", "-C", "-T", ref, "-o", cram, files[0])
    run(sam, "index", cram)
    assert records(run(*args, cram, *files[1:])) == full
    for flags in [
        ["-r", "chr1:0-20"],
        ["-r", "bad"],
        ["--shard", "0/2"],
        ["-t", "-2"],
        ["--min-af", "nan"],
    ]:
        run(*args, *flags, *files, ok=False)
    run(*args, *files[:9], ok=False)
    run(*args, *files, files[0], ok=False)
    bad = d / "bad.bed"
    bad.write_text("chr1\t0\t95000\n")
    run(*args, "-L", bad, *files, ok=False)
    # Force a failure after the writer opens.
    badref = d / "bad.fa"
    badref.write_text(">chr1\n" + "A" * 200 + "\n")
    run(sam, "faidx", badref)
    run(ns, "call", "-f", badref, "-o", d / "bad.vcf", *files, ok=False)
    assert not list(d.glob("bad.vcf*"))


def test_junctions(d):
    # A single targeted anchor. The right flank is outside the BED interval.
    ref = d / "junction.fa"
    ref.write_text(">j\n" + "A" * 100 + "\n")
    run(sam, "faidx", ref)
    bed = d / "one.bed"
    bed.write_text("j\t9\t10\n")
    files = []
    for i in range(20):
        bam = d / f"J{i}.bam"
        header = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:j\tLN:100\n@RG\tID:r\tSM:J{i}\n"
        reads = []

        def add(cigar, seq, number=1, flag=0, pos=1, reads=reads):
            for _ in range(number):
                reads.append(
                    f"r{len(reads)}\t{flag}\tj\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t{'I' * len(seq)}\tRG:Z:r\n"
                )

        if i == 0:
            add("20M", "A" * 20, 42)
            add("10=10M", "A" * 20, 28, 16)
            add("10M1I10M", "A" * 10 + "C" + "A" * 10, 4)
            add("10M1I10M", "A" * 10 + "C" + "A" * 10, 16, 16)
            add("10M1D10M", "A" * 20, 10)
            # None of these is informative for the simple event at j:10.
            add("10M", "A" * 10)
            add("10M5S", "A" * 15)
            add("10M2N10M", "A" * 20)
            add("10M1I", "A" * 10 + "C")
            add("10M1D", "A" * 10)
            add("10M1I1D10M", "A" * 10 + "C" + "A" * 10)
            add("10M1D1I10M", "A" * 10 + "C" + "A" * 10)
            add("10M1I10M", "A" * 10 + "N" + "A" * 10)
            # No reference base exists inside an insertion to resolve '=' (#175).
            add("10M2I10M", "A" * 10 + "C=" + "A" * 10, 4)
            add("10M1I10M", "A" * 9 + "TC" + "A" * 10)
        else:
            add("20M", "A" * 20, 100)
        # A separate insertion with a majority of ALT samples exercises inversion.
        n = 20 if i == 0 else 0
        add("10M1I10M", "A" * 10 + "T" + "A" * 10, 100 - n, pos=31)
        add("20M", "A" * 20, n, pos=31)
        run(sam, "view", "-b", "-o", bam, "-", stdin=(header + "".join(reads)).encode())
        run(sam, "index", bam)
        files.append(bam)
    args = [ns, "call", "-f", ref, "-B"]
    default_rows = records(run(*args, "-L", bed, *files))
    assert [r[4] for r in default_rows] == ["AC"]
    rows = records(run(*args, "--sb-indel", "100", "-L", bed, *files))
    assert len(rows) == 2
    by_alt = {r[4]: samples(r)[0] for r in rows}
    assert by_alt["AC"]["SB"] == "42,28,4,16"
    # Independent R fisher.test on the table above, Phred transformed.
    assert abs(float(by_alt["AC"]["FS"]) - 26.83822) < 0.0001
    assert by_alt["A"]["SB"] == "42,28,10,0"
    assert all(r["DP"] == "100" and r["RO"] == "70" for r in by_alt.values())
    assert all(info(r)["DP"] == "2000" and info(r)["RO"] == "1970" for r in rows)
    snv = records(run(*args, "-L", bed, "--all-snvs", "--no-indels", *files))[0]
    assert samples(snv)[0]["DP"] == "113" and samples(snv)[0]["RO"] == "112"
    inv = records(run(*args, "-r", "j:40-40", *files))[0]
    assert {"INV_REF", "SINGLE_SUPPORT"} <= set(info(inv)["WARN"].split("/"))
    assert info(inv)["RO"] == "20"
    assert float(samples(inv)[0]["QVAL_INV"]) > 50
    assert samples(inv)[1]["RO"] == "0"


def test_strand_limits(d):
    ref = d / "strand.fa"
    ref.write_text(">m\n" + "A" * 90 + "\n")
    run(sam, "faidx", ref)
    files = []
    # Opposite strands in both directions, all ALT, one strand, asymmetric ALT.
    tables = [(80, 0, 0, 20), (0, 80, 20, 0), (0, 0, 50, 50), (80, 0, 20, 0),
              (80, 0, 1, 19), (0, 80, 19, 1), (20, 0, 40, 40), (45, 45, 1, 0),
              (20, 20, 60, 0)]
    for i in range(20):
        bam = d / f"B{i}.bam"
        lines = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:m\tLN:90\n@RG\tID:r\tSM:B{i}\n"]
        for j, table in enumerate(tables):
            background = (0, 0, 50, 50) if j in (6, 7) else (50, 50, 0, 0)
            if j == 8 and i == 1:
                background = (48, 48, 2, 2)
            for k, count in enumerate(table if i == 0 else background):
                seq = "AAAATAAAAA" if k >= 2 else "A" * 10
                for _ in range(count):
                    lines.append(
                        f"r{len(lines)}\t{16*(k%2)}\tm\t{10*j+1}\t60\t10M\t*\t0\t0\t{seq}\tIIIIIIIIII\tRG:Z:r\n"
                    )
        run(sam, "view", "-b", "-o", bam, "-", stdin="".join(lines).encode())
        run(sam, "index", bam)
        files.append(bam)
    args = [ns, "call", "-f", ref, "-B"]
    for metric, threshold in (("SOR", "4"), ("RVSB", "0.85")):
        flags = [*args, "--sb-type", metric, "--sb-snv", threshold]
        output = run(*flags, "--all-snvs", *files)
        rows = [r for r in records(output) if int(info(r)["AO"])]
        scored = [samples(r)[0] for r in rows]
        bad, good = scored[6:8]
        assert bad["SB"] == "20,0,40,40" and float(bad["QVAL_INV"]) > 50
        assert bad["FT"] == "StrandBias" and bad["GT"] == "./."
        assert good["SB"] == "45,45,1,0" and good["FT"] == "PASS" and good["GT"] == "0/0"
        assert info(rows[6])[metric] == bad[metric] == ("99" if metric == "SOR" else "1")
        assert [info(rows[6])[k] for k in ("SRF", "SRR", "SAF", "SAR")] == ["20", "0", "990", "990"]
        if metric == "SOR":
            assert [s["FT"] for s in scored[:6]] == ["StrandBias"]*2 + ["PASS"]*2 + ["StrandBias"]*2
            assert [float(s["SOR"]) for s in scored[:4]] == [99, 99, -1, -1]
            assert scored[2]["GT"] == "1/1" and scored[0]["GT"] == "./."
            calls = records(run(*flags, *files))
            assert [r[1] for r in calls] == ["25", "35", "75", "85"]
            rejected, carrier = samples(calls[-1])[:2]
            assert rejected["FT"] == "StrandBias" and rejected["QVAL"] == "1000"
            assert carrier["FT"] == "PASS" and 50 <= float(carrier["QVAL"]) < 80
            assert calls[-1][5:7] == [carrier["QVAL"], "PASS"]
            assert info(calls[-1])["NS_CALL_FRAC"] == info(rows[7])["NS_CALL_FRAC"] == "0.05"
            assert rows[6][6] == "StrandBias" and info(rows[6])["NS_CALL_FRAC"] == "0"
            assert rows[6][5] == bad["QVAL_INV"]
            selected = run(bcf, "view", "-H", "-f", "PASS", "-i", "QUAL>=80", "-", stdin=output)
            assert [r[1] for r in records(selected)] == ["25", "35", "75"]


def test_fit_states(d):
    # Case 68 of benchmarks/stress.R, then a flat dispersion profile,
    # then all-zero background after high-AF exclusions.
    # fmt: off
    depths = [
        47, 98, 168, 109, 64, 90, 148, 121, 278, 118, 156, 217, 138, 39, 112, 178,
        54, 125, 27, 277, 211, 30, 233, 42, 116, 132, 46, 230, 92, 201, 59, 85,
        139, 153, 139, 21, 156, 182, 68, 258, 61, 153, 82, 105, 18, 46, 238, 86,
        59, 261, 67, 114, 69, 87, 57, 262, 187, 25, 260, 117, 186, 158, 238, 0,
    ]
    # fmt: on
    support = {0: 4, 1: 60, 24: 1, 43: 1, 62: 1}
    ref = d / "models.fa"
    ref.write_text(">m\n" + "A" * 60 + "\n")
    run(sam, "faidx", ref)
    paths = []
    for i, depth in enumerate(depths):
        bam = d / f"M{i}.bam"
        lines = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:m\tLN:60\n@RG\tID:r\tSM:M{i}\n"]
        for pos, dp, ao in [
            (1, depth, support.get(i, 0)),
            (21, 100, 4 if i == 0 else 0),
            (41, 100, 50 if i < 10 else 0),
        ]:
            for j in range(dp):
                seq = "AAAA" + ("T" if j < ao else "A") + "AAAAA"
                lines.append(
                    f"r{pos}_{j}\t{16 * (j % 2)}\tm\t{pos}\t60\t10M\t*\t0\t0\t{seq}\tIIIIIIIIII\tRG:Z:r\n"
                )
        run(sam, "view", "-b", "-o", bam, "-", stdin="".join(lines).encode())
        run(sam, "index", bam)
        paths.append(bam)
    pair = d / "models.tsv"
    pair.write_text("TUMOR\tNORMAL\nM1\tM0\n")
    args = [ns, "call", "-f", ref, "-B", "--min-dp", "1", "--pairs", pair]
    a, b, c = records(run(*args, "--solver", "profile", "--extra-robust", *paths))
    assert a[6] == "PASS" and set(info(a)["WARN"].split("/")) == {"EXTRA_ROBUST_GL", "MULTIPLE_FITS"}
    assert info(a)["FIT"] == "SIG_MIN" and info(a)["OTHER_FITS"].endswith("|10")
    normal, tumor = samples(a)[:2]
    assert normal["FT"] == "ModelConflict" and normal["GT"] == "./."
    assert abs(float(normal["QVAL_LO"]) - 36.8573) < 0.0001
    assert abs(float(normal["QVAL_HI"]) - 87.5731) < 0.001
    assert tumor["STATUS"] == "UNKNOWN" and tumor["FT"] == "PASS"
    assert info(a)["NS"] == "63"
    assert abs(float(info(a)["NS_CALL_FRAC"]) - 1 / 63) < 1e-6
    assert a[5] == tumor["QVAL_LO"]
    assert samples(a)[-1]["FT"] == "NoDepth" and samples(a)[-1]["AF"] == "."
    assert b[6] == "ModelConflict" and samples(b)[0]["GT"] == "./."
    assert b[5] == samples(b)[0]["QVAL"]
    # With no passing carrier, keep the primary score and both rejection reasons in BCF.
    raw = run(*args, "--solver", "profile", "--extra-robust", "--sb-snv", "0.01",
              "-Ob", "-r", "m:5-5", *paths)
    mixed = records(run(bcf, "view", "-H", "-", stdin=raw))[0]
    assert mixed[6] == "ModelConflict;StrandBias"
    assert float(mixed[5]) == max(float(s["QVAL"]) for s in samples(mixed))
    below = run(*args, "--solver", "profile", "--min-qval", "500", "--all-snvs", "-r", "m:25-25", *paths)
    low_q = next(r for r in records(below) if r[4] == "T")
    assert low_q[6] == "LowQVAL" and info(low_q)["NS_CALL_FRAC"] == "0"
    assert low_q[5] == samples(b)[0]["QVAL"]
    assert c[5:7] == [".", "NoFit"] and info(c)["FIT"] == "NO_BACKGROUND"
    assert info(c)["ERR"] == info(c)["SIG"] == info(c)["NS_CALL_FRAC"] == "."
    assert all(x["QVAL"] == x["QVAL_minAF"] == "." and x["GT"] == "./." for x in samples(c))
    # The reserved missing float must survive binary encoding, including sample scores.
    no_fit = run(*args, "--solver", "profile", "--extra-robust", "-Ob", "-r", "m:45-45", *paths)
    assert records(run(bcf, "view", "-H", "-", stdin=no_fit)) == [c]
    # V1's cycling estimate stays available for comparison.
    old = records(run(*args, "--legacy-model", "-r", "m:5-5", *paths))[0]
    assert info(old)["FIT"] == "LEGACY" and info(old)["WARN"] == "ITER_LIMIT"
    assert abs(float(samples(old)[0]["QVAL"]) - 21.49) < 0.02
    # With BH + no-extra-robust, compat resolves the KKT upper boundary cleanly at SIG=10.
    compat_bh = records(run(*args, "--solver", "compat", "--p-adjust", "bh",
                            "--no-extra-robust", "--min-qval", "50", "--legacy-gt",
                            "-r", "m:5-5", *paths))[0]
    assert info(compat_bh)["FIT"] == "COMPAT" and info(compat_bh)["SIG"] == "10"
    assert info(compat_bh)["DISP_RES"] == "0"
    assert abs(float(samples(compat_bh)[0]["QVAL"]) - 21.3768) < 0.001
    assert "SLOPE_RESIDUAL" in info(compat_bh)["WARN"]
    # Default v2.0.0 uses PAdjust::None and extra-robust (excluding M1).
    current = records(run(*args, "-r", "m:5-5", *paths))[0]
    assert info(current)["FIT"] == "COMPAT" and info(current)["SIG"] == "10"
    assert info(current)["DISP_RES"] == "0" and "EXTRA_ROBUST_GL" in info(current)["WARN"]
    assert abs(float(samples(current)[0]["QVAL"]) - 36.8574) < 0.001
    assert samples(current)[0]["FT"] == "LowPower" and "OTHER_FITS" not in info(current)
    clean = [*args, "--extra-robust", "-r", "m:45-45"]
    low = run(*clean, *paths)
    guard = records(low)[0]
    plot = Path(__file__).resolve().parents[1] / "examples/plot.R"
    if shutil.which("Rscript") and plot.is_file():
        assert float(info(guard)["ERR"]) * max(int(s["DP"]) for s in samples(guard)) < 0.01
        pdf = d / "low.pdf"
        run("Rscript", "--vanilla", plot, pdf, stdin=low)
        assert pdf.read_bytes().startswith(b"%PDF")
    historic = records(run(*clean, "--solver", "legacy", *paths))[0]
    assert guard[5:7] == historic[5:7] == ["1000", "PASS"]
    assert [(s["GT"], s["QVAL"], s["FT"]) for s in samples(guard)] == [
        (s["GT"], s["QVAL"], s["FT"]) for s in samples(historic)
    ]
    assert info(guard)["SIG"] == "10" and info(historic)["SIG"] == "0.001"
    assert "ZERO_BACKGROUND" in info(guard)["WARN"] and "ZERO_BACKGROUND" not in info(historic)["WARN"]
    for flag, limit in [("--min-ao", "51"), ("--min-af", ".51")]:
        assert not records(run(*clean, flag, limit, *paths))
        all_sites = records(run(*clean, flag, limit, "--all-snvs", *paths))
        assert len(all_sites) == 3 and all(info(x)["FIT"] == "SKIPPED" for x in all_sites)
        assert all(x[5:7] == [".", "NoFit"] for x in all_sites)

    # Annotation is per ALT. Preserve input genotypes and filters, even when
    # one ALT has conflicting fits and the other has no remaining background.
    header = (
        "##fileformat=VCFv4.3\n##contig=<ID=m,length=60>\n"
        '##FILTER=<ID=Test,Description="Input filter">\n'
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Input ALT frequencies">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Counts">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"M{i}" for i in range(64))
        + "\n"
    )
    cells = ["0/1:100:96,4,0"] + ["0/2:100:50,0,50"] * 10 + ["0/0:100:100,0,0"] * 53
    line = "m\t5\t.\tA\tG,T\t90\tTest\tAF=0.01,0.12\tGT:DP:AD\t" + "\t".join(cells) + "\n"
    ann = [ns, "annotate", "--extra-robust", "-Ob"]
    raw = run(*ann, "--solver", "profile", "-", stdin=(header + line).encode())
    row = records(run(bcf, "view", "-H", "-", stdin=raw))[0]
    assert row[5:7] == ["90", "Test"] and info(row)["AF"] == "0.01,0.12"
    assert "NS_CALL_FRAC" not in info(row) and "NS_QVAL" not in info(row)
    assert [":".join(s[k] for k in ("GT", "DP", "AD")) for s in samples(row)] == cells
    assert info(row)["FIT"] == "SIG_MIN,NO_BACKGROUND"
    assert info(row)["OTHER_FITS"].endswith("|10,.")
    for key in ["QVAL", "QVAL_LO", "QVAL_HI"]:
        assert samples(row)[0][key] == samples(b)[0][key] + ",."
    raw = run(*ann, "-", stdin=(header + line).encode())
    row = records(run(bcf, "view", "-H", "-", stdin=raw))[0]
    assert info(row)["FIT"] == "COMPAT,COMPAT"
    # Compat now satisfies both equations on the first allele while flagging zero background on the second.
    for key in ["SLOPE_RES", "DISP_RES"]:
        value, clean_value = info(row)[key].split(",")
        assert abs(float(value)) < 1e-6 and clean_value != "."
    first, second = info(row)["WARN"].split(",")
    assert first == "SINGLE_SUPPORT/FLAT_PROFILE"
    assert {"ZERO_BACKGROUND", "EXTRA_ROBUST_GL", "SLOPE_RESIDUAL"} <= set(second.split("/"))


def test_sparse():
    # Fix the only nonzero count. Perturb one of the 39 controls by one read.
    header = (
        "##fileformat=VCFv4.3\n##contig=<ID=m,length=3>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Counts">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"M{i}" for i in range(40))
        + "\n"
    )
    for i, dp in enumerate([99, 100, 101], 1):
        cells = ["100:95,5", f"{dp}:{dp},0"] + ["100:100,0"] * 38
        header += f"m\t{i}\t.\tA\tG\t90\tPASS\t.\tDP:AD\t" + "\t".join(cells) + "\n"
    data = header.encode()
    legacy = run(ns, "annotate", "--legacy-model", "-", stdin=data)
    assert legacy == run(ns, "annotate", "--solver", "legacy", "--p-adjust", "bh",
                         "--no-extra-robust", "--extra-min", "0.1", "-", stdin=data)
    assert legacy != run(ns, "annotate", "--solver", "legacy", "-", stdin=data)
    rows = records(run(ns, "annotate", "-", stdin=data))
    assert len(rows) == 3
    for i, row in enumerate(rows):
        f = info(row)
        assert "SINGLE_SUPPORT" in f["WARN"] and abs(float(f["SLOPE_RES"])) < 1e-6
        assert ("DISPERSION_RESIDUAL" in f["WARN"]) == (i == 2)
        assert ("ITER_LIMIT" in f["WARN"]) == (i == 2)
        assert ("FLAT_PROFILE" in f["WARN"]) == (i == 1)
        assert abs(float(samples(row)[0]["QVAL"]) - [100.658, 96.92, 84.5291][i]) < 0.01
    assert abs(float(info(rows[0])["DISP_RES"])) < 1e-6
    assert float(info(rows[2])["DISP_RES"]) < -3e-6
    legacy_rows = records(legacy)
    for i, row in enumerate(legacy_rows):
        assert abs(float(samples(row)[0]["QVAL"]) - [48.5681, 46.2004, 44.0758][i]) < 0.01
    profile = records(run(ns, "annotate", "--solver", "profile", "-", stdin=data))
    assert all("SINGLE_SUPPORT" in info(row)["WARN"] for row in profile)
    assert "FLAT_PROFILE" in info(profile[1])["WARN"]
    assert [info(row)["FIT"] for row in profile] == ["SIG_MIN", "SIG_MIN", "SIG_MAX"]
    mid = samples(profile[1])[0]
    assert float(mid["QVAL_LO"]) < 48 and float(mid["QVAL_HI"]) > 100


def test_split_depth():
    header = (
        "##fileformat=VCFv4.3\n##contig=<ID=m,length=2>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Counts">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"S{i:02}" for i in range(40)) + "\n"
    )
    first = ["1/1:200:1,194,5"] + ["0/1:200:99,100,1"] * 14 + ["0/0:200:199,0,1"] * 25
    second = ["1/1:100:2,98,0"] * 25 + ["0/0:100:99,0,1"] * 14 + ["0/2:100:80,0,20"]
    vcf = (header + "m\t1\t.\tA\tG,T\t.\tPASS\t.\tGT:DP:AD\t" + "\t".join(first) +
           "\nm\t2\t.\tA\tG,T\t.\tPASS\t.\tGT:DP:AD\t" + "\t".join(second) + "\n").encode()
    split = run(bcf, "norm", "-m", "-any", "-", stdin=vcf)
    for mode in ("compat", "legacy", "profile"):
        args = [ns, "annotate", "--solver", mode, "-"]
        unsplit = records(run(*args, stdin=vcf))
        output = run(*args, stdin=split)
        assert b'##needlestackAnnotation=<ID=needlestack,depth="MAX_DP_AD",reference="AD0">' in output
        t = [r for r in records(output) if r[4] == "T"]
        assert len(t) == 2 and float(samples(t[0])[0]["QVAL"]) < 30
        for row, single in zip(unsplit, t):
            assert info(single)["FIT"] == info(row)["FIT"].split(",")[1] != "SKIPPED"
            assert [s["QVAL"].split(",")[1] for s in samples(row)] == [s["QVAL"] for s in samples(single)]
    ad_only = run(ns, "annotate", "--ad-depth", "-", stdin=split)
    assert b'depth="SUM_AD",reference="AD0"' in ad_only
    t = [r for r in records(ad_only) if r[4] == "T"]
    assert float(samples(t[0])[0]["QVAL"]) > 70 and info(t[1])["FIT"] == "SKIPPED"

    prefix = "m\t1\t.\tA\tT\t.\tPASS\t.\t"
    cells = ["0/0:100:99,1"] * 36 + ["0/1:100:80,20"]
    def score(data):
        return records(run(ns, "annotate", "-", stdin=data))[0]

    for missing in (["./.:5:.,.", "./.:5", "./.:5:."], ["./.:0:."] * 3):
        data = (header + prefix + "GT:DP:AD\t" + "\t".join(cells + missing) + "\n").encode()
        got = score(data)
        assert samples(got)[-1]["GT"] == "./."
        assert samples(got)[-1]["DP"] == missing[-1].split(":")[1]
        assert samples(score(run(bcf, "view", "-Ob", "-", stdin=data))) == samples(got)
        expected = [s["QVAL"] for s in samples(got)]
        assert float(expected[36]) > 50
        ad = [s.split(":")[-1] for s in cells] + ["."] * 3
        for h in (header, "".join(x for x in header.splitlines(True) if "ID=DP," not in x)):
            result = score((h + prefix + "AD\t" + "\t".join(ad) + "\n").encode())
            assert [s["QVAL"] for s in samples(result)] == expected
        result = score(data.replace(b":100:", b":.:"))
        assert [s["QVAL"] for s in samples(result)] == expected
    run(ns, "annotate", "-", stdin=data.replace(b"DP,Number=1,Type=Integer", b"DP,Number=1,Type=Float"), ok=False)


def test_descriptors(d, target):
    args = [ns, "annotate", target]
    expected = run(*args)
    sink = d / "redirected.vcf"
    original = target.read_bytes()
    for alias in ("-", "/dev/stdout", "/dev/fd/1", "/proc/self/fd/1"):
        cmd = [ns, "annotate", "-o", alias, target]
        assert run(*cmd) == expected  # pipe
        with sink.open("wb") as stream:
            subprocess.run(cmd, stdout=stream, stderr=subprocess.PIPE, check=True)
        assert sink.read_bytes() == expected
        with target.open("r+b") as stream:
            r = subprocess.run(cmd, stdout=stream, stderr=subprocess.PIPE)
            assert r.returncode and b"would replace input" in r.stderr
    reader, writer = socket.socketpair()
    with reader, writer:
        subprocess.run([ns, "annotate", "-o", "/dev/stdout", target], stdout=writer,
                       stderr=subprocess.PIPE, check=True)
        writer.close()
        assert reader.makefile("rb").read() == expected
    for prefix in ("/dev/fd/", "/proc/self/fd/"):
        def send(stream, *flags, ok=True):
            fd = stream.fileno()
            r = subprocess.run([ns, "annotate", *flags, "-o", prefix + str(fd), target],
                               pass_fds=(fd,), capture_output=True)
            assert (r.returncode == 0) == ok, r.stderr
            return r.stderr

        with sink.open("wb") as stream, subprocess.Popen(["cat"], stdin=subprocess.PIPE, stdout=stream) as pipe:
            send(pipe.stdin)
        assert pipe.returncode == 0 and sink.read_bytes() == expected
        with sink.open("wb") as stream:
            send(stream)
        assert sink.read_bytes() == expected
        sink.write_bytes(b"x" * (len(expected) + 200))
        with sink.open("r+b") as stream:
            assert b"already exists" in send(stream, ok=False)
            send(stream, "--force")
        assert sink.read_bytes() == expected
        sink.write_bytes(b"head" + b"x" * (len(expected) + 200))
        with sink.open("r+b") as stream:
            stream.seek(4)
            send(stream, "--force")
        assert sink.read_bytes() == b"head" + expected
        with sink.open("ab") as stream:
            send(stream, "--force")
        assert sink.read_bytes() == b"head" + expected * 2
        with target.open("r+b") as stream:
            assert b"would replace input" in send(stream, "--force", ok=False)
        reader, writer = socket.socketpair()
        with reader, writer:
            send(writer)
            writer.close()
            assert reader.makefile("rb").read() == expected
    assert target.read_bytes() == original


def test_annotation(d):
    header = (
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=90000>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="counts">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"S{i:02}" for i in range(20))
        + "\n"
    )
    s = ["100:100,0,0"] * 17 + ["100:80,20,0", "100:86,0,14", ".:."]
    row = "chr1\t1\t.\tA\tG,C\t.\tPASS\t.\tDP:AD\t" + "\t".join(s) + "\n"
    inv = (
        "chr1\t2\t.\tT\tC,G\t.\tPASS\t.\tDP:AD\t"
        + "\t".join(["100:0,100,0"] * 19 + ["100:20,60,20"])
        + "\n"
    )
    data = (header + row + inv).encode()
    args = [ns, "annotate", "-t", "2"]
    out = records(run(*args, "-", stdin=data))
    # Removing a previous run's annotation tags can leave its metadata behind.
    for key in ("needlestackModel", "needlestackAnnotation"):
        stale = f'##{key}=<ID=needlestack,solver="profile">\n'.encode()
        run(*args, "-", stdin=data.replace(b"#CHROM", stale + b"#CHROM"), ok=False)
    run(*args, "-o", os.devnull, "-", stdin=data)
    target = d / "scored.vcf"
    target.write_bytes(data)
    test_descriptors(d, target)
    run(*args, "--force", "-o", target, target, ok=False)
    broken = data.replace(b"100:80,20,0", b"100:80,-1,0")
    run(*args, "--force", "-o", target, "-", stdin=broken, ok=False)
    assert target.read_bytes() == data and not list(d.glob("scored.vcf.tmp.*"))
    run(*args, "--force", "-o", target, "-", stdin=data)
    assert records(target.read_bytes()) == out
    assert len(out) == 2 and out[0][4] == "G,C"
    assert all(float(x) > 0 for x in info(out[0])["ERR"].split(","))
    assert float(samples(out[0])[17]["QVAL"].split(",")[0]) > 50
    assert float(samples(out[0])[18]["QVAL"].split(",")[1]) > 50
    inverted, other_flags = info(out[1])["WARN"].split(",")
    assert {"INV_REF", "SINGLE_SUPPORT"} <= set(inverted.split("/"))
    assert "SINGLE_SUPPORT" in other_flags and "INV_REF" not in other_flags
    assert samples(out[1])[0]["QVAL"].startswith(".,")
    assert samples(out[1])[0]["QVAL_INV"].endswith(",.")
    # Forty samples with and without a single background error, in both orientations.
    wide = header.rstrip() + "\t" + "\t".join(f"S{i}" for i in range(20, 40)) + "\n"
    for inverted in (False, True):
        for noise in (0, 1):
            counts = [50] * 8 + [noise] + [0] * 31
            if inverted:
                counts = [100 - k for k in counts]
            cells = "\t".join(f"100:{100-k},{k}" for k in counts)
            site = f"chr1\t2\t.\tT\tC\t.\tPASS\t.\tDP:AD\t{cells}\n"
            opts = [*args, "--extra-robust"]
            scored = records(run(*opts, "-", stdin=(wide + site).encode()))[0]
            key = "QVAL_INV" if inverted else "QVAL"
            assert all(float(s[key]) >= 50 for s in samples(scored)[:8])
            assert ("ZERO_BACKGROUND" in info(scored)["WARN"]) == (noise == 0)
            if not noise:
                failed = records(run(*opts, "--solver", "profile", "-", stdin=(wide + site).encode()))[0]
                assert info(failed)["FIT"] == "NO_BACKGROUND"
    # Missing AD in every sample is stored as Number=1, including in BCF.
    empty = "chr1\t3\t.\tA\tG,T\t.\tPASS\t.\tDP:AD\t" + "\t".join([".:.", "5:."] * 10) + "\n"
    no_dp = (header + empty).encode()
    for uncov in [no_dp, run(bcf, "view", "-Ob", "-", stdin=no_dp)]:
        site = records(run(*args, "-", stdin=uncov))[0]
        assert info(site)["WARN"] == "NO_FIT,NO_FIT"
        assert samples(site)[0]["QVAL"] == ".,."
    # Exercise buffer reuse and deterministic ordering in a second batch.
    many = (header + row * 1024 + inv).encode()
    expected = run(ns, "annotate", "-", stdin=many)
    assert run(*args, "-", stdin=many) == expected
    for fmt in ("-Oz", "-Ob"):
        encoded = run(bcf, "view", fmt, "-", stdin=many)
        threaded = [ns, "annotate", "--io-threads", "1"]
        run(*threaded, "-t", "1", fmt, "-", stdin=encoded, ok=False)
        for threads in ("2", "4"):
            got = run(*threaded, "-t", threads, fmt, "-", stdin=encoded)
            assert records(run(bcf, "view", "-H", "-", stdin=got)) == records(expected)
    run(*threaded, "-t", "4", "-", stdin=data, ok=False)
    raw = run(bcf, "view", "-Ob", "-", stdin=data)
    assert records(run(bcf, "view", "-H", "-", stdin=run(*args, "-Ob", "-", stdin=raw))) == out
    # Non-informative depth cannot be assigned to REF. Correct only the model input.
    def score(data, *flags):
        line = "chr1\t2\t.\tT\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(data) + "\n"
        return records(run(*args, *flags, "-", stdin=(header + line).encode()))[0]

    test = score(["100:0,90"] * 19 + ["100:15,85"])
    assert samples(test)[0]["DP"] == "100"
    same_ref = score(["100:0,100"] * 19 + ["100:15,85"])
    assert samples(test)[-1]["QVAL_INV"] == samples(same_ref)[-1]["QVAL_INV"] != "."
    old = score(["100:0,90"] * 19 + ["100:15,85"], "--ad-depth")
    assert abs(float(samples(old)[-1]["QVAL_INV"]) - 342.887) < .01
    old_bh = score(["100:0,90"] * 19 + ["100:15,85"], "--ad-depth", "--p-adjust", "bh")
    assert abs(float(samples(old_bh)[-1]["QVAL_INV"]) - 329.876) < .01
    old_legacy = score(["100:0,90"] * 19 + ["100:15,85"], "--ad-depth", "--legacy-model")
    assert abs(float(samples(old_legacy)[-1]["QVAL_INV"]) - 331.177) < .01
    greater = score(["100:100,0"] * 19 + ["25:12,15"])
    matched = score(["100:100,0"] * 19 + ["27:12,15"])
    assert samples(greater)[-1]["QVAL"] == samples(matched)[-1]["QVAL"] != "."
    assert samples(greater)[-1]["DP"] == "25" and samples(greater)[-1]["AD"] == "12,15"
    for bad in (
        row.replace("100:80,20,0", "100:2147483647,42,0"),
        row.replace("100:80,20,0", "100:-1,1,0"),
        row.replace("100:80,20,0", "-1:80,20,0"),
        row.replace("100:80,20,0", "100:50,.,0"),
        row.replace("100:80,20,0", "0:0,.,0"),
        row.replace("DP:AD", "DP:XY"),
        empty.replace("5:.", "0:0"),
    ):
        run(*args, "-o", d / "broken.bcf", "-", stdin=(header + bad).encode(), ok=False)
        assert not list(d.glob("broken.bcf*"))
    run(*args, "-", stdin=run(*args, "-", stdin=data), ok=False)


def test_v2_contracts(d):
    # #130 binomial LLR genotype dosage, --legacy-model precedence, annotate --legacy-gt rejection,
    # and multi-tile 2D (tile, sample) threading bit-identity across 65kb tiles + --shard.
    seq = "A" * 200000
    ref = d / "v2.fa"
    ref.write_text(">m\n" + seq + "\n")
    run(sam, "faidx", ref)
    files = []
    # Positions: 10 (8/10 ALT), 30 (9/10 ALT), 50 (INV_REF 8/10 REF), 70 (INV_REF 9/10 REF),
    # plus variants in tiles 2 and 3 (70000 and 140000) for multi-tile threading + sharding.
    sites = [(1, 8, 2), (21, 9, 1), (41, 2, 8), (61, 1, 9)]
    for i in range(20):
        bam = d / f"V{i:02}.bam"
        lines = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:m\tLN:{len(seq)}\n@RG\tID:r\tSM:V{i:02}\n"]
        for start, ao_s0, alt_other in sites:
            ao = ao_s0 if i == 0 else (10 if alt_other > 5 else 0)
            for j in range(10):
                base = "C" if j < ao else "A"
                s = "A" * 9 + base + "A" * 10
                lines.append(
                    f"r{len(lines)}\t{16 * (j % 2)}\tm\t{start}\t60\t20M\t*\t0\t0\t{s}\t{'I'*20}\tRG:Z:r\n"
                )
        for pos in (70000, 140000):
            for j in range(20):
                base = "G" if (i == 0 and j < 10) else "A"
                s = "A" * 9 + base + "A" * 10
                lines.append(
                    f"r{len(lines)}\t{16 * (j % 2)}\tm\t{pos - 9}\t60\t20M\t*\t0\t0\t{s}\t{'I'*20}\tRG:Z:r\n"
                )
        run(sam, "view", "-b", "-o", bam, "-", stdin="".join(lines).encode())
        run(sam, "index", bam)
        files.append(bam)

    gt_args = [ns, "call", "-f", ref, "-B", "--min-dp", "1", "-r", "m:1-80"]
    default_vcf = run(*gt_args, *files)
    default_rows = records(default_vcf)
    assert [(r[1], samples(r)[0]["GT"]) for r in default_rows] == [
        ("10", "0/1"),
        ("30", "1/1"),
        ("50", "0/1"),
        ("70", "0/0"),
    ]
    for flag in ("--legacy-gt", "--legacy-model"):
        legacy_rows = records(run(*gt_args, flag, *files))
        assert [(r[1], samples(r)[0]["GT"]) for r in legacy_rows] == [
            ("10", "1/1"),
            ("30", "1/1"),
            ("50", "0/0"),
            ("70", "0/0"),
        ]

    # --legacy-model order-independent precedence on call and annotate, and annotate --legacy-gt rejection.
    a = run(*gt_args, "--min-qval", "70", "--legacy-model", *files)
    b = run(*gt_args, "--legacy-model", "--min-qval", "70", *files)
    assert a == b
    assert b'##needlestackCall=<ID=needlestack,minQVAL="70",' in a
    assert b',solver="legacy",p_adjust="bh">' in a
    assert b',legacyGT="1">' in a

    ann_in = (
        "##fileformat=VCFv4.3\n##contig=<ID=m,length=100>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Counts">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"V{i:02}" for i in range(20))
        + "\nm\t10\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
        + "\t".join(["100:90,10"] + ["100:100,0"] * 19)
        + "\n"
    ).encode()
    ann_a = run(ns, "annotate", "--legacy-model", "-", stdin=ann_in)
    assert b',extraRobust="0",extraAF="0.2",extraMin="0.1",extraMax="0.5",solver="legacy",p_adjust="bh">' in ann_a
    ann_b = run(ns, "annotate", "--p-adjust", "none", "--legacy-model", "-", stdin=ann_in)
    ann_c = run(ns, "annotate", "--legacy-model", "--p-adjust", "none", "-", stdin=ann_in)
    assert ann_b == ann_c and b',solver="legacy",p_adjust="none">' in ann_b
    rej = subprocess.run([ns, "annotate", "--legacy-gt", "-"], input=ann_in, capture_output=True)
    assert rej.returncode == 2 and b"calling option used with annotate" in rej.stderr

    # Genuine multi-tile 2D (tile, sample) batching across four widely separated
    # BED targets (nt = 4 > 1), mixed BAM/CRAM inputs, overlapping mates,
    # insertions, live/disabled BAQ, depth caps, constrained RLIMIT_NOFILE, and
    # missing-contig worker error propagation.
    import resource

    sparse_bed = d / "sparse_tiles.bed"
    sparse_bed.write_text("m\t0\t120\nm\t9980\t10100\nm\t69980\t70100\nm\t139980\t140100\n")
    mixed, all_crams = [], []
    for i in range(20):
        extra_sam = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:m\tLN:{len(seq)}\n@RG\tID:r\tSM:M{i:02}\n"]
        # Tile 1 (pos 15 SNV via overlapping proper-pair mates) + Tile 2 (pos 10000 insertion)
        # + Tile 3 (pos 70000 SNV) + Tile 4 (pos 140000 SNV)
        for j in range(18):
            b15 = "T" if (i == 0 and j < 10) else "A"
            s1 = "A" * 14 + b15 + "A" * 15
            extra_sam.append(f"p{j}\t99\tm\t1\t60\t30M\t=\t10\t39\t{s1}\t{'I'*30}\tRG:Z:r\n")
        for j in range(18):
            b15 = "T" if (i == 0 and j < 10) else "A"
            s2 = "A" * 5 + b15 + "A" * 24
            extra_sam.append(f"p{j}\t147\tm\t10\t60\t30M\t=\t1\t-39\t{s2}\t{'I'*30}\tRG:Z:r\n")
        for j in range(20):
            cig = "10M2I10M" if (i == 1 and j < 11) else "20M"
            sq = ("A" * 10 + "CG" + "A" * 10) if cig == "10M2I10M" else ("A" * 20)
            extra_sam.append(f"ins{j}\t{16*(j%2)}\tm\t9991\t60\t{cig}\t*\t0\t0\t{sq}\t{'I'*len(sq)}\tRG:Z:r\n")
        for pos in (70000, 140000):
            for j in range(20):
                base = "G" if (i == 0 and j < 12) else "A"
                sq = "A" * 9 + base + "A" * 10
                extra_sam.append(f"w{pos}_{j}\t{16*(j%2)}\tm\t{pos-9}\t60\t20M\t*\t0\t0\t{sq}\t{'I'*20}\tRG:Z:r\n")
        sam_bytes = "".join(extra_sam).encode()
        cram_p = d / f"M{i:02}.cram"
        run(sam, "view", "-C", "-T", ref, "-o", cram_p, "-", stdin=sam_bytes)
        run(sam, "index", cram_p)
        all_crams.append(cram_p)
        if i % 2 == 0:
            bam_p = d / f"M{i:02}.bam"
            run(sam, "view", "-b", "-o", bam_p, "-", stdin=sam_bytes)
            run(sam, "index", bam_p)
            mixed.append(bam_p)
        else:
            mixed.append(cram_p)

    for extra_flags in (["-B"], [], ["-d", "12"]):
        mt_cmd = [ns, "call", "-f", ref, "-L", sparse_bed, "--min-dp", "1", *extra_flags]
        ref_out = run(*mt_cmd, "-t", "1", *mixed)
        for threads in ("4", "32"):
            assert ref_out == run(*mt_cmd, "-t", threads, *mixed)
        sharded = [r for k in range(1, 5) for r in records(run(*mt_cmd, "-t", "4", "--shard", f"{k}/4", *mixed))]
        assert sharded == records(ref_out)

    # M1 regression: 20 pure CRAMs at -t 32 under soft=64 / hard=155 descriptors across nt=4 tiles.
    soft_prev, hard_prev = resource.getrlimit(resource.RLIMIT_NOFILE)
    if hard_prev >= 155:
        cram_t1 = run(ns, "call", "-f", ref, "-L", sparse_bed, "--min-dp", "1", "-B", "-t", "1", *all_crams)
        cram_out = d / "cram_fd.vcf"
        proc = subprocess.run(
            [ns, "call", "-f", ref, "-L", sparse_bed, "--min-dp", "1", "-B", "-t", "32", "-o", cram_out, *all_crams],
            preexec_fn=lambda: resource.setrlimit(resource.RLIMIT_NOFILE, (min(64, soft_prev), 155)),
            capture_output=True,
        )
        assert proc.returncode == 0, proc.stderr.decode()
        assert cram_out.read_bytes() == cram_t1

    # Missing-contig error inside 2D multi-tile worker propagates cleanly without partial output.
    bad_sam = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:other\tLN:1000\n@RG\tID:r\tSM:BAD\n".encode()
    bad_bam = d / "BAD.bam"
    run(sam, "view", "-b", "-o", bad_bam, "-", stdin=bad_sam)
    run(sam, "index", bad_bam)
    partial = d / "should_not_exist.vcf"
    bad_proc = subprocess.run(
        [ns, "call", "-f", ref, "-L", sparse_bed, "-t", "8", "-o", partial, *mixed[:19], bad_bam],
        capture_output=True,
    )
    assert bad_proc.returncode != 0 and not partial.exists()


def test_overlap_modes(d):
    # Exercise --overlap-mode htslib|discard-discordant|independent across CLI
    # conflicts, unequal qualities, both strand orientations, -Q 0, ambiguous
    # templates, deletions/refskips/indel junctions, depth caps + mixed replay,
    # BAQ modes (stored BQ, -E, -B), tile boundaries (65536/65537), and shards.
    sub = d / "overlap_modes"
    sub.mkdir()
    ref_len = 131072
    rng = random.Random(20261219)
    # Keep fixed homopolymer-free A/C/G/T blocks around test loci and the 65536 boundary,
    # except a deliberate poly-A tract at 885..896 for testing fresh BAQ (-E) realignment penalty.
    seq_list = [rng.choice("ACGT") for _ in range(ref_len)]
    for p0 in range(0, 1200):
        seq_list[p0] = "ACGT"[p0 % 4]
    for p0 in range(884, 896):
        seq_list[p0] = "A"
    for p0 in range(65480, 65600):
        seq_list[p0] = "ACGT"[p0 % 4]
    seq = "".join(seq_list)
    ref = sub / "ref.fa"
    ref.write_text(">m\n" + seq + "\n")
    run(sam, "faidx", ref)

    def alt_at(pos1, step=1):
        r = seq[pos1 - 1]
        return "ACGT"[("ACGT".index(r) + step) % 4]

    def mut(start1, length, edits):
        arr = list(seq[start1 - 1 : start1 - 1 + length])
        for p1, ch in edits.items():
            arr[p1 - start1] = ch
        return "".join(arr)

    bams = []
    for i in range(12):
        hdr = (
            f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:m\tLN:{ref_len}\n"
            f"@RG\tID:r\tSM:O{i:02}\n@RG\tID:r2\tSM:O{i:02}\n"
        )
        lines = []

        def add(qname, flag, pos1, cigar, rnext, pnext, tlen, bases, quals, rg="r", extra=""):
            tag_rg = f"\tRG:Z:{rg}" if rg is not None else ""
            lines.append(
                f"{qname}\t{flag}\tm\t{pos1}\t60\t{cigar}\t{rnext}\t{pnext}\t{tlen}\t{bases}\t{quals}{tag_rg}{extra}\n"
            )

        # Baseline non-overlapping depth=40 across 1..1100 and 65500..65580 in every sample.
        for block_start in (1, 60, 120, 180, 240, 300, 360, 420, 480, 540, 600, 660, 720, 780, 840, 900, 65501):
            bs = seq[block_start - 1 : block_start - 1 + 80]
            for j in range(36):
                add(f"bg_{block_start}_{j}", 16 * (j % 2), block_start, "80M", "*", 0, 0, bs, "I" * 80)

        if i == 0:
            # 1) Pos 30, 35, 40, 42, 45: discordant & concordant valid pairs with unequal qualities and both strand winners.
            #    Pos 30: R1 fwd (99, +) Q=40 ALT, R2 rev (147, -) Q=18 (<25) REF -> htslib keeps fwd ALT (SAF=10, SAR=0), dd drops both.
            #    Pos 35: R1 fwd (99, +) Q=18 (<25) REF, R2 rev (147, -) Q=40 ALT -> htslib keeps rev ALT (SAF=0, SAR=10), dd drops both.
            #    Pos 40: concordant valid pair with Q1=16 + Q2=16 (each <25, HTSlib sum 32 >= 25) supporting ALT!
            #    Pos 42: concordant ALT with left rev (147, -) & right fwd (99, +) -> HTSlib concordant winner is right fwd + (SAF=10, SAR=0).
            #    Pos 45: concordant ALT with left fwd (99, +) & right rev (147, -) -> HTSlib concordant winner is right rev - (SAF=0, SAR=10).
            a30, a35, a40, a42, a45 = alt_at(30), alt_at(35), alt_at(40), alt_at(42), alt_at(45)
            for j in range(10):
                s1 = mut(15, 35, {30: a30, 40: a40, 45: a45})
                q1 = list("I" * 35)
                q1[40 - 15] = "1"  # Phred 16
                q1[45 - 15] = "3"  # Phred 18
                s2 = mut(20, 35, {40: a40, 45: a45})
                q2 = list("I" * 35)
                q2[30 - 20] = "3"  # Phred 18
                q2[40 - 20] = "1"  # Phred 16
                add(f"d_fwd_{j}", 99, 15, "35M", "=", 20, 40, s1, "".join(q1))
                add(f"d_fwd_{j}", 147, 20, "35M", "=", 15, -40, s2, "".join(q2))

                sr1 = mut(16, 35, {35: a35, 42: a42})
                qr1 = list("I" * 35)
                qr1[42 - 16] = "3"  # Phred 18 on left rev ALT at Pos 42
                sr2 = mut(21, 35, {42: a42})
                qr2 = list("I" * 35)
                qr2[35 - 21] = "3"  # Phred 18 on right fwd REF at Pos 35 (loses to left rev Q=40 ALT)
                add(f"d_rev_{j}", 147, 16, "35M", "=", 21, 40, sr1, "".join(qr1))
                add(f"d_rev_{j}", 99, 21, "35M", "=", 16, -40, sr2, "".join(qr2))

            # 2) Pos 150: Q=0 discordant pair + Q=0 concordant pair + Q=0 singleton (for -Q 0 test).
            a150 = alt_at(150)
            add("q0_disc", 99, 140, "25M", "=", 145, 30, mut(140, 25, {150: a150}), "!" * 25)
            add("q0_disc", 147, 145, "25M", "=", 140, -30, mut(145, 25, {}), "!" * 25)
            add("q0_conc", 99, 140, "25M", "=", 145, 30, mut(140, 25, {150: a150}), "!" * 25)
            add("q0_conc", 147, 145, "25M", "=", 140, -30, mut(145, 25, {150: a150}), "!" * 25)
            add("q0_solo", 0, 140, "25M", "*", 0, 0, mut(140, 25, {150: a150}), "!" * 25)

            # 3) Ambiguous / invalid pair fallbacks (each must match htslib, NOT be discarded):
            #    Pos 210: count == 3 alignments sharing QNAME.
            a210 = alt_at(210)
            add("amb_gt2", 99, 200, "25M", "=", 205, 30, mut(200, 25, {210: a210}), "I" * 25)
            add("amb_gt2", 147, 205, "25M", "=", 200, -30, mut(205, 25, {}), "5" * 25)
            add("amb_gt2", 99 | 2048, 202, "25M", "=", 205, 28, mut(202, 25, {}), "5" * 25)
            #    Pos 270: 2 alignments where second is supplementary (2048).
            a270 = alt_at(270)
            add("amb_supp", 99, 260, "25M", "=", 265, 30, mut(260, 25, {270: a270}), "I" * 25)
            add("amb_supp", 147 | 2048, 265, "25M", "=", 260, -30, mut(265, 25, {}), "5" * 25)
            #    Pos 330: same READ1 flag on both mates (and R1|R2 malformed flag at Pos 335).
            a330, a335 = alt_at(330), alt_at(335)
            add("amb_r11", 99, 320, "25M", "=", 325, 30, mut(320, 25, {330: a330}), "I" * 25)
            add("amb_r11", 83, 325, "25M", "=", 320, -30, mut(325, 25, {}), "5" * 25)
            add("amb_r12both", 99 | 128, 320, "25M", "=", 325, 30, mut(320, 25, {335: a335}), "I" * 25)
            add("amb_r12both", 147, 325, "25M", "=", 320, -30, mut(325, 25, {}), "5" * 25)
            #    Pos 390: non-reciprocal mpos (pnext points to 386 instead of 385).
            a390 = alt_at(390)
            add("amb_mpos", 99, 380, "25M", "=", 386, 30, mut(380, 25, {390: a390}), "I" * 25)
            add("amb_mpos", 147, 385, "25M", "=", 380, -30, mut(385, 25, {}), "5" * 25)
            #    Pos 450: RG mismatch (r vs r2), Pos 455: one RG missing (r vs None), Pos 460: N base vs ALT,
            #    Pos 490: QNAME=* missing template identity (must NOT be paired or counted as ambiguous QNAME).
            a450, a455, a460, a490 = alt_at(450), alt_at(455), alt_at(460), alt_at(490)
            add("amb_rg", 99, 440, "30M", "=", 445, 35, mut(440, 30, {450: a450}), "I" * 30, rg="r")
            add("amb_rg", 147, 445, "30M", "=", 440, -35, mut(445, 30, {}), "5" * 30, rg="r2")
            add("amb_rg1", 99, 440, "30M", "=", 445, 35, mut(440, 30, {455: a455}), "I" * 30, rg="r")
            add("amb_rg1", 147, 445, "30M", "=", 440, -35, mut(445, 30, {}), "5" * 30, rg=None)
            add("amb_n", 99, 440, "30M", "=", 445, 35, mut(440, 30, {460: a460}), "I" * 30)
            add("amb_n", 147, 445, "30M", "=", 440, -35, mut(445, 30, {460: "N"}), "5" * 30)
            add("*", 99, 480, "18M", "=", 482, 20, mut(480, 18, {490: a490}), "I" * 18)
            add("*", 147, 482, "18M", "=", 480, -20, mut(482, 18, {}), "5" * 18)

            # 4) Deletions, refskips, and indel junctions (500..650):
            #    Pos 505: concordant 2D deletion carried by both mates -> AO == 6 in both modes.
            #    Pos 511: deleted on R1 (11M2D13M anchored at 510) while R2 carries ALT -> is_del is not
            #    aligned-base discordance, so discard-discordant matches htslib identically!
            a511 = alt_at(511)
            for j in range(6):
                rc1 = seq[495 - 1 : 505] + seq[507:520]  # 11M2D13M anchored at 505, deletes 506..507
                rc2 = seq[499 - 1 : 505] + seq[507:522]  # 7M2D15M anchored at 505, deletes 506..507
                add(f"del_conc_{j}", 99, 495, "11M2D13M", "=", 499, 28, rc1, "I" * 24)
                add(f"del_conc_{j}", 147, 499, "7M2D15M", "=", 495, -28, rc2, "3" * 22)
                r1_del = seq[500 - 1 : 510] + seq[512:525]  # 11M2D13M anchored at 510, deletes 511..512
                add(f"del_ov_{j}", 99, 500, "11M2D13M", "=", 504, 26, r1_del, "3" * 24)
                add(f"del_ov_{j}", 147, 504, "21M", "=", 500, -26, mut(504, 21, {511: a511}), "I" * 21)
            #    Pos 570: R1 has REF + 2I ("GT") insertion (Q=40), R2 has discordant ALT at 570 (Q=18) ->
            #    discard-discordant must drop BOTH the SNV base AND the +2GT junction evidence at 570!
            #    Pos 580: R1 has REF + 2I ("CA") insertion (Q=40), R2 has concordant REF at 580 (Q=18) ->
            #    discard-discordant keeps both SNV REF and the +2CA insertion identically to htslib!
            a570 = alt_at(570)
            for j in range(8):
                r1_d = seq[560 - 1 : 570] + "GT" + seq[570 : 585]  # 11M2I15M anchored at 570
                add(f"j_disc_{j}", 99, 560, "11M2I15M", "=", 564, 26, r1_d, "I" * 28)
                add(f"j_disc_{j}", 147, 564, "21M", "=", 560, -26, mut(564, 21, {570: a570}), "3" * 21)

                r1_c = seq[570 - 1 : 580] + "CA" + seq[580:595]  # 11M2I15M anchored at 580
                r2_c = seq[574 - 1 : 580] + "CA" + seq[580:595]  # 7M2I15M anchored at 580
                add(f"j_conc_{j}", 99, 570, "11M2I15M", "=", 574, 26, r1_c, "I" * 28)
                add(f"j_conc_{j}", 147, 574, "7M2I15M", "=", 570, -26, r2_c, "3" * 24)

            #    Pos 630: discordant valid pair + 3rd supplementary record with 10N refskip jumping over 630 ->
            #    refskip is not an aligned base at 630, so the discordant valid pair is still discarded!
            #    Pos 640 & 645: discordant valid pair + 3rd supplementary record carrying N (at 640) or IUPAC 'R' (at 645) ->
            #    ambiguous base is excluded before QNAME grouping, so the discordant valid pair is still discarded!
            #    Pos 680 & 685: identical mate start positions (mpos == pos = 670 / 671), discordant at 680 & concordant Q16+Q16 at 685!
            a630, a640, a645 = alt_at(630), alt_at(640), alt_at(645)
            for j in range(5):
                add(f"sk_disc_{j}", 99, 620, "28M", "=", 624, 32, mut(620, 28, {630: a630, 640: a640, 645: a645}), "I" * 28)
                add(f"sk_disc_{j}", 147, 624, "28M", "=", 620, -32, mut(624, 28, {}), "3" * 28)
                sk_b = seq[614:624] + mut(635, 14, {640: "N", 645: "R"})  # 10M10N14M skips 625..634, has N at 640 & R at 645
                add(f"sk_disc_{j}", 99 | 2048, 615, "10M10N14M", "=", 624, 34, sk_b, "3" * 24)
            a680, a685 = alt_at(680), alt_at(685)
            for j in range(8):
                add(f"eq_disc_{j}", 99, 670, "25M", "=", 670, 25, mut(670, 25, {680: a680}), "I" * 25)
                add(f"eq_disc_{j}", 147, 670, "25M", "=", 670, -25, mut(670, 25, {}), "3" * 25)
                qc_eq = list("I" * 25)
                qc_eq[685 - 671] = "1"  # Phred 16 -> concordant sum 32 >= 25
                add(f"eq_conc_{j}", 99, 671, "25M", "=", 671, 25, mut(671, 25, {685: a685}), "".join(qc_eq))
                add(f"eq_conc_{j}", 147, 671, "25M", "=", 671, -25, mut(671, 25, {685: a685}), "".join(qc_eq))

            # 5) Pos 700..760: Genuine mid-tile pileup batch drain (paused=true -> bam_mplp_reset) BEFORE
            #    subsequent mixed contiguous + overlapping reads:
            #    - 25,001 overlapping pairs at 700..717 + unpaired 1M1I1M at 718 (50,003 pileup records),
            #    - trigger read pair at 719..728 (pos 719 >= pending_end 718 -> triggers paused=true & bam_mplp_reset!),
            #    - 36 baseline contiguous 80M REF reads at 720..799 (consumed via contiguous() in batch 2),
            #    - 300 discordant valid pairs at 730..754 + 14 concordant ALT pairs at 732..756 + 1 ambiguous RG-mismatch pair at 734..758.
            for j in range(25001):
                add(f"pre_drain_{j}", 99, 700, "18M", "=", 701, 19, seq[699:717], "I" * 18)
                add(f"pre_drain_{j}", 147, 701, "17M", "=", 700, -19, seq[700:717], "I" * 17)
            add("batch_stop", 0, 718, "1M1I1M", "*", 0, 0, "AGA", "!!!")
            add("drain_trig", 99, 719, "10M", "=", 720, 11, seq[718:728], "I" * 10)
            add("drain_trig", 147, 720, "9M", "=", 719, -11, seq[719:728], "I" * 9)
            a740 = alt_at(740)
            for j in range(300):
                add(f"cap_disc_{j}", 99, 730, "25M", "=", 731, 26, mut(730, 25, {740: a740}), "I" * 25)
                add(f"cap_disc_{j}", 147, 731, "25M", "=", 730, -26, mut(731, 25, {}), "3" * 25)
            for j in range(14):
                add(f"cap_conc_{j}", 99, 732, "25M", "=", 733, 26, mut(732, 25, {740: a740}), "I" * 25)
                add(f"cap_conc_{j}", 147, 733, "25M", "=", 732, -26, mut(733, 25, {740: a740}), "I" * 25)
            add("cap_ambrg", 99, 734, "25M", "=", 735, 26, mut(734, 25, {}), "I" * 25, rg="r")
            add("cap_ambrg", 147, 735, "25M", "=", 734, -26, mut(735, 25, {}), "I" * 25, rg="r2")

            # 6) Pos 855, 860, 895: BAQ interaction across stored BQ:Z:, fresh BAQ (-E), and disabled BAQ (-B).
            #    HTSlib subtracts (ord(BQ) - 64) from raw base quality: '@' (64) is offset 0 (no penalty),
            #    while 'Z' (90) subtracts 26!
            #    - Pos 855 (clean ACGT context): concordant ALT pair with raw Q=24 ('9', sum 48 >= 25) and stored BQ:Z:'Z'*25 (-26 -> Q=0).
            #      Default stored BQ -> AO=0; -E fresh BAQ (offset 0 in clean context) -> AO=6; -B disabled -> AO=6!
            #    - Pos 860: discordant valid pair with stored BQ:Z:'@'*25 (offset 0, raw Q=30 '?' vs Q=20 '5') -> AO=0 in all BAQ modes under dd!
            #    - Pos 895 (inside poly-A 885..896 adjacent to 1bp deletion): concordant C ALT pair at 895 on 11M1D13M reads with raw Q=16 ('1', sum 32 >= 25)
            #      and stored BQ:Z:'@'*24 (offset 0). Default stored BQ -> AO=6; -B disabled -> AO=6; -E fresh BAQ penalizes poly-A indel alignment -> AO=0!
            a855, a860 = alt_at(855), alt_at(860)
            for j in range(6):
                add(
                    f"baq_c855_{j}", 99, 845, "25M", "=", 847, 27,
                    mut(845, 25, {855: a855}), "9" * 25, extra="\tBQ:Z:" + ("Z" * 25),
                )
                add(
                    f"baq_c855_{j}", 147, 847, "25M", "=", 845, -27,
                    mut(847, 25, {855: a855}), "9" * 25, extra="\tBQ:Z:" + ("Z" * 25),
                )
                add(
                    f"baq_disc_{j}", 99, 850, "25M", "=", 852, 27,
                    mut(850, 25, {860: a860}), "?" * 25, extra="\tBQ:Z:" + ("@" * 25),
                )
                add(
                    f"baq_disc_{j}", 147, 852, "25M", "=", 850, -27,
                    mut(852, 25, {}), "5" * 25, extra="\tBQ:Z:" + ("@" * 25),
                )
                # Poly-A 885..896: 10M1D14M starting at 883 deletes A at 893 and carries C mismatch at 895 (qpos 11 in R1, 9 in R2)
                p_r1 = seq[882:892] + mut(894, 14, {895: "C"})
                p_r2 = seq[884:892] + mut(894, 16, {895: "C"})
                add(
                    f"baq_poly_{j}", 99, 883, "10M1D14M", "=", 885, 25,
                    p_r1, "1" * 24, extra="\tBQ:Z:" + ("@" * 24),
                )
                add(
                    f"baq_poly_{j}", 147, 885, "8M1D16M", "=", 883, -25,
                    p_r2, "1" * 24, extra="\tBQ:Z:" + ("@" * 24),
                )

            # 7) Native tile boundary 65536 (end of tile 1) & 65537 (start of tile 2):
            #    8 discordant pairs + 9 concordant ALT2 pairs straddling 65536..65537.
            a65536_1, a65536_2 = alt_at(65536, 1), alt_at(65536, 2)
            a65537_1, a65537_2 = alt_at(65537, 1), alt_at(65537, 2)
            for j in range(8):
                add(
                    f"tb_disc_{j}", 99, 65520, "30M", "=", 65525, 35,
                    mut(65520, 30, {65536: a65536_1, 65537: a65537_1}), "I" * 30,
                )
                add(
                    f"tb_disc_{j}", 147, 65525, "30M", "=", 65520, -35,
                    mut(65525, 30, {}), "3" * 30,
                )
            for j in range(9):
                add(
                    f"tb_conc_{j}", 99, 65521, "30M", "=", 65526, 35,
                    mut(65521, 30, {65536: a65536_2, 65537: a65537_2}), "I" * 30,
                )
                add(
                    f"tb_conc_{j}", 147, 65526, "30M", "=", 65521, -35,
                    mut(65526, 30, {65536: a65536_2, 65537: a65537_2}), "I" * 30,
                )

        # Coordinate-sort via samtools sort so mixed start positions are valid indexed BAMs.
        unsorted = (hdr + "".join(lines)).encode()
        bam = sub / f"O{i:02}.bam"
        p_view = subprocess.Popen([sam, "view", "-u", "-"], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
        p_sort = subprocess.Popen([sam, "sort", "-o", str(bam), "-"], stdin=p_view.stdout, stderr=subprocess.PIPE)
        p_view.stdout.close()
        p_view.stdin.write(unsorted)
        p_view.stdin.close()
        _, err_s = p_sort.communicate()
        assert p_view.wait() == 0 and p_sort.returncode == 0, err_s.decode()
        run(sam, "index", bam)
        bams.append(bam)

    # A. CLI option aliases, VCF header provenance, annotate rejection, and order-independent conflicts.
    base_cmd = [ns, "call", "-f", ref, "-B", "-Q", "25", "-r", "m:1-100", "--all-snvs"]
    out_default = run(*base_cmd, *bams)
    out_hts = run(*base_cmd, "--overlap-mode", "htslib", *bams)
    assert out_default == out_hts
    assert b',dedupOverlap="1",overlapMode="htslib",' in out_default

    out_x = run(*base_cmd, "-x", *bams)
    for alias in (
        ["--count-overlaps"],
        ["--overlap-mode", "independent"],
        ["-x", "--overlap-mode", "independent"],
        ["--overlap-mode", "independent", "--count-overlaps"],
    ):
        assert run(*base_cmd, *alias, *bams) == out_x
    assert b',dedupOverlap="0",overlapMode="independent",' in out_x

    out_dd = run(*base_cmd, "--overlap-mode", "discard-discordant", *bams)
    assert out_dd == run(*base_cmd, "--overlap-mode", "discard-discordant", "--overlap-mode", "discard-discordant", *bams)
    assert b',dedupOverlap="1",overlapMode="discard-discordant",' in out_dd

    for bad_opts in (
        ["-x", "--overlap-mode", "htslib"],
        ["--overlap-mode", "htslib", "-x"],
        ["--count-overlaps", "--overlap-mode", "discard-discordant"],
        ["--overlap-mode", "discard-discordant", "--count-overlaps"],
        ["--overlap-mode", "htslib", "--overlap-mode", "discard-discordant"],
        ["--overlap-mode", "discard-discordant", "--overlap-mode", "htslib"],
        ["--overlap-mode", "independent", "--overlap-mode", "htslib"],
        ["--overlap-mode", "htslib", "--overlap-mode", "independent"],
        ["--overlap-mode", "independent", "--overlap-mode", "discard-discordant"],
        ["--overlap-mode", "discard-discordant", "--overlap-mode", "independent"],
        ["--overlap-mode", "mode-b"],
        ["--overlap-mode", ""],
    ):
        bad_p = subprocess.run([*base_cmd, *bad_opts, *bams], capture_output=True)
        assert bad_p.returncode == 2, (bad_opts, bad_p.returncode, bad_p.stderr)

    ann_min = (
        "##fileformat=VCFv4.3\n##contig=<ID=m,length=100>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Counts">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"O{i:02}" for i in range(12))
        + "\nm\t10\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
        + "\t".join(["50:40,10"] + ["50:50,0"] * 11)
        + "\n"
    ).encode()
    ann_rej = subprocess.run([ns, "annotate", "--overlap-mode", "discard-discordant", "-"], input=ann_min, capture_output=True)
    assert ann_rej.returncode == 2 and b"calling option used with annotate" in ann_rej.stderr

    def by_pos_alt(vcf_bytes):
        return {(int(r[1]), r[3], r[4]): samples(r)[0] for r in records(vcf_bytes)}

    # B. Discordant vs concordant aligned bases, unequal qualities, both strand winners, and combined Q.
    m_hts, m_dd, m_ind = by_pos_alt(out_hts), by_pos_alt(out_dd), by_pos_alt(out_x)
    for pos1 in (30, 35):
        key = (pos1, seq[pos1 - 1], alt_at(pos1))
        assert (int(m_hts[key]["DP"]), int(m_hts[key]["RO"]), int(m_hts[key]["AO"])) == (56, 46, 10)
        assert (int(m_dd[key]["DP"]), int(m_dd[key]["RO"]), int(m_dd[key]["AO"])) == (46, 46, 0)
        assert (int(m_ind[key]["DP"]), int(m_ind[key]["RO"]), int(m_ind[key]["AO"])) == (66, 56, 10)
    # Pos 30 htslib winner is fwd (+): SAF=10, SAR=0; Pos 35 htslib winner is rev (-): SAF=0, SAR=10.
    assert [int(x) for x in m_hts[(30, seq[29], alt_at(30))]["SB"].split(",")][2:] == [10, 0]
    assert [int(x) for x in m_hts[(35, seq[34], alt_at(35))]["SB"].split(",")][2:] == [0, 10]
    assert [int(x) for x in m_dd[(35, seq[34], alt_at(35))]["SB"].split(",")][2:] == [0, 0]
    # Pos 40: concordant Q1=16 + Q2=16 -> HTSlib combined Q=32 >= 25 in both htslib and discard-discordant (0 AO in independent).
    k40 = (40, seq[39], alt_at(40))
    assert m_dd[k40] == m_hts[k40]
    assert (int(m_dd[k40]["DP"]), int(m_dd[k40]["AO"])) == (56, 10)
    assert (int(m_ind[k40]["DP"]), int(m_ind[k40]["AO"])) == (56, 0)
    # Pos 42 & Pos 45: concordant pairs with unequal qualities (18 vs 40 in opposite orientations):
    # HTSlib assigns combined quality using its strand-balanced QNAME hash ([7, 3] and [4, 6], rather than
    # skewing 10:0 to the higher-Q mate), and discard-discordant preserves HTSlib's exact winning-mate strand!
    k42, k45 = (42, seq[41], alt_at(42)), (45, seq[44], alt_at(45))
    assert m_dd[k42] == m_hts[k42] and [int(x) for x in m_dd[k42]["SB"].split(",")][2:] == [7, 3]
    assert m_dd[k45] == m_hts[k45] and [int(x) for x in m_dd[k45]["SB"].split(",")][2:] == [4, 6]

    # C. -Q 0 behavior: Q=0 discordant pair dropped (0), Q=0 concordant pair counted once (1), Q=0 singleton counted (1).
    q0_cmd = [ns, "call", "-f", ref, "-B", "-Q", "0", "-r", "m:150-150", "--all-snvs"]
    s_q0_hts = by_pos_alt(run(*q0_cmd, "--overlap-mode", "htslib", *bams))[(150, seq[149], alt_at(150))]
    s_q0_dd = by_pos_alt(run(*q0_cmd, "--overlap-mode", "discard-discordant", *bams))[(150, seq[149], alt_at(150))]
    s_q0_ind = by_pos_alt(run(*q0_cmd, "-x", *bams))[(150, seq[149], alt_at(150))]
    assert (int(s_q0_hts["DP"]), int(s_q0_dd["DP"]), int(s_q0_ind["DP"])) == (39, 38, 41)
    assert (int(s_q0_dd["RO"]), int(s_q0_dd["AO"])) == (36, 2)
    assert (int(s_q0_ind["RO"]), int(s_q0_ind["AO"])) == (37, 4)

    # D. Ambiguous templates, QNAME=* fallback, ambiguous-overlap stderr diagnostic, and no-RG valid pair.
    amb_hts = by_pos_alt(run(ns, "call", "-f", ref, "-B", "-Q", "13", "-r", "m:200-495", "--all-snvs", *bams))
    amb_dd_p = subprocess.run(
        [ns, "call", "-f", ref, "-B", "-Q", "13", "-r", "m:200-495", "--all-snvs", "--overlap-mode", "discard-discordant", *bams],
        capture_output=True, check=True,
    )
    amb_dd = by_pos_alt(amb_dd_p.stdout)
    for pos1 in (210, 270, 330, 335, 390, 450, 455, 460, 490):
        k = (pos1, seq[pos1 - 1], alt_at(pos1))
        assert amb_dd[k] == amb_hts[k] and int(amb_dd[k]["AO"]) == 1, (pos1, amb_dd[k], amb_hts[k])

    # Verify exact ambiguous overlapping QNAME site-groups counts (and zero double-counting on capped replay / multi-threading):
    def amb_count(*extra):
        p = subprocess.run([ns, "call", "-f", ref, "-B", "-Q", "13", "--overlap-mode", "discard-discordant", *extra, *bams], capture_output=True, check=True)
        txt = p.stderr.decode()
        marker = " ambiguous overlapping QNAME site-groups,"
        assert marker in txt, txt
        return int(txt.split(marker)[0].split(", ")[-1])

    assert amb_count("-r", "m:30-30") == 0
    assert amb_count("-r", "m:490-490") == 0  # QNAME=* is not a QNAME group
    assert amb_count("-r", "m:210-210") == 1  # amb_gt2 (count == 3 aligned bases)
    assert amb_count("-r", "m:270-270") == 1  # amb_supp
    assert amb_count("-r", "m:460-460") == 2  # amb_rg + amb_rg1 (amb_n mate 2 is N, excluded before grouping!)
    assert amb_count("-r", "m:208-212", "-d", "37", "-t", "1") == 5
    assert amb_count("-r", "m:208-212", "-d", "37", "-t", "4") == 5

    # Verify default htslib and -x stderr omit the discard-discordant-only diagnostic counter.
    hts_err = subprocess.run([ns, "call", "-f", ref, "-B", "-r", "m:210-210", *bams], capture_output=True, check=True).stderr
    assert b"ambiguous overlapping" not in hts_err

    # Also verify a valid discordant pair where BOTH mates lack RG tags (--use-file-name) IS discarded,
    # AND test the exact -d 1 audit counterexample where a supplementary N or IUPAC 'Y' alignment shares QNAME
    # with a discordant valid primary pair followed by one independent REF read!
    norg_bams = []
    for idx in range(10):
        nh = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:m\tLN:{ref_len}\n"
        nl = [f"u{j}\t{16*(j%2)}\tm\t1\t60\t60M\t*\t0\t0\t{seq[:60]}\t{'I'*60}\n" for j in range(32)]
        if idx == 0:
            nl.append(f"p_norg\t99\tm\t10\t60\t30M\t=\t15\t35\t{mut(10, 30, {25: alt_at(25)})}\t{'I'*30}\n")
            nl.append(f"p_norg\t147\tm\t15\t60\t30M\t=\t10\t-35\t{mut(15, 30, {})}\t{'5'*30}\n")
            # Pos 120 (-d 1 counterexample with supplementary N at 120 and IUPAC 'Y' at 125):
            nl.append(f"p_supn\t99\tm\t110\t60\t20M\t=\t112\t22\t{mut(110, 20, {120: alt_at(120), 125: alt_at(125)})}\t{'I'*20}\n")
            nl.append(f"p_supn\t99|2048\tm\t111\t60\t20M\t=\t112\t21\t{mut(111, 20, {120: 'N', 125: 'Y'})}\t{'I'*20}\n".replace("99|2048", str(99 | 2048)))
            nl.append(f"p_supn\t147\tm\t112\t60\t20M\t=\t110\t-22\t{mut(112, 20, {})}\t{'3'*20}\n")
            nl.append(f"ref_solo\t0\tm\t115\t60\t20M\t*\t0\t0\t{seq[114:134]}\t{'I'*20}\n")
        else:
            for j in range(32):
                nl.append(f"b2_{j}\t{16*(j%2)}\tm\t105\t60\t35M\t*\t0\t0\t{seq[104:139]}\t{'I'*35}\n")
        nb = sub / f"NORG{idx:02}.bam"
        run(sam, "view", "-b", "-o", nb, "-", stdin=(nh + "".join(nl)).encode())
        run(sam, "index", nb)
        norg_bams.append(nb)
    norg_hts = by_pos_alt(run(ns, "call", "-f", ref, "-B", "--use-file-name", "--all-snvs", "-r", "m:25-25", *norg_bams))
    norg_dd = by_pos_alt(
        run(ns, "call", "-f", ref, "-B", "--use-file-name", "--all-snvs", "--overlap-mode", "discard-discordant", "-r", "m:25-25", *norg_bams)
    )
    k25 = (25, seq[24], alt_at(25))
    assert (int(norg_hts[k25]["DP"]), int(norg_hts[k25]["AO"])) == (33, 1)
    assert (int(norg_dd[k25]["DP"]), int(norg_dd[k25]["AO"])) == (32, 0)

    for pos_amb in (120, 125):
        k_amb = (pos_amb, seq[pos_amb - 1], alt_at(pos_amb))
        p_d1_hts = subprocess.run(
            [ns, "call", "-f", ref, "-B", "--use-file-name", "-Q", "13", "-d", "1", "--all-snvs", "-r", f"m:{pos_amb}-{pos_amb}", *norg_bams],
            capture_output=True, check=True,
        )
        p_d1_dd = subprocess.run(
            [ns, "call", "-f", ref, "-B", "--use-file-name", "-Q", "13", "-d", "1", "--all-snvs", "--overlap-mode", "discard-discordant", "-r", f"m:{pos_amb}-{pos_amb}", *norg_bams],
            capture_output=True, check=True,
        )
        s_d1_hts = by_pos_alt(p_d1_hts.stdout)[k_amb]
        s_d1_dd = by_pos_alt(p_d1_dd.stdout)[k_amb]
        # Under htslib -d 1, discordant ALT wins and displaces ref_solo (DP=1, RO=0, AO=1);
        # under discard-discordant -d 1, discordant pair is dropped despite supplementary N/Y, so ref_solo is retained (DP=1, RO=1, AO=0)!
        assert (int(s_d1_hts["DP"]), int(s_d1_hts["RO"]), int(s_d1_hts["AO"])) == (1, 0, 1)
        assert (int(s_d1_dd["DP"]), int(s_d1_dd["RO"]), int(s_d1_dd["AO"])) == (1, 1, 0)
        assert b", 0 ambiguous overlapping QNAME site-groups," in p_d1_dd.stderr

    # E. Deletions, refskips, supplementary N/IUPAC, identical mate starts (mpos == pos), and indel junctions (500..695).
    ind_cmd = [ns, "call", "-f", ref, "-B", "-Q", "25", "-r", "m:500-695", "--all-snvs", "--min-ao", "1", "--min-qval", "0"]
    ind_hts = by_pos_alt(run(*ind_cmd, *bams))
    ind_dd = by_pos_alt(run(*ind_cmd, "--overlap-mode", "discard-discordant", *bams))
    ind_x = by_pos_alt(run(*ind_cmd, "-x", *bams))
    # Pos 505 concordant 2D deletion (AO == 6) & Pos 510/511 asymmetric deletion overlap: preserved identically!
    k_del505 = (505, seq[504:507], seq[504])
    k_del510 = (510, seq[509:512], seq[509])
    k_snv511 = (511, seq[510], alt_at(511))
    assert ind_dd[k_del505] == ind_hts[k_del505] and int(ind_dd[k_del505]["AO"]) == 6
    assert ind_dd.get(k_del510) == ind_hts.get(k_del510)
    assert ind_dd[k_snv511] == ind_hts[k_snv511] and int(ind_dd[k_snv511]["AO"]) > 0
    # Pos 570 +2GT insertion on discordant anchor: present in htslib (AO=8), completely absent (0 junction AO, 0 SNV AO) in discard-discordant!
    k_ins570 = (570, seq[569], seq[569] + "GT")
    k_snv570 = (570, seq[569], alt_at(570))
    assert int(ind_hts[k_ins570]["AO"]) == 8 and k_ins570 not in ind_dd
    assert int(ind_dd[k_snv570]["AO"]) == 0 and int(ind_dd[k_snv570]["DP"]) == 44
    # Pos 580 +2CA insertion on concordant REF anchor: preserved identically!
    k_ins580 = (580, seq[579], seq[579] + "CA")
    assert ind_dd[k_ins580] == ind_hts[k_ins580] and int(ind_dd[k_ins580]["AO"]) == 8
    # Pos 630 (refskip), Pos 640 (supplementary N), Pos 645 (supplementary IUPAC 'R'): discordant primary pair still discarded!
    for pos_sk in (630, 640, 645):
        k_sk = (pos_sk, seq[pos_sk - 1], alt_at(pos_sk))
        assert int(ind_hts[k_sk]["AO"]) == 5 and int(ind_dd[k_sk]["AO"]) == 0 and int(ind_dd[k_sk]["DP"]) == 36
    # Pos 680 & 685: identical start positions (mpos == pos), discordant dropped at 680 & concordant Q16+Q16=32 >= 25 kept at 685!
    k680, k685 = (680, seq[679], alt_at(680)), (685, seq[684], alt_at(685))
    assert int(ind_hts[k680]["AO"]) == 8 and int(ind_dd[k680]["AO"]) == 0
    assert ind_dd[k685] == ind_hts[k685] and int(ind_dd[k685]["AO"]) == 8 and int(ind_x[k685]["AO"]) == 0

    # F. Depth caps (-d 51 and -d 40), genuine mid-tile pileup batch drain before subsequent overlaps, and mixed direct+pileup replay.
    cap51_hts = subprocess.run(
        [ns, "call", "-f", ref, "-B", "-Q", "13", "-d", "51", "-r", "m:740-740", "--all-snvs", *bams],
        capture_output=True, check=True,
    )
    cap51_dd = subprocess.run(
        [ns, "call", "-f", ref, "-B", "-Q", "13", "-d", "51", "-r", "m:740-740", "--all-snvs", "--overlap-mode", "discard-discordant", *bams],
        capture_output=True, check=True,
    )
    assert cap51_hts.stderr.endswith(b", 1 sample depths capped\n"), cap51_hts.stderr
    assert cap51_dd.stderr.endswith(b", 1 ambiguous overlapping QNAME site-groups, 0 sample depths capped\n"), cap51_dd.stderr
    s740_dd51 = by_pos_alt(cap51_dd.stdout)[(740, seq[739], alt_at(740))]
    # 36 bg REF + 14 concordant ALT + 1 cap_ambrg REF = 51 usable non-discordant bases (AO = 14)
    assert (int(s740_dd51["DP"]), int(s740_dd51["RO"]), int(s740_dd51["AO"])) == (51, 37, 14)

    # Region m:700-760 forces >=256 pileup reads at 700..717 -> drain_trig at 719 triggers paused=true & bam_mplp_reset
    # BEFORE batch 2 processes contiguous bg_720 (36 REF) + 300 cap_disc + 14 cap_conc + 1 cap_ambrg (spanning 735..758 = 24 sites)!
    cap40_cmd = [
        ns, "call", "-f", ref, "-B", "-Q", "13", "-d", "40", "-r", "m:700-760",
        "--all-snvs", "--overlap-mode", "discard-discordant",
    ]
    cap40_t1 = subprocess.run([*cap40_cmd, "-t", "1", *bams], capture_output=True, check=True)
    cap40_t4 = subprocess.run([*cap40_cmd, "-t", "4", *bams], capture_output=True, check=True)
    assert cap40_t1.stdout == cap40_t4.stdout and cap40_t1.stderr == cap40_t4.stderr
    assert b", 1 ambiguous overlapping QNAME site-groups," in cap40_t1.stderr, cap40_t1.stderr
    s740_dd40 = by_pos_alt(cap40_t1.stdout)[(740, seq[739], alt_at(740))]
    # Strict BAM file order at 740: 36 bg REF (pos 720) -> 300 skipped discordant (pos 730..731) -> first 4 of 14 concordant ALT (pos 732..733)!
    assert (int(s740_dd40["DP"]), int(s740_dd40["RO"]), int(s740_dd40["AO"])) == (40, 36, 4)
    sh40_runs = [
        subprocess.run([*cap40_cmd, "--shard", f"{k}/3", *bams], capture_output=True, check=True)
        for k in range(1, 4)
    ]
    assert records(cap40_t1.stdout) == [r for sr in sh40_runs for r in records(sr.stdout)]
    assert sum(
        int(re.search(rb"(\d+) ambiguous overlapping QNAME site-groups", sr.stderr).group(1))
        for sr in sh40_runs
    ) == 1

    # Ambiguous-template diagnostic invariance across -d 1 / -d 0 and --shard 1/2 + 2/2 when
    # contiguous reads saturate the left half of a contig before spanning 3-member QNAME groups.
    amb_work = sub / "amb_shard"
    amb_work.mkdir(exist_ok=True)
    amb_ref = amb_work / "ref.fa"
    amb_ref.write_text(">x\n" + ("A" * 40) + "\n")
    run(sam, "faidx", amb_ref)
    amb_bams = []
    for s_idx in range(10):
        sam_txt = (
            f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:x\tLN:40\n@RG\tID:s{s_idx}\tSM:s{s_idx}\n"
            + "".join(
                f"d{k}\t0\tx\t1\t60\t20M\t*\t0\t0\t{'A' * 20}\t{'I' * 20}\tRG:Z:s{s_idx}\n"
                for k in (1, 2)
            )
            + "".join(
                f"p\t{fl}\tx\t11\t60\t20M\t=\t11\t20\t{'A' * 20}\t{'I' * 20}\tRG:Z:s{s_idx}\n"
                for fl in (99, 147, 2147)
            )
        )
        ab = amb_work / f"{s_idx}.bam"
        run(sam, "view", "-b", "-o", ab, "-", stdin=sam_txt.encode())
        run(sam, "index", ab)
        amb_bams.append(ab)
    for cap_val, exp_amb_tot in ((1, 100), (0, 200)):
        amb_counts = []
        amb_recs = []
        for sh in (None, "1/2", "2/2"):
            acmd = [
                ns, "call", "-f", str(amb_ref), "-B", "--no-indels", "--all-snvs",
                "-d", str(cap_val), "--overlap-mode", "discard-discordant",
                *(["--shard", sh] if sh else []), *map(str, amb_bams),
            ]
            ar = subprocess.run(acmd, capture_output=True, text=True, check=True)
            m_amb = re.search(r"(\d+) ambiguous overlapping QNAME site-groups", ar.stderr)
            assert m_amb is not None, ar.stderr
            amb_counts.append(int(m_amb.group(1)))
            amb_recs.append([ln for ln in ar.stdout.splitlines() if ln and not ln.startswith("#")])
        assert amb_recs[0] == amb_recs[1] + amb_recs[2]
        assert amb_counts[0] == exp_amb_tot and amb_counts[0] == amb_counts[1] + amb_counts[2], amb_counts

    # G. BAQ modes (default stored BQ, -E fresh BAQ, -B disabled) with concordant positive controls + threading (-t 1 vs -t 4).
    #    Expected (AO_855, AO_860, AO_895) under -Q 25 and --overlap-mode discard-discordant:
    #    - Default (stored BQ:Z:'Z'=-26 at 855, '@'=+0 at 860 & 895): (0, 0, 6)
    #    - -E (fresh BAQ: 0 penalty in clean 855, discordant dropped at 860, poly-A indel penalty at 895): (6, 0, 0)
    #    - -B (disabled BAQ: raw Q24+24=48 at 855, discordant dropped at 860, raw Q16+16=32 at 895): (6, 0, 6)
    for baq_flags, exp_aos in (([], (0, 0, 6)), (["-E"], (6, 0, 0)), (["-B"], (6, 0, 6))):
        baq_cmd = [ns, "call", "-f", ref, *baq_flags, "-Q", "25", "-r", "m:845-905", "--all-snvs", "--overlap-mode", "discard-discordant"]
        b_t1 = run(*baq_cmd, "-t", "1", *bams)
        b_t4 = run(*baq_cmd, "-t", "4", *bams)
        assert b_t1 == b_t4
        bm = by_pos_alt(b_t1)
        got_aos = (
            int(bm[(855, seq[854], alt_at(855))]["AO"]),
            int(bm[(860, seq[859], alt_at(860))]["AO"]),
            int(bm[(895, "A", "C")]["AO"]),
        )
        assert got_aos == exp_aos, (baq_flags, got_aos, exp_aos)

    # H. Whole-contig scan forcing the internal 65536 | 65537 tile boundary across uncapped, capped (-d 40), threading, and sharding.
    for cap_flags, exp_dp_ao_conc in (([], (45, 9)), (["-d", "40"], (40, 4))):
        wc_cmd = [
            ns, "call", "-f", ref, "-B", "-Q", "25", *cap_flags,
            "--min-ao", "1", "--min-qval", "0", "--overlap-mode", "discard-discordant",
        ]
        wc_t1 = subprocess.run([*wc_cmd, "-t", "1", *bams], capture_output=True, check=True)
        wc_t4 = subprocess.run([*wc_cmd, "-t", "4", *bams], capture_output=True, check=True)
        assert wc_t1.stdout == wc_t4.stdout and wc_t1.stderr == wc_t4.stderr
        wc_map = by_pos_alt(wc_t1.stdout)
        for pos1 in (65536, 65537):
            k_disc = (pos1, seq[pos1 - 1], alt_at(pos1, 1))
            k_conc = (pos1, seq[pos1 - 1], alt_at(pos1, 2))
            assert k_disc not in wc_map
            assert (int(wc_map[k_conc]["DP"]), int(wc_map[k_conc]["AO"])) == exp_dp_ao_conc
        for n_sh in (2, 3):
            sh_rows = [r for k in range(1, n_sh + 1) for r in records(run(*wc_cmd, "-t", "2", "--shard", f"{k}/{n_sh}", *bams))]
            assert sh_rows == records(wc_t1.stdout)


def test_pg_lodo_engine(root: Path):
    work = root / "pg_lodo"
    work.mkdir()

    # Build a 2-contig reference with 6 disjoint 120-bp amplicon intervals (720 bp >= 500 bp, 6 blocks)
    rng_bases = "ACGT"
    seq1 = "".join(rng_bases[(i * 7 + 3) % 4] for i in range(1200))
    seq2 = "".join(rng_bases[(i * 11 + 1) % 4] for i in range(1200))
    ref = work / "ref.fa"
    ref.write_text(f">chr1\n{seq1}\n>chr2\n{seq2}\n")
    run(sam, "faidx", ref)

    def write_bam(bam_path: Path, sam_text: str):
        run(sam, "sort", "-o", str(bam_path), "-", stdin=sam_text.encode())
        run(sam, "index", str(bam_path))

    def fail(*args):
        return subprocess.run([ns, *map(str, args)], text=True, capture_output=True)

    bed = work / "panel.bed"
    ivs = [
        ("chr1", 100, 220),
        ("chr1", 300, 420),
        ("chr1", 500, 620),
        ("chr2", 100, 220),
        ("chr2", 300, 420),
        ("chr2", 500, 620),
    ]
    bed.write_text("".join(f"{c}\t{a}\t{b}\n" for c, a, b in ivs))

    def alt_base(seq_s: str, pos1: int) -> str:
        r = seq_s[pos1 - 1]
        return {"A": "G", "C": "T", "G": "A", "T": "C"}[r]

    # Site 1 (chr1:150, block 0): true low-VAF somatic SNV in S0 (AO=6/200), zero-ALT in all other donors
    s1_pos = 150
    s1_alt = alt_base(seq1, s1_pos)
    # Site 2 (chr1:350, block 1): 50% AF common polymorphism in EVERY donor -> InsufficientBg (0 PASS!)
    s2_pos = 350
    s2_alt = alt_base(seq1, s2_pos)
    # Site 3 (chr2:150, block 3): forward-only single-end amplicon variant in S1 (StrandBias vs --amplicon-single-end)
    s3_pos = 150
    s3_alt = alt_base(seq2, s3_pos)

    def make_sample_bam(name: str, dp_by_chr: dict, muts: list, err_stride: int = 0) -> Path:
        lines = [
            "@HD\tVN:1.6\tSO:coordinate",
            "@SQ\tSN:chr1\tLN:1200",
            "@SQ\tSN:chr2\tLN:1200",
            f"@RG\tID:{name}\tSM:{name}",
        ]
        q_idx = 0
        for chrom, a0, b0 in ivs:
            full_seq = seq1 if chrom == "chr1" else seq2
            dp = dp_by_chr.get(chrom, 120)
            seg_ref = list(full_seq[a0:b0])
            for r_i in range(dp):
                arr = list(seg_ref)
                # Inject sparse background technical errors on training blocks when err_stride > 0
                if err_stride > 0 and (r_i == 0):
                    off = (a0 + q_idx) % 90 + 10
                    if not (chrom == "chr1" and (a0 + off + 1) in (s1_pos, s2_pos)) and not (
                        chrom == "chr2" and (a0 + off + 1) == s3_pos
                    ):
                        arr[off] = {"A": "C", "C": "A", "G": "T", "T": "G"}[arr[off]]
                for m_chr, m_pos1, m_alt, m_cnt, fwd_only in muts:
                    if m_chr == chrom and a0 < m_pos1 <= b0 and r_i < m_cnt:
                        arr[m_pos1 - 1 - a0] = m_alt
                rev = False if any(
                    m_chr == chrom and a0 < m_pos1 <= b0 and r_i < m_cnt and fwd_only
                    for m_chr, m_pos1, m_alt, m_cnt, fwd_only in muts
                ) else (r_i % 2 == 1)
                flag = 16 if rev else 0
                s_str = "".join(arr)
                lines.append(
                    f"r_{name}_{q_idx}\t{flag}\t{chrom}\t{a0 + 1}\t60\t{b0 - a0}M\t*\t0\t0\t{s_str}\t{'I' * (b0 - a0)}\tRG:Z:{name}"
                )
                q_idx += 1
        bam = work / f"{name}.bam"
        write_bam(bam, "\n".join(lines) + "\n")
        return bam

    # Create 12 distinct donors D0..D11, with D2 having 3 replicate libraries (D2_a, D2_b, D2_c) at unequal depths
    bams = []
    donor_rows = ["SAMPLE\tDONOR"]
    for d in range(12):
        if d == 2:
            for sub, dp_v in (("a", 60), ("b", 180), ("c", 240)):
                nm = f"S2_{sub}"
                muts = [("chr1", s2_pos, s2_alt, dp_v // 2, False)]
                bams.append(make_sample_bam(nm, {"chr1": dp_v, "chr2": dp_v}, muts, err_stride=1))
                donor_rows.append(f"{nm}\tD2")
        else:
            nm = f"S{d}"
            dp_v = 200 if d in (0, 1) else (100 + 15 * d)
            muts = [("chr1", s2_pos, s2_alt, dp_v // 2, False)]
            if d == 0:
                muts.append(("chr1", s1_pos, s1_alt, 7, False))
            if d == 1:
                muts.append(("chr2", s3_pos, s3_alt, 8, True))
            bams.append(make_sample_bam(nm, {"chr1": dp_v, "chr2": dp_v}, muts, err_stride=1))
            donor_rows.append(f"{nm}\tD{d}")

    dmap = work / "donors.tsv"
    dmap.write_text("\n".join(donor_rows) + "\n")

    # 1. Fast CLI failures for invalid option combinations (including unused compat statistical flags)
    for bad_args in (
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", *bams],  # missing --min-pgq
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo-m2", *bams],  # missing --min-pgq
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "20", "--shard", "1/2", *bams],  # missing --bg-model
        ["call", "-f", ref, "-r", "chr1:101-220", "--model", "pg-lodo-m2", "--min-pgq", "20", *bams],  # -r without --bg-model
        ["call", "-f", ref, "-L", bed, "--min-pgq", "20", *bams],  # --min-pgq with default compat
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo-m2", "--min-pgq", "20", "--bg-unit", "library", "--donor-map", dmap, *bams],
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "20", "--export-bg-model", work / "x.bg", "--shard", "1/2", *bams],
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "20", "--no-indels", "--solver", "legacy", *bams],
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "20", "--no-indels", "--solver", "profile", *bams],
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "20", "--no-indels", "--p-adjust", "bh", *bams],
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "20", "--legacy-model", *bams],
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "20", "--no-indels", "--legacy-model", *bams],
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "20", "--no-indels", "--min-qval", "999", *bams],
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo-m2", "--min-pgq", "20", "--no-indels", "--no-extra-robust", *bams],
        ["call", "-f", ref, "-L", bed, "--model", "pg-lodo-m2", "--min-pgq", "20", "--no-indels", "--extra-af", "0.1", *bams],
    ):
        res = fail(*bad_args)
        assert res.returncode != 0

    # Conflicting --donor-map vs --pairs must fail fast
    bad_pairs = work / "bad_pairs.tsv"
    bad_pairs.write_text("TUMOR\tNORMAL\nS0\tS1\n")
    assert fail(
        "call", "-f", ref, "-L", bed, "--model", "pg-lodo-m2", "--min-pgq", "20",
        "--donor-map", dmap, "--pairs", bad_pairs, *bams
    ).returncode != 0

    # 2. Live cohort call (-t 1 vs -t 4 bit-identity), export --export-bg-model, donor deduplication, and InsufficientBg
    bg_prefix = work / "cohort.bg"
    base_cmd = [
        "call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "25",
        "--min-ao", "3", "--donor-map", dmap,
    ]
    p_t1 = subprocess.run(
        [ns, *map(str, [*base_cmd, "-t", "1", "--export-bg-model", bg_prefix, *bams])],
        text=True, capture_output=True, check=True,
    )
    p_t4 = subprocess.run(
        [ns, *map(str, [*base_cmd, "-t", "4", *bams])],
        text=True, capture_output=True, check=True,
    )
    assert p_t1.stdout == p_t4.stdout, "live PG output must be bit-identical across thread counts"
    assert (work / "cohort.bg.json").exists() and (work / "cohort.bg.counts.gz").exists()

    def parse_pg_vcf(vcf_txt: str):
        recs = {}
        hdr_lines = []
        samples_hdr = []
        for ln in vcf_txt.splitlines():
            if ln.startswith("##"):
                hdr_lines.append(ln)
            elif ln.startswith("#CHROM"):
                samples_hdr = ln.split("\t")[9:]
            elif ln:
                cols = ln.split("\t")
                info_d = {}
                for kv in cols[7].split(";"):
                    if "=" in kv:
                        k, v = kv.split("=", 1)
                        info_d[k] = v
                fmt_keys = cols[8].split(":")
                s_map = {}
                for s_nm, s_raw in zip(samples_hdr, cols[9:]):
                    s_map[s_nm] = dict(zip(fmt_keys, s_raw.split(":")))
                recs[(cols[0], int(cols[1]), cols[3], cols[4])] = {
                    "qual": cols[5],
                    "filter": cols[6],
                    "info": info_d,
                    "samples": s_map,
                    "raw": ln,
                }
        return hdr_lines, recs

    hdr_lines, recs = parse_pg_vcf(p_t1.stdout)
    assert any(h.startswith("##needlestackPGModel=") for h in hdr_lines)
    assert not any("LIBRARY_BG_UNIT_NO_INTER_DONOR_CALIBRATION" in h for h in hdr_lines)

    # Site 1 (true somatic SNV in S0): PASS, MODEL=PG_LODO, FIT absent (.), QVAL absent, BG_DON=11 (12 donors minus S0; D2's 3 BAMs count once!)
    r1 = recs[("chr1", s1_pos, seq1[s1_pos - 1], s1_alt)]
    assert r1["filter"] == "PASS" and r1["info"]["MODEL"] == "PG_LODO" and "FIT" not in r1["info"]
    assert "QVAL" not in r1["samples"]["S0"] and float(r1["samples"]["S0"]["PGQ"]) >= 25.0
    assert r1["samples"]["S0"]["FT"] == "PASS" and r1["samples"]["S0"]["GT"] == "0/1"
    assert int(r1["samples"]["S0"]["BG_DON"]) == 11
    assert "ZERO_BG_ALT" in r1["samples"]["S0"]["BG_STAT"]
    # For D2's 3 replicate libraries (S2_a=60, S2_b=180, S2_c=240 -> 480 total), excluding D2 excludes all 3 BAMs!
    bg_dp_s0 = int(r1["samples"]["S0"]["BG_DP"])
    bg_dp_s2a = int(r1["samples"]["S2_a"]["BG_DP"])
    assert bg_dp_s0 - bg_dp_s2a == (60 + 180 + 240) - 200

    # Site 2 (50% AF carrier across all 12 donors): 0 prior-only PASS calls! FILTER=InsufficientBg, PGQ=.
    r2 = recs[("chr1", s2_pos, seq1[s2_pos - 1], s2_alt)]
    assert r2["filter"] == "InsufficientBg" and r2["qual"] == "."
    for snm, sdict in r2["samples"].items():
        assert sdict["PGQ"] == "." and sdict["FT"] == "InsufficientBg" and sdict["GT"] == "./."
        assert int(sdict["BG_DON"]) == 0
        st_flags = sdict["BG_STAT"].split("/")
        assert "INSUFFICIENT_BG" in st_flags
        assert "SUSPECTED_HIGH_AF_CARRIER" in st_flags
        assert "BG_CARRIERS_EXCLUDED" in st_flags

    # Site 3 (forward-only amplicon variant in S1): StrandBias by default, PASS with --amplicon-single-end
    r3 = recs[("chr2", s3_pos, seq2[s3_pos - 1], s3_alt)]
    assert r3["filter"] == "StrandBias" and r3["samples"]["S1"]["FT"] == "StrandBias"
    p_amp = subprocess.run(
        [ns, *map(str, [*base_cmd, "--amplicon-single-end", "--bg-unit", "library",
                                 "-f", ref, "-L", bed])],
        text=True, capture_output=True,
    )
    # Note: base_cmd had --donor-map, so test --amplicon-single-end cleanly without --bg-unit conflict:
    p_amp = subprocess.run(
        [ns, *map(str, [*base_cmd, "--amplicon-single-end", *bams])],
        text=True, capture_output=True, check=True,
    )
    _, recs_amp = parse_pg_vcf(p_amp.stdout)
    assert recs_amp[("chr2", s3_pos, seq2[s3_pos - 1], s3_alt)]["filter"] == "PASS"

    # Also verify --bg-unit library warning header
    p_lib = subprocess.run(
        [ns, *map(str, ["call", "-f", ref, "-L", bed, "--model", "pg-lodo-m2",
                                 "--min-pgq", "25", "--bg-unit", "library", *bams])],
        text=True, capture_output=True, check=True,
    )
    hdr_lib, _ = parse_pg_vcf(p_lib.stdout)
    assert any("LIBRARY_BG_UNIT_NO_INTER_DONOR_CALIBRATION" in h for h in hdr_lib)

    # 3. Mode 1 sharded & region calling with --bg-model must be bit-identical to unsharded call!
    sh_raw = []
    for k in range(1, 5):
        psh = subprocess.run(
            [ns, *map(str, [*base_cmd, "-t", "2", "--shard", f"{k}/4",
                                     "--bg-model", bg_prefix, *bams])],
            text=True, capture_output=True, check=True,
        )
        sh_raw.extend(ln for ln in psh.stdout.splitlines() if ln and not ln.startswith("#"))
    full_raw = [ln for ln in p_t1.stdout.splitlines() if ln and not ln.startswith("#")]
    assert sh_raw == full_raw, "sharded Mode 1 --bg-model output must match unsharded bit-for-bit"

    preg = subprocess.run(
        [ns, *map(str, ["call", "-f", ref, "-r", "chr1:101-220", "--model", "pg-lodo",
                                 "--min-pgq", "25", "--min-ao", "3", "--bg-model", bg_prefix, *bams])],
        text=True, capture_output=True, check=True,
    )
    _, reg_recs = parse_pg_vcf(preg.stdout)
    assert reg_recs[("chr1", s1_pos, seq1[s1_pos - 1], s1_alt)]["raw"] == r1["raw"]

    # 4. Section 3.D exact 4-donor AO=0 unequal-depth (300 vs 900) standalone Mode 2 LODO counterexample
    b_d1 = make_sample_bam("R_D1", {"chr1": 300, "chr2": 300}, [], err_stride=1)
    b_d2 = make_sample_bam("R_D2", {"chr1": 900, "chr2": 900}, [], err_stride=1)
    b_d3 = make_sample_bam("R_D3", {"chr1": 150, "chr2": 150}, [], err_stride=1)
    b_d4 = make_sample_bam("R_D4", {"chr1": 150, "chr2": 150}, [], err_stride=1)
    b_t1 = make_sample_bam("T_from_D1", {"chr1": 250, "chr2": 250}, [("chr1", s1_pos, s1_alt, 5, False)])
    b_t2 = make_sample_bam("T_from_D2", {"chr1": 250, "chr2": 250}, [("chr1", s1_pos, s1_alt, 5, False)])
    b_tx = make_sample_bam("T_ext", {"chr1": 250, "chr2": 250}, [("chr1", s1_pos, s1_alt, 5, False)])

    ref4_map = work / "ref4_donors.tsv"
    ref4_map.write_text(
        "SAMPLE\tDONOR\nR_D1\tDON1\nR_D2\tDON2\nR_D3\tDON3\nR_D4\tDON4\n"
        "T_from_D1\tDON1\nT_from_D2\tDON2\nT_ext\tDON_EXT\n"
    )
    ref4_bgs = work / "ref4_bg.txt"
    ref4_bgs.write_text("R_D1\nR_D2\nR_D3\nR_D4\n")
    ref4_pref = work / "ref4.bg"

    # Export 4-donor reference panel model (total depth = 300+900+150+150 = 1500, AO=0 at s1_pos)
    subprocess.run(
        [ns, *map(str, [
            "call", "-f", ref, "-L", bed, "--model", "pg-lodo-m2", "--min-pgq", "10",
            "--min-ao", "3", "--donor-map", ref4_map, "--export-bg-model", ref4_pref,
            b_d1, b_d2, b_d3, b_d4,
        ])],
        text=True, capture_output=True, check=True,
    )
    # Also run joint live cohort call with --bg-samples for exact PGQ comparison
    p_joint4 = subprocess.run(
        [ns, *map(str, [
            "call", "-f", ref, "-L", bed, "--model", "pg-lodo-m2", "--min-pgq", "10",
            "--min-ao", "3", "--donor-map", ref4_map, "--bg-samples", ref4_bgs,
            b_d1, b_d2, b_d3, b_d4, b_t1, b_t2, b_tx,
        ])],
        text=True, capture_output=True, check=True,
    )
    _, joint4_recs = parse_pg_vcf(p_joint4.stdout)
    jr = joint4_recs[("chr1", s1_pos, seq1[s1_pos - 1], s1_alt)]["samples"]

    # Standalone Mode 2 scoring WITHOUT background BAMs (even on a single -r region!)
    p_std4 = subprocess.run(
        [ns, *map(str, [
            "call", "-f", ref, "-r", "chr1:101-220", "--model", "pg-lodo-m2", "--min-pgq", "10",
            "--min-ao", "3", "--donor-map", ref4_map, "--bg-model", ref4_pref,
            b_t1, b_t2, b_tx,
        ])],
        text=True, capture_output=True, check=True,
    )
    _, std4_recs = parse_pg_vcf(p_std4.stdout)
    sr = std4_recs[("chr1", s1_pos, seq1[s1_pos - 1], s1_alt)]["samples"]

    assert int(sr["T_from_D1"]["BG_DON"]) == 3 and int(sr["T_from_D1"]["BG_DP"]) == 1200
    assert int(sr["T_from_D2"]["BG_DON"]) == 3 and int(sr["T_from_D2"]["BG_DP"]) == 600
    assert int(sr["T_ext"]["BG_DON"]) == 4 and int(sr["T_ext"]["BG_DP"]) == 1500
    assert float(sr["T_from_D1"]["PGQ"]) > float(sr["T_from_D2"]["PGQ"])
    for nm in ("T_from_D1", "T_from_D2", "T_ext"):
        assert sr[nm]["PGQ"] == jr[nm]["PGQ"], f"standalone LODO PGQ mismatch for {nm}"

    # Standalone Mode 2 with --model pg-lodo on an unlisted external sample must fail fast on partial -r/--shard
    assert fail(
        "call", "-f", ref, "-r", "chr1:101-220", "--model", "pg-lodo", "--min-pgq", "25",
        "--bg-model", bg_prefix, b_tx,
    ).returncode != 0
    # And succeed on full-panel targets, matching joint --bg-samples cohort PGQ & S_MULT!
    bg15_list = work / "bg15.txt"
    bg15_list.write_text("\n".join(b.stem for b in bams) + "\n")
    p_ext_std = subprocess.run(
        [ns, *map(str, [
            "call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "10",
            "--min-ao", "3", "--bg-model", bg_prefix, b_tx,
        ])],
        text=True, capture_output=True, check=True,
    )
    p_ext_jnt = subprocess.run(
        [ns, *map(str, [
            "call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "10",
            "--min-ao", "3", "--donor-map", dmap, "--bg-samples", bg15_list, *bams, b_tx,
        ])],
        text=True, capture_output=True, check=True,
    )
    _, ext_std_r = parse_pg_vcf(p_ext_std.stdout)
    _, ext_jnt_r = parse_pg_vcf(p_ext_jnt.stdout)
    key1 = ("chr1", s1_pos, seq1[s1_pos - 1], s1_alt)
    assert ext_std_r[key1]["samples"]["T_ext"]["PGQ"] == ext_jnt_r[key1]["samples"]["T_ext"]["PGQ"]
    assert ext_std_r[key1]["samples"]["T_ext"]["S_MULT"] == ext_jnt_r[key1]["samples"]["T_ext"]["S_MULT"]

    # 5. Artifact integrity & compatibility validation checks
    # Incompatible pileup / model options must fail fast
    assert fail(
        "call", "-f", ref, "-r", "chr1:101-220", "--model", "pg-lodo-m2", "--min-pgq", "10",
        "-Q", "25", "--bg-model", ref4_pref, b_tx,
    ).returncode != 0
    assert fail(
        "call", "-f", ref, "-r", "chr1:101-220", "--model", "pg-lodo-m2", "--min-pgq", "10",
        "--min-dp", "50", "--bg-model", ref4_pref, b_tx,
    ).returncode != 0
    # Uncovered target coordinate outside --bg-model must fail fast
    assert fail(
        "call", "-f", ref, "-r", "chr1:1-50", "--model", "pg-lodo-m2", "--min-pgq", "10",
        "--bg-model", ref4_pref, b_tx,
    ).returncode != 0
    # Tampered .bg.json payload must fail SHA-256 verification
    corrupt_pref = work / "corrupt.bg"
    (work / "corrupt.bg.json").write_text(
        (work / "ref4.bg.json").read_text().replace('"min_dp":30', '"min_dp":31')
    )
    (work / "corrupt.bg.counts.gz").write_bytes((work / "ref4.bg.counts.gz").read_bytes())
    assert fail(
        "call", "-f", ref, "-r", "chr1:101-220", "--model", "pg-lodo-m2", "--min-pgq", "10",
        "--bg-model", corrupt_pref, b_tx,
    ).returncode != 0
    # Tampered .bg.counts.gz must fail SHA-256 verification
    (work / "corrupt.bg.json").write_text((work / "ref4.bg.json").read_text())
    raw_gz = bytearray((work / "ref4.bg.counts.gz").read_bytes())
    raw_gz[-12] ^= 0xFF
    (work / "corrupt.bg.counts.gz").write_bytes(bytes(raw_gz))
    assert fail(
        "call", "-f", ref, "-r", "chr1:101-220", "--model", "pg-lodo-m2", "--min-pgq", "10",
        "--bg-model", corrupt_pref, b_tx,
    ).returncode != 0

    # 6. Audit regressions: frozen donor exclusion without --donor-map, external library of known donor,
    #    modified reference FASTA (REF, FLANK, OUTSIDE +-3bp) in -L and -r, hardened .bg.json parsing,
    #    output collision protection, AO=0 non-PASS at --min-pgq 0 --min-ao 0, and >16,384-allele BAM
    #    held-out donor coverage invariance at --min-pgq 30.
    import hashlib

    # 6a. Known panel sample S0 scored standalone WITH and WITHOUT --donor-map must both exclude D0!
    m2_pref = work / "m2_cohort.bg"
    subprocess.run(
        [ns, *map(str, ["call", "-f", ref, "-L", bed, "--model", "pg-lodo-m2", "--min-pgq", "25",
                        "--min-ao", "3", "--donor-map", dmap, "--export-bg-model", m2_pref, *bams])],
        text=True, capture_output=True, check=True,
    )
    for mdl, bgp in (("pg-lodo", bg_prefix), ("pg-lodo-m2", m2_pref)):
        p_with = subprocess.run(
            [ns, *map(str, ["call", "-f", ref, "-r", "chr1:150-150", "--model", mdl,
                            "--min-pgq", "25", "--all-snvs", "--bg-model", bgp,
                            "--donor-map", dmap, bams[0]])],
            text=True, capture_output=True, check=True,
        )
        p_omit = subprocess.run(
            [ns, *map(str, ["call", "-f", ref, "-r", "chr1:150-150", "--model", mdl,
                            "--min-pgq", "25", "--all-snvs", "--bg-model", bgp, bams[0]])],
            text=True, capture_output=True, check=True,
        )
        assert p_with.stdout == p_omit.stdout
        _, om_recs = parse_pg_vcf(p_omit.stdout)
        s0_om = om_recs[key1]["samples"]["S0"]
        assert int(s0_om["BG_DON"]) == 11 and int(s0_om["BG_AO"]) == 0 and s0_om["FT"] == "PASS"

    # Conflicting --donor-map for known sample S0, or unmapped unknown sample colliding with donor "D0"
    bad_dmap = work / "bad_s0_dmap.tsv"
    bad_dmap.write_text("SAMPLE\tDONOR\nS0\tD99\n")
    assert fail(
        "call", "-f", ref, "-r", "chr1:150-150", "--model", "pg-lodo-m2", "--min-pgq", "25",
        "--bg-model", m2_pref, "--donor-map", bad_dmap, bams[0],
    ).returncode != 0
    b_amb_d0 = make_sample_bam("D0", {"chr1": 150, "chr2": 150}, [("chr1", s1_pos, s1_alt, 6, False)])
    assert fail(
        "call", "-f", ref, "-r", "chr1:150-150", "--model", "pg-lodo-m2", "--min-pgq", "25",
        "--bg-model", m2_pref, b_amb_d0,
    ).returncode != 0

    # External library T_from_D1 belonging to known panel donor D1 under --model pg-lodo (full panel)
    ext_d1_map = work / "ext_d1_map.tsv"
    ext_d1_map.write_text("SAMPLE\tDONOR\nT_from_D1\tD1\n")
    jnt_d1_map = work / "jnt_d1_map.tsv"
    jnt_d1_map.write_text(dmap.read_text() + "T_from_D1\tD1\n")
    p_d1_std = subprocess.run(
        [ns, *map(str, ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "10",
                        "--min-ao", "3", "--bg-model", bg_prefix, "--donor-map", ext_d1_map, b_t1])],
        text=True, capture_output=True, check=True,
    )
    p_d1_jnt = subprocess.run(
        [ns, *map(str, ["call", "-f", ref, "-L", bed, "--model", "pg-lodo", "--min-pgq", "10",
                        "--min-ao", "3", "--donor-map", jnt_d1_map, "--bg-samples", bg15_list,
                        *bams, b_t1])],
        text=True, capture_output=True, check=True,
    )
    _, d1_std_r = parse_pg_vcf(p_d1_std.stdout)
    _, d1_jnt_r = parse_pg_vcf(p_d1_jnt.stdout)
    assert int(d1_std_r[key1]["samples"]["T_from_D1"]["BG_DON"]) == 11
    assert d1_std_r[key1]["samples"]["T_from_D1"]["PGQ"] == d1_jnt_r[key1]["samples"]["T_from_D1"]["PGQ"]
    assert d1_std_r[key1]["samples"]["T_from_D1"]["S_MULT"] == d1_jnt_r[key1]["samples"]["T_from_D1"]["S_MULT"]

    # 6b. Reference identity checks (REF at 149, FLANK at 148, OUTSIDE 1bp flank at 99) in -L and -r
    for mut_idx in (149, 148, 99):
        mod_s1 = list(seq1)
        mod_s1[mut_idx] = "T" if mod_s1[mut_idx] != "T" else "A"
        mod_fa = work / f"mod_{mut_idx}.fa"
        mod_fa.write_text(f">chr1\n{''.join(mod_s1)}\n>chr2\n{seq2}\n")
        run(sam, "faidx", mod_fa)
        for reg_args in (["-L", bed], ["-r", "chr1:150-150"]):
            unwritten_out = work / f"should_not_exist_{mut_idx}_{reg_args[0][1]}.vcf"
            assert fail(
                "call", "-f", mod_fa, *reg_args, "--model", "pg-lodo", "--min-pgq", "25",
                "--bg-model", bg_prefix, "-o", unwritten_out, bams[0],
            ).returncode != 0
            assert not unwritten_out.exists(), "incompatible reference must fail before creating output"

    # Valid subset BED reload on unmodified reference must succeed
    sub_bed = work / "sub_panel.bed"
    sub_bed.write_text("chr1\t100\t220\n")
    p_sub = subprocess.run(
        [ns, *map(str, ["call", "-f", ref, "-L", sub_bed, "--model", "pg-lodo", "--min-pgq", "25",
                        "--min-ao", "3", "--bg-model", bg_prefix, bams[0]])],
        text=True, capture_output=True, check=True,
    )
    _, sub_r = parse_pg_vcf(p_sub.stdout)
    assert key1 in sub_r and sub_r[key1]["filter"] == "PASS"

    # 6c. Hardened .bg.json / .bg.counts.gz validation (including validly re-checksummed tampering)
    raw_meta = (work / "cohort.bg.json").read_text().strip()
    orig_payload = raw_meta.split('"payload":', 1)[1][:-1]
    tamper_pref = work / "tamper.bg"
    shutil.copyfile(work / "cohort.bg.counts.gz", work / "tamper.bg.counts.gz")
    for bad_payload in (
        orig_payload.replace('"format_version":2', '"format_version":1'),
        orig_payload.replace('"format_version":2', '"format_version":2.9'),
        orig_payload.replace('"format_version":2', '"format_version":1,"format_version":2'),
        orig_payload.replace('"excl_unit":0', '"excl_unit":12', 1),
        orig_payload.replace('"min_dp":30', '"min_dp":4294967326'),
        orig_payload.replace('"min_dp":30', '"min_dp":1e20'),
    ):
        digest = hashlib.sha256(bad_payload.encode()).hexdigest()
        (work / "tamper.bg.json").write_text(
            f'{{"needlestack_bg_meta_sha256":"{digest}","payload":{bad_payload}}}\n'
        )
        assert fail(
            "call", "-f", ref, "-L", bed, "--no-indels", "--model", "pg-lodo",
            "--min-pgq", "25", "--bg-model", tamper_pref, *bams,
        ).returncode != 0

    # 6d. Output collision protection (--force --export-bg-model coll.bg -o coll.bg.json)
    coll_pref = work / "coll.bg"
    sentinel_bytes = (work / "cohort.bg.json").read_bytes()
    (work / "coll.bg.json").write_bytes(sentinel_bytes)
    for bad_out in (work / "coll.bg.json", work / "coll.bg.counts.gz"):
        assert fail(
            "call", "-f", ref, "-L", bed, "--no-indels", "--model", "pg-lodo",
            "--min-pgq", "25", "--donor-map", dmap, "--export-bg-model", coll_pref,
            "-o", bad_out, "--force", *bams,
        ).returncode != 0
    assert (work / "coll.bg.json").read_bytes() == sentinel_bytes

    # 6e. Zero ALT observations must never produce PASS or GT=0/1 at --min-pgq 0 --min-ao 0 --all-snvs
    for z_mdl in ("pg-lodo", "pg-lodo-m2"):
        pz = subprocess.run(
            [ns, *map(str, ["call", "-f", ref, "-r", "chr1:105-105", "--no-indels",
                            "--model", z_mdl, "--min-pgq", "0", "--min-ao", "0", "--all-snvs",
                            "--bg-model", bg_prefix if z_mdl == "pg-lodo" else m2_pref, *bams])],
            text=True, capture_output=True, check=True,
        )
        _, z_recs = parse_pg_vcf(pz.stdout)
        assert len(z_recs) == 3
        for z_rec in z_recs.values():
            if int(z_rec["info"]["AO"]) == 0:
                assert z_rec["filter"] == "LowPGQ"
                for zs in z_rec["samples"].values():
                    assert zs["GT"] == "0/0" and zs["PGQ"] == "0" and zs["FT"] == "PASS"

    # 6f. BAM-to-VCF >16,384-allele held-out donor coverage invariance at --min-pgq 30 (mini.py reproducer)
    mini_dir = work / "mini_pgq30"
    mini_dir.mkdir(exist_ok=True)
    mini_ref = mini_dir / "ref.fa"
    mini_ref.write_text(">chr1\n" + ("ACAT" * 3000) + "\n")
    run(sam, "faidx", mini_ref)
    mini_bed = mini_dir / "panel.bed"
    mini_bed.write_text("".join(f"chr1\t{b * 2000}\t{b * 2000 + 1200}\n" for b in range(6)))
    for s_id in range(6):
        nm = f"S{s_id % 5}"
        sam_lns = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:12000\n@RG\tID:{nm}\tSM:{nm}\n"]
        for b in range(6):
            for half in (0, 1):
                st0 = b * 2000 + 600 * half
                dp_h = (100, 1000)[half] if b else (2000 if s_id % 5 == 0 else 1000)
                if s_id == 5 and b:
                    dp_h = (3700, 100)[half]
                for ri in range(dp_h):
                    sq = "ACAT" * 150
                    if b == 0 and half == 0 and s_id % 5 == 0 and ri < 4:
                        sq = "AA" + sq[2:]
                    elif b and s_id == 1 and ri < 4:
                        arr_s = list(sq)
                        for jx in range(150):
                            kx = int(jx >= 138) if half == 0 else (
                                0 if jx < 90 else (1 if jx < 120 else (2 if jx < 135 else 4))
                            )
                            if ri < kx:
                                arr_s[4 * jx + 1] = "A"
                        sq = "".join(arr_s)
                    sam_lns.append(
                        f"r{st0}_{ri}\t{16 * (ri & 1)}\tchr1\t{st0 + 1}\t60\t600M\t*\t0\t0\t{sq}\t"
                        + ("I" * 600) + f"\tRG:Z:{nm}\n"
                    )
        write_bam(mini_dir / f"{s_id}.bam", "".join(sam_lns))
    bg_mini = [str(mini_dir / f"{k}.bam") for k in (1, 2, 3, 4)]
    for mdl in ("pg-lodo", "pg-lodo-m2"):
        p_orig_1 = subprocess.run(
            [ns, "call", "-f", str(mini_ref), "-L", str(mini_bed), "-B", "--no-indels",
             "--model", mdl, "--min-pgq", "1", "-t", "4", str(mini_dir / "0.bam"), *bg_mini],
            text=True, capture_output=True, check=True,
        )
        p_pert_1 = subprocess.run(
            [ns, "call", "-f", str(mini_ref), "-L", str(mini_bed), "-B", "--no-indels",
             "--model", mdl, "--min-pgq", "1", "-t", "4", str(mini_dir / "5.bam"), *bg_mini],
            text=True, capture_output=True, check=True,
        )
        _, r_o1 = parse_pg_vcf(p_orig_1.stdout)
        _, r_p1 = parse_pg_vcf(p_pert_1.stdout)
        assert r_o1[("chr1", 2, "C", "A")]["samples"]["S0"]["PGQ"] == "29.9029"
        assert r_p1[("chr1", 2, "C", "A")]["samples"]["S0"]["PGQ"] == "29.9029"
        for s_bam in ("0.bam", "5.bam"):
            p_q30 = subprocess.run(
                [ns, "call", "-f", str(mini_ref), "-L", str(mini_bed), "-B", "--no-indels",
                 "--model", mdl, "--min-pgq", "30", "-t", "4", str(mini_dir / s_bam), *bg_mini],
                text=True, capture_output=True, check=True,
            )
            _, r_q30 = parse_pg_vcf(p_q30.stdout)
            assert ("chr1", 2, "C", "A") not in r_q30, "held-out donor depth change must not flip PGQ 30"


def test_pg_integration(d: Path):
    """Milestone 3: mixed SNV+indel calling, biological-donor paired STATUS, discrete QVAL_minAF,
    BCF/VCF Number=A round-trips, S_EXTRAP, and needlestack annotate PG integration."""
    work = d / "pg_m3"
    work.mkdir(exist_ok=True)

    rng = random.Random(20261221)
    non_hp = ["ACGT", "CGTA", "GTAC", "TACG", "ATCG", "CTAG", "GATC", "TCGA"]
    s1_list = list("".join(rng.choice(non_hp) for _ in range(250)))
    s2_list = list("".join(rng.choice(non_hp) for _ in range(250)))

    # Pin deterministic local contexts on chr1 (Interval 0: 100..220, 1-based 101..220)
    # 120: REF=A (SNV A>C)
    s1_list[116:124] = list("GTCATGCG")
    # 135: REF=T (multiallelic SNVs T>C with high-AF carrier, T>G clean zero-ALT)
    s1_list[131:139] = list("CGATCGTA")
    # 150: REF=TC (1-bp deletion TC>T deleting C at 1-based 151)
    s1_list[146:155] = list("ACGTCGTAC")
    # 165: REF=T (2-bp insertion T>TGA after 1-based 165)
    s1_list[162:170] = list("CGTACGTA")
    # 180: REF=CA (co-located SNV C>T and 1-bp deletion CA>C at exact coordinate 180)
    s1_list[177:185] = list("GTCATGCG")
    # 195: REF=G (germline SNV G>A in D0 across multiple tumours + shared normal)
    s1_list[192:200] = list("TAGCTAGC")
    # 205: REF=C (somatic SNV C>A in T1 with StrandBias in same-donor replicate normal N1_b)
    s1_list[202:208] = list("GTCATG")
    # 212: REF=G (somatic SNV G>T in T1 with StrandBias in unrelated donor S5 -> contamination flag)
    s1_list[209:216] = list("TAGCTAG")

    # Pin deterministic local contexts on chr2 (Interval 3: 100..220, 1-based 101..220)
    s2_list[117:123] = list("CGATCG")  # 120: REF=A (A>C in T2 vs LowPower N2)
    s2_list[132:138] = list("CGATCG")  # 135: REF=A (A>G in T3 vs NoDepth N3)
    s2_list[147:153] = list("ATCGAT")  # 150: REF=C (C>T in T4 vs StrandBias N4)
    s2_list[162:168] = list("CGTCGA")  # 165: REF=T (T>G in unpaired T6)

    seq1 = "".join(s1_list)
    seq2 = "".join(s2_list)
    ref = work / "ref.fa"
    ref.write_text(f">chr1\n{seq1}\n>chr2\n{seq2}\n")
    run(sam, "faidx", ref)

    blocks = [
        ("chr1", 100, 220),
        ("chr1", 300, 420),
        ("chr1", 500, 620),
        ("chr2", 100, 220),
        ("chr2", 300, 420),
        ("chr2", 500, 620),
    ]
    bed = work / "panel.bed"
    bed.write_text("".join(f"{c}\t{a}\t{b}\n" for c, a, b in blocks))

    protected_chr1 = {120, 135, 150, 151, 165, 166, 180, 181, 195, 205, 212}
    protected_chr2 = {120, 135, 150, 165}

    def build_bam(name: str, dp_fn, snvs=(), indels=(), err_per_blk: int = 7):
        """snvs: (chrom, pos1, alt_base, count, fwd_only)
        indels: (chrom, pos1_anchor, kind['1D'|'2I'], ins_seq, count)"""
        hdr = [
            "@HD\tVN:1.6\tSO:coordinate",
            f"@SQ\tSN:chr1\tLN:{len(seq1)}",
            f"@SQ\tSN:chr2\tLN:{len(seq2)}",
            f"@RG\tID:{name}\tSM:{name}",
        ]
        rows = list(hdr)
        qid = 0
        for b_idx, (chrom, a0, b0) in enumerate(blocks):
            dp = dp_fn(chrom, a0)
            if dp <= 0:
                continue
            fseq = seq1 if chrom == "chr1" else seq2
            prot = protected_chr1 if chrom == "chr1" else protected_chr2
            seg = list(fseq[a0:b0])
            blk_indels = [x for x in indels if x[0] == chrom and a0 < x[1] <= b0]
            blk_snvs = [x for x in snvs if x[0] == chrom and a0 < x[1] <= b0]

            for ri in range(dp):
                # Check if this read carries an indel (keep indel reads separate from SNV indices)
                used_indel = None
                cur_slot = dp - 1 - ri
                for ic, ipos1, ikind, iseq, icnt in blk_indels:
                    if cur_slot < icnt:
                        used_indel = (ipos1, ikind, iseq)
                        break
                    cur_slot -= icnt

                if used_indel is not None:
                    ipos1, ikind, iseq = used_indel
                    anchor_off = ipos1 - 1 - a0  # 0-based offset of anchor base inside [a0, b0)
                    if ikind == "1D":
                        left_len = anchor_off + 1
                        right_len = (b0 - a0) - left_len - 1
                        r_seq = "".join(seg[:left_len] + seg[left_len + 1 :])
                        cigar = f"{left_len}M1D{right_len}M"
                    else:
                        left_len = anchor_off + 1
                        right_len = (b0 - a0) - left_len
                        r_seq = "".join(seg[:left_len]) + iseq + "".join(seg[left_len:])
                        cigar = f"{left_len}M{len(iseq)}I{right_len}M"
                    flag = 16 if (ri % 2 == 1) else 0
                    rows.append(
                        f"r_{name}_{qid}\t{flag}\t{chrom}\t{a0 + 1}\t60\t{cigar}\t*\t0\t0\t"
                        f"{r_seq}\t{'I' * len(r_seq)}\tRG:Z:{name}"
                    )
                    qid += 1
                    continue

                arr = list(seg)
                if err_per_blk > 0 and ri < err_per_blk:
                    off = (17 * b_idx + 23 * ri + sum(ord(c) for c in name)) % 95 + 10
                    if (a0 + off + 1) not in prot:
                        arr[off] = {"A": "C", "C": "A", "G": "T", "T": "G"}[arr[off]]
                force_fwd = False
                for _, spos1, salt, scnt, sfwd in blk_snvs:
                    if ri < scnt:
                        arr[spos1 - 1 - a0] = salt
                        if sfwd:
                            force_fwd = True
                rev = False if force_fwd else (ri % 2 == 1)
                flag = 16 if rev else 0
                r_seq = "".join(arr)
                rows.append(
                    f"r_{name}_{qid}\t{flag}\t{chrom}\t{a0 + 1}\t60\t{b0 - a0}M\t*\t0\t0\t"
                    f"{r_seq}\t{'I' * len(r_seq)}\tRG:Z:{name}"
                )
                qid += 1
        bam_p = work / f"{name}.bam"
        run(sam, "view", "-b", "-o", bam_p, "-", stdin=("\n".join(rows) + "\n").encode())
        run(sam, "index", bam_p)
        return bam_p

    def parse_vcf_full(txt: str):
        hdrs = []
        shdr = []
        out_list = []
        by_key = {}
        for ln in txt.splitlines():
            if ln.startswith("##"):
                hdrs.append(ln)
            elif ln.startswith("#CHROM"):
                shdr = ln.split("\t")[9:]
            elif ln:
                c = ln.split("\t")
                inf = {}
                if c[7] != ".":
                    for kv in c[7].split(";"):
                        if "=" in kv:
                            k, v = kv.split("=", 1)
                            inf[k] = v
                        else:
                            inf[kv] = True
                fkeys = c[8].split(":") if len(c) > 8 else []
                smap = {sn: dict(zip(fkeys, sv.split(":"))) for sn, sv in zip(shdr, c[9:])}
                rec = {
                    "chrom": c[0],
                    "pos": int(c[1]),
                    "id": c[2],
                    "ref": c[3],
                    "alt": c[4],
                    "qual": c[5],
                    "filter": c[6],
                    "info": inf,
                    "format": c[8] if len(c) > 8 else "",
                    "samples": smap,
                    "raw": ln,
                }
                out_list.append(rec)
                by_key[(c[0], int(c[1]), c[3], c[4])] = rec
        return hdrs, out_list, by_key

    # Construct multi-donor cohort exercising:
    # - D0: shared normal N0 + tumours T0_a, T0_b, T0_c (T0_c has 0 depth on chr1:100-220)
    # - D1: replicate normals N1_a, N1_b + tumour T1 (T1 omitted from --donor-map, merged via --pairs!)
    # - D2: T2 + low-power normal N2_low (DP=32 on chr2:100-220)
    # - D3: T3 + no-depth normal N3_nodp (DP=0 on chr2:100-220)
    # - D4: T4 + strand-biased normal N4_sb (also 50% T>C carrier at chr1:135 in N4_sb & T4)
    # - D5..D11: background donors, with D8 duplicated into 4 BAMs (S8_1..S8_4) and S9 noisy (err_per_blk=10)
    # - D_UNP: unpaired tumour T6_unp (T6_unp\tNA)
    bams = []
    bams.append(build_bam("N0", lambda c, a: 200, snvs=[("chr1", 195, "A", 96, False)]))
    bams.append(
        build_bam(
            "T0_a",
            lambda c, a: 200,
            snvs=[
                ("chr1", 120, "C", 18, False),
                ("chr1", 135, "C", 16, False),
                ("chr1", 180, "T", 18, False),
                ("chr1", 195, "A", 92, False),
            ],
            indels=[("chr1", 150, "1D", "", 18)],
        )
    )
    bams.append(build_bam("T0_b", lambda c, a: 200, snvs=[("chr1", 135, "G", 16, False)]))
    bams.append(build_bam("T0_c", lambda c, a: 0 if (c == "chr1" and a == 100) else 160))

    bams.append(build_bam("N1_a", lambda c, a: 180))
    bams.append(build_bam("N1_b", lambda c, a: 180, snvs=[("chr1", 205, "A", 14, True)]))
    bams.append(
        build_bam(
            "T1",
            lambda c, a: 200,
            snvs=[("chr1", 205, "A", 18, False), ("chr1", 212, "T", 18, False)],
            indels=[("chr1", 165, "2I", "GA", 18), ("chr1", 180, "1D", "", 18)],
        )
    )

    bams.append(build_bam("N2_low", lambda c, a: 32 if (c == "chr2" and a == 100) else 180))
    bams.append(build_bam("T2", lambda c, a: 200, snvs=[("chr2", 120, "C", 55, False)]))

    bams.append(build_bam("N3_nodp", lambda c, a: 0 if (c == "chr2" and a == 100) else 180))
    bams.append(build_bam("T3", lambda c, a: 200, snvs=[("chr2", 135, "G", 26, False)]))

    bams.append(
        build_bam(
            "N4_sb",
            lambda c, a: 200,
            snvs=[("chr1", 135, "C", 100, False), ("chr2", 150, "T", 16, True)],
        )
    )
    bams.append(
        build_bam(
            "T4",
            lambda c, a: 200,
            snvs=[("chr1", 135, "C", 100, False), ("chr2", 150, "T", 26, False)],
        )
    )

    bams.append(build_bam("S5", lambda c, a: 200, snvs=[("chr1", 212, "T", 14, True)]))
    bams.append(build_bam("S6", lambda c, a: 190))
    bams.append(build_bam("S7", lambda c, a: 190))
    for rep in range(1, 5):
        bams.append(build_bam(f"S8_{rep}", lambda c, a: 120))
    bams.append(build_bam("S9_noisy", lambda c, a: 220, err_per_blk=52))
    bams.append(build_bam("S10", lambda c, a: 185, err_per_blk=22))
    bams.append(build_bam("S11", lambda c, a: 185, err_per_blk=25))
    bams.append(build_bam("T6_unp", lambda c, a: 200, snvs=[("chr2", 165, "G", 26, False)]))

    # Donor map: maps N1_a & N1_b -> D1 (omitting T1 so --pairs merges T1 into D1) and S8_1..S8_4 -> D8
    # (omitting D0, D2, D3, D4 pairs so --pairs merges each pair cleanly without redundant rows!)
    dmap = work / "donors_m3.tsv"
    dmap.write_text(
        "SAMPLE\tDONOR\n"
        "N1_a\tD1\n"
        "N1_b\tD1\n"
        "S8_1\tD8\n"
        "S8_2\tD8\n"
        "S8_3\tD8\n"
        "S8_4\tD8\n"
    )
    pairs_f = work / "pairs_m3.tsv"
    pairs_f.write_text(
        "TUMOR\tNORMAL\n"
        "T0_a\tN0\n"
        "T0_b\tN0\n"
        "T0_c\tN0\n"
        "T1\tN1_a\n"
        "T2\tN2_low\n"
        "T3\tN3_nodp\n"
        "T4\tN4_sb\n"
        "T6_unp\tNA\n"
    )
    bg_normals = work / "bg_normals.txt"
    bg_normals.write_text(
        "\n".join(
            [
                "N0",
                "N1_a",
                "N1_b",
                "N2_low",
                "N3_nodp",
                "N4_sb",
                "S5",
                "S6",
                "S7",
                "S8_1",
                "S8_2",
                "S8_3",
                "S8_4",
                "S9_noisy",
                "S10",
                "S11",
            ]
        )
        + "\n"
    )
    # Distinct background biological donors = 12:
    # {N0(D0), D1(N1_a+N1_b), N2_low, N3_nodp, N4_sb, S5, S6, S7, D8(S8_1..4), S9_noisy, S10, S11}

    bg_pref = work / "m3_panel.bg"
    p_mix = subprocess.run(
        [
            ns,
            *map(
                str,
                [
                    "call",
                    "-f",
                    ref,
                    "-L",
                    bed,
                    "--model",
                    "pg-lodo",
                    "--min-pgq",
                    "55",
                    "--min-qval",
                    "30",
                    "--min-ao",
                    "3",
                    "--donor-map",
                    dmap,
                    "--pairs",
                    pairs_f,
                    "--bg-samples",
                    bg_normals,
                    "--export-bg-model",
                    bg_pref,
                    "-t",
                    "4",
                    *bams,
                ],
            ),
        ],
        text=True,
        capture_output=True,
        check=True,
    )
    p_compat = subprocess.run(
        [
            ns,
            *map(
                str,
                [
                    "call",
                    "-f",
                    ref,
                    "-L",
                    bed,
                    "--model",
                    "compat",
                    "--min-qval",
                    "30",
                    "--min-ao",
                    "3",
                    "--pairs",
                    pairs_f,
                    "-t",
                    "4",
                    *bams,
                ],
            ),
        ],
        text=True,
        capture_output=True,
        check=True,
    )
    hdr_mix, list_mix, by_mix = parse_vcf_full(p_mix.stdout)
    _, _, by_compat = parse_vcf_full(p_compat.stdout)

    # --- 1. Mixed SNV (PG_LODO) + Indel (COMPAT) verification (Section 15 & Acceptance Test #4) ---
    # Clean somatic SNV chr1:120 A>C
    snv_120 = by_mix[("chr1", 120, "A", "C")]
    assert snv_120["info"]["TYPE"] == "snv"
    assert snv_120["info"]["MODEL"] == "PG_LODO"
    assert "FIT" not in snv_120["info"]
    assert "PG_CTX" in snv_120["info"] and "|" in snv_120["info"]["PG_PRIOR"]
    assert "PGQ" in snv_120["samples"]["T0_a"] and "QVAL" not in snv_120["samples"]["T0_a"]
    assert snv_120["samples"]["T0_a"]["STATUS"] == "SOMATIC"
    # D0 (N0) is excluded once; D1 (2 BAMs) and D8 (4 BAMs) each count once -> 11 remaining donors!
    assert int(snv_120["samples"]["T0_a"]["BG_DON"]) == 11
    assert int(snv_120["samples"]["S8_1"]["BG_DON"]) == 11
    # Duplicating D8 into 4 BAMs (4 * 120 = 480) excludes all 4 BAMs when scoring S8_1 vs N0 (200)
    assert int(snv_120["samples"]["T0_a"]["BG_DP"]) - int(snv_120["samples"]["S8_1"]["BG_DP"]) == 480 - 200

    # S_EXTRAP diagnostic flag on elevated-error sample S9_noisy
    assert "S_EXTRAP" in snv_120["samples"]["S9_noisy"]["BG_STAT"].split("/")
    assert float(snv_120["samples"]["S9_noisy"]["S_MULT"]) > 1.5

    # Indel records: 1-bp deletion chr1:150 TC>T, 2-bp insertion chr1:165 T>TGA, and co-located chr1:180 CA>C
    for ikey, exp_type, carrier in (
        (("chr1", 150, "TC", "T"), "del", "T0_a"),
        (("chr1", 165, "T", "TGA"), "ins", "T1"),
        (("chr1", 180, "CA", "C"), "del", "T1"),
    ):
        irec = by_mix[ikey]
        crec = by_compat[ikey]
        assert irec["info"]["TYPE"] == exp_type
        assert irec["info"]["MODEL"] == "COMPAT"
        assert irec["info"]["FIT"] == crec["info"]["FIT"] == "COMPAT"
        assert "PG_CTX" not in irec["info"] and "PG_PRIOR" not in irec["info"]
        assert "PGQ" not in irec["samples"][carrier] and "BG_STAT" not in irec["samples"][carrier]
        for snm in irec["samples"]:
            assert irec["samples"][snm]["QVAL"] == crec["samples"][snm]["QVAL"]
            assert irec["samples"][snm]["QVAL_minAF"] == crec["samples"][snm]["QVAL_minAF"]
            assert irec["samples"][snm]["GT"] == crec["samples"][snm]["GT"]
            assert irec["samples"][snm]["STATUS"] == crec["samples"][snm]["STATUS"]

    # Co-located SNV chr1:180 C>T and deletion chr1:180 CA>C at exact same coordinate
    snv_180 = by_mix[("chr1", 180, "C", "T")]
    assert snv_180["info"]["MODEL"] == "PG_LODO" and snv_180["samples"]["T0_a"]["STATUS"] == "SOMATIC"
    pos180_models = [r["info"]["MODEL"] for r in list_mix if r["chrom"] == "chr1" and r["pos"] == 180]
    assert pos180_models == ["PG_LODO", "COMPAT"]

    # --min-qval / --solver / --p-adjust control compat-scored indels without altering SNV PGQ
    p_hi_qval = subprocess.run(
        [
            ns,
            *map(
                str,
                [
                    "call",
                    "-f",
                    ref,
                    "-L",
                    bed,
                    "--model",
                    "pg-lodo",
                    "--min-pgq",
                    "55",
                    "--min-qval",
                    "999",
                    "--solver",
                    "profile",
                    "--p-adjust",
                    "bh",
                    "--min-ao",
                    "3",
                    "--donor-map",
                    dmap,
                    "--pairs",
                    pairs_f,
                    "--bg-samples",
                    bg_normals,
                    *bams,
                ],
            ),
        ],
        text=True,
        capture_output=True,
        check=True,
    )
    _, _, by_hi_qval = parse_vcf_full(p_hi_qval.stdout)
    assert ("chr1", 150, "TC", "T") not in by_hi_qval
    assert ("chr1", 165, "T", "TGA") not in by_hi_qval
    assert by_hi_qval[("chr1", 120, "A", "C")]["samples"]["T0_a"]["PGQ"] == snv_120["samples"]["T0_a"]["PGQ"]

    # --- 2. Biological donor safeguards, paired STATUS, and discrete power (Sections 16 & 17) ---
    # Shared normal N0 with 3 tumours: T0_a (Positive -> GERMLINE_CONFIRMED),
    # T0_b (Negative -> GERMLINE_UNCONFIRMED), T0_c (NoDepth -> GERMLINE_UNCONFIRMABLE)
    germ_195 = by_mix[("chr1", 195, "G", "A")]["samples"]
    assert germ_195["T0_a"]["STATUS"] == "GERMLINE_CONFIRMED"
    assert germ_195["T0_b"]["STATUS"] == "GERMLINE_UNCONFIRMED"
    assert germ_195["T0_c"]["FT"] == "NoDepth" and germ_195["T0_c"]["STATUS"] == "GERMLINE_UNCONFIRMABLE"
    assert germ_195["N0"]["STATUS"] == "GERMLINE_CONFIRMED"

    # Replicated normal N1_b (same donor D1 as T1 via --donor-map + --pairs union-find):
    # T1 excludes BOTH N1_a (180) and N1_b (180), and N1_b's StrandBias does NOT flag cross-sample contamination!
    som_205 = by_mix[("chr1", 205, "C", "A")]["samples"]
    assert int(som_205["T1"]["BG_DON"]) == 11
    assert int(snv_120["samples"]["T0_a"]["BG_DP"]) - int(som_205["T1"]["BG_DP"]) == (180 + 180) - 200
    assert som_205["N1_b"]["FT"] == "StrandBias"
    assert som_205["T1"]["STATUS"] == "SOMATIC"

    # Unrelated donor S5 carrying StrandBias DOES trigger POSSIBLE_CONTAMINATION_FROM_S5
    som_212 = by_mix[("chr1", 212, "G", "T")]["samples"]
    assert som_212["S5"]["FT"] == "StrandBias"
    assert som_212["T1"]["STATUS"] == "POSSIBLE_CONTAMINATION_FROM_S5"

    # Uninterpretable matched normals MUST NEVER produce SOMATIC:
    # (a) LowPower matched normal N2_low: at --min-pgq 55, DP=32 has QVAL_minAF ~ 130 (SOMATIC);
    # raising --min-pgq to 200 puts 0 < QVAL_minAF < min_pgq on N2_low while T2 (55/200) stays Positive -> LowPower + UNKNOWN!
    r_okp = by_mix[("chr2", 120, "A", "C")]["samples"]
    n2_pwr = float(r_okp["N2_low"]["QVAL_minAF"])
    t2_pgq = float(r_okp["T2"]["PGQ"])
    assert 55.0 < n2_pwr < 200.0 < t2_pgq
    assert r_okp["N2_low"]["FT"] == "PASS" and r_okp["T2"]["STATUS"] == "SOMATIC"
    p_lowp = subprocess.run(
        [
            ns,
            *map(
                str,
                [
                    "call",
                    "-f",
                    ref,
                    "-r",
                    "chr2:120-120",
                    "--no-indels",
                    "--model",
                    "pg-lodo",
                    "--min-pgq",
                    "200",
                    "--min-ao",
                    "3",
                    "--donor-map",
                    dmap,
                    "--pairs",
                    pairs_f,
                    "--bg-model",
                    bg_pref,
                    *bams,
                ],
            ),
        ],
        text=True,
        capture_output=True,
        check=True,
    )
    _, _, by_lowp = parse_vcf_full(p_lowp.stdout)
    r_lowp = by_lowp[("chr2", 120, "A", "C")]["samples"]
    assert r_lowp["N2_low"]["FT"] == "LowPower"
    assert float(r_lowp["N2_low"]["QVAL_minAF"]) == n2_pwr
    assert r_lowp["T2"]["FT"] == "PASS" and r_lowp["T2"]["STATUS"] == "UNKNOWN"
    assert r_lowp["N2_low"]["STATUS"] == "UNKNOWN"

    # (b) NoDepth matched normal N3_nodp (DP=0 -> FT=NoDepth, QVAL_minAF=0 -> UNKNOWN)
    r_nodp = by_mix[("chr2", 135, "A", "G")]["samples"]
    assert r_nodp["N3_nodp"]["FT"] == "NoDepth" and float(r_nodp["N3_nodp"]["QVAL_minAF"]) == 0.0
    assert r_nodp["T3"]["FT"] == "PASS" and r_nodp["T3"]["STATUS"] == "UNKNOWN"

    # (c) StrandBias matched normal N4_sb (FT=StrandBias -> UNKNOWN)
    r_sbn = by_mix[("chr2", 150, "C", "T")]["samples"]
    assert r_sbn["N4_sb"]["FT"] == "StrandBias"
    assert r_sbn["T4"]["FT"] == "PASS" and r_sbn["T4"]["STATUS"] == "UNKNOWN"

    # (d) Unpaired tumour T6_unp (paired with NA -> UNKNOWN)
    r_unp = by_mix[("chr2", 165, "T", "G")]["samples"]
    assert r_unp["T6_unp"]["FT"] == "PASS" and r_unp["T6_unp"]["STATUS"] == "UNKNOWN"

    # (e) Insufficient background after LODO donor exclusion (3 background donors {N0, S5, S6}, --min-bg-donors 3):
    # Excluding D0 drops T0_a & N0 to BG_DON=2 < 3 -> InsufficientBg, PGQ=., QVAL_minAF=0, never SOMATIC!
    bg3 = work / "bg3.txt"
    bg3.write_text("N0\nS5\nS6\n")
    p_insuff = subprocess.run(
        [
            ns,
            *map(
                str,
                [
                    "call",
                    "-f",
                    ref,
                    "-L",
                    bed,
                    "--no-indels",
                    "--model",
                    "pg-lodo-m2",
                    "--min-pgq",
                    "25",
                    "--min-ao",
                    "3",
                    "--donor-map",
                    dmap,
                    "--pairs",
                    pairs_f,
                    "--bg-samples",
                    bg3,
                    *bams,
                ],
            ),
        ],
        text=True,
        capture_output=True,
        check=True,
    )
    _, _, by_insuff = parse_vcf_full(p_insuff.stdout)
    r_ib = by_insuff[("chr1", 120, "A", "C")]
    assert r_ib["filter"] == "InsufficientBg"
    assert int(r_ib["samples"]["T0_a"]["BG_DON"]) == 2
    assert r_ib["samples"]["T0_a"]["FT"] == "InsufficientBg"
    assert r_ib["samples"]["T0_a"]["PGQ"] == "."
    assert float(r_ib["samples"]["T0_a"]["QVAL_minAF"]) == 0.0
    assert r_ib["samples"]["T0_a"]["STATUS"] == "."
    # Meanwhile T1 (donor D1, not in {N0, S5, S6}) still sees all 3 background donors -> SOMATIC!
    assert int(by_insuff[("chr1", 205, "C", "A")]["samples"]["T1"]["BG_DON"]) == 3
    assert by_insuff[("chr1", 205, "C", "A")]["samples"]["T1"]["STATUS"] == "SOMATIC"

    # BCF (-Ob) round-trip of mixed SNV+indel call output through bcftools view
    mixed_bcf = work / "mixed_call.bcf"
    run(
        ns,
        "call",
        "-f",
        ref,
        "-L",
        bed,
        "-Ob",
        "-o",
        mixed_bcf,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "55",
        "--min-qval",
        "30",
        "--min-ao",
        "3",
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        "--bg-samples",
        bg_normals,
        *bams,
    )
    bcf_txt = run(bcf, "view", mixed_bcf).decode()
    _, _, by_bcf = parse_vcf_full(bcf_txt)
    assert by_bcf[("chr1", 120, "A", "C")]["samples"]["T0_a"] == snv_120["samples"]["T0_a"]
    assert by_bcf[("chr1", 150, "TC", "T")]["samples"]["T0_a"] == by_mix[("chr1", 150, "TC", "T")]["samples"]["T0_a"]

    # --- 3. Multiallelic Number=A schema & needlestack annotate PG integration (Sections 18 & 19) ---
    # Extract exact call records at chr1:135 (T>C has N4_sb high-AF carrier excluded -> BG_DON=10;
    # T>G has clean zero-ALT background -> BG_DON=11)
    call_135_c = by_mix[("chr1", 135, "T", "C")]
    call_135_g = by_mix[("chr1", 135, "T", "G")]
    assert int(call_135_c["samples"]["T0_a"]["BG_DON"]) == 10
    assert "BG_CARRIERS_EXCLUDED" in call_135_c["samples"]["T0_a"]["BG_STAT"].split("/")
    assert int(call_135_g["samples"]["T0_b"]["BG_DON"]) == 11
    assert "BG_CARRIERS_EXCLUDED" not in call_135_g["samples"]["T0_b"]["BG_STAT"].split("/")

    # Build a variant-only VCF with upstream QUAL, FILTER, ID, INFO/AF, INFO/UPSTREAM_NOTE, GT:DP:AD:GQ
    # containing:
    #   Row 1: biallelic SNV chr1:120 A>C
    #   Row 2: unsplit multiallelic SNV chr1:135 T>C,G (different BG_DON and BG_STAT per ALT!)
    #   Row 3: pure deletion chr1:150 TC>T (COMPAT)
    #   Row 4: unsplit mixed SNV + deletion chr1:180 CA>TA,C (PG_LODO,COMPAT on one record!)
    s_names = [
        "N0",
        "T0_a",
        "T0_b",
        "T0_c",
        "N1_a",
        "N1_b",
        "T1",
        "N2_low",
        "T2",
        "N3_nodp",
        "T3",
        "N4_sb",
        "T4",
        "S5",
        "S6",
        "S7",
        "S8_1",
        "S8_2",
        "S8_3",
        "S8_4",
        "S9_noisy",
        "S10",
        "S11",
        "T6_unp",
    ]

    def fmt_cell_from_calls(s_nm: str, recs_for_alts):
        dps = [int(r["samples"][s_nm]["DP"]) for r in recs_for_alts]
        dp_v = max(dps)
        if dp_v == 0:
            return "./.:0:" + ",".join(["0"] * (len(recs_for_alts) + 1)) + ":."
        aos = [int(r["samples"][s_nm]["AO"]) for r in recs_for_alts]
        ro_v = max(0, dp_v - sum(aos))
        gt_v = "0/1" if any(a > 0 for a in aos) else "0/0"
        return f"{gt_v}:{dp_v}:{ro_v}," + ",".join(map(str, aos)) + ":99"

    ann_hdr = (
        "##fileformat=VCFv4.3\n"
        f"##contig=<ID=chr1,length={len(seq1)}>\n"
        f"##contig=<ID=chr2,length={len(seq2)}>\n"
        '##FILTER=<ID=UpstreamPass,Description="Upstream caller filter">\n'
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Upstream allele frequency">\n'
        '##INFO=<ID=UPSTREAM_NOTE,Number=1,Type=String,Description="Preserved upstream tag">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Upstream genotype quality">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(s_names) + "\n"
    )
    ann_rows = [
        "chr1\t120\trs120\tA\tC\t111.5\tUpstreamPass\tAF=0.01;UPSTREAM_NOTE=keep1\tGT:DP:AD:GQ\t"
        + "\t".join(fmt_cell_from_calls(s, [snv_120]) for s in s_names),
        "chr1\t135\trs135\tT\tC,G\t222.25\tPASS\tAF=0.05,0.01;UPSTREAM_NOTE=keep2\tGT:DP:AD:GQ\t"
        + "\t".join(fmt_cell_from_calls(s, [call_135_c, call_135_g]) for s in s_names),
        "chr1\t150\trs150\tTC\tT\t77.0\tPASS\tAF=0.02;UPSTREAM_NOTE=keep3\tGT:DP:AD:GQ\t"
        + "\t".join(fmt_cell_from_calls(s, [by_mix[("chr1", 150, "TC", "T")]]) for s in s_names),
        "chr1\t180\trs180\tCA\tTA,C\t333.75\tUpstreamPass\tAF=0.02,0.02;UPSTREAM_NOTE=keep4\tGT:DP:AD:GQ\t"
        + "\t".join(
            fmt_cell_from_calls(s, [snv_180, by_mix[("chr1", 180, "CA", "C")]]) for s in s_names
        ),
    ]
    var_vcf = work / "variants_only.vcf"
    var_vcf.write_text(ann_hdr + "\n".join(ann_rows) + "\n")

    # Fast failures on needlestack annotate --model pg-lodo* (Acceptance Test #3)
    no_counts_pref = work / "nocounts.bg"
    shutil.copyfile(work / "m3_panel.bg.json", work / "nocounts.bg.json")
    wrong_len_vcf = work / "wrong_len.vcf"
    wrong_len_vcf.write_text(
        (ann_hdr + ann_rows[0] + "\n").replace(f"length={len(seq1)}", "length=99999")
    )
    wrong_ref_vcf = work / "wrong_ref.vcf"
    wrong_ref_vcf.write_text((ann_hdr + ann_rows[0] + "\n").replace("\tA\tC\t", "\tG\tC\t"))
    ext_var_vcf = work / "ext_var.vcf"
    ext_var_vcf.write_text(
        (ann_hdr + ann_rows[0] + "\n").replace("\tT0_a\t", "\tEXT_NEW_SAMPLE\t")
    )
    # Also test a >500-site sparse variant-only VCF (isolated variants every 10 bp across chr1+chr2)
    sparse_600_ref = work / "sparse600.fa"
    s600_seq = "ACGT" * 2000  # 8000 bp
    sparse_600_ref.write_text(f">chr1\n{s600_seq}\n")
    run(sam, "faidx", sparse_600_ref)
    s600_rows = [
        "##fileformat=VCFv4.3",
        "##contig=<ID=chr1,length=8000>",
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4",
    ]
    for k_i in range(600):
        p1 = 1 + k_i * 10
        rb = s600_seq[p1 - 1]
        ab = "C" if rb != "C" else "A"
        s600_rows.append(
            f"chr1\t{p1}\t.\t{rb}\t{ab}\t.\tPASS\t.\tDP:AD\t200:190,10\t200:200,0\t200:200,0\t200:200,0"
        )
    sparse_600_vcf = work / "sparse_600_variants.vcf"
    sparse_600_vcf.write_text("\n".join(s600_rows) + "\n")

    for bad_ann in (
        ["annotate", "--model", "pg-lodo", "--min-pgq", "40", "--bg-model", bg_pref, var_vcf],  # no -f
        ["annotate", "-f", ref, "--model", "pg-lodo", "--bg-model", bg_pref, var_vcf],  # no --min-pgq
        ["annotate", "-f", ref, "--model", "pg-lodo", "--min-pgq", "40", var_vcf],  # variant-only without --bg-model
        ["annotate", "-f", ref, "--model", "pg-lodo", "--min-pgq", "40", "--all-sites", var_vcf],  # <500 VCF claiming --all-sites
        ["annotate", "-f", sparse_600_ref, "--model", "pg-lodo-m2", "--min-pgq", "40", "--all-sites", sparse_600_vcf],  # 600 isolated variants claiming --all-sites
        ["annotate", "-f", ref, "--model", "pg-lodo", "--min-pgq", "40", "--bg-model", no_counts_pref, var_vcf],  # missing .counts.gz
        ["annotate", "-f", ref, "--model", "pg-lodo", "--min-pgq", "40", "--bg-model", bg_pref, wrong_len_vcf],  # contig length mismatch
        ["annotate", "-f", ref, "--model", "pg-lodo", "--min-pgq", "40", "--bg-model", bg_pref, wrong_ref_vcf],  # REF base mismatch
        ["annotate", "-f", ref, "--model", "pg-lodo", "--min-pgq", "40", "--bg-model", bg_pref, ext_var_vcf],  # unlisted external sample on variant-only VCF under pg-lodo
        ["annotate", "-f", ref, "--model", "pg-lodo", "--min-pgq", "40", "--bg-model", bg_pref, "--no-indels", var_vcf],  # call-only flag
    ):
        unwritten = work / "must_not_create.vcf"
        r_bad = subprocess.run(
            [ns, *map(str, [*bad_ann, "-o", unwritten])], text=True, capture_output=True
        )
        assert r_bad.returncode != 0, f"expected failure for {bad_ann}"
        assert not unwritten.exists()

    # External unlisted sample on variant-only VCF succeeds under fixed-multiplier --model pg-lodo-m2!
    m2_bg_pref = work / "m3_panel_m2.bg"
    run(
        ns,
        "call",
        "-f",
        ref,
        "-L",
        bed,
        "--no-indels",
        "--model",
        "pg-lodo-m2",
        "--min-pgq",
        "40",
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        "--bg-samples",
        bg_normals,
        "--export-bg-model",
        m2_bg_pref,
        *bams,
    )
    ext_m2_out = run(
        ns,
        "annotate",
        "-f",
        ref,
        "--model",
        "pg-lodo-m2",
        "--min-pgq",
        "40",
        "--bg-model",
        m2_bg_pref,
        ext_var_vcf,
    ).decode()
    _, _, by_ext_m2 = parse_vcf_full(ext_m2_out)
    assert int(by_ext_m2[("chr1", 120, "A", "C")]["samples"]["EXT_NEW_SAMPLE"]["BG_DON"]) == 12
    assert float(by_ext_m2[("chr1", 120, "A", "C")]["samples"]["EXT_NEW_SAMPLE"]["PGQ"]) > 50.0

    # Positive annotate --model pg-lodo --bg-model in both VCFv4.3 and BCF (-Ob -> bcftools view)
    ann_vcf_txt = run(
        ns,
        "annotate",
        "-f",
        ref,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "55",
        "--bg-model",
        bg_pref,
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        "-t",
        "2",
        var_vcf,
    ).decode()
    ann_bcf_path = work / "ann_out.bcf"
    run(
        ns,
        "annotate",
        "-f",
        ref,
        "-Ob",
        "-o",
        ann_bcf_path,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "55",
        "--bg-model",
        bg_pref,
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        "-t",
        "2",
        var_vcf,
    )
    ann_bcf_txt = run(bcf, "view", ann_bcf_path).decode()
    _, _, by_ann = parse_vcf_full(ann_vcf_txt)
    _, _, by_ann_bcf = parse_vcf_full(ann_bcf_txt)

    # Verify upstream preservation & exact 0-ULP parity with needlestack call across VCF and BCF!
    a120 = by_ann[("chr1", 120, "A", "C")]
    assert a120["id"] == "rs120" and a120["qual"] == "111.5" and a120["filter"] == "UpstreamPass"
    assert a120["info"]["AF"] == "0.01" and a120["info"]["UPSTREAM_NOTE"] == "keep1"
    assert a120["info"]["MODEL"] == "PG_LODO" and "FIT" not in a120["info"]
    assert a120["info"]["PG_CTX"] == snv_120["info"]["PG_CTX"]
    assert a120["info"]["PG_PRIOR"] == snv_120["info"]["PG_PRIOR"]
    for s in s_names:
        assert a120["samples"][s]["GQ"] == ("99" if int(a120["samples"][s]["DP"]) > 0 else ".")
        for k_f in ("PGQ", "S_MULT", "BG_DON", "BG_DP", "BG_AO", "BG_STAT"):
            assert a120["samples"][s][k_f] == snv_120["samples"][s][k_f]
            assert by_ann_bcf[("chr1", 120, "A", "C")]["samples"][s][k_f] == snv_120["samples"][s][k_f]

    # Multiallelic SNV record chr1:135 T>C,G: Number=A parity per allele in VCF and BCF
    a135 = by_ann[("chr1", 135, "T", "C,G")]
    a135_b = by_ann_bcf[("chr1", 135, "T", "C,G")]
    assert a135["info"]["MODEL"] == "PG_LODO,PG_LODO"
    assert a135["info"]["PG_CTX"] == f"{call_135_c['info']['PG_CTX']},{call_135_g['info']['PG_CTX']}"
    assert a135["info"]["PG_PRIOR"] == f"{call_135_c['info']['PG_PRIOR']},{call_135_g['info']['PG_PRIOR']}"
    for s in ("T0_a", "T0_b", "N0", "N4_sb", "S9_noisy"):
        for k_f in ("PGQ", "S_MULT", "BG_DON", "BG_DP", "BG_AO", "BG_STAT"):
            exp_pair = f"{call_135_c['samples'][s][k_f]},{call_135_g['samples'][s][k_f]}"
            assert a135["samples"][s][k_f] == exp_pair
            assert a135_b["samples"][s][k_f] == exp_pair

    # Mixed SNV + deletion multiallelic record chr1:180 CA>TA,C: MODEL=PG_LODO,COMPAT & FIT=.,COMPAT
    a180 = by_ann[("chr1", 180, "CA", "TA,C")]
    a180_b = by_ann_bcf[("chr1", 180, "CA", "TA,C")]
    del_180 = by_mix[("chr1", 180, "CA", "C")]
    assert a180["info"]["MODEL"] == "PG_LODO,COMPAT" and a180_b["info"]["MODEL"] == "PG_LODO,COMPAT"
    assert a180["info"]["FIT"] == ".,COMPAT" and a180_b["info"]["FIT"] == ".,COMPAT"
    assert a180["info"]["PG_CTX"] == f"{snv_180['info']['PG_CTX']},."
    assert a180["info"]["PG_PRIOR"] == f"{snv_180['info']['PG_PRIOR']},."
    assert a180["samples"]["T0_a"]["PGQ"] == f"{snv_180['samples']['T0_a']['PGQ']},."
    assert a180_b["samples"]["T0_a"]["PGQ"] == f"{snv_180['samples']['T0_a']['PGQ']},."
    assert a180["samples"]["T1"]["QVAL"].startswith(".,")
    assert float(a180["samples"]["T1"]["QVAL"].split(",")[1]) > 40.0
    assert a180["samples"]["T0_a"]["BG_STAT"] == f"{snv_180['samples']['T0_a']['BG_STAT']},."
    assert a180_b["samples"]["T0_a"]["BG_STAT"] == f"{snv_180['samples']['T0_a']['BG_STAT']},."

    # Split vs unsplit parity via bcftools norm -m -any
    split_vcf_bytes = run(bcf, "norm", "-m", "-any", var_vcf)
    split_ann_txt = run(
        ns,
        "annotate",
        "-f",
        ref,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "55",
        "--bg-model",
        bg_pref,
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        "-",
        stdin=split_vcf_bytes,
    ).decode()
    _, _, by_split_ann = parse_vcf_full(split_ann_txt)
    for s in s_names:
        assert (
            by_split_ann[("chr1", 135, "T", "C")]["samples"][s]["PGQ"]
            == a135["samples"][s]["PGQ"].split(",")[0]
        )
        assert (
            by_split_ann[("chr1", 135, "T", "G")]["samples"][s]["PGQ"]
            == a135["samples"][s]["PGQ"].split(",")[1]
        )
        assert (
            by_split_ann[("chr1", 180, "CA", "C")]["samples"][s]["QVAL"]
            == a180["samples"][s]["QVAL"].split(",")[1]
        )

    # --- 4. Live multi-donor --all-sites VCF annotation without --bg-model (Section 19) ---
    # First obtain exact per-position counts across all 720 panel bases via --all-snvs call, then emit
    # an all-sites VCF combining monomorphic ALT=. (DP-only) & ALT=<*> rows with variant rows!
    p_allsites_call = subprocess.run(
        [
            ns,
            *map(
                str,
                [
                    "call",
                    "-f",
                    ref,
                    "-L",
                    bed,
                    "--no-indels",
                    "--all-snvs",
                    "--model",
                    "pg-lodo",
                    "--min-pgq",
                    "55",
                    "--min-ao",
                    "3",
                    "--donor-map",
                    dmap,
                    "--pairs",
                    pairs_f,
                    "--bg-samples",
                    bg_normals,
                    *bams,
                ],
            ),
        ],
        text=True,
        capture_output=True,
        check=True,
    )
    _, list_all_call, _ = parse_vcf_full(p_allsites_call.stdout)
    by_coord = {}
    for r in list_all_call:
        by_coord.setdefault((r["chrom"], r["pos"]), []).append(r)

    all_sites_lines = [ann_hdr.rstrip("\n")]
    for (chrom, pos1), rlist in sorted(
        by_coord.items(), key=lambda kv: (0 if kv[0][0] == "chr1" else 1, kv[0][1])
    ):
        ref_b = rlist[0]["ref"]
        active_alts = [r for r in rlist if int(r["info"]["AO"]) > 0]
        if not active_alts:
            # Exercise both monomorphic ALT=. (DP-only!) and gVCF-style ALT=<*> rows
            if pos1 % 2 == 0:
                cells = []
                for s in s_names:
                    dp_v = int(rlist[0]["samples"][s]["DP"])
                    cells.append(f"./.:{dp_v}" if dp_v == 0 else f"0/0:{dp_v}")
                all_sites_lines.append(
                    f"{chrom}\t{pos1}\t.\t{ref_b}\t.\t.\tPASS\t.\tGT:DP\t" + "\t".join(cells)
                )
            else:
                cells = []
                for s in s_names:
                    dp_v = int(rlist[0]["samples"][s]["DP"])
                    cells.append("./.:0:0,0:." if dp_v == 0 else f"0/0:{dp_v}:{dp_v},0:99")
                all_sites_lines.append(
                    f"{chrom}\t{pos1}\t.\t{ref_b}\t<*>\t.\tPASS\t.\tGT:DP:AD:GQ\t"
                    + "\t".join(cells)
                )
        else:
            alt_str = ",".join(r["alt"] for r in active_alts)
            cells = [fmt_cell_from_calls(s, active_alts) for s in s_names]
            all_sites_lines.append(
                f"{chrom}\t{pos1}\t.\t{ref_b}\t{alt_str}\t50.0\tPASS\tUPSTREAM_NOTE=allsites\tGT:DP:AD:GQ\t"
                + "\t".join(cells)
            )
    allsites_vcf = work / "panel_allsites.vcf"
    allsites_vcf.write_text("\n".join(all_sites_lines) + "\n")

    allsites_exp_bg = work / "allsites_exported.bg"
    allsites_ann_txt = run(
        ns,
        "annotate",
        "-f",
        ref,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "55",
        "--all-sites",
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        "--bg-samples",
        bg_normals,
        "--export-bg-model",
        allsites_exp_bg,
        "-t",
        "4",
        allsites_vcf,
    ).decode()
    _, _, by_as_ann = parse_vcf_full(allsites_ann_txt)
    as_120 = by_as_ann[("chr1", 120, "A", "C")]
    assert as_120["info"]["UPSTREAM_NOTE"] == "allsites"
    for s in s_names:
        for k_f in ("PGQ", "S_MULT", "BG_DON", "BG_DP", "BG_AO", "BG_STAT"):
            assert as_120["samples"][s][k_f] == snv_120["samples"][s][k_f]

    # Reload the --all-sites-exported --bg-model on variant-only VCF (regression for sorted sparse bg alts)
    # AND reload a call-exported -Q 25 --overlap-mode discard-discordant --bg-model in annotate!
    reloaded_from_as = run(
        ns,
        "annotate",
        "-f",
        ref,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "55",
        "--bg-model",
        allsites_exp_bg,
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        var_vcf,
    ).decode()
    _, _, by_rel_as = parse_vcf_full(reloaded_from_as)
    assert by_rel_as[("chr1", 135, "T", "C,G")]["samples"]["T0_a"]["PGQ"] == a135["samples"]["T0_a"]["PGQ"]

    q25_bg = work / "q25_modeb.bg"
    run(
        ns,
        "call",
        "-f",
        ref,
        "-L",
        bed,
        "-Q",
        "25",
        "--overlap-mode",
        "discard-discordant",
        "--no-indels",
        "--model",
        "pg-lodo",
        "--min-pgq",
        "55",
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        "--bg-samples",
        bg_normals,
        "--export-bg-model",
        q25_bg,
        *bams,
    )
    q25_ann = run(
        ns,
        "annotate",
        "-f",
        ref,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "55",
        "--bg-model",
        q25_bg,
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        var_vcf,
    ).decode()
    _, _, by_q25_ann = parse_vcf_full(q25_ann)
    assert by_q25_ann[("chr1", 120, "A", "C")]["samples"]["T0_a"]["PGQ"] == snv_120["samples"]["T0_a"]["PGQ"]

    # --- 5. Audit counterexample regressions (Findings A-J) ---
    import gzip
    import hashlib
    import json
    import struct

    # A & C: All-sites validator (sparse, consecutive variant-only, positive symbolic <*>, AD-only)
    # and padded/split/multiallelic SNV exposure reconciliation.
    fa_a = work / "audit_a.fa"
    fa_a.write_text(">chr1\n" + "A" * 3200 + "\n")
    run(sam, "faidx", fa_a)
    hdr_a = (
        "##fileformat=VCFv4.3\n"
        "##contig=<ID=chr1,length=3200>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="ad">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tT\tN1\tN2\tN3\tN4\n"
    )

    def run_allsites_case(tag, row_builder, expect_ok):
        vp = work / f"as_{tag}.vcf"
        rows = [hdr_a]
        for pos in range(1, 3001):
            built = row_builder(pos)
            if built is not None:
                if isinstance(built, list):
                    rows.extend(x + "\n" for x in built)
                else:
                    rows.append(built + "\n")
        vp.write_text("".join(rows))
        out_p = work / f"as_{tag}.out.vcf"
        bg_p = work / f"as_{tag}.bg"
        res = subprocess.run(
            [
                ns,
                "annotate",
                "-f",
                str(fa_a),
                "--model",
                "pg-lodo-m2",
                "--min-pgq",
                "30",
                "--all-sites",
                "--export-bg-model",
                str(bg_p),
                "-o",
                str(out_p),
                str(vp),
            ],
            text=True,
            capture_output=True,
        )
        assert (res.returncode == 0) == expect_ok, (tag, res.returncode, res.stderr)
        if not expect_ok:
            assert not out_p.exists()
            assert not (work / f"as_{tag}.bg.json").exists()
        return res, out_p, bg_p

    # Reject sparse every-2nd-coordinate, consecutive variant-only, single-carrier variant-only, and positive <*>
    run_allsites_case(
        "odd",
        lambda i: f"chr1\t{i}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:99,1"] * 5)
        if i % 2
        else None,
        False,
    )
    run_allsites_case(
        "every",
        lambda i: f"chr1\t{i}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:99,1"] * 5),
        False,
    )
    run_allsites_case(
        "dense_gap",
        lambda i: f"chr1\t{i}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:99,1"] * 5)
        if i % 100 != 0
        else None,
        False,
    )
    run_allsites_case(
        "one_of_five_var",
        lambda i: f"chr1\t{i}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
        + "\t".join("100:99,1" if j == (i % 5) else "100:100,0" for j in range(5)),
        False,
    )
    run_allsites_case(
        "symbol_pos",
        lambda i: f"chr1\t{i}\t.\tA\t<*>\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:99,1"] * 5),
        False,
    )
    # Accept legitimate zero-support ALT=<*> and FORMAT=AD-only all-sites inputs
    run_allsites_case(
        "symbol_zero",
        lambda i: f"chr1\t11\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:990,10"] * 5)
        if i == 11
        else f"chr1\t{i}\t.\tA\t<*>\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100,0"] * 5),
        True,
    )
    run_allsites_case(
        "ad_only",
        lambda i: f"chr1\t11\t.\tA\tC\t.\tPASS\t.\tAD\t" + "\t".join(["990,10"] * 5)
        if i == 11
        else f"chr1\t{i}\t.\tA\t.\t.\tPASS\t.\tAD\t" + "\t".join(["100"] * 5),
        True,
    )

    # C: Equivalent normalized vs padded SNVs (direct2 == same == noref), conflicting destination DP,
    # conflicting duplicate AO, split AO sum > DP, and multiallelic padded SNV + deletion.
    _, out_dir2, bg_dir2 = run_allsites_case(
        "direct2",
        lambda i: (
            f"chr1\t10\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:1000"] * 5)
            if i == 10
            else f"chr1\t11\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:970,30"] * 5)
            if i == 11
            else f"chr1\t{i}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5)
        ),
        True,
    )
    _, out_same, bg_same = run_allsites_case(
        "same",
        lambda i: (
            f"chr1\t10\t.\tAA\tAC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:970,30"] * 5)
            if i == 10
            else f"chr1\t11\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:1000"] * 5)
            if i == 11
            else f"chr1\t{i}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5)
        ),
        True,
    )
    _, out_noref, bg_noref = run_allsites_case(
        "noref",
        lambda i: (
            f"chr1\t10\t.\tAA\tAC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:970,30"] * 5)
            if i == 10
            else None
            if i == 11
            else f"chr1\t{i}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5)
        ),
        True,
    )
    _, _, by_dir2 = parse_vcf_full(out_dir2.read_text())
    _, _, by_same = parse_vcf_full(out_same.read_text())
    _, _, by_noref = parse_vcf_full(out_noref.read_text())
    t_dir2 = by_dir2[("chr1", 11, "A", "C")]["samples"]["T"]
    t_same = by_same[("chr1", 10, "AA", "AC")]["samples"]["T"]
    t_noref = by_noref[("chr1", 10, "AA", "AC")]["samples"]["T"]
    assert (t_dir2["BG_DON"], t_dir2["BG_DP"], t_dir2["BG_AO"]) == ("4", "4000", "120")
    assert t_dir2["PGQ"] == t_same["PGQ"] == t_noref["PGQ"]
    assert (
        Path(f"{bg_dir2}.counts.gz").read_bytes()
        == Path(f"{bg_same}.counts.gz").read_bytes()
        == Path(f"{bg_noref}.counts.gz").read_bytes()
    )
    # Frozen-model annotation parity between normalized A>C and padded AA>AC (including multiallelic AA>AC,A)
    pad_frozen_vcf = work / "pad_frozen.vcf"
    pad_frozen_vcf.write_text(
        hdr_a.replace("#CHROM", '##INFO=<ID=UPSTREAM,Number=1,Type=String,Description="u">\n#CHROM')
        + "chr1\t11\t.\tA\tC\t.\tPASS\tUPSTREAM=keep1\tDP:AD\t"
        + "\t".join(["1000:970,30"] * 5)
        + "\n"
        + "chr1\t10\t.\tAA\tAC,A\t.\tPASS\tUPSTREAM=keep2\tDP:AD\t1000:950,30,20\t"
        + "\t".join(["1000:970,30,0"] * 4)
        + "\n"
    )
    pad_frozen_out = run(
        ns,
        "annotate",
        "-f",
        fa_a,
        "--model",
        "pg-lodo-m2",
        "--min-pgq",
        "30",
        "--bg-model",
        bg_dir2,
        pad_frozen_vcf,
    ).decode()
    _, _, by_pf = parse_vcf_full(pad_frozen_out)
    assert by_pf[("chr1", 11, "A", "C")]["info"]["UPSTREAM"] == "keep1"
    assert by_pf[("chr1", 10, "AA", "AC,A")]["info"]["UPSTREAM"] == "keep2"
    assert by_pf[("chr1", 10, "AA", "AC,A")]["info"]["MODEL"] == "PG_LODO_M2,COMPAT"
    assert (
        by_pf[("chr1", 10, "AA", "AC,A")]["samples"]["T"]["PGQ"].split(",")[0]
        == by_pf[("chr1", 11, "A", "C")]["samples"]["T"]["PGQ"]
    )

    # Reject conflicting destination DP, conflicting duplicate AO, and split AO sum > DP
    run_allsites_case(
        "padded_dp_conflict",
        lambda i: (
            f"chr1\t10\t.\tAA\tAC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:970,30"] * 5)
            if i == 10
            else f"chr1\t{i}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5)
        ),
        False,
    )
    run_allsites_case(
        "dup_ao_conflict",
        lambda i: (
            [
                f"chr1\t11\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:970,30"] * 5),
                f"chr1\t11\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:950,50"] * 5),
            ]
            if i == 11
            else f"chr1\t{i}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5)
        ),
        False,
    )
    run_allsites_case(
        "split_ao_exceeds_dp",
        lambda i: (
            [
                f"chr1\t11\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:40,60"] * 5),
                f"chr1\t11\t.\tA\tT\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:40,60"] * 5),
            ]
            if i == 11
            else f"chr1\t{i}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5)
        ),
        False,
    )

    # B: 6 canonical bases padded with 119 N bases per interval must fail live BAM training
    six_fa = work / "six_n.fa"
    six_fa.write_text("".join(f">c{i}\nA" + "N" * 199 + "\n" for i in range(6)))
    run(sam, "faidx", six_fa)
    six_bed = work / "six_n.bed"
    six_bed.write_text("".join(f"c{i}\t0\t120\n" for i in range(6)))
    bams_six = []
    for s_idx in range(5):
        sam_six = (
            "@HD\tVN:1.6\tSO:coordinate\n"
            + "".join(f"@SQ\tSN:c{i}\tLN:200\n" for i in range(6))
            + f"@RG\tID:r\tSM:S{s_idx}\n"
            + "".join(
                f"r{i}_{k}\t0\tc{i}\t1\t60\t1M\t*\t0\t0\t{'C' if (s_idx == 0 and i == 0 and k < 10) else 'A'}\tI\tRG:Z:r\n"
                for i in range(6)
                for k in range(50)
            )
        )
        bp_six = work / f"six_{s_idx}.bam"
        run(sam, "sort", "-o", bp_six, "-", stdin=sam_six.encode())
        run(sam, "index", bp_six)
        bams_six.append(bp_six)
    res_six = subprocess.run(
        [
            ns,
            "call",
            "-f",
            str(six_fa),
            "-L",
            str(six_bed),
            "-B",
            "--model",
            "pg-lodo-m2",
            "--min-pgq",
            "20",
            "--export-bg-model",
            str(work / "six.bg"),
            *map(str, bams_six),
        ],
        text=True,
        capture_output=True,
    )
    assert res_six.returncode != 0 and "500 callable" in res_six.stderr
    assert not (work / "six.bg.json").exists()

    # D: Frozen-model donor collision when external sample named D1 is paired (TUMOR=D1, NORMAL=NEW)
    d1_pair_vcf = work / "d1_pair.vcf"
    d1_lines = []
    for ln in var_vcf.read_text().splitlines():
        cols = ln.split("\t")
        if ln.startswith("##"):
            d1_lines.append(ln)
        elif ln.startswith("#CHROM"):
            cols[9], cols[10] = "D1", "NEW"
            d1_lines.append("\t".join(cols[:11]))
        else:
            d1_lines.append("\t".join(cols[:11]))
    d1_pair_vcf.write_text("\n".join(d1_lines) + "\n")
    pair_d1 = work / "pair_d1.tsv"
    pair_d1.write_text("TUMOR\tNORMAL\nD1\tNEW\n")
    for bg_cand in (m2_bg_pref, bg_pref):
        r_amb = subprocess.run(
            [
                ns,
                "annotate",
                "-f",
                str(ref),
                "--model",
                "pg-lodo-m2" if bg_cand == m2_bg_pref else "pg-lodo",
                "--min-pgq",
                "40",
                "--bg-model",
                str(bg_cand),
                "--pairs",
                str(pair_d1),
                str(d1_pair_vcf),
            ],
            text=True,
            capture_output=True,
        )
        assert r_amb.returncode != 0 and "matches a donor identifier" in r_amb.stderr
    map_d1_same = work / "map_d1_same.tsv"
    map_d1_same.write_text("SAMPLE\tDONOR\nD1\tD1\n")
    map_d1_ext = work / "map_d1_ext.tsv"
    map_d1_ext.write_text("SAMPLE\tDONOR\nD1\tEXT_DONOR\n")
    ann_d1_same = run(
        ns,
        "annotate",
        "-f",
        ref,
        "--model",
        "pg-lodo-m2",
        "--min-pgq",
        "40",
        "--bg-model",
        m2_bg_pref,
        "--pairs",
        pair_d1,
        "--donor-map",
        map_d1_same,
        d1_pair_vcf,
    ).decode()
    ann_d1_ext = run(
        ns,
        "annotate",
        "-f",
        ref,
        "--model",
        "pg-lodo-m2",
        "--min-pgq",
        "40",
        "--bg-model",
        m2_bg_pref,
        "--pairs",
        pair_d1,
        "--donor-map",
        map_d1_ext,
        d1_pair_vcf,
    ).decode()
    _, _, by_d1_same = parse_vcf_full(ann_d1_same)
    _, _, by_d1_ext = parse_vcf_full(ann_d1_ext)
    assert by_d1_same[("chr1", 120, "A", "C")]["samples"]["D1"]["BG_DON"] == "11"
    assert by_d1_same[("chr1", 120, "A", "C")]["samples"]["NEW"]["BG_DON"] == "11"
    assert by_d1_ext[("chr1", 120, "A", "C")]["samples"]["D1"]["BG_DON"] == "12"
    assert by_d1_ext[("chr1", 120, "A", "C")]["samples"]["NEW"]["BG_DON"] == "12"

    # E: Zero-power normals must remain LowPower and produce STATUS=UNKNOWN even at --min-pgq 0
    pgq0_ao10 = run(
        ns,
        "call",
        "-f",
        ref,
        "-L",
        bed,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "0",
        "--min-qval",
        "30",
        "--min-ao",
        "10",
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        "--bg-samples",
        bg_normals,
        "-t",
        "4",
        *bams,
    ).decode()
    _, _, by_q0 = parse_vcf_full(pgq0_ao10)
    r_q0_120_c2 = by_q0[("chr2", 120, "A", "C")]["samples"]
    assert r_q0_120_c2["N2_low"]["FT"] == "LowPower"
    assert r_q0_120_c2["N2_low"]["GT"] == "./."
    assert float(r_q0_120_c2["N2_low"]["QVAL_minAF"]) == 0.0
    assert r_q0_120_c2["T2"]["STATUS"] == "UNKNOWN"
    # Eligible normal N0 (DP=200, y01=38 >= 10) still confirms SOMATIC at --min-pgq 0
    r_q0_120_c1 = by_q0[("chr1", 120, "A", "C")]["samples"]
    assert r_q0_120_c1["N0"]["FT"] == "PASS" and r_q0_120_c1["N0"]["GT"] == "0/0"
    assert r_q0_120_c1["T0_a"]["STATUS"] == "SOMATIC"
    # NoDepth, StrandBias, and absent-normal pairs also remain UNKNOWN at --min-pgq 0
    k_c2_135 = [k for k in by_q0 if k[0] == "chr2" and k[1] == 135][0]
    k_c2_150 = [k for k in by_q0 if k[0] == "chr2" and k[1] == 150][0]
    k_c2_165 = [k for k in by_q0 if k[0] == "chr2" and k[1] == 165][0]
    assert by_q0[k_c2_135]["samples"]["T3"]["STATUS"] == "UNKNOWN"
    assert by_q0[k_c2_150]["samples"]["T4"]["STATUS"] == "UNKNOWN"
    assert by_q0[k_c2_165]["samples"]["T6_unp"]["STATUS"] == "UNKNOWN"
    # --min-af gate (y01/DP = 38/200 = 0.19 < 0.25) also keeps normal LowPower at --min-pgq 0
    pgq0_af25 = run(
        ns,
        "call",
        "-f",
        ref,
        "-L",
        bed,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "0",
        "--min-qval",
        "30",
        "--min-af",
        "0.25",
        "--donor-map",
        dmap,
        "--pairs",
        pairs_f,
        "--bg-samples",
        bg_normals,
        "-t",
        "2",
        *bams,
    ).decode()
    _, _, by_q0_af = parse_vcf_full(pgq0_af25)
    assert by_q0_af[("chr2", 120, "A", "C")]["samples"]["T2"]["STATUS"] == "UNKNOWN"
    assert by_q0_af[("chr2", 120, "A", "C")]["samples"]["N2_low"]["FT"] == "LowPower"

    # F: Donor-aware contamination check applies consistently to mixed SNVs and compat indels
    rep_bam = build_bam(
        "Rep",
        lambda c, a: 200,
        snvs=[("chr1", 120, "C", 18, False)],
        indels=[("chr1", 150, "1D", "", 18)],
    )
    dmap_same_don = work / "donors_rep_same.tsv"
    dmap_same_don.write_text(dmap.read_text() + "Rep\tN0\n")
    dmap_unrel_don = work / "donors_rep_unrel.tsv"
    dmap_unrel_don.write_text(dmap.read_text() + "Rep\tD_UNRELATED\n")
    vcf_rep_same = run(
        ns,
        "call",
        "-f",
        ref,
        "-L",
        bed,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "55",
        "--min-qval",
        "30",
        "--donor-map",
        dmap_same_don,
        "--pairs",
        pairs_f,
        "--bg-samples",
        bg_normals,
        "-t",
        "2",
        *bams,
        rep_bam,
    ).decode()
    _, _, by_rep_same = parse_vcf_full(vcf_rep_same)
    assert by_rep_same[("chr1", 120, "A", "C")]["samples"]["T0_a"]["STATUS"] == "SOMATIC"
    del_150_key = [k for k in by_rep_same if k[0] == "chr1" and k[1] == 150][0]
    assert by_rep_same[del_150_key]["samples"]["T0_a"]["STATUS"] == "SOMATIC"

    vcf_rep_unrel = run(
        ns,
        "call",
        "-f",
        ref,
        "-L",
        bed,
        "--model",
        "pg-lodo",
        "--min-pgq",
        "55",
        "--min-qval",
        "30",
        "--donor-map",
        dmap_unrel_don,
        "--pairs",
        pairs_f,
        "--bg-samples",
        bg_normals,
        "-t",
        "2",
        *bams,
        rep_bam,
    ).decode()
    _, _, by_rep_unrel = parse_vcf_full(vcf_rep_unrel)
    assert by_rep_unrel[("chr1", 120, "A", "C")]["samples"]["T0_a"]["STATUS"] == "POSSIBLE_CONTAMINATION_FROM_Rep"
    assert by_rep_unrel[del_150_key]["samples"]["T0_a"]["STATUS"] == "POSSIBLE_CONTAMINATION_FROM_Rep"

    # H: Checked 64-bit donor DP/AO aggregation (zero UBSan overflow at 1.2e9 + 1.2e9, explicit
    # 32-bit VCF output schema guard above INT32_MAX, and valid execution at 9e8 + 9e8).
    dmap_h = work / "dmap_h64.tsv"
    dmap_h.write_text("SAMPLE\tDONOR\nR1\tD0\nR2\tD0\nN1\tN1\nN2\tN2\nN3\tN3\nN4\tN4\n")
    hdr_h = (
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=3200>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="ad">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR1\tR2\tN1\tN2\tN3\tN4\n"
    )
    for tag_h, dp_rep, ok_h in (("h_over", 1200000000, False), ("h_ok", 900000000, True)):
        vh = work / f"{tag_h}.vcf"
        vh.write_text(
            hdr_h
            + "".join(
                f"chr1\t10\t.\tA\tC\t.\tPASS\t.\tDP:AD\t{dp_rep}:{dp_rep - 10},10\t{dp_rep}:{dp_rep},0\t100:100,0\t100:100,0\t100:100,0\t100:100,0\n"
                if p_i == 10
                else f"chr1\t{p_i}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t{dp_rep}:{dp_rep}\t{dp_rep}:{dp_rep}\t100:100\t100:100\t100:100\t100:100\n"
                for p_i in range(1, 2601)
            )
        )
        res_h = subprocess.run(
            [
                ns,
                "annotate",
                "-f",
                str(fa_a),
                "--model",
                "pg-lodo-m2",
                "--min-pgq",
                "20",
                "--all-sites",
                "--donor-map",
                str(dmap_h),
                "--export-bg-model",
                str(work / f"{tag_h}.bg"),
                "-o",
                str(work / f"{tag_h}.out.vcf"),
                str(vh),
            ],
            text=True,
            capture_output=True,
        )
        assert "runtime error:" not in res_h.stderr and "UndefinedBehaviorSanitizer" not in res_h.stderr
        assert (res_h.returncode == 0) == ok_h, (tag_h, res_h.returncode, res_h.stderr)
        if not ok_h:
            assert "exceeds 32-bit VCF integer limit" in res_h.stderr

    # I: --bg-unit library combined with --pairs rejected at startup in both call and annotate
    for bad_lib_pairs in (
        [
            "call",
            "-f",
            ref,
            "-L",
            bed,
            "--model",
            "pg-lodo-m2",
            "--min-pgq",
            "30",
            "--bg-unit",
            "library",
            "--pairs",
            pairs_f,
            *bams,
        ],
        [
            "annotate",
            "-f",
            ref,
            "--model",
            "pg-lodo-m2",
            "--min-pgq",
            "30",
            "--bg-unit",
            "library",
            "--pairs",
            pairs_f,
            "--all-sites",
            var_vcf,
        ],
    ):
        r_lp = subprocess.run([ns, *map(str, bad_lib_pairs)], text=True, capture_output=True)
        assert r_lp.returncode == 2 and "--pairs cannot be combined with --bg-unit library" in r_lp.stderr

    # J: Artifact integrity checks with recomputed SHA-256 checksums:
    # (1) missing 28-byte BGZF EOF, (2) truncated terminal chunk when querying chr1 only,
    # (3) summed sparse AO > library DP, and (4) JSON \u014e0 escape vs valid \u004e0.
    raw_pay = Path(f"{m2_bg_pref}.json").read_text().strip().split('"payload":')[1][:-1]
    raw_cnt = Path(f"{m2_bg_pref}.counts.gz").read_bytes()
    meta_j = json.loads(raw_pay)
    chr1_only_vcf = work / "chr1_only_audit.vcf"
    chr1_only_vcf.write_text(
        "\n".join(
            ln for ln in var_vcf.read_text().splitlines() if ln.startswith("#") or ln.startswith("chr1\t")
        )
        + "\n"
    )

    def run_tampered_bg(tag_j, pay_txt, cnt_bytes):
        cp = work / f"tamper_{tag_j}.bg.counts.gz"
        jp = work / f"tamper_{tag_j}.bg.json"
        cp.write_bytes(cnt_bytes)
        pay2 = pay_txt.replace(
            hashlib.sha256(raw_cnt).hexdigest(), hashlib.sha256(cnt_bytes).hexdigest()
        )
        jp.write_text(
            '{"needlestack_bg_meta_sha256":"'
            + hashlib.sha256(pay2.encode()).hexdigest()
            + '","payload":'
            + pay2
            + "}\n"
        )
        return subprocess.run(
            [
                ns,
                "annotate",
                "-f",
                str(ref),
                "--model",
                "pg-lodo-m2",
                "--min-pgq",
                "40",
                "--bg-model",
                str(work / f"tamper_{tag_j}.bg"),
                str(chr1_only_vcf),
            ],
            text=True,
            capture_output=True,
        )

    assert run_tampered_bg("no_eof28", raw_pay, raw_cnt[:-28]).returncode != 0

    # Truncate terminal chunk and re-compress with valid 28-byte BGZF EOF via Python gzip/BGZF block
    # or raw BGZF EOF trailer appended to truncated terminal chunk
    BGZF_EOF = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00"
    o1, o2 = [ck["voff"] >> 16 for ck in meta_j["chunks"]]
    assert run_tampered_bg("trunc_term_with_eof", raw_pay, raw_cnt[:o2] + BGZF_EOF).returncode != 0

    # Craft valid BGZF block via bcftools/htslib or Python zlib raw deflate for (1) truncated terminal
    # chunk payload and (2) ao_sum 110 + 110 = 220 > DP 200 in chunk 0
    import zlib

    def bgzf_block(uncompressed: bytes) -> bytes:
        comp_obj = zlib.compressobj(6, zlib.DEFLATED, -15)
        cdata = comp_obj.compress(uncompressed) + comp_obj.flush()
        bsize = 18 + len(cdata) + 8 - 1
        crc = zlib.crc32(uncompressed) & 0xFFFFFFFF
        hdr_b = struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, bsize)
        trl_b = struct.pack("<II", crc, len(uncompressed) & 0xFFFFFFFF)
        return hdr_b + cdata + trl_b

    term_plain = gzip.decompress(raw_cnt[o2:])
    assert (
        run_tampered_bg(
            "trunc_term_deflated", raw_pay, raw_cnt[:o2] + bgzf_block(term_plain[:-40]) + BGZF_EOF
        ).returncode
        != 0
    )

    c0_plain = bytearray(gzip.decompress(raw_cnt[o1:o2]))
    nbl_j = sum(1 for s_it in meta_j["cohort_samples"] if s_it["is_bg"])
    ofs_j = 4
    while ofs_j < len(c0_plain):
        pos_j = struct.unpack_from("<q", c0_plain, ofs_j + 4)[0]
        nz_ofs = ofs_j + 19 + 4 * nbl_j
        nz_cnt = struct.unpack_from("<H", c0_plain, nz_ofs)[0]
        ent_ofs = nz_ofs + 2
        if pos_j == 119:
            bad_ents = [(0, 1, 110), (0, 2, 110)]
            mod_c0 = (
                bytes(c0_plain[:nz_ofs])
                + struct.pack("<H", len(bad_ents))
                + b"".join(struct.pack("<HBi", * row_e) for row_e in bad_ents)
                + bytes(c0_plain[ent_ofs + 7 * nz_cnt :])
            )
            z_c0 = bgzf_block(mod_c0)
            mod_pay = raw_pay.replace(str(o2 << 16), str((o1 + len(z_c0)) << 16))
            r_aosum = run_tampered_bg("ao_sum", mod_pay, raw_cnt[:o1] + z_c0 + raw_cnt[o2:])
            assert r_aosum.returncode != 0 and "exceeds library depth" in r_aosum.stderr
            break
        ofs_j = ent_ofs + 7 * nz_cnt

    assert (
        run_tampered_bg("unicode_u014e0", raw_pay.replace('"unit":"N0"', '"unit":"\\u014e0"', 1), raw_cnt).returncode
        != 0
    )
    assert (
        run_tampered_bg("unicode_u004e0", raw_pay.replace('"unit":"N0"', '"unit":"\\u004e0"', 1), raw_cnt).returncode
        == 0
    )

    # K: Release-candidate regressions:
    # (1) Ultra-deep complete panels (DP=50,000, mean ALT=5, 10, 15 with 0 zero-allele cells) and
    #     negatively-correlated heterogeneous depth/error panels (50k@2e-4 + 200k@1e-4) pass both PG models.
    # (2) Missing-observation substitution (0:.,.), high-AF single-carrier variant-only, and positive
    #     symbolic FORMAT/AO (<NON_REF>, <*>, ALT=.) fail both PG models.
    # (3) bcftools norm -m -any split vs unsplit all-sites panels produce byte-identical .bg models and PGQ.
    # (4) Frozen --bg-model rejects contradictory duplicate AO, conflicting DP, sum(AO)>DP (including across
    #     the 1024-record batch boundary) while accepting identical duplicates and preserving upstream fields.
    # (5) --min-dp 100000001 and --max-bg-af 1e-10 round-trip cleanly through --export-bg-model / --bg-model.
    # (6) Documentation benchmark numbers match verified denominators and percentages.
    rc_ref = work / "rc_deep_ref.fa"
    rc_ref.write_text(">chr1\n" + "A" * 1600 + "\n")
    run(sam, "faidx", rc_ref)
    rc_pos = [b * 200 + j + 1 for b in range(6) for j in range(120)]  # 720 bp across 6 >= 5 target blocks
    rc_hdr = (
        "##fileformat=VCFv4.3\n"
        "##contig=<ID=chr1,length=1600>\n"
        '##FILTER=<ID=UpPass,Description="Upstream pass">\n'
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Upstream AF">\n'
        '##INFO=<ID=CUST,Number=1,Type=String,Description="Custom upstream tag">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n'
        '##FORMAT=<ID=AO,Number=A,Type=Integer,Description="Alternate count">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tU1\tU2\tU3\tU4\tU5\n"
    )

    # (1) Ultra-deep complete 720-bp panels across 6 blocks (including lam=15 with 0 zero-allele cells)
    # and negatively-correlated 50k/200k heterogeneous panel
    for tag_u, cell_fn in (
        ("umi_lam15_nozeros", lambda pos1: ["50000:49955,15,15,15"] * 5),
        (
            "umi_mix_50k_200k",
            lambda pos1: (
                ["50000:49970,10,10,10"] * 3 + ["200000:199940,20,20,20"] * 2
                if pos1 > 1
                else ["50000:49980,0,10,10", "50000:49980,10,0,10", "50000:49970,10,10,10",
                      "200000:199940,20,20,20", "200000:199940,20,20,20"]
            ),
        ),
    ):
        uvcf = work / f"{tag_u}.vcf"
        uvcf.write_text(
            rc_hdr
            + "".join(
                f"chr1\t{p1}\t.\tA\tC,G,T\t.\tPASS\t.\tDP:AD\t" + "\t".join(cell_fn(p1)) + "\n"
                for p1 in rc_pos
            )
        )
        for mdl_u in ("pg-lodo-m2", "pg-lodo"):
            r_u = subprocess.run(
                [ns, "annotate", "-f", str(rc_ref), "--model", mdl_u, "--min-pgq", "30",
                 "--all-sites", "-o", "/dev/null", str(uvcf)],
                text=True,
                capture_output=True,
            )
            assert r_u.returncode == 0, (tag_u, mdl_u, r_u.stderr)

    # (2) Missing-observation substitution (0:.,.), high-AF single-carrier, and positive symbolic AO
    for bad_tag, bad_fn in (
        (
            "missing_sub3",
            lambda p1: f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
            + "\t".join(
                "10000:9993,7" if ((p1 + s_i) % 5) < 3 else "0:.,." for s_i in range(5)
            ),
        ),
        (
            "single_highaf_carrier",
            lambda p1: f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
            + "\t".join("100:50,50" if (p1 % 5) == s_i else "100:100,0" for s_i in range(5)),
        ),
        (
            "sym_nonref_pos_ao",
            lambda p1: (
                f"chr1\t{p1}\t.\tA\t<NON_REF>\t.\tPASS\t.\tDP:AD:AO\t" + "\t".join(["100:99,0:1"] * 5)
                if p1 == 250
                else f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5)
            ),
        ),
        (
            "sym_star_pos_ao",
            lambda p1: (
                f"chr1\t{p1}\t.\tA\t<*>\t.\tPASS\t.\tDP:AD:AO\t" + "\t".join(["100:100,0:1"] * 5)
                if p1 == 250
                else f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5)
            ),
        ),
        (
            "ref_dot_pos_ao",
            lambda p1: (
                f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD:AO\t" + "\t".join(["100:100:1"] * 5)
                if p1 == 250
                else f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5)
            ),
        ),
    ):
        bvcf = work / f"rc_bad_{bad_tag}.vcf"
        bvcf.write_text(rc_hdr + "".join(bad_fn(p1) + "\n" for p1 in rc_pos))
        for mdl_b in ("pg-lodo-m2", "pg-lodo"):
            r_b = subprocess.run(
                [ns, "annotate", "-f", str(rc_ref), "--model", mdl_b, "--min-pgq", "30",
                 "--all-sites", "-o", "/dev/null", str(bvcf)],
                text=True,
                capture_output=True,
            )
            assert r_b.returncode != 0, (bad_tag, mdl_b)

    # Zero-support <NON_REF> and <*> with FORMAT=DP:AD:AO 100:100,0:0 remain accepted
    ok_sym_vcf = work / "rc_ok_sym_ao0.vcf"
    ok_sym_vcf.write_text(
        rc_hdr
        + "".join(
            f"chr1\t{p1}\t.\tA\t{'<NON_REF>' if p1 % 2 else '<*>'}\t.\tPASS\t.\tDP:AD:AO\t"
            + "\t".join(["100:100,0:0"] * 5)
            + "\n"
            for p1 in rc_pos
        )
    )
    assert (
        subprocess.run(
            [ns, "annotate", "-f", str(rc_ref), "--model", "pg-lodo", "--min-pgq", "30",
             "--all-sites", "-o", "/dev/null", str(ok_sym_vcf)],
            text=True,
            capture_output=True,
        ).returncode
        == 0
    )

    # (3) bcftools norm -m -any split vs unsplit live training & export parity
    unsplit_all_vcf = work / "rc_consistent_unsplit.vcf"
    unsplit_all_vcf.write_text(
        rc_hdr
        + "".join(
            (
                f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5) + "\n"
                if p1 % 5 == 0
                else (
                    f"chr1\t{p1}\trs{p1}\tA\tC,G\t50.5\tUpPass\tAF=0.01,0.01;CUST=ok\tGT:DP:AD\t"
                    + "\t".join(["0/0:100:99,1,0"] * 3 + ["0/0:100:99,0,1"] * 2)
                    + "\n"
                )
            )
            for p1 in rc_pos
        )
    )
    split_all_vcf = work / "rc_consistent_split.vcf"
    run(bcf, "norm", "-m", "-any", "-Ov", "-o", split_all_vcf, unsplit_all_vcf)
    for mdl_c in ("pg-lodo-m2", "pg-lodo"):
        bg_un = work / f"rc_un_{mdl_c}.bg"
        bg_sp = work / f"rc_sp_{mdl_c}.bg"
        out_un = run(
            ns, "annotate", "-f", rc_ref, "--model", mdl_c, "--min-pgq", "30",
            "--all-sites", "--export-bg-model", bg_un, unsplit_all_vcf,
        ).decode()
        out_sp = run(
            ns, "annotate", "-f", rc_ref, "--model", mdl_c, "--min-pgq", "30",
            "--all-sites", "--export-bg-model", bg_sp, split_all_vcf,
        ).decode()
        assert Path(f"{bg_un}.json").read_bytes() == Path(f"{bg_sp}.json").read_bytes()
        assert Path(f"{bg_un}.counts.gz").read_bytes() == Path(f"{bg_sp}.counts.gz").read_bytes()
        _, _, by_un = parse_vcf_full(out_un)
        _, _, by_sp = parse_vcf_full(out_sp)
        u1 = by_un[("chr1", 1, "A", "C,G")]
        s1_c = by_sp[("chr1", 1, "A", "C")]
        s1_g = by_sp[("chr1", 1, "A", "G")]
        assert s1_c["qual"] == "50.5" and s1_c["filter"] == "UpPass" and s1_c["info"]["CUST"] == "ok"
        for smp in ("U1", "U4"):
            for fld_c in ("PGQ", "BG_DON", "BG_DP", "BG_AO", "S_MULT", "BG_STAT"):
                assert f"{s1_c['samples'][smp][fld_c]},{s1_g['samples'][smp][fld_c]}" == u1["samples"][smp][fld_c]

    # (4) Frozen --bg-model normalized-locus consistency (including across the 1024-record batch boundary)
    for mdl_f in ("pg-lodo-m2", "pg-lodo"):
        bg_f = work / f"rc_un_{mdl_f}.bg"
        for bad_f_tag, bad_f_body in (
            (
                "dup_ao",
                "chr1\t11\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:970,30"] * 5) + "\n"
                + "chr1\t11\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:969,31"] * 5) + "\n",
            ),
            (
                "conf_dp",
                "chr1\t10\t.\tAA\tAC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["1000:970,30"] * 5) + "\n"
                + "chr1\t11\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5) + "\n",
            ),
            (
                "sum_ao_gt_dp",
                "chr1\t11\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:40,60"] * 5) + "\n"
                + "chr1\t11\t.\tA\tG\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:40,60"] * 5) + "\n",
            ),
            (
                "batch_boundary_1024",
                "".join(
                    f"chr1\t{p1}\t.\tA\t{alt_b}\t.\tPASS\t.\tDP:AD\t"
                    + "\t".join(["100:98,1"] * 5)
                    + "\n"
                    for p1 in rc_pos[:512]
                    for alt_b in ("C", "T")
                )
                + f"chr1\t{rc_pos[511]}\t.\tA\tT\t.\tPASS\t.\tDP:AD\t"
                + "\t".join(["100:97,2"] * 5)
                + "\n",
            ),
        ):
            bf_vcf = work / f"rc_frz_bad_{mdl_f}_{bad_f_tag}.vcf"
            bf_vcf.write_text(rc_hdr + bad_f_body)
            bf_out = work / f"rc_frz_bad_{mdl_f}_{bad_f_tag}_out.vcf"
            r_fb = subprocess.run(
                [ns, "annotate", "-f", str(rc_ref), "--model", mdl_f, "--min-pgq", "30",
                 "--bg-model", str(bg_f), "-o", str(bf_out), str(bf_vcf)],
                text=True,
                capture_output=True,
            )
            assert r_fb.returncode != 0 and not bf_out.exists(), (mdl_f, bad_f_tag, r_fb.stderr)

        # Coherent identical duplicates (even with AO=60 at DP=100, and padded+normalized) pass & preserve fields
        id_dup_vcf = work / f"rc_frz_iddup_{mdl_f}.vcf"
        id_dup_vcf.write_text(
            rc_hdr
            + "chr1\t10\trs10p\tAA\tAC\t77.5\tUpPass\tAF=0.6;CUST=pad\tGT:DP:AD\t"
            + "\t".join(["0/1:100:40,60"] * 5)
            + "\n"
            + "chr1\t11\trs11d\tA\tC\t88.25\tUpPass\tAF=0.6;CUST=dir\tGT:DP:AD\t"
            + "\t".join(["0/1:100:40,60"] * 5)
            + "\n"
        )
        id_out = run(
            ns, "annotate", "-f", rc_ref, "--model", mdl_f, "--min-pgq", "30",
            "--bg-model", bg_f, id_dup_vcf,
        ).decode()
        _, id_recs, _ = parse_vcf_full(id_out)
        assert len(id_recs) == 2
        assert id_recs[0]["qual"] == "77.5" and id_recs[0]["info"]["CUST"] == "pad"
        assert id_recs[1]["qual"] == "88.25" and id_recs[1]["info"]["CUST"] == "dir"
        assert id_recs[0]["samples"]["U1"]["PGQ"] == id_recs[1]["samples"]["U1"]["PGQ"]

    # (5) Option round-trip boundaries: --min-dp 100000001 and --max-bg-af 1e-10
    for opt_tag, opt_flags, opt_dp in (
        ("mindp_1e8p1", ["--min-dp", "100000001"], 100000002),
        ("maxbgaf_1e10", ["--max-bg-af", "1e-10"], 100),
    ):
        ov_all = work / f"rc_opt_{opt_tag}_all.vcf"
        ov_all.write_text(
            rc_hdr
            + "".join(
                f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t"
                + "\t".join([f"{opt_dp}:{opt_dp}"] * 5)
                + "\n"
                for p1 in rc_pos
            )
        )
        ov_var = work / f"rc_opt_{opt_tag}_var.vcf"
        ov_var.write_text(
            rc_hdr
            + f"chr1\t11\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
            + "\t".join([f"{opt_dp}:{opt_dp - 10},10"] * 5)
            + "\n"
        )
        for mdl_o in ("pg-lodo-m2", "pg-lodo"):
            obg = work / f"rc_opt_{opt_tag}_{mdl_o}.bg"
            run(
                ns, "annotate", "-f", rc_ref, "--model", mdl_o, "--min-pgq", "30",
                "--all-sites", *opt_flags, "--export-bg-model", obg, "-o", "/dev/null", ov_all,
            )
            run(
                ns, "annotate", "-f", rc_ref, "--model", mdl_o, "--min-pgq", "30",
                "--bg-model", obg, *opt_flags, "-o", "/dev/null", ov_var,
            )

    # =========================================================================
    # L. Final RC2 regressions: per-unit/external exposure, multi-coord padded
    #    split SNVs, bounded streaming memory across contig orders, CLI/AO checks
    # =========================================================================
    def read_bcf_snv_pgq_words(bcf_file: Path) -> dict[tuple[str, int, str, str, str], int]:
        raw = gzip.decompress(bcf_file.read_bytes())
        assert raw[:5] == b"BCF\x02\x02", raw[:5]
        hlen = struct.unpack_from("<I", raw, 5)[0]
        htxt = raw[9 : 9 + hlen].rstrip(b"\x00").decode()
        contigs: list[str] = []
        fmt_idx_to_id: list[str] = []
        samples: list[str] = []
        # BCF dictionary index order: INFO/FILTER/FORMAT IDs share one sequential dictionary
        # table starting with PASS at index 0 unless declared earlier.
        dict_ids: list[str] = ["PASS"]
        seen_ids = {"PASS"}
        for line in htxt.splitlines():
            if line.startswith("##contig=<"):
                m = re.search(r"ID=([^,>]+)", line)
                if m:
                    contigs.append(m.group(1))
            elif line.startswith(("##FILTER=<", "##INFO=<", "##FORMAT=<")):
                m = re.search(r"ID=([^,>]+)", line)
                if m and m.group(1) not in seen_ids:
                    seen_ids.add(m.group(1))
                    dict_ids.append(m.group(1))
            elif line.startswith("#CHROM\t"):
                samples = line.split("\t")[9:]
        _ = fmt_idx_to_id

        def read_typed_int(buf: bytes, off: int) -> tuple[int, int]:
            tb = buf[off]
            off += 1
            cnt = tb >> 4
            tcode = tb & 0x0F
            if cnt == 15:
                cnt, off = read_typed_int(buf, off)
            assert cnt == 1 and tcode in (1, 2, 3), (cnt, tcode)
            if tcode == 1:
                return struct.unpack_from("<b", buf, off)[0], off + 1
            if tcode == 2:
                return struct.unpack_from("<h", buf, off)[0], off + 2
            return struct.unpack_from("<i", buf, off)[0], off + 4

        def skip_typed_val(buf: bytes, off: int) -> int:
            tb = buf[off]
            off += 1
            cnt = tb >> 4
            tcode = tb & 0x0F
            if cnt == 15:
                cnt, off = read_typed_int(buf, off)
            sz = {0: 0, 1: 1, 2: 2, 3: 4, 5: 4, 7: 1}[tcode]
            return off + cnt * sz

        def read_typed_str(buf: bytes, off: int) -> tuple[str, int]:
            tb = buf[off]
            off += 1
            cnt = tb >> 4
            tcode = tb & 0x0F
            if cnt == 15:
                cnt, off = read_typed_int(buf, off)
            assert tcode == 7, tcode
            s = buf[off : off + cnt].rstrip(b"\x00").decode()
            return s, off + cnt

        out_words: dict[tuple[str, int, str, str, str], int] = {}
        pos = 9 + hlen
        nsmp = len(samples)
        while pos < len(raw):
            l_shared, l_indiv = struct.unpack_from("<II", raw, pos)
            pos += 8
            sh = raw[pos : pos + l_shared]
            indiv = raw[pos + l_shared : pos + l_shared + l_indiv]
            pos += l_shared + l_indiv
            rid, pos0, _rlen, _qual, n_info_al, n_fmt_smp = struct.unpack_from("<iiIfII", sh, 0)
            n_allele = n_info_al >> 16
            n_fmt = n_fmt_smp >> 24
            soff = 24
            soff = skip_typed_val(sh, soff)  # ID
            alleles: list[str] = []
            for _ in range(n_allele):
                al_s, soff = read_typed_str(sh, soff)
                alleles.append(al_s)
            ioff = 0
            for _ in range(n_fmt):
                fid, ioff = read_typed_int(indiv, ioff)
                tb = indiv[ioff]
                ioff += 1
                cnt = tb >> 4
                tcode = tb & 0x0F
                if cnt == 15:
                    cnt, ioff = read_typed_int(indiv, ioff)
                sz = {0: 0, 1: 1, 2: 2, 3: 4, 5: 4, 7: 1}[tcode]
                blk = indiv[ioff : ioff + nsmp * cnt * sz]
                ioff += nsmp * cnt * sz
                if 0 <= fid < len(dict_ids) and dict_ids[fid] == "PGQ":
                    assert tcode == 5 and cnt == n_allele - 1, (tcode, cnt, n_allele)
                    ref_a = alleles[0].upper()
                    for j in range(cnt):
                        alt_a = alleles[j + 1].upper()
                        if not alt_a or alt_a in (".", "*") or alt_a.startswith("<"):
                            continue
                        r_trim, a_trim, p_adj = ref_a, alt_a, pos0 + 1
                        while len(r_trim) > 1 and len(a_trim) > 1 and r_trim[-1] == a_trim[-1]:
                            r_trim, a_trim = r_trim[:-1], a_trim[:-1]
                        while len(r_trim) > 1 and len(a_trim) > 1 and r_trim[0] == a_trim[0]:
                            r_trim, a_trim, p_adj = r_trim[1:], a_trim[1:], p_adj + 1
                        if len(r_trim) == 1 and len(a_trim) == 1 and r_trim in "ACGT" and a_trim in "ACGT":
                            for si, sname in enumerate(samples):
                                w = struct.unpack_from("<I", blk, (si * cnt + j) * 4)[0]
                                out_words[(contigs[rid], p_adj, r_trim, a_trim, sname)] = w
        return out_words

    # (L1) --max-bg-af CLI diagnostic reports exact supported interval [1e-300, 0.5]
    for bad_af in ("0", "9.9999e-301"):
        r_af = subprocess.run(
            [str(ns), "annotate", "-f", str(rc_ref), "--model", "pg-lodo-m2", "--min-pgq", "30",
             "--all-sites", "--max-bg-af", bad_af, str(ov_all)],
            text=True, capture_output=True,
        )
        assert r_af.returncode == 2 and "[1e-300, 0.5]" in r_af.stderr, (bad_af, r_af.stderr)

    # (L2) Per-unit background and adaptive external-sample exposure integrity (B2)
    b2_samps = ["X0", "X1", "X2", "X3", "X4"]
    b2_hdr = (
        "##fileformat=VCFv4.3\n"
        "##contig=<ID=chr1,length=1600>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(b2_samps) + "\n"
    )
    # Complete 5-donor baseline and wholly inactive 5th donor (0:.,.) both succeed
    b2_comp_vcf = work / "rc2_b2_complete.vcf"
    b2_inact_vcf = work / "rc2_b2_inactive5.vcf"
    b2_legit_drop_vcf = work / "rc2_b2_legit_drop60.vcf"
    b2_comp_vcf.write_text(
        b2_hdr
        + "".join(
            f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
            + ("1000:995,5" if idx == 100 else "1000:1000,0") + "\t"
            + "\t".join(["1000:1000,0"] * 3) + "\t"
            + ("1000:999,1" if idx % 20 == 0 else "1000:1000,0") + "\n"
            for idx, p1 in enumerate(rc_pos)
        )
    )
    b2_inact_vcf.write_text(
        b2_hdr
        + "".join(
            f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
            + ("1000:995,5" if idx == 100 else "1000:1000,0") + "\t"
            + "\t".join(["1000:1000,0"] * 3) + "\t0:.,.\n"
            for idx, p1 in enumerate(rc_pos)
        )
    )
    # Legitimate 66.7% contiguous target coverage (4 of 6 120-bp blocks callable, 2 blocks dropped out at DP=5)
    b2_legit_drop_vcf.write_text(
        b2_hdr
        + "".join(
            f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
            + "\t".join(["1000:1000,0"] * 4) + "\t"
            + ("1000:1000,0" if idx < 480 else "5:5,0") + "\n"
            for idx, p1 in enumerate(rc_pos)
        )
    )
    for ok_b2 in (b2_comp_vcf, b2_inact_vcf, b2_legit_drop_vcf):
        for mdl_b2 in ("pg-lodo-m2", "pg-lodo"):
            run(ns, "annotate", "-f", rc_ref, "--model", mdl_b2, "--min-pgq", "30",
                "--all-sites", "-o", "/dev/null", ok_b2)

    # Masked 5th donor counterexamples: 5% positive-only, 55% contiguous variant-only, 60% 6-bp runs, 33% low-DP dropout, 0% callable (all DP=5)
    for bad_b2_tag, cell5_fn, exp_sub in (
        ("masked5_pos_only", lambda idx: "1000:999,1" if idx % 20 == 0 else "0:.,.", "background donor 'X4' covers only"),
        ("masked5_55pct_varonly", lambda idx: "100:99,1" if idx < 400 else "0:.,.", "background donor 'X4' lacks expected callable zero-ALT"),
        ("masked5_6bp_gaps", lambda idx: "1000:1000,0" if (idx % 10) < 6 else "0:.,.", "background donor 'X4' has discontinuous"),
        ("masked5_33pct_lowdp", lambda idx: "100:100,0" if idx < 240 else "5:5,0", "additional positions have 0 < DP < 30"),
        ("masked5_all_lowdp", lambda _idx: "5:5,0", "background donor 'X4' has insufficient depth"),
    ):
        bv = work / f"rc2_b2_{bad_b2_tag}.vcf"
        bv.write_text(
            b2_hdr
            + "".join(
                f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
                + "\t".join(["1000:1000,0"] * 4) + "\t" + cell5_fn(idx) + "\n"
                for idx, p1 in enumerate(rc_pos)
            )
        )
        for mdl_b2 in ("pg-lodo-m2", "pg-lodo"):
            r_b2 = subprocess.run(
                [str(ns), "annotate", "-f", str(rc_ref), "--model", mdl_b2, "--min-pgq", "30",
                 "--all-sites", "-o", "/dev/null", str(bv)],
                text=True, capture_output=True,
            )
            assert r_b2.returncode != 0 and exp_sub in r_b2.stderr, (bad_b2_tag, mdl_b2, r_b2.stderr)

    # Technical replicates: RepA (first 240 sites = 33.3%) + RepB (sites 240..540 = 41.7%) aggregate to 75% >= 50% for donor D_REP
    rep_samps = ["D1", "D2", "D3", "RepA", "RepB"]
    rep_dmap = work / "rc2_rep_dmap.tsv"
    rep_dmap.write_text("D1\tD1\nD2\tD2\nD3\tD3\nRepA\tD_REP\nRepB\tD_REP\n")
    rep_vcf = work / "rc2_rep_agg.vcf"
    rep_vcf.write_text(
        b2_hdr.replace("\t".join(b2_samps), "\t".join(rep_samps))
        + "".join(
            f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
            + "\t".join(["200:200,0"] * 3) + "\t"
            + ("200:200,0" if idx < 240 else "0:.,.") + "\t"
            + ("200:200,0" if 240 <= idx < 540 else "0:.,.") + "\n"
            for idx, p1 in enumerate(rc_pos)
        )
    )
    for mdl_rep in ("pg-lodo-m2", "pg-lodo"):
        run(ns, "annotate", "-f", rc_ref, "--model", mdl_rep, "--min-pgq", "30",
            "--all-sites", "--donor-map", rep_dmap, "-o", "/dev/null", rep_vcf)
        # Without --donor-map, RepA and RepB are separate <50% donors and must fail
        r_norep = subprocess.run(
            [str(ns), "annotate", "-f", str(rc_ref), "--model", mdl_rep, "--min-pgq", "30",
             "--all-sites", "-o", "/dev/null", str(rep_vcf)],
            text=True, capture_output=True,
        )
        assert r_norep.returncode != 0 and "RepA" in r_norep.stderr, (mdl_rep, r_norep.stderr)

    # External adaptive --all-sites --bg-model on 12-donor heterogeneous frozen model
    rng_ext = random.Random(137)
    ext12_samps = [f"TR{j}" for j in range(12)]
    ext12_hdr = (
        "##fileformat=VCFv4.3\n"
        "##contig=<ID=chr1,length=1600>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ext12_samps) + "\n"
    )
    ext12_train = work / "rc2_ext12_train.vcf"
    ext12_train.write_text(
        ext12_hdr
        + "".join(
            f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
            + "\t".join("1000:999,1" if rng_ext.random() < (j + 1) * 0.02 else "1000:1000,0" for j in range(12))
            + "\n"
            for p1 in rc_pos
        )
    )
    ext12_bg = work / "rc2_ext12.bg"
    run(ns, "annotate", "-f", rc_ref, "--model", "pg-lodo", "--min-pgq", "30",
        "--all-sites", "--export-bg-model", ext12_bg, "-o", "/dev/null", ext12_train)

    ext1_hdr = ext12_hdr.replace("\t".join(ext12_samps), "EXTERNAL")
    ext_full_vcf = work / "rc2_ext_full.vcf"
    ext_zero_vcf = work / "rc2_ext_zero.vcf"
    ext_full_vcf.write_text(
        ext1_hdr
        + "".join(
            f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
            + ("1000:997,3" if idx == 200 else ("1000:999,1" if idx % 20 == 0 else "1000:1000,0"))
            + "\n"
            for idx, p1 in enumerate(rc_pos)
        )
    )
    ext_zero_vcf.write_text(
        ext1_hdr + "".join(f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t1000:1000,0\n" for p1 in rc_pos)
    )
    ext_full_out = run(ns, "annotate", "-f", rc_ref, "--model", "pg-lodo", "--min-pgq", "30",
                       "--all-sites", "--bg-model", ext12_bg, ext_full_vcf).decode()
    _, ext_full_recs, _ = parse_vcf_full(ext_full_out)
    assert float(ext_full_recs[200]["samples"]["EXTERNAL"]["S_MULT"]) < 0.8
    assert float(ext_full_recs[200]["samples"]["EXTERNAL"]["PGQ"]) > 30.0
    run(ns, "annotate", "-f", rc_ref, "--model", "pg-lodo", "--min-pgq", "30",
        "--all-sites", "--bg-model", ext12_bg, "-o", "/dev/null", ext_zero_vcf)

    # External cohort with 1 valid external sample + 1 wholly inactive external sample succeeds (PGQ=. on inactive)
    ext2_vcf = work / "rc2_ext_with_inactive.vcf"
    ext2_vcf.write_text(
        ext12_hdr.replace("\t".join(ext12_samps), "EXTERNAL\tDEAD_EXT")
        + "".join(
            f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
            + ("1000:997,3" if idx == 200 else ("1000:999,1" if idx % 20 == 0 else "1000:1000,0"))
            + "\t0:.,.\n"
            for idx, p1 in enumerate(rc_pos)
        )
    )
    ext2_out = run(ns, "annotate", "-f", rc_ref, "--model", "pg-lodo", "--min-pgq", "30",
                   "--all-sites", "--bg-model", ext12_bg, ext2_vcf).decode()
    _, ext2_recs, _ = parse_vcf_full(ext2_out)
    assert ext2_recs[200]["samples"]["EXTERNAL"]["PGQ"] == ext_full_recs[200]["samples"]["EXTERNAL"]["PGQ"]
    assert ext2_recs[200]["samples"]["DEAD_EXT"]["PGQ"] == "."

    for ext_bad_tag, ext_cell_fn, ext_msg in (
        ("ext_60pct_gaps", lambda idx: "1000:997,3" if idx == 200 else ("1000:999,1" if idx % 20 == 0 else ("0:.,." if idx % 10 >= 6 else "1000:1000,0")), "external sample 'EXTERNAL' has discontinuous"),
        ("ext_pos_only", lambda idx: "1000:997,3" if idx == 200 else ("1000:999,1" if idx % 20 == 0 else "0:.,."), "external sample 'EXTERNAL' covers only"),
        ("ext_all_missing", lambda _idx: "0:.,.", "no external samples with callable coverage"),
    ):
        ebv = work / f"rc2_{ext_bad_tag}.vcf"
        ebv.write_text(
            ext1_hdr + "".join(f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t{ext_cell_fn(idx)}\n" for idx, p1 in enumerate(rc_pos))
        )
        r_eb = subprocess.run(
            [str(ns), "annotate", "-f", str(rc_ref), "--model", "pg-lodo", "--min-pgq", "30",
             "--all-sites", "--bg-model", str(ext12_bg), "-o", "/dev/null", str(ebv)],
            text=True, capture_output=True,
        )
        assert r_eb.returncode != 0 and ext_msg in r_eb.stderr, (ext_bad_tag, r_eb.stderr)

    # (L3) Multi-coordinate padded multiallelic SNVs (AA > CA,AG), same-pos padded (AA > AC,AT),
    #      mixed SNV+indel (A > C,AT), duplicates, with & without destination records (B3)
    b3_rows_nodest: list[str] = []
    b3_rows_withdest: list[str] = []
    for b in range(6):
        base1 = b * 200 + 1
        for k2 in range(0, 120, 2):
            p1 = base1 + k2
            pair_idx = (b * 60) + (k2 // 2)
            if pair_idx % 5 == 4:
                rec0 = f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5) + "\n"
                rec1 = f"chr1\t{p1 + 1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5) + "\n"
                b3_rows_nodest.extend([rec0, rec1])
                b3_rows_withdest.extend([rec0, rec1])
            elif pair_idx == 7:
                # Same-coordinate padded multiallelic SNV (AA > AC,AT -> both at p1+1)
                rec_sp = f"chr1\t{p1}\t.\tAA\tAC,AT\t.\tPASS\t.\tDP:AD\t100:98,1,1\t" + "\t".join(["100:99,1,0"] * 4) + "\n"
                b3_rows_nodest.append(rec_sp)
                b3_rows_withdest.append(rec_sp)
                b3_rows_withdest.append(f"chr1\t{p1 + 1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5) + "\n")
            elif pair_idx == 13:
                # Mixed SNV + indel at p1, reference at p1+1
                rec_m0 = f"chr1\t{p1}\t.\tA\tC,AT\t.\tPASS\t.\tDP:AD\t100:97,2,1\t" + "\t".join(["100:98,1,1"] * 4) + "\n"
                rec_m1 = f"chr1\t{p1 + 1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5) + "\n"
                b3_rows_nodest.extend([rec_m0, rec_m1])
                b3_rows_withdest.extend([rec_m0, rec_m1])
            else:
                # Different-coordinate padded multiallelic SNV (AA > CA,AG -> p1 A>C and p1+1 A>G)
                rec_mp = f"chr1\t{p1}\t.\tAA\tCA,AG\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:98,1,1"] * 5) + "\n"
                b3_rows_nodest.append(rec_mp)
                b3_rows_withdest.append(rec_mp)
                b3_rows_withdest.append(f"chr1\t{p1 + 1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5) + "\n")

    b3_unsplit = work / "rc2_b3_unsplit.vcf"
    b3_split = work / "rc2_b3_split.vcf"
    b3_dest_unsplit = work / "rc2_b3_dest_unsplit.vcf"
    b3_dest_split = work / "rc2_b3_dest_split.vcf"
    b3_twins = work / "rc2_b3_twins.vcf"
    b3_unsplit.write_text(rc_hdr + "".join(b3_rows_nodest))
    b3_dest_unsplit.write_text(rc_hdr + "".join(b3_rows_withdest))
    b3_twins.write_text(rc_hdr + "".join(r + r for r in b3_rows_nodest))
    run(bcf, "norm", "-m", "-any", "-Ov", "-o", b3_split, b3_unsplit)
    run(bcf, "norm", "-m", "-any", "-Ov", "-o", b3_dest_split, b3_dest_unsplit)

    for mdl_b3 in ("pg-lodo-m2", "pg-lodo"):
        ref_bg_json: bytes | None = None
        ref_bg_cnts: bytes | None = None
        ref_words: dict[tuple[str, int, str, str, str], int] | None = None
        for tag_b3, vcf_b3 in (
            ("unsplit", b3_unsplit),
            ("split", b3_split),
            ("dest_unsplit", b3_dest_unsplit),
            ("dest_split", b3_dest_split),
            ("twins", b3_twins),
        ):
            bg_b3 = work / f"rc2_b3_{mdl_b3}_{tag_b3}.bg"
            bcf_b3 = work / f"rc2_b3_{mdl_b3}_{tag_b3}.bcf"
            run(ns, "annotate", "-f", rc_ref, "--model", mdl_b3, "--min-pgq", "30",
                "--all-sites", "--export-bg-model", bg_b3, "-Ob", "-o", bcf_b3, vcf_b3)
            bj = Path(str(bg_b3) + ".json").read_bytes()
            bc = Path(str(bg_b3) + ".counts.gz").read_bytes()
            wd = read_bcf_snv_pgq_words(bcf_b3)
            assert len(wd) > 1000
            if ref_words is None:
                ref_bg_json, ref_bg_cnts, ref_words = bj, bc, wd
            else:
                assert bj == ref_bg_json, (mdl_b3, tag_b3, "bg.json mismatch")
                assert bc == ref_bg_cnts, (mdl_b3, tag_b3, "bg.counts.gz mismatch")
                assert wd == ref_words, (mdl_b3, tag_b3, "BCF float32 PGQ mismatch")

    # (L4) Streaming frozen --bg-model memory & contig-order invariance (B4)
    two_ref = work / "rc2_two.fa"
    two_ref.write_text(f">chr1\n{'A' * 1600}\n>chr2\n{'A' * 1600}\n")
    run(sam, "faidx", two_ref)
    two_hdr_fwd = (
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1600>\n##contig=<ID=chr2,length=1600>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="D">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="A">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tU1\tU2\tU3\tU4\tU5\n"
    )
    two_hdr_rev = two_hdr_fwd.replace(
        "##contig=<ID=chr1,length=1600>\n##contig=<ID=chr2,length=1600>\n",
        "##contig=<ID=chr2,length=1600>\n##contig=<ID=chr1,length=1600>\n",
    )
    two_train_fwd = work / "rc2_two_train_fwd.vcf"
    two_train_rev = work / "rc2_two_train_rev.vcf"
    chr1_iv_pos = [b * 200 + j + 1 for b in range(3) for j in range(120)]
    chr2_iv_pos = [b * 200 + j + 1 for b in range(2) for j in range(120)]
    chr1_rows = [f"chr1\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100,0"] * 5) + "\n" for p1 in chr1_iv_pos]
    chr2_rows = [f"chr2\t{p1}\t.\tA\tC\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100,0"] * 5) + "\n" for p1 in chr2_iv_pos]
    two_train_fwd.write_text(two_hdr_fwd + "".join(chr1_rows + chr2_rows))
    two_train_rev.write_text(two_hdr_rev + "".join(chr2_rows + chr1_rows))
    two_bg_fwd = work / "rc2_two_fwd.bg"
    two_bg_rev = work / "rc2_two_rev.bg"
    run(ns, "annotate", "-f", two_ref, "--model", "pg-lodo-m2", "--min-pgq", "30",
        "--all-sites", "--export-bg-model", two_bg_fwd, "-o", "/dev/null", two_train_fwd)
    run(ns, "annotate", "-f", two_ref, "--model", "pg-lodo-m2", "--min-pgq", "30",
        "--all-sites", "--export-bg-model", two_bg_rev, "-o", "/dev/null", two_train_rev)
    assert Path(str(two_bg_fwd) + ".json").read_bytes() == Path(str(two_bg_rev) + ".json").read_bytes()
    assert Path(str(two_bg_fwd) + ".counts.gz").read_bytes() == Path(str(two_bg_rev) + ".counts.gz").read_bytes()

    # 512-sample reversed-contig streaming (>512 loci so eviction fires) + local swap vs out-of-window unsorted + active padded coordinate
    s512_names = [f"S{i}" for i in range(512)]
    s512_hdr_rev = (
        "##fileformat=VCFv4.3\n##contig=<ID=chr2,length=1600>\n##contig=<ID=chr1,length=1600>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="D">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="A">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(s512_names) + "\n"
    )
    cell512_ref = "\t".join(["100:100"] * 512)
    cell512_c1 = "\t".join(["100:99,1"] * 512)
    cell512_c2 = "\t".join(["100:98,2"] * 512)

    two_train_wide = work / "rc2_two_wide.vcf"
    wide_c1 = list(range(1, 701)) + list(range(801, 921)) + list(range(1001, 1121))
    two_train_wide.write_text(
        two_hdr_fwd
        + "".join(f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5) + "\n" for p1 in wide_c1)
        + "".join(f"chr2\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5) + "\n" for p1 in chr2_iv_pos)
    )
    two_bg_wide = work / "rc2_two_wide.bg"
    run(ns, "annotate", "-f", two_ref, "--model", "pg-lodo-m2", "--min-pgq", "30",
        "--all-sites", "--export-bg-model", two_bg_wide, "-o", "/dev/null", two_train_wide)

    s512_rev_vcf = work / "rc2_512_rev.vcf"
    s512_rev_vcf.write_text(
        s512_hdr_rev
        + f"chr2\t1\t.\tA\tC\t.\tPASS\t.\tDP:AD\t{cell512_c1}\n"
        + f"chr1\t2\t.\tA\t.\t.\tPASS\t.\tDP:AD\t{cell512_ref}\n"
        + f"chr1\t1\t.\tA\t.\t.\tPASS\t.\tDP:AD\t{cell512_ref}\n"
        + "".join(f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t{cell512_ref}\n" for p1 in range(3, 601))
    )
    run(ns, "annotate", "-f", two_ref, "--model", "pg-lodo-m2", "--min-pgq", "30",
        "--bg-model", two_bg_wide, "-Ob", "-o", "/dev/null", s512_rev_vcf)

    pad_far_conflict = work / "rc2_512_pad_far_conflict.vcf"
    pad_far_conflict.write_text(
        s512_hdr_rev
        + f"chr1\t1\t.\t{'A' * 650}\t{'A' * 649}C\t.\tPASS\t.\tDP:AD\t{cell512_c1}\n"
        + "".join(f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t{cell512_ref}\n" for p1 in range(2, 650))
        + f"chr1\t650\t.\tA\tC\t.\tPASS\t.\tDP:AD\t{cell512_c2}\n"
    )
    pad_far_out = work / "rc2_512_pad_far_out.bcf"
    r_pf = subprocess.run(
        [str(ns), "annotate", "-f", str(two_ref), "--model", "pg-lodo-m2", "--min-pgq", "30",
         "--bg-model", str(two_bg_wide), "-Ob", "-o", str(pad_far_out), str(pad_far_conflict)],
        text=True, capture_output=True,
    )
    assert r_pf.returncode != 0 and "chr1:650" in r_pf.stderr and not pad_far_out.exists(), r_pf.stderr

    uns_evict_vcf = work / "rc2_512_unsorted_evicted.vcf"
    uns_evict_vcf.write_text(
        s512_hdr_rev
        + "".join(f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t{cell512_ref}\n" for p1 in range(1, 550))
        + f"chr1\t1\t.\tA\tC\t.\tPASS\t.\tDP:AD\t{cell512_c1}\n"
    )
    uns_evict_out = work / "rc2_512_unsorted_out.bcf"
    r_ue = subprocess.run(
        [str(ns), "annotate", "-f", str(two_ref), "--model", "pg-lodo-m2", "--min-pgq", "30",
         "--bg-model", str(two_bg_wide), "-Ob", "-o", str(uns_evict_out), str(uns_evict_vcf)],
        text=True, capture_output=True,
    )
    assert r_ue.returncode != 0 and "exceeds streaming consistency window" in r_ue.stderr and not uns_evict_out.exists(), r_ue.stderr

    # (L5) Symbolic and malformed FORMAT/AO checks: truncated AO, missing AD with present AO,
    #      explicit missing '.' on symbolic AO, and positive symbolic AO allowed in frozen variant-only
    ao_hdr2 = (
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=1600>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n'
        '##FORMAT=<ID=AO,Number=A,Type=Integer,Description="AO">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tU1\tU2\tU3\tU4\tU5\n"
    )
    for bad_ao2_tag, alt_s, fmt_val, exp_ao_msg in (
        ("trunc_ao", "C,<*>", "100:99,1,0:1", "incomplete FORMAT/AO vector"),
        ("missing_ad_present_ao", "C,<*>", "100:.,.,.:1,0", "contradictory FORMAT/AD and FORMAT/AO"),
    ):
        bao2_vcf = work / f"rc2_{bad_ao2_tag}.vcf"
        bao2_vcf.write_text(ao_hdr2 + f"chr1\t11\t.\tA\t{alt_s}\t.\tPASS\t.\tDP:AD:AO\t" + "\t".join([fmt_val] * 5) + "\n")
        r_bao2 = subprocess.run(
            [str(ns), "annotate", "-f", str(rc_ref), "--model", "pg-lodo-m2", "--min-pgq", "30",
             "--bg-model", str(work / "rc_un_pg-lodo-m2.bg"), "-o", "/dev/null", str(bao2_vcf)],
            text=True, capture_output=True,
        )
        assert r_bao2.returncode != 0 and exp_ao_msg in r_bao2.stderr, (bad_ao2_tag, r_bao2.stderr)

    # Explicit missing '.' on symbolic AO passes both --all-sites and --bg-model; positive symbolic AD/AO passes frozen variant-only
    sym_dot_all = work / "rc2_sym_dot_all.vcf"
    sym_dot_all.write_text(
        ao_hdr2
        + f"chr1\t1\t.\tA\tC,<*>\t.\tPASS\t.\tDP:AD:AO\t" + "\t".join(["100:99,1,0:1,."] * 5) + "\n"
        + "".join(f"chr1\t{p1}\t.\tA\t.\t.\tPASS\t.\tDP:AD\t" + "\t".join(["100:100"] * 5) + "\n" for p1 in rc_pos[1:])
    )
    run(ns, "annotate", "-f", rc_ref, "--model", "pg-lodo-m2", "--min-pgq", "30",
        "--all-sites", "-o", "/dev/null", sym_dot_all)

    sym_pos_frz = work / "rc2_sym_pos_frz.vcf"
    sym_pos_frz.write_text(
        ao_hdr2 + "chr1\t11\t.\tA\tC,<NON_REF>\t.\tPASS\t.\tDP:AD:AO\t" + "\t".join(["100:98,1,1:1,1"] * 5) + "\n"
    )
    sym_frz_out = run(ns, "annotate", "-f", rc_ref, "--model", "pg-lodo-m2", "--min-pgq", "30",
                      "--bg-model", work / "rc_un_pg-lodo-m2.bg", sym_pos_frz).decode()
    _, sym_frz_recs, _ = parse_vcf_full(sym_frz_out)
    assert sym_frz_recs[0]["info"]["MODEL"] == "PG_LODO_M2,."
    assert sym_frz_recs[0]["samples"]["U1"]["PGQ"].endswith(",.")

    # =========================================================================
    # M. RC3 audit regressions: eviction boundary consistency, live/frozen
    #    coverage denominator + inactive-donor gating, split padded symbolic
    #    siblings, and cohort position heuristic 15.0 boundary
    # =========================================================================
    rc3_ref = work / "rc3_ref3000.fa"
    rc3_ref.write_text(">chr1\n" + ("A" * 3000) + "\n")
    run(sam, "faidx", rc3_ref)

    def rc3_hdr(sample_names: list[str]) -> str:
        return (
            "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=3000>\n"
            '##INFO=<ID=AF,Number=A,Type=Float,Description="Upstream AF">\n'
            '##FILTER=<ID=UpLow,Description="Upstream filter">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(sample_names)
            + "\n"
        )

    # (M1) Streaming eviction boundary: 512 samples at N={512,513,514} and 128 samples at N={2048,2049,2050}
    rc3_c10 = work / "rc3_c10.txt"
    rc3_c10.write_text("\n".join(f"X{i}" for i in range(10)) + "\n")
    for nsmp_m1, stops_m1, backs_m1 in (
        (512, (512, 513, 514), (1, 257, 258)),
        (128, (2048, 2049, 2050), (1,)),
    ):
        names_m1 = [f"X{i}" for i in range(nsmp_m1)]
        hdr_m1 = rc3_hdr(names_m1)
        row_ref_m1 = "\t".join(["0/0:100:100,0"] * nsmp_m1)
        row_c1_m1 = "\t".join(["0/0:100:99,1"] * nsmp_m1)
        row_c2_m1 = "\t".join(["0/0:100:98,2"] * nsmp_m1)
        tr_m1 = work / f"rc3_tr_{nsmp_m1}.vcf"
        tr_m1.write_text(
            hdr_m1 + "".join(f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t{row_ref_m1}\n" for p in range(1, 3001))
        )
        for mdl_m1 in ("pg-lodo-m2", "pg-lodo"):
            bg_m1 = work / f"rc3_bg_{nsmp_m1}_{mdl_m1}.bg"
            run(ns, "annotate", "-f", rc3_ref, "--model", mdl_m1, "--min-pgq", "30",
                "--all-sites", "--bg-samples", rc3_c10, "--export-bg-model", bg_m1,
                "-o", "/dev/null", tr_m1)
            for st_m1 in stops_m1:
                for bk_m1 in backs_m1:
                    if bk_m1 > st_m1:
                        continue
                    jv_m1 = work / f"rc3_jump_{nsmp_m1}_{st_m1}_{bk_m1}.vcf"
                    jv_m1.write_text(
                        hdr_m1
                        + "".join(f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t{row_c1_m1}\n" for p in range(1, st_m1 + 1))
                        + f"chr1\t{bk_m1}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t{row_c2_m1}\n"
                    )
                    out_m1 = work / f"rc3_jump_{nsmp_m1}_{mdl_m1}_{st_m1}_{bk_m1}.bcf"
                    r_m1 = subprocess.run(
                        [str(ns), "annotate", "-f", str(rc3_ref), "--model", mdl_m1, "--min-pgq", "30",
                         "--bg-model", str(bg_m1), "-Ob", "-o", str(out_m1), str(jv_m1)],
                        text=True, capture_output=True,
                    )
                    assert r_m1.returncode == 1 and not out_m1.exists(), (
                        nsmp_m1, mdl_m1, st_m1, bk_m1, r_m1.returncode, r_m1.stderr
                    )
                    max_loci_m1 = 262144 // nsmp_m1
                    evict_cut_m1 = (max_loci_m1 + 1) - (max_loci_m1 // 2) if st_m1 > max_loci_m1 else 0
                    if bk_m1 <= evict_cut_m1:
                        assert "exceeds streaming consistency window" in r_m1.stderr, r_m1.stderr
                    else:
                        assert f"conflicting alternate allele count across records covering chr1:{bk_m1}" in r_m1.stderr, r_m1.stderr

        # Post-eviction local ordering swap within remaining window (515 before 514 after 1..513) succeeds
        if nsmp_m1 == 512:
            swap_post_vcf = work / "rc3_post_evict_swap512.vcf"
            swap_post_vcf.write_text(
                hdr_m1
                + "".join(f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t{row_c1_m1}\n" for p in range(1, 514))
                + f"chr1\t515\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t{row_c1_m1}\n"
                + f"chr1\t514\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t{row_c1_m1}\n"
            )
            run(ns, "annotate", "-f", rc3_ref, "--model", "pg-lodo-m2", "--min-pgq", "30",
                "--bg-model", work / "rc3_bg_512_pg-lodo-m2.bg", "-Ob", "-o", "/dev/null", swap_post_vcf)

    # (M2) Consistent canonical target denominator (live vs frozen) + inactive background donor gating
    m2_names11 = [f"X{i}" for i in range(11)]
    m2_train = work / "rc3_b2_train.vcf"
    m2_live = work / "rc3_b2_live.vcf"
    m2_ext = work / "rc3_b2_ext.vcf"
    m2_train.write_text(
        rc3_hdr(m2_names11[:10])
        + "".join(
            f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t"
            + "\t".join(["0/0:1000:1000,0" if (p - 1) % 500 < 300 else "0/0:5:5,0"] * 10)
            + "\n"
            for p in range(1, 3001)
        )
    )
    m2_live.write_text(
        rc3_hdr(m2_names11)
        + "".join(
            f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t"
            + "\t".join(["0/0:1000:1000,0" if (p - 1) % 500 < 300 else "0/0:5:5,0"] * 10)
            + "\t"
            + ("0/1:1000:995,5" if p == 55 else ("0/0:1000:1000,0" if (p - 1) % 500 < 150 else "./.:0:.,."))
            + "\n"
            for p in range(1, 3001)
        )
    )
    m2_ext.write_text(
        rc3_hdr(["X10"])
        + "".join(
            f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t"
            + ("0/1:1000:995,5" if p == 55 else ("0/0:1000:1000,0" if (p - 1) % 500 < 150 else "./.:0:.,."))
            + "\n"
            for p in range(1, 3001)
        )
    )
    m2_ctr_bg = work / "rc3_b2_ctr.bg"
    run(ns, "annotate", "-f", rc3_ref, "--model", "pg-lodo", "--min-pgq", "30",
        "--all-sites", "--export-bg-model", m2_ctr_bg, "-o", "/dev/null", m2_train)
    for m2_tag, m2_cmd in (
        ("live", [str(ns), "annotate", "-f", str(rc3_ref), "--model", "pg-lodo", "--min-pgq", "30",
                  "--all-sites", "--bg-samples", str(rc3_c10), "-Ob", "-o", str(work / "rc3_b2_live.bcf"), str(m2_live)]),
        ("frozen", [str(ns), "annotate", "-f", str(rc3_ref), "--model", "pg-lodo", "--min-pgq", "30",
                    "--all-sites", "--bg-model", str(m2_ctr_bg), "-Ob", "-o", str(work / "rc3_b2_frz.bcf"), str(m2_ext)]),
    ):
        r_m2 = subprocess.run(m2_cmd, text=True, capture_output=True)
        assert r_m2.returncode == 1 and "covers only 900/3000 target positions" in r_m2.stderr, (m2_tag, r_m2.stderr)

    # Exact 50% (1500/3000) accepted vs 1499/3000 rejected
    for n_cov50, ok50 in ((1500, True), (1499, False)):
        v50 = work / f"rc3_cov_{n_cov50}.vcf"
        v50.write_text(
            rc3_hdr(m2_names11[:5])
            + "".join(
                f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t"
                + "\t".join(["0/0:1000:1000,0"] * 4) + "\t"
                + ("0/0:1000:1000,0" if p <= n_cov50 else "./.:0:.,.") + "\n"
                for p in range(1, 3001)
            )
        )
        r50 = subprocess.run(
            [str(ns), "annotate", "-f", str(rc3_ref), "--model", "pg-lodo", "--min-pgq", "30",
             "--all-sites", "-o", "/dev/null", str(v50)],
            text=True, capture_output=True,
        )
        assert (r50.returncode == 0) == ok50, (n_cov50, r50.returncode, r50.stderr)

    # Adding an inactive 10th background donor must not alter sparse target eligibility (9+0 vs 9+1)
    pgq_nine_scores: list[str] = []
    ext_sparse_x10 = work / "rc3_x10_sparse.vcf"
    ext_sparse_x10.write_text(
        rc3_hdr(["X10"])
        + "".join(
            f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t"
            + ("0/1:1000:999,1" if p % 20 == 0 else "./.:0:.,.") + "\n"
            for p in range(1, 3001)
        )
    )
    for extra_inact in (0, 1):
        c9p = work / f"rc3_c9plus{extra_inact}.txt"
        c9p.write_text("\n".join(m2_names11[: 9 + extra_inact]) + "\n")
        v9p = work / f"rc3_inact_{extra_inact}.vcf"
        v9p.write_text(
            rc3_hdr(m2_names11[: 9 + extra_inact] + ["X10"])
            + "".join(
                f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t"
                + "\t".join(["0/0:1000:1000,0"] * 9 + ["./.:0:.,."] * extra_inact)
                + "\t" + ("0/1:1000:999,1" if p % 20 == 0 else "./.:0:.,.") + "\n"
                for p in range(1, 3001)
            )
        )
        bg9p = work / f"rc3_bg9plus{extra_inact}.bg"
        out9p = run(ns, "annotate", "-f", rc3_ref, "--model", "pg-lodo", "--min-pgq", "30",
                    "--all-sites", "--bg-samples", c9p, "--export-bg-model", bg9p, v9p).decode()
        _, recs9p, _ = parse_vcf_full(out9p)
        pgq_nine_scores.append(recs9p[19]["samples"]["X10"]["PGQ"])
        assert recs9p[19]["samples"]["X10"]["S_MULT"] == "1"
        out9p_frz = run(ns, "annotate", "-f", rc3_ref, "--model", "pg-lodo", "--min-pgq", "30",
                        "--all-sites", "--bg-model", bg9p, ext_sparse_x10).decode()
        _, recs9p_frz, _ = parse_vcf_full(out9p_frz)
        assert recs9p_frz[19]["samples"]["X10"]["PGQ"] == recs9p[19]["samples"]["X10"]["PGQ"]
    assert pgq_nine_scores[0] == pgq_nine_scores[1] and pgq_nine_scores[0] != "."

    # (M3) Split padded SNVs with zero-support <NON_REF> and <*> siblings + negative control + upstream preservation
    for sym_tag, alt_pat, ad_pat, mix_ref_every5, expect_ok in (
        ("nonref3", "AC,AG,AT,<NON_REF>", "0/1:300:297,1,1,1,0", False, True),
        ("star3", "AC,AG,AT,<*>", "0/1:300:297,1,1,1,0", False, True),
        ("cc_nonref", "CA,AG,<NON_REF>", "0/1:300:298,1,1,0", True, True),
        ("mix_indel_nonref", "CA,AG,A,<NON_REF>", "0/1:300:297,1,1,1,0", True, True),
        ("neg_unexplained", "AC,<NON_REF>", "0/1:300:296,1,0", False, False),
    ):
        un_m3 = work / f"rc3_m3_{sym_tag}_un.vcf"
        sp_m3 = work / f"rc3_m3_{sym_tag}_sp.vcf"
        m3_rows: list[str] = []
        n_alt_m3 = len(alt_pat.split(","))
        af_str = ",".join(["0.003"] * (n_alt_m3 - 1) + ["0"])
        for p in range(1, 3001, 2):
            if mix_ref_every5 and ((p - 1) // 2) % 5 == 0:
                m3_rows.append(f"chr1\t{p}\t.\tA\t.\t.\tPASS\t.\tGT:DP:AD\t" + "\t".join(["0/0:300:300"] * 5) + "\n")
                m3_rows.append(f"chr1\t{p + 1}\t.\tA\t.\t.\tPASS\t.\tGT:DP:AD\t" + "\t".join(["0/0:300:300"] * 5) + "\n")
            else:
                m3_rows.append(
                    f"chr1\t{p}\trs{p}\tAA\t{alt_pat}\t77.5\tUpLow\tAF={af_str}\tGT:DP:AD\t"
                    + "\t".join([ad_pat] * 5) + "\n"
                )
        un_m3.write_text(rc3_hdr(m2_names11[:5]) + "".join(m3_rows))
        run(bcf, "norm", "-m", "-any", "-Ov", "-o", sp_m3, un_m3)
        for mdl_m3 in ("pg-lodo-m2", "pg-lodo"):
            if expect_ok:
                bg_u = work / f"rc3_m3_{sym_tag}_{mdl_m3}_u.bg"
                bg_s = work / f"rc3_m3_{sym_tag}_{mdl_m3}_s.bg"
                bcf_u = work / f"rc3_m3_{sym_tag}_{mdl_m3}_u.bcf"
                bcf_s = work / f"rc3_m3_{sym_tag}_{mdl_m3}_s.bcf"
                run(ns, "annotate", "-f", rc3_ref, "--model", mdl_m3, "--min-pgq", "30",
                    "--all-sites", "--export-bg-model", bg_u, "-Ob", "-o", bcf_u, un_m3)
                run(ns, "annotate", "-f", rc3_ref, "--model", mdl_m3, "--min-pgq", "30",
                    "--all-sites", "--export-bg-model", bg_s, "-Ob", "-o", bcf_s, sp_m3)
                assert Path(str(bg_u) + ".json").read_bytes() == Path(str(bg_s) + ".json").read_bytes(), (sym_tag, mdl_m3)
                assert Path(str(bg_u) + ".counts.gz").read_bytes() == Path(str(bg_s) + ".counts.gz").read_bytes(), (sym_tag, mdl_m3)
                wu = read_bcf_snv_pgq_words(bcf_u)
                ws = read_bcf_snv_pgq_words(bcf_s)
                assert len(wu) > 1000 and wu == ws, (sym_tag, mdl_m3)
                # Verify upstream QUAL, FILTER, INFO/AF, GT preserved untouched
                txt_u = run(bcf, "view", "-i", "POS=3", bcf_u).decode()
                _, u_recs_chk, _ = parse_vcf_full(txt_u)
                assert u_recs_chk[0]["qual"] == "77.5"
                assert u_recs_chk[0]["filter"] == "UpLow"
                assert u_recs_chk[0]["info"]["AF"] == af_str
                assert u_recs_chk[0]["samples"]["X0"]["GT"] == "0/1"
            else:
                r_neg = subprocess.run(
                    [str(ns), "annotate", "-f", str(rc3_ref), "--model", mdl_m3, "--min-pgq", "30",
                     "--all-sites", "-o", "/dev/null", str(sp_m3)],
                    text=True, capture_output=True,
                )
                assert r_neg.returncode == 1 and "lacks expected callable zero-ALT" in r_neg.stderr, (sym_tag, mdl_m3, r_neg.stderr)

    # (M4) Cohort-wide all-clean position heuristic activation boundary at 15.0 (14.99 accepted, 15.01 rejected)
    import math
    for pos_cut, pos_ok in ((14.99, True), (15.01, False)):
        k_tot = round(3000 * math.log(3000.0 / pos_cut))
        pos_vcf = work / f"rc3_pos_{pos_cut}.vcf"
        pos_rows: list[str] = []
        for idx0 in range(3000):
            a_cnt = (k_tot // 3000) + (1 if idx0 < (k_tot % 3000) else 0)
            pos_rows.append(
                f"chr1\t{idx0 + 1}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t"
                + "\t".join(f"0/1:1000:{1000 - a_cnt},{a_cnt}" if j == (idx0 % 5) else "0/0:1000:1000,0" for j in range(5))
                + "\n"
            )
        pos_vcf.write_text(rc3_hdr(m2_names11[:5]) + "".join(pos_rows))
        r_pc = subprocess.run(
            [str(ns), "annotate", "-f", str(rc3_ref), "--model", "pg-lodo", "--min-pgq", "30",
             "--all-sites", "-o", "/dev/null", str(pos_vcf)],
            text=True, capture_output=True,
        )
        assert (r_pc.returncode == 0) == pos_ok, (pos_cut, r_pc.returncode, r_pc.stderr)

    # (M5) Frozen --all-sites --bg-model mixed donor-shared fixed-multiplier target (T -> X0, 9 active
    #      training donors) + inactive/sparse companions and entirely empty external inputs
    m5_dmap = work / "rc4_m5_donors.tsv"
    m5_dmap.write_text("T\tX0\n")
    m5_ctrl_names = m2_names11[:10]
    m5_ctrl_vcf = work / "rc4_m5_ctrls10.vcf"
    m5_ctrl_vcf.write_text(
        rc3_hdr(m5_ctrl_names)
        + "".join(
            f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t" + "\t".join(["0/0:1000:1000,0"] * 10) + "\n"
            for p in range(1, 3001)
        )
    )
    m5_bg10 = work / "rc4_m5_panel10.bg"
    run(ns, "annotate", "-f", rc3_ref, "--model", "pg-lodo", "--min-pgq", "30",
        "--all-sites", "--export-bg-model", m5_bg10, "-o", "/dev/null", m5_ctrl_vcf)

    def write_m5_vcf(path_v: Path, cols: list[str], t_sparse: bool = False) -> Path:
        rows_v: list[str] = []
        for p in range(1, 3001):
            cells_v: list[str] = []
            for s_col in cols:
                if s_col in ("Z", "Z2"):
                    cells_v.append("./.:0:.,.")
                elif s_col == "Z_LOW":
                    cells_v.append("0/0:5:5,0")
                elif s_col == "U_SPARSE":
                    cells_v.append("0/1:1000:995,5" if p == 55 else ("0/0:1000:1000,0" if p <= 150 else "./.:0:.,."))
                elif s_col == "T":
                    if p == 55:
                        cells_v.append("0/1:1000:995,5")
                    elif t_sparse and p > 150:
                        cells_v.append("./.:0:.,.")
                    else:
                        cells_v.append("0/0:1000:1000,0")
                else:
                    cells_v.append("0/0:1000:1000,0")
            rows_v.append(f"chr1\t{p}\t.\tA\tC\t.\tPASS\t.\tGT:DP:AD\t" + "\t".join(cells_v) + "\n")
        path_v.write_text(rc3_hdr(cols) + "".join(rows_v))
        return path_v

    # 1-5: Full T (mapped to X0) across live ['T'], live ['T','Z'], frozen ['T'], frozen ['T','Z'], frozen ['Z','T']
    m5_full_tuples: list[tuple[str, str, str]] = []
    for m5_mode, m5_samps in (
        ("live", ["T"]),
        ("live", ["T", "Z"]),
        ("frozen", ["T"]),
        ("frozen", ["T", "Z"]),
        ("frozen", ["Z", "T"]),
    ):
        cols_m5 = (m5_ctrl_names + m5_samps) if m5_mode == "live" else m5_samps
        qv_m5 = write_m5_vcf(work / f"rc4_m5_full_{m5_mode}_{'_'.join(m5_samps)}.vcf", cols_m5, t_sparse=False)
        mode_args = ["--bg-samples", rc3_c10] if m5_mode == "live" else ["--bg-model", m5_bg10]
        out_m5 = run(ns, "annotate", "-f", rc3_ref, "--model", "pg-lodo", "--min-pgq", "30",
                     "--all-sites", "--donor-map", m5_dmap, *mode_args, qv_m5).decode()
        _, recs_m5, _ = parse_vcf_full(out_m5)
        t_55 = recs_m5[54]["samples"]["T"]
        m5_full_tuples.append((t_55["PGQ"], t_55["S_MULT"], t_55["BG_DON"]))
        if "Z" in m5_samps:
            assert recs_m5[54]["samples"]["Z"]["PGQ"] == "."
    assert len(set(m5_full_tuples)) == 1, m5_full_tuples
    assert 195.8 < float(m5_full_tuples[0][0]) < 195.9, m5_full_tuples[0]
    assert m5_full_tuples[0][1] == "1" and m5_full_tuples[0][2] == "9", m5_full_tuples[0]

    # 6: Sparse but eligible fixed-multiplier T (9 effective training donors after excluding X0), live and frozen, alone and with Z
    m5_sparse_t_tuples: list[tuple[str, str, str]] = []
    for m5_mode, m5_samps in (
        ("live", ["T", "Z"]),
        ("frozen", ["T"]),
        ("frozen", ["T", "Z"]),
        ("frozen", ["Z", "T"]),
    ):
        cols_m5 = (m5_ctrl_names + m5_samps) if m5_mode == "live" else m5_samps
        qv_m5 = write_m5_vcf(work / f"rc4_m5_sparset_{m5_mode}_{'_'.join(m5_samps)}.vcf", cols_m5, t_sparse=True)
        mode_args = ["--bg-samples", rc3_c10] if m5_mode == "live" else ["--bg-model", m5_bg10]
        out_m5 = run(ns, "annotate", "-f", rc3_ref, "--model", "pg-lodo", "--min-pgq", "30",
                     "--all-sites", "--donor-map", m5_dmap, *mode_args, qv_m5).decode()
        _, recs_m5, _ = parse_vcf_full(out_m5)
        t_55 = recs_m5[54]["samples"]["T"]
        m5_sparse_t_tuples.append((t_55["PGQ"], t_55["S_MULT"], t_55["BG_DON"]))
    assert len(set(m5_sparse_t_tuples)) == 1 and m5_sparse_t_tuples[0] == m5_full_tuples[0], (
        m5_sparse_t_tuples, m5_full_tuples[0]
    )

    # 7: Entirely inactive external inputs (including <10 training-donor cases: 9-donor bg model and donor-shared T -> X0)
    m5_bg9 = work / "rc3_bg9plus0.bg"
    for empty_tag, bg_empty, cols_empty, dmap_args in (
        ("bg9_z", m5_bg9, ["Z"], []),
        ("bg10_shared_t_empty", m5_bg10, ["Z"], ["--donor-map", str(work / "rc4_m5_z_to_x0.tsv")]),
        ("bg10_z_and_z2", m5_bg10, ["Z", "Z2"], ["--donor-map", str(work / "rc4_m5_z_to_x0.tsv")]),
    ):
        (work / "rc4_m5_z_to_x0.tsv").write_text("Z\tX0\n")
        ev_m5 = write_m5_vcf(work / f"rc4_m5_empty_{empty_tag}.vcf", cols_empty)
        r_em5 = subprocess.run(
            [str(ns), "annotate", "-f", str(rc3_ref), "--model", "pg-lodo", "--min-pgq", "30",
             "--all-sites", "--bg-model", str(bg_empty), *dmap_args, "-o", "/dev/null", str(ev_m5)],
            text=True, capture_output=True,
        )
        assert r_em5.returncode == 1 and "no external samples with callable coverage" in r_em5.stderr, (
            empty_tag, r_em5.returncode, r_em5.stderr
        )

    # 8: Unrelated sparse external sample with 10 active training donors must still fail adaptive exposure validation
    for u_cols in (["U_SPARSE"], ["T", "U_SPARSE"]):
        uv_m5 = write_m5_vcf(work / f"rc4_m5_usparse_{'_'.join(u_cols)}.vcf", u_cols, t_sparse=False)
        u_dmap = ["--donor-map", str(m5_dmap)] if "T" in u_cols else []
        r_um5 = subprocess.run(
            [str(ns), "annotate", "-f", str(rc3_ref), "--model", "pg-lodo", "--min-pgq", "30",
             "--all-sites", "--bg-model", str(m5_bg10), *u_dmap,
             "-o", "/dev/null", str(uv_m5)],
            text=True, capture_output=True,
        )
        assert r_um5.returncode == 1 and "external sample 'U_SPARSE' covers only 150/3000" in r_um5.stderr, (
            u_cols, r_um5.returncode, r_um5.stderr
        )


if __name__ == "__main__":
    test_sparse()
    test_split_depth()
    with tempfile.TemporaryDirectory(prefix="needle test ") as folder:
        test_call(Path(folder))
        test_tile_boundary(Path(folder))
        test_junctions(Path(folder))
        test_strand_limits(Path(folder))
        test_fit_states(Path(folder))
        test_annotation(Path(folder))
        test_v2_contracts(Path(folder))
        test_overlap_modes(Path(folder))
        test_pg_lodo_engine(Path(folder))
        test_pg_integration(Path(folder))
