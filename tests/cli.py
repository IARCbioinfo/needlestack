"""Generate deterministic, non-biological alignments with known counts."""

import os
import random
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
