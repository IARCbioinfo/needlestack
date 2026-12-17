"""Run with python3 tests/capped.py BINARY [BASELINE]. Requires samtools."""
import random
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def fixture(d):
    rng = random.Random(147)
    seq = "".join(rng.choices("ACGT", k=62000))
    ref = d / "tile.fa"
    ref.write_text(">m\n" + seq + "\n")
    subprocess.run(["samtools", "faidx", ref], check=True)
    bams = []
    for i in range(10):
        bam = d / f"S{i}.bam"
        lines = [f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:m\tLN:62000\n@RG\tID:r\tSM:S{i}\n"]
        if not i:
            # Two groups of reads overlap at just one base.
            starts = [p for p in range(0, 61900, 5) if not 30700 <= p <= 31300]
            starts.extend([30900] * 101 + [31000] * 101)
            for k, start in enumerate(sorted(starts)):
                bases = seq[start:start+101]
                cigar = "101M"
                if k % 127 == 0 and start not in (30900, 31000):
                    cigar = "50M1I51M"
                    bases = bases[:50] + "A" + bases[50:]
                lines.append(f"r{k}\t0\tm\t{start+1}\t60\t{cigar}\t*\t0\t0\t{bases}\t{'I'*len(bases)}\n")
        subprocess.run(["samtools", "view", "-b", "-o", bam, "-"], input="".join(lines).encode(), check=True)
        subprocess.run(["samtools", "index", bam], check=True)
        bams.append(bam)
    return ref, bams


def check(binary, ref, bams):
    timings = {0: [], 200: []}
    for i in range(6):
        for cap in ([0, 200] if i % 2 else [200, 0]):
            start = time.perf_counter()
            result = subprocess.run([binary, "call", "-f", ref, "-t", "1", "-d", str(cap), *bams],
                                    capture_output=True, check=True)
            timings[cap].append(time.perf_counter() - start)
            expected = 1 if cap else 0
            assert result.stderr.endswith(f", {expected} sample depths capped\n".encode()), result.stderr
    full, limited = (statistics.median(v[1:]) for v in timings.values())
    print(f"{binary}  uncapped {full:.4f}s  capped {limited:.4f}s  ratio {limited/full:.2f}", flush=True)
    return limited / full


with tempfile.TemporaryDirectory() as folder:
    ref, bams = fixture(Path(folder))
    ratios = [check(binary, ref, bams) for binary in sys.argv[1:]]
    assert ratios[0] < 1.5, "check for full-tile BAQ replay on an idle Release build"
