"""Generate a small, reproducible deep panel. No genomic data required."""

import argparse
import random
import subprocess
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--depth", type=int, default=10000)
    parser.add_argument("--samples", type=int, default=24)
    parser.add_argument("--uncached", action="store_true", help="omit BQ tags to measure fresh BAQ")
    args = parser.parse_args()
    if args.samples < 10 or args.depth < 1:
        parser.error("need at least ten samples and positive depth")
    folder = args.directory
    folder.mkdir()
    random_source = random.Random(938)
    length = 150
    seq = "".join(random_source.choices("ACGT", k=length))
    ref = folder / "ref.fa"
    ref.write_text(">panel\n" + seq + "\n")
    subprocess.run(["samtools", "faidx", ref], check=True)
    for i in range(args.samples):
        name = f"S{i:03}"
        bam = folder / (name + ".bam")
        # Precomputed BQ isolates decoding, counting, modelling and output from BAQ realignment.
        header = f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:panel\tLN:{length}\n@RG\tID:r\tSM:{name}\n"
        tag = "" if args.uncached else "\tBQ:Z:" + "@" * length
        suffix = "\t" + "I" * length + "\tRG:Z:r" + tag + "\n"
        with subprocess.Popen(
            ["samtools", "view", "-b", "-o", bam, "-"], stdin=subprocess.PIPE
        ) as proc:
            proc.stdin.write(header.encode())
            for j in range(round(args.depth * (0.8 + 0.4 * i / (args.samples - 1)))):
                bases = seq
                if random_source.random() < 0.30:
                    pos = random_source.randrange(length)
                    base = random_source.choice("ACGT".replace(seq[pos], ""))
                    bases = seq[:pos] + base + seq[pos + 1 :]
                if i == 0 and j < args.depth // 100:
                    for pos in (10, 60, 90):
                        bases = bases[:pos] + "ACGT".replace(seq[pos], "")[0] + bases[pos + 1 :]
                core = f"r{j}\t{(j % 2) * 16}\tpanel\t1\t60\t{length}M\t*\t0\t0\t"
                proc.stdin.write((core + bases + suffix).encode())
        if proc.returncode:
            raise RuntimeError(f"samtools failed for {name}")
        subprocess.run(["samtools", "index", bam], check=True)


if __name__ == "__main__":
    main()
