"""Run with python3 -B tests/nextflow.py needlestack samtools bcftools (all on PATH)."""
import subprocess
import tempfile
from pathlib import Path

from cli import bcf, fixtures, ns, records, run, sam

project = Path(__file__).resolve().parents[1]
workflow = project / "examples/nextflow/main.nf"
with tempfile.TemporaryDirectory() as folder:
    root = Path(folder)
    reads = root / "input files"
    reads.mkdir()
    ref, _, bams = fixtures(reads)
    # Preserve a nonalphabetic order, including a CRAM and a short-form index.
    cram = reads / "other.cram"
    run(sam, "view", "-C", "-T", ref, "-o", cram, bams[0])
    run(sam, "index", cram)
    bams[1].with_suffix(".bam.bai").rename(bams[1].with_suffix(".bai"))
    ordered = [bams[3], cram, bams[1], bams[2], *bams[4:]]
    manifest = root / "inputs.list"
    manifest.write_text("# cohort\n" + "".join(str(p.relative_to(root)) + "\n" for p in ordered))
    region = "chr1:1-65"
    common = ["nextflow", "run", workflow, "--ref", ref, "--parts", "2"]
    subprocess.run([*common, "--bams", manifest, "--region", region, "--use_file_name",
                    "--all_snvs", "--no_indels",
                    "--no_baq", "--outdir", "listed"], cwd=root, check=True)
    actual = run(bcf, "view", "--no-version", root / "listed/needlestack.vcf.gz")
    expected = run(ns, "call", "-f", ref, "-r", region, "-B", "--use-file-name", "--all-snvs",
                   "--no-indels", *ordered)
    assert records(actual) == records(expected)
    assert b"#CHROM" in actual and b"\tS03\tother\tS01\tS02\t" in actual
    # Compare directory mode with native calling after removing the duplicate sample.
    cram.rename(root / "other.cram")
    subprocess.run([*common, "--bams", reads, "--no_baq", "--outdir", "directory"],
                   cwd=root, check=True)
    actual = run(bcf, "view", "-H", root / "directory/needlestack.vcf.gz")
    assert records(actual) == records(run(ns, "call", "-f", ref, "-B", *bams))

    # Launch the repository as a project. A staged BED must exclude the other calls.
    bed = root / "targets.bed"
    bed.write_text("chr1\t9\t20\n")
    subprocess.run(["nextflow", "run", project, "--ref", ref, "--parts", "2",
                    "--bams", reads, "--bed", bed, "--no_baq", "--outdir", "panel"],
                   cwd=root, check=True)
    actual = records(run(bcf, "view", "-H", root / "panel/needlestack.vcf.gz"))
    assert actual and actual == records(run(ns, "call", "-f", ref, "-r", "chr1:10-20", "-B", *bams))
