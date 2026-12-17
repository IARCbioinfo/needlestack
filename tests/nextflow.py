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

    # Exercise v2.0.0 Nextflow parameters: p_adjust, extra_robust, legacy_model, legacy_gt.
    subprocess.run([*common, "--bams", reads, "--bed", bed, "--no_baq",
                    "--p_adjust", "bh", "--extra_robust", "false", "--legacy_gt",
                    "--outdir", "v2_flags"], cwd=root, check=True)
    actual = records(run(bcf, "view", "-H", root / "v2_flags/needlestack.vcf.gz"))
    assert actual == records(run(ns, "call", "-f", ref, "-r", "chr1:10-20", "-B",
                                 "--p-adjust", "bh", "--no-extra-robust", "--legacy-gt", *bams))

    subprocess.run([*common, "--bams", reads, "--bed", bed, "--no_baq",
                    "--legacy_model", "--outdir", "legacy_mode"], cwd=root, check=True)
    actual = records(run(bcf, "view", "-H", root / "legacy_mode/needlestack.vcf.gz"))
    assert actual == records(run(ns, "call", "-f", ref, "-r", "chr1:10-20", "-B",
                                 "--legacy-model", *bams))

    # Reject --legacy_gt on annotate mode; allow --legacy_model and --p_adjust on annotate.
    ann_vcf = (
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=90000>\n"
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Counts">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"S{i:02}" for i in range(20))
        + "\nchr1\t10\t.\tA\tC\t.\tPASS\t.\tDP:AD\t"
        + "\t".join(["100:80,20"] + ["100:100,0"] * 19)
        + "\n"
    ).encode()
    ann_in = root / "ann_input.vcf.gz"
    run(bcf, "view", "-Oz", "-o", ann_in, "-", stdin=ann_vcf)
    rej = subprocess.run(["nextflow", "run", workflow, "--annotate", ann_in, "--legacy_gt",
                          "--outdir", "ann_rej"], cwd=root, capture_output=True)
    assert rej.returncode != 0
    rej_slv = subprocess.run(["nextflow", "run", workflow, "--annotate", ann_in, "--legacy_model",
                              "--solver", "profile", "--outdir", "ann_rej_slv"], cwd=root, capture_output=True)
    assert rej_slv.returncode != 0
    subprocess.run(["nextflow", "run", workflow, "--annotate", ann_in, "--legacy_model",
                    "--p_adjust", "none", "--outdir", "ann_ok"], cwd=root, check=True)
    ann_out = records(run(bcf, "view", "-H", root / "ann_ok/annotated.vcf.gz"))
    assert ann_out and ann_out == records(run(ns, "annotate", "--legacy-model", "--p-adjust", "none", ann_in))
