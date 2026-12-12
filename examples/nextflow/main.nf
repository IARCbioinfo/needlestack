nextflow.enable.dsl=2

params.ref = null
params.bams = null
params.bed = null
params.parts = 4
params.threads = 2
params.solver = 'compat'
params.outdir = 'results'

process CALL {
    tag "part ${part} of ${parts}"
    cpus { params.threads as int }

    input:
    val part
    val parts
    path alignments, stageAs: 'samples'
    path reference, stageAs: 'ref/*'
    path targets, stageAs: 'targets.bed'

    output:
    path 'part-*.bcf'

    script:
    def bed = params.bed ? '-L targets.bed' : ''
    def prefix = String.format('part-%010d', part)
    """
    export LC_ALL=C
    shopt -s nullglob
    reads=(samples/*.bam samples/*.cram)
    indices=(ref/*.fai)
    needlestack call -f "\${indices[0]%.fai}" $bed --shard $part/$parts \
        --solver $params.solver -t $task.cpus -o ${prefix}.bcf "\${reads[@]}"
    """
}

process GATHER {
    publishDir params.outdir, mode: 'copy', overwrite: false

    input:
    path chunks

    output:
    path 'needlestack.vcf.gz*'

    script:
    """
    export LC_ALL=C
    bcftools concat --no-version -Oz -o needlestack.vcf.gz part-*.bcf
    bcftools index needlestack.vcf.gz
    """
}

workflow {
    if (!params.ref || !params.bams) error 'Supply --ref FASTA and --bams DIRECTORY'
    if (!(params.solver in ['compat', 'profile', 'legacy'])) error 'solver must be compat, profile or legacy'
    def parts = params.parts as int
    if (parts < 1 || (params.threads as int) < 1) error 'parts and threads must be positive'
    def reference = [file(params.ref, checkIfExists: true),
                     file("${params.ref}.fai", checkIfExists: true)]
    if (params.ref.toString().endsWith('.gz') || params.ref.toString().endsWith('.bgz')) {
        reference.add(file("${params.ref}.gzi", checkIfExists: true))
    }
    def bed = params.bed ? file(params.bed, checkIfExists: true) : []
    CALL(channel.fromList((1..parts).toList()), parts, file(params.bams, checkIfExists: true), reference, bed)
    GATHER(CALL.out.collect())
}
