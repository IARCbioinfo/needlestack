nextflow.enable.dsl=2

params.ref = null
params.bams = null
params.bed = null
params.region = null
params.use_file_name = false
params.no_indels = false
params.all_snvs = false
params.ad_depth = false
params.pairs = null
params.annotate = null
params.parts = 4
params.threads = 2
params.solver = null
params.p_adjust = null
params.legacy_model = false
params.legacy_gt = false
params.outdir = 'results'
params.min_dp = null
params.min_ao = null
params.min_af = null
params.extra_robust = null
params.extra_af = null
params.extra_min = null
params.extra_max = null
params.no_baq = false
params.redo_baq = false
params.min_baseq = null
params.min_mapq = null
params.max_depth = null
params.min_qval = null
params.sb_type = null
params.sb_snv = null
params.sb_indel = null
params.power_min_af = null
params.sigma_normal = null

// Only validated numbers, enumerated values and fixed switches reach Bash.
def numericFlags(Map values) {
    values.findAll { key, value -> value != null }.collect { key, value ->
        if (!(value.toString() ==~ /(?:[0-9]+(?:[.][0-9]*)?|[.][0-9]+)(?:[eE][+-]?[0-9]+)?/))
            error "Expected a number for --${key}"
        "--${key.replace('_', '-')} ${value}"
    }.join(' ')
}

// Stage each manifest entry with its index. Numbered directories preserve
// input order and keep identical basenames from different runs separate.
def manifestEntries(source) {
    def reads = []
    def indexes = []
    source.eachLine { line ->
        if (line && !line.startsWith('#')) {
            def bam = source.parent.resolve(line).normalize()
            def suffixes = bam.name.endsWith('.bam') ? ['.bai', '.csi'] : ['.crai']
            if (!(bam.name.endsWith('.bam') || bam.name.endsWith('.cram')) || !bam.isFile())
                error "Invalid alignment in manifest: ${line}"
            def index = suffixes.collectMany { suffix ->
                [bam.resolveSibling(bam.name + suffix), bam.resolveSibling(bam.baseName + suffix)]
            }.find { it.isFile() }
            if (!index) error "Missing alignment index for ${line}"
            reads.add(bam)
            indexes.add(index)
        }
    }
    if (!reads) error 'Empty alignment manifest'
    return [reads, indexes]
}

process CALL {
    tag "part ${part} of ${parts}"
    cpus { params.threads as int }

    input:
    val part
    val parts
    path alignments, stageAs: 'samples'
    path listed, stageAs: 'entry??????/*'
    path indexes, stageAs: 'entry??????/*'
    env 'NS_REGION'
    path reference, stageAs: 'ref/*'
    path targets, stageAs: 'targets.bed'
    path pair_table, stageAs: 'pairs.tsv'
    val flags

    output:
    path 'part-*.bcf'

    script:
    def target = params.bed ? '-L targets.bed' : ''
    if (params.region) target = '-r "$NS_REGION"'
    def pairs = params.pairs ? '--pairs pairs.tsv' : ''
    def prefix = String.format('part-%010d', part)
    """
    export LC_ALL=C
    shopt -s nullglob
    reads=(samples/*.bam samples/*.cram entry??????/*.[bc]*am)
    indices=(ref/*.fai)
    (( \${#reads[@]} )) || { echo 'No BAM or CRAM inputs' >&2; exit 1; }
    printf '%s\\n' "\${reads[@]}" > inputs.list
    needlestack call -f "\${indices[0]%.fai}" -b inputs.list $target $pairs \
        --shard $part/$parts $flags -t $task.cpus -o ${prefix}.bcf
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
    printf '%s\\n' part-*.bcf > parts.list
    bcftools concat --no-version -Oz -o needlestack.vcf.gz -f parts.list
    bcftools index needlestack.vcf.gz
    """
}

process ANNOTATE {
    publishDir params.outdir, mode: 'copy', overwrite: false
    cpus { params.threads as int }

    input:
    path cohort, stageAs: 'cohort.input'
    val flags

    output:
    path 'annotated.vcf.gz'

    script:
    """
    needlestack annotate $flags -t $task.cpus -o annotated.vcf.gz cohort.input
    """
}

workflow {
    if (params.legacy_model && params.solver != null)
        error 'specify either --legacy_model or --solver'
    def solver = params.solver ?: 'compat'
    if (!(solver in ['compat', 'profile', 'legacy'])) error 'solver must be compat, profile or legacy'
    if (params.p_adjust != null && !(params.p_adjust in ['none', 'bh']))
        error 'p_adjust must be none or bh'
    if ((params.threads as int) < 1) error 'threads must be positive'
    def common = numericFlags([min_dp: params.min_dp, min_ao: params.min_ao, min_af: params.min_af,
        extra_af: params.extra_af, extra_min: params.extra_min, extra_max: params.extra_max])
    if (params.legacy_model) {
        common += ' --legacy-model'
    } else {
        common += " --solver ${solver}"
    }
    if (params.p_adjust != null) common += " --p-adjust ${params.p_adjust}"
    if (params.extra_robust != null) {
        if (params.extra_robust in [true, 'true'])
            common += ' --extra-robust'
        else if (params.extra_robust in [false, 'false'])
            common += ' --no-extra-robust'
        else
            error 'extra_robust must be true or false'
    }

    def calling = numericFlags([min_baseq: params.min_baseq, min_mapq: params.min_mapq,
        max_depth: params.max_depth, min_qval: params.min_qval, sb_snv: params.sb_snv,
        sb_indel: params.sb_indel, power_min_af: params.power_min_af, sigma_normal: params.sigma_normal])
    if (params.sb_type) {
        if (!(params.sb_type in ['SOR', 'FS', 'RVSB'])) error 'sb_type must be SOR, FS or RVSB'
        calling += " --sb-type ${params.sb_type}"
    }
    if (params.no_baq && params.redo_baq) error 'Choose --no_baq or --redo_baq'
    if (params.use_file_name) calling += ' --use-file-name'
    if (params.no_indels) calling += ' --no-indels'
    if (params.all_snvs) calling += ' --all-snvs'
    if (params.no_baq) calling += ' -B'
    if (params.redo_baq) calling += ' -E'
    if (params.legacy_gt) calling += ' --legacy-gt'

    if (params.annotate) {
        if (params.ref || params.bams || params.bed || params.region || params.pairs || calling)
            error 'Do not mix --annotate with calling options'
        if (params.ad_depth) common += ' --ad-depth'
        ANNOTATE(file(params.annotate, checkIfExists: true), common)
    } else {
        if (!params.ref || !params.bams) error 'Supply --ref FASTA and --bams DIRECTORY_OR_LIST'
        if (params.ad_depth) error '--ad_depth requires --annotate'
        if (params.region && params.bed) error 'Choose --region or --bed'
        def source = file(params.bams, checkIfExists: true)
        def directory = source.isDirectory()
        def (listed, indexes) = directory ? [[], []] : manifestEntries(source)
        def parts = params.parts as int
        if (parts < 1) error 'parts must be positive'
        def reference = [file(params.ref, checkIfExists: true),
                         file("${params.ref}.fai", checkIfExists: true)]
        if (params.ref.toString().endsWith('.gz') || params.ref.toString().endsWith('.bgz')) {
            reference.add(file("${params.ref}.gzi", checkIfExists: true))
        }
        def bed = params.bed ? file(params.bed, checkIfExists: true) : []
        def pairs = params.pairs ? file(params.pairs, checkIfExists: true) : []
        CALL(channel.fromList((1..parts).toList()), parts, directory ? source : [], listed, indexes,
             params.region ?: '-', reference, bed, pairs, "${common} ${calling}")
        GATHER(CALL.out.collect())
    }
}
