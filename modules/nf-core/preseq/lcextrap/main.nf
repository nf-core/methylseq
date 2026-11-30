nextflow.enable.types = true

process PRESEQ_LCEXTRAP {
    tag "${id}"
    label 'process_single'
    label 'error_retry'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/preseq:3.2.0--hdcf5f25_6':
        'biocontainers/preseq:3.2.0--hdcf5f25_6' }"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { preseq_lcextrap_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        single_end: Boolean,
        bam: Path,
        preseq_lcextrap_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id        : id,
        meta      : meta,
        lc_extrap : file("*.lc_extrap.txt"),
        lc_log    : file("*.log")
    )

    topic:
    record(process: "${task.process}", tool: 'preseq', version: eval("preseq 2>&1 | sed -n 's/Version: //p'")) >> 'versions'

    script:
    def args = task.attempt > 1 ? task.ext.args + ' -defects' : task.ext.args  // Disable testing for defects
    def paired_end = single_end ? '' : '-pe'
    """
    preseq \\
        lc_extrap \\
        ${args} \\
        $paired_end \\
        -output ${task.ext.prefix}.lc_extrap.txt \\
        $bam
    cp .command.err ${task.ext.prefix}.command.log
    """

    stub:
    """
    touch ${task.ext.prefix}.lc_extrap.txt
    touch ${task.ext.prefix}.command.log
    """
}
