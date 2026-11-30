nextflow.enable.types = true

process METHURATOR_GTESTIMATOR {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/methurator:2.2.0--pyhdfd78af_0'
        : 'quay.io/biocontainers/methurator:2.2.0--pyhdfd78af_0'}"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { methurator_gtestimator_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        methurator_gtestimator_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id                 : id,
        meta               : meta,
        methurator_summary : file("${task.ext.prefix}.yml")
    )

    topic:
    record(process: "${task.process}", tool: 'methurator', version: eval("methurator --version | sed 's/.* //'")) >> 'versions'

    script:
    """
    methurator gt-estimator \\
        ${bam} \\
        --fasta ${fasta} \\
        -@ ${task.cpus} \\
        --outdir . \\
        ${task.ext.args}

    mv methurator_summary.yml ${task.ext.prefix}.yml
    """

    stub:
    """
    touch ${task.ext.prefix}.yml

    """
}
