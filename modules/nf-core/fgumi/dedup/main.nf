// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_DEDUP {
    tag "${id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/8b/8b1b1f653fc1fef5eb7d31f72d7cc60e29ff0eec5552802523ce97b1b5d0f920/data'
        : 'community.wave.seqera.io/library/fgumi:0.9.0--1f0a2f2a31a251a3'}"
    ext [ prefix: { output_prefix ?: "${id}_dedup" }, args: { fgumi_dedup_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        bam: Path,
        fgumi_dedup_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id                          : id,
        meta                        : meta,
        bam                         : file("*.bam"),
        fgumi_metrics               : file("*.metrics.txt"),
        fgumi_family_size_histogram : file("*.family_size_histogram.txt")
    )

    topic:
    record(process: "${task.process}", tool: 'fgumi', version: eval('fgumi --version | sed "s/^fgumi //"')) >> 'versions'

    script:
    if ("${bam}" == "${task.ext.prefix}.bam") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    fgumi \\
        dedup \\
        --input ${bam} \\
        --output ${task.ext.prefix}.bam \\
        --metrics ${task.ext.prefix}.metrics.txt \\
        --family-size-histogram ${task.ext.prefix}.family_size_histogram.txt \\
        --threads ${task.cpus} \\
        ${task.ext.args}
    """

    stub:
    if ("${bam}" == "${task.ext.prefix}.bam") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    touch ${task.ext.prefix}.bam
    touch ${task.ext.prefix}.metrics.txt
    touch ${task.ext.prefix}.family_size_histogram.txt
    """
}
