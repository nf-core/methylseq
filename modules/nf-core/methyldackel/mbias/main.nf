// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METHYLDACKEL_MBIAS {
    tag "${id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/methyldackel:0.6.1--he4a0461_7' :
        'quay.io/biocontainers/methyldackel:0.6.1--he4a0461_7' }"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { methyldackel_mbias_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        methyldackel_mbias_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id                 : id,
        meta               : meta,
        methyldackel_mbias : file("*.mbias.txt")
    )

    topic:
    record(process: "${task.process}", tool: 'methyldackel', version: eval("MethylDackel --version 2>&1 | cut -f1 -d' '")) >> 'versions'

    script:
    """
    MethylDackel mbias \\
        ${task.ext.args} \\
        ${fasta} \\
        ${bam} \\
        ${task.ext.prefix} \\
        --txt \\
        > ${task.ext.prefix}.mbias.txt
    """

    stub:
    """
    touch ${task.ext.prefix}.mbias.txt
    """
}
