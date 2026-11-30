// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METHYLSIEVE {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b6/b6ddf32365a6fe29b43b89e0ed11ca9dda2d3f73d9a72827c9910a24ef169b2f/data'
        : 'community.wave.seqera.io/library/methylsieve:0.3.0--fabcb86b0e4a4051'}"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { methylsieve_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        bam: Path,
        fasta: Path,
        fai: Path,
        methylsieve_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id                            : id,
        meta                          : meta,
        bam                           : file("${task.ext.prefix}.bam"),
        methylsieve_summary           : file("*.summary.tsv"),
        methylsieve_mbias             : file("*.mbias.tsv"),
        methylsieve_conversion_matrix : file("*.conversion-matrix.tsv", optional: true),
        methylsieve_pdf               : files("*.pdf").toSorted()
    )

    topic:
    record(process: "${task.process}", tool: 'methylsieve', version: eval("methylsieve --version | sed 's/^methylsieve //'")) >> 'versions'

    script:
    if ("${bam}" == "${task.ext.prefix}.bam") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    methylsieve \\
        --reference ${fasta} \\
        --input ${bam} \\
        --output ${task.ext.prefix}.bam \\
        --metrics-prefix ${task.ext.prefix} \\
        ${task.ext.args}
    """

    stub:
    if ("${bam}" == "${task.ext.prefix}.bam") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    touch ${task.ext.prefix}.bam
    touch ${task.ext.prefix}.summary.tsv
    touch ${task.ext.prefix}.mbias.tsv
    touch ${task.ext.prefix}.conversion-matrix.tsv
    touch ${task.ext.prefix}.mbias.pdf
    touch ${task.ext.prefix}.conversion-matrix.pdf
    """
}
