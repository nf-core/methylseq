// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_DICT {
    tag "${id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"
    ext [ args: { samtools_dict_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        fasta: Path,
        samtools_dict_args: String?
    )

    output:
    record(
        id   : id,
        meta : meta,
        dict : file("*.dict")
    )

    topic:
    record(process: "${task.process}", tool: 'samtools', version: eval("samtools version | sed '1!d;s/.* //'")) >> 'versions'

    script:
    """
    samtools \\
        dict \\
        ${task.ext.args} \\
        ${fasta} \\
        > ${fasta}.dict

    """

    stub:
    """
    touch ${fasta}.dict
    """
}
