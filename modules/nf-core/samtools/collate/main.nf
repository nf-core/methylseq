// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_COLLATE {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { samtools_collate_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        bam: Path,
        fasta: Path?,
        fai: Path?,
        samtools_collate_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id   : id,
        meta : meta,
        bam  : file("*.bam", optional: true),
        cram : file("*.cram", optional: true),
        sam  : file("*.sam", optional: true)
    )

    topic:
    record(process: "${task.process}", tool: 'samtools', version: eval("samtools version | sed '1!d;s/.* //'")) >> 'versions'

    script:
    def reference = fasta ? "--reference ${fasta}" : ""
    def extension = task.ext.args.contains("--output-fmt sam")
        ? "sam"
        : task.ext.args.contains("--output-fmt bam")
            ? "bam"
            : task.ext.args.contains("--output-fmt cram")
                ? "cram"
                : "bam"
    if ("${bam}" == "${task.ext.prefix}.${extension}") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    """
    samtools \\
        collate \\
        ${task.ext.args} \\
        ${reference} \\
        -@ ${task.cpus} \\
        -o ${task.ext.prefix}.${extension} \\
        ${bam}
    """

    stub:
    def extension = task.ext.args.contains("--output-fmt sam")
        ? "sam"
        : task.ext.args.contains("--output-fmt bam")
            ? "bam"
            : task.ext.args.contains("--output-fmt cram")
                ? "cram"
                : "bam"
    """
    touch ${task.ext.prefix}.${extension}
    """
}
