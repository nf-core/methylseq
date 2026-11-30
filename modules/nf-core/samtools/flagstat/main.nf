// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process SAMTOOLS_FLAGSTAT {
    tag "${id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"
    ext [ prefix: { output_prefix ?: "${id}" } ]

    input:
    record(
        id: String,
        meta: Record?,
        bam: Path,
        bai: Path,
        output_prefix: String?
    )

    output:
    record(
        id                : id,
        meta              : meta,
        samtools_flagstat : file("*.flagstat")
    )

    topic:
    record(process: "${task.process}", tool: 'samtools', version: eval("samtools version | sed '1!d;s/.* //'")) >> 'versions'

    script:
    """
    samtools \\
        flagstat \\
        --threads ${task.cpus} \\
        ${bam} \\
        > ${task.ext.prefix}.flagstat
    """

    stub:
    """
    cat <<-END_FLAGSTAT > ${task.ext.prefix}.flagstat
    1000000 + 0 in total (QC-passed reads + QC-failed reads)
    0 + 0 secondary
    0 + 0 supplementary
    0 + 0 duplicates
    900000 + 0 mapped (90.00% : N/A)
    1000000 + 0 paired in sequencing
    500000 + 0 read1
    500000 + 0 read2
    800000 + 0 properly paired (80.00% : N/A)
    850000 + 0 with mate mapped to a different chr
    50000 + 0 with mate mapped to a different chr (mapQ>=5)
    END_FLAGSTAT
    """
}
