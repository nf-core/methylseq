// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISMARK_DEDUPLICATE {
    tag "${id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd54015a6a5cc268371cf89e1d32b6a58746763323bad8d8d05ed563db93da47/data' :
        'community.wave.seqera.io/library/bismark:3.5.0--2f04024e3a475197' }"

    input:
    record(
        id: String,
        meta: Record?,
        single_end: Boolean,
        bam: Path
    )

    output:
    record(
        id           : id,
        meta         : meta,
        bam          : file("*.deduplicated.bam"),
        dedup_report : file("*.deduplication_report.txt")
    )

    topic:
    record(process: "${task.process}", tool: 'bismark', version: eval("bismark --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+'")) >> 'versions'

    script:
    def args    = task.ext.args ?: ''
    def seqtype = single_end ? '-s' : '-p'
    """
    deduplicate_bismark \\
        ${args} \\
        ${seqtype} \\
        --bam ${bam}
    """

    stub:
    def prefix = task.ext.prefix ?: "${id}"
    """
    touch ${prefix}.deduplicated.bam
    touch ${prefix}.deduplication_report.txt
    """
}
