// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISMARK_REPORT {
    tag "${id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd54015a6a5cc268371cf89e1d32b6a58746763323bad8d8d05ed563db93da47/data' :
        'community.wave.seqera.io/library/bismark:3.5.0--2f04024e3a475197' }"
    ext [ args: { bismark_report_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        align_report: Path,
        dedup_report: Path?,
        methylation_report: Path,
        methylation_mbias: Path,
        bismark_report_args: String?
    )

    output:
    record(
        id             : id,
        meta           : meta,
        bismark_report : files("*report.{html,txt}").toSorted()
    )

    topic:
    record(process: "${task.process}", tool: 'bismark', version: eval("bismark --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+'")) >> 'versions'

    script:
    """
    bismark2report ${task.ext.args}
    """

    stub:
    """
    touch ${id}.report.txt
    touch ${id}.report.html
    """
}
