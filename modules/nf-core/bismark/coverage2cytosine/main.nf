// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISMARK_COVERAGE2CYTOSINE {
    tag "${id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd54015a6a5cc268371cf89e1d32b6a58746763323bad8d8d05ed563db93da47/data' :
        'community.wave.seqera.io/library/bismark:3.5.0--2f04024e3a475197' }"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { bismark_coverage2cytosine_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        methylation_coverage: Path,
        fasta: Path,
        bismark_index: Path?,
        bismark_coverage2cytosine_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs fasta, 'tmp/*' // Mount as directory containing the FASTA file to prevent nested symlinks

    output:
    record(
        id                         : id,
        meta                       : meta,
        coverage2cytosine_coverage : files("*.cov.gz", optional: true).toSorted(),
        coverage2cytosine_report   : files("*report.txt.gz").toSorted(),
        coverage2cytosine_summary  : file("*cytosine_context_summary.txt")
    )

    topic:
    record(process: "${task.process}", tool: 'bismark', version: eval("bismark --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+'")) >> 'versions'

    script:
    // Without a Bismark index, the folder holding the staged FASTA is the genome
    def genome = bismark_index ? "${bismark_index}" : "tmp"
    """
    coverage2cytosine \\
        ${methylation_coverage} \\
        --genome ${genome} \\
        --output ${task.ext.prefix} \\
        --gzip \\
        ${task.ext.args}
    """

    stub:
    """
    echo "" | gzip > ${task.ext.prefix}.cov.gz
    echo "" | gzip > ${task.ext.prefix}.report.txt.gz
    touch ${task.ext.prefix}.cytosine_context_summary.txt
    """
}
