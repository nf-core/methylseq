// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BISMARK_METHYLATIONEXTRACTOR {
    tag "${id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dd/dd54015a6a5cc268371cf89e1d32b6a58746763323bad8d8d05ed563db93da47/data' :
        'community.wave.seqera.io/library/bismark:3.5.0--2f04024e3a475197' }"
    ext [ args: { bismark_methylationextractor_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        single_end: Boolean,
        bam: Path,
        bismark_index: Path?,
        bismark_methylationextractor_args: String?
    )

    output:
    record(
        id                   : id,
        meta                 : meta,
        methylation_bedgraph : file("*.bedGraph.gz"),
        methylation_calls    : files("*.txt.gz").toSorted(),
        methylation_coverage : file("*.cov.gz"),
        methylation_report   : file("*_splitting_report.txt"),
        methylation_mbias    : file("*.M-bias.txt")
    )

    topic:
    record(process: "${task.process}", tool: 'bismark', version: eval("bismark --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+'")) >> 'versions'

    script:
    def args = task.ext.args
    // Assign sensible numbers for multicore and buffer_size based on bismark docs
    if(!args.contains('--multicore') && task.cpus >= 6){
        args += " --multicore ${task.cpus.intdiv(3)}"
    }
    // Only set buffer_size when there are more than 6.GB of memory available
    if(!args.contains('--buffer_size') && task.memory?.toGiga() > 6){
        args += " --buffer_size ${task.memory.toGiga() - 2}G"
    }

    def seqtype  = single_end ? '-s' : '-p'
    """
    bismark_methylation_extractor \\
        ${bam} \\
        --bedGraph \\
        --counts \\
        --gzip \\
        --report \\
        ${seqtype} \\
        ${args}
    """

    stub:
    """
    echo "" | gzip > ${id}.bedGraph.gz
    echo "" | gzip > ${id}.txt.gz
    echo "" | gzip > ${id}.cov.gz
    touch ${id}_splitting_report.txt
    touch ${id}.M-bias.txt
    """
}
