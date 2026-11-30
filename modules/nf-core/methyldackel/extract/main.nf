// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process METHYLDACKEL_EXTRACT {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/methyldackel:0.6.1--he4a0461_7' :
        'quay.io/biocontainers/methyldackel:0.6.1--he4a0461_7' }"
    ext [ args: { methyldackel_extract_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        methyldackel_extract_args: String?
    )

    output:
    record(
        id                     : id,
        meta                   : meta,
        methyldackel_bedgraph  : files("*.bedGraph", optional: true).toSorted(),
        methyldackel_methylkit : files("*.methylKit", optional: true).toSorted()
    )

    topic:
    record(process: "${task.process}", tool: 'methyldackel', version: eval("MethylDackel --version 2>&1 | cut -f1 -d' '")) >> 'versions'

    script:
    """
    MethylDackel extract \\
        ${task.ext.args} \\
        ${fasta} \\
        ${bam}
    """

    stub:
    def out_extension = task.ext.args.contains('--methylKit') ? 'methylKit' : 'bedGraph'
    """
    touch ${bam.baseName}_CpG.${out_extension}
    """
}
