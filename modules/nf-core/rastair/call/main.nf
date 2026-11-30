// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RASTAIR_CALL {
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/15/15120636da858ba73a2493281bfa418005f08c0ed09369a837c05f3f9e14a4a6/data' :
        'community.wave.seqera.io/library/rastair:0.8.2--bf70eeab4121509c' }"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { rastair_call_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        trim_OT: String,
        trim_OB: String,
        rastair_call_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id           : id,
        meta         : meta,
        rastair_call : file("*.rastair_call.txt")
    )

    topic:
    record(process: "${task.process}", tool: 'rastair', version: eval("rastair --version | sed 's/rastair //'")) >> 'versions'

    script:

    """
    rastair call \\
        ${task.ext.args} \\
        --threads ${task.cpus} \\
        --nOT ${trim_OT} \\
        --nOB ${trim_OB} \\
        --fasta-file ${fasta} \\
        ${bam} > ${task.ext.prefix}.rastair_call.txt
    """

    stub:
    """
    touch ${task.ext.prefix}.rastair_call.txt
    """
}
