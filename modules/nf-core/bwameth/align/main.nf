// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAMETH_ALIGN {
    tag "${id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
?         'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/1a/1a13a91efc1657e8ff4ea44354fd7ac8723d6b47f6a83b36f4ca99d035e91f05/data'
:         'community.wave.seqera.io/library/bwameth_samtools:1ff0dd4d9a699bdc' }"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { bwameth_align_args ?: '' }, args2: { samtools_view_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        reads: List<Path>,
        fasta: Path,
        bwameth_index: Path,
        bwameth_align_args: String?,
        samtools_view_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id   : id,
        meta : meta,
        bam  : file("*.bam")
    )

    topic:
    record(process: "${task.process}", tool: 'bwameth', version: eval("bwameth.py --version | cut -f2 -d ' '")) >> 'versions'
    record(process: "${task.process}", tool: 'samtools', version: eval("samtools version | sed '1!d;s/.* //'")) >> 'versions'

    script:
    """
    export BWA_METH_SKIP_TIME_CHECKS=1

    # bwameth.py expects the fasta next to its index files. Build a task-local directory of
    # symlinks instead of writing into the staged index, which is shared by concurrent tasks
    # (and may be read-only).
    mkdir -p bwameth_ref
    for f in ${bwameth_index}/*; do
        ln -s "../\$f" "bwameth_ref/\$(basename "\$f")"
    done
    ln -sf "../${fasta}" "bwameth_ref/${fasta}"

    bwameth.py \\
        ${task.ext.args} \\
        -t ${task.cpus} \\
        --reference bwameth_ref/${fasta} \\
        ${reads.join(" ")} \\
        | samtools view ${task.ext.args2} -@ ${task.cpus} -bhS -o ${task.ext.prefix}.bam -
    """

    stub:
    """
    touch ${task.ext.prefix}.bam
    """
}
