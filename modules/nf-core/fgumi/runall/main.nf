// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process FGUMI_RUNALL {
    tag "${id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f5/f5c9ad9982b305e1991119fa62a4cb3e51f85cc25d37535da335867d4df01670/data'
        : 'community.wave.seqera.io/library/bwa-mem3_fgumi_coreutils_findutils:586e53443c420260'}"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { fgumi_runall_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        reads: List<Path>,
        library: String?,
        fasta: Path?,
        fai: Path?,
        dict: Path?,
        bwamem3_index: Set<Path>?,
        start_from: String,
        stop_after: String,
        fgumi_runall_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id   : id,
        meta : meta,
        bam  : file("${task.ext.prefix}.bam")
    )

    topic:
    record(process: "${task.process}", tool: 'fgumi', version: eval('fgumi --version | sed "s/^fgumi //"')) >> 'versions'
    record(process: "${task.process}", tool: 'bwamem3', version: eval("bwa-mem3 version | sed -nE '1 s/^([0-9]+(\\.[0-9]+)+).*/\\1/p'")) >> 'versions'

    script:
    def input = start_from == 'extract'
        ? "--extract::inputs ${reads.join(' ')} --extract::sample ${id} --extract::library ${library ?: id}"
        : "--input ${reads.join(' ')}"
    if (reads.any { r -> r.name == "${task.ext.prefix}.bam" }) {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    // The aligner reads its index from the `--ref` path, so the FASTA and the index must share one prefix
    def link_reference = bwamem3_index
        ? """
        # The index is a directory or a list of files: search the work directory, as bwamem3/mem does
        INDEX=`find -L ./ -name "*.amb" ! -name "*.meth.amb" | sed 's/\\.amb\$//'`
        REF=reference/`basename \$INDEX`
        mkdir reference
        for file in \$INDEX.*; do ln -s `realpath \$file` reference/; done
        ln -sf `realpath ${fasta}` \$REF
        ln -sf `realpath ${fai}` \$REF.fai
        ln -sf `realpath ${dict}` \$REF.dict
        """.stripIndent()
        : "REF=${fasta}"
    def reference = fasta ? "--ref \$REF" : ''
    """
    ${link_reference}

    fgumi runall \\
        --start-from ${start_from} \\
        --stop-after ${stop_after} \\
        ${input} \\
        ${reference} \\
        --output ${task.ext.prefix}.bam \\
        --threads ${task.cpus} \\
        ${task.ext.args}
    """

    stub:
    """
    touch ${task.ext.prefix}.bam
    """
}
