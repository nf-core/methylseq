// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process PARABRICKS_FQ2BAMMETH {
    tag "${id}"
    label 'process_high'
    label 'process_gpu'
    // needed by the module to work properly can be removed when fixed upstream - see: https://github.com/nf-core/modules/issues/7226
    stageInMode 'copy'

    container "nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { parabricks_fq2bammeth_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        single_end: Boolean,
        reads: List<Path>,
        fasta: Path,
        bwameth_index: Path,
        known_sites: Set<Path>?,
        parabricks_fq2bammeth_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id                : id,
        meta              : meta,
        bam               : file("*.bam"),
        bai               : file("*.bai"),
        qc_metrics        : file("qc_metrics", optional: true),
        bqsr_table        : file("*.table", optional: true),
        duplicate_metrics : file("duplicate-metrics.txt", optional: true)
    )

    topic:
    record(process: "${task.process}", tool: 'parabricks', version: eval("pbrun version | grep -m1 '^pbrun:' | sed 's/^pbrun:[[:space:]]*//'")) >> 'versions'

    script:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    def in_fq_command       = single_end ? "--in-se-fq ${reads.join(' ')}" : "--in-fq ${reads.join(' ')}"
    def known_sites_command = known_sites ? known_sites.collect { knownSite ->  "--knownSites ${knownSite}" }.join(' ') : ""
    def known_sites_output  = known_sites ? "--out-recal-file ${task.ext.prefix}.table" : ""
    def num_gpus            = task.accelerator ? "--num-gpus ${task.accelerator.request}" : ''
    """
    if [ -L ${fasta} ]; then
        ln -sf \$(readlink ${fasta}) ${bwameth_index}/${fasta}
    else
        ln -sf ../${fasta} ${bwameth_index}/${fasta}
    fi

    pbrun \\
        fq2bam_meth \\
        --ref ${bwameth_index}/${fasta} \\
        ${in_fq_command} \\
        --out-bam ${task.ext.prefix}.bam \\
        ${known_sites_command} \\
        ${known_sites_output} \\
        ${num_gpus} \\
        ${task.ext.args}
    """

    stub:
    // Exit if running this module with -profile conda / -profile mamba
    if (workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1) {
        error("Parabricks module does not support Conda. Please use Docker / Singularity / Podman instead.")
    }
    """
    touch ${task.ext.prefix}.bam
    touch ${task.ext.prefix}.bam.bai
    """
}
