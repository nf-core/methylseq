/*
 * Summarise MethylDackel bedGraphs, Bismark coverage files or rastair 0.8 calls as MultiQC custom content:
 * General Statistics columns, a per-CpG methylation distribution and spike-in/control methylation.
 */
nextflow.enable.types = true

process METHYLATION_SUMMARY {
    tag "${id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/75/759bb68f05a46782e9715e821380f641adfb2ba92d41a0b7bfc98536086e101c/data'
        : 'community.wave.seqera.io/library/gawk_gzip:f7d38a45baa28337'}"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { methylation_summary_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        calls: Set<Path>,
        methylation_summary_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs calls, 'calls/*'
    stageAs file("${moduleDir}/bin/methylation_summary.sh"), '*'

    output:
    record(
        id   : id,
        meta : meta,
        mqc  : files("*_mqc.tsv", optional: true).toSorted()
    )

    topic:
    record(process: "${task.process}", tool: 'gawk', version: eval("awk --version | sed '1!d; s/^GNU Awk //; s/,.*//'")) >> 'versions'

    script:
    """
    bash methylation_summary.sh -f bedgraph ${task.ext.args} -- "${task.ext.prefix}" calls/*
    """

    stub:
    """
    touch ${task.ext.prefix}.methylation_generalstats_mqc.tsv
    touch ${task.ext.prefix}.methylation_beta_hist_mqc.tsv
    touch ${task.ext.prefix}.methylation_contigs_mqc.tsv
    """
}
