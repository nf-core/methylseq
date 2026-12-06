/*
 * Turn methylsieve metrics (whole BAM, or one region of interest with meta.region) into MultiQC custom content:
 * a conversion table and a CpG M-bias line graph.
 */
process METHYLSIEVE_SUMMARY {
    tag "${meta.id}${meta.region ? ' ' + meta.region : ''}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/75/759bb68f05a46782e9715e821380f641adfb2ba92d41a0b7bfc98536086e101c/data'
        : 'community.wave.seqera.io/library/gawk_gzip:f7d38a45baa28337'}"

    input:
    tuple val(meta), path(summary), path(mbias)

    output:
    tuple val(meta), path("*_mqc.{tsv,yaml}"), emit: mqc
    tuple val("${task.process}"), val('gawk'), eval("awk --version | sed '1!d; s/^GNU Awk //; s/,.*//'"), topic: versions, emit: versions_gawk

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    methylsieve_summary.sh ${args} -- "${prefix}" ${summary} ${mbias}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.methylsieve_mqc.tsv
    touch ${prefix}.methylsieve_mbias_mqc.yaml
    """
}
