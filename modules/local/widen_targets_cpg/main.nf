// Widen each target by 1 bp at an edge that cuts a reference CpG, so filtered calls keep both strands of it
process WIDEN_TARGETS_CPG {
    tag "${targets.name}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/bedtools:2.31.1--hf5e1c6e_0'
        : 'biocontainers/bedtools:2.31.1--hf5e1c6e_0'}"

    input:
    tuple val(meta), path(targets, stageAs: 'targets/*')
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fai)

    output:
    tuple val(meta), path("widened_targets.bed"), emit: targets
    tuple val(meta), path("target_issues.txt"), emit: issues
    tuple val("${task.process}"), val('bedtools'), eval("bedtools --version | sed -e 's/bedtools v//g'"), topic: versions, emit: versions_bedtools

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    widen_targets_cpg.sh ${targets} ${fasta} ${fai}
    """

    stub:
    """
    touch widened_targets.bed target_issues.txt
    """
}
