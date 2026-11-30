// Widen each target by 1 bp at an edge that cuts a reference CpG, so filtered calls keep both strands of it
nextflow.enable.types = true

process WIDEN_TARGETS_CPG {
    tag "${targets.name}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/bedtools:2.31.1--hf5e1c6e_0'
        : 'biocontainers/bedtools:2.31.1--hf5e1c6e_0'}"

    input:
    record(
        id: String,
        meta: Record?,
        targets: Path,
        fasta: Path,
        fai: Path
    )

    stage:
    stageAs targets, 'targets/*'
    stageAs file("${moduleDir}/bin/widen_targets_cpg.sh"), '*'

    output:
    record(
        id      : id,
        meta    : meta,
        targets : file("widened_targets.bed"),
        issues  : file("target_issues.txt")
    )

    topic:
    record(process: "${task.process}", tool: 'bedtools', version: eval("bedtools --version | sed -e 's/bedtools v//g'")) >> 'versions'

    script:
    """
    bash widen_targets_cpg.sh ${targets} ${fasta} ${fai}
    """

    stub:
    """
    touch widened_targets.bed target_issues.txt
    """
}
