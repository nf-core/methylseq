// Keep the Bismark coverage rows (1-based `pos pos`) whose position falls in a target, each row once and unchanged
nextflow.enable.types = true

process FILTER_COV_TARGETS {
    tag "${id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/bedtools:2.31.1--hf5e1c6e_0'
        : 'biocontainers/bedtools:2.31.1--hf5e1c6e_0'}"

    input:
    record(
        id: String,
        meta: Record?,
        coverage: Path,
        targets: Path
    )

    output:
    record(
        id                 : id,
        meta               : meta,
        coverage_intersect : file("*.targeted.cov")
    )

    topic:
    record(process: "${task.process}", tool: 'bedtools', version: eval("bedtools --version | sed -e 's/bedtools v//g'")) >> 'versions'

    script:
    def prefix = task.ext.prefix ?: "${coverage.baseName}"
    """
    # Each row becomes [pos-1, pos) followed by the original row, which is written back unchanged
    case "${coverage}" in
        *.gz) zcat ${coverage} ;;
        *) cat ${coverage} ;;
    esac \\
        | awk 'BEGIN{FS=OFS="\t"} NF{print \$1, \$2-1, \$2, \$0}' \\
        | bedtools intersect -a stdin -b ${targets} -wa -u \\
        | cut -f 4- \\
        > ${prefix}.targeted.cov
    """

    stub:
    def prefix = task.ext.prefix ?: "${coverage.baseName}"
    """
    touch ${prefix}.targeted.cov
    """
}
