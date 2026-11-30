nextflow.enable.types = true

process METHURATOR_PLOT {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/methurator:2.2.0--pyhdfd78af_0'
        : 'quay.io/biocontainers/methurator:2.2.0--pyhdfd78af_0'}"

    input:
    record(
        id: String,
        meta: Record?,
        methurator_summary: Path
    )

    output:
    record(
        id               : id,
        meta             : meta,
        methurator_plots : files("plots/*.html").toSorted()
    )

    topic:
    record(process: "${task.process}", tool: 'methurator', version: eval("methurator --version | sed 's/.* //'")) >> 'versions'

    script:
    """
    methurator plot \\
        --summary ${methurator_summary} \\
        --outdir .

    """

    stub:
    def prefix = task.ext.prefix ?: "${id}"
    """
    mkdir plots/
    touch plots/${prefix}.html

    """
}
