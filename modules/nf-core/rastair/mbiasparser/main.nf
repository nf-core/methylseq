// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RASTAIR_MBIASPARSER {
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/15/15120636da858ba73a2493281bfa418005f08c0ed09369a837c05f3f9e14a4a6/data' :
        'community.wave.seqera.io/library/rastair:0.8.2--bf70eeab4121509c' }"
    ext [ prefix: { output_prefix ?: "${id}" } ]

    input:
    record(
        id: String,
        meta: Record?,
        rastair_mbias: Path,
        output_prefix: String?
    )

    output:
    record(
        id                : id,
        meta              : meta,
        rastair_mbias_pdf : file("*.rastair_mbias_processed.pdf", optional: true),
        rastair_mbias_csv : file("*.rastair_mbias_processed.csv"),
        trim_OT           : env('TRIM_OT'),
        trim_OB           : env('TRIM_OB')
    )

    topic:
    record(process: "${task.process}", tool: 'rastair', version: eval("rastair --version | sed 's/rastair //'")) >> 'versions'

    script:

    """
    plot_mbias.R --pdf -o ${task.ext.prefix}.rastair_mbias_processed.pdf ${rastair_mbias} > ${task.ext.prefix}.rastair_mbias_processed.txt

    parse_mbias.R ${task.ext.prefix}.rastair_mbias_processed.txt ${task.ext.prefix}.rastair_mbias_processed.csv
    export TRIM_OT=\$(head -n 1 ${task.ext.prefix}.rastair_mbias_processed.csv)
    export TRIM_OB=\$(head -n 2 ${task.ext.prefix}.rastair_mbias_processed.csv | tail -n 1)
    """

    stub:
    """
    touch ${task.ext.prefix}.rastair_mbias_processed.pdf
    touch ${task.ext.prefix}.rastair_mbias_processed.csv
    export TRIM_OT="0"
    export TRIM_OB="0"
    """
}
