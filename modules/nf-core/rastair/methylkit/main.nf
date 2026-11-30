// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process RASTAIR_METHYLKIT {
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
        rastair_call: Path,
        output_prefix: String?
    )

    output:
    record(
        id                : id,
        meta              : meta,
        rastair_methylkit : file("*methylkit.txt.gz")
    )

    topic:
    record(process: "${task.process}", tool: 'rastair', version: eval("rastair --version | sed 's/rastair //'")) >> 'versions'

    script:

    """
    cat ${rastair_call} | rastair_call_to_methylkit.sh | gzip -c > ${task.ext.prefix}.rastair_methylkit.txt.gz
    """

    stub:
    """
    echo "" | gzip > ${task.ext.prefix}.rastair_methylkit.txt.gz
    """
}
