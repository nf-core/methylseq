nextflow.enable.types = true

process PICARD_BEDTOINTERVALLIST {
    tag "${id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/08/0861295baa7c01fc593a9da94e82b44a729dcaf8da92be8e565da109aa549b25/data' :
        'community.wave.seqera.io/library/picard:3.4.0--e9963040df0a9bf6' }"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { picard_bedtointervallist_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        bed: Path,
        dict: Path,
        arguments_file: Path?,
        picard_bedtointervallist_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id           : id,
        meta         : meta,
        intervallist : file("*.intervallist")
    )

    topic:
    record(process: "${task.process}", tool: 'picard', version: eval("picard BedToIntervalList --version 2>&1 | sed -n 's/.*Version://p'")) >> 'versions'

    script:
    def args_file = arguments_file ? "--arguments_file ${arguments_file}" : ""
    def avail_mem = 3072
    if (!task.memory) {
        log.info '[Picard BedToIntervalList] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    """
    picard \\
        -Xmx${avail_mem}M \\
        BedToIntervalList \\
        --INPUT ${bed} \\
        --OUTPUT ${task.ext.prefix}.intervallist \\
        --SEQUENCE_DICTIONARY ${dict} \\
        --TMP_DIR . \\
        ${args_file} \\
        ${task.ext.args}
    """

    stub:
    def avail_mem = 3072
    if (!task.memory) {
        log.info '[Picard BedToIntervalList] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }
    def args_file = arguments_file ? "--arguments_file ${arguments_file}" : ""
    """
    echo "picard \\
        -Xmx${avail_mem}M \\
        BedToIntervalList \\
        --INPUT ${bed} \\
        --OUTPUT ${task.ext.prefix}.intervallist \\
        --SEQUENCE_DICTIONARY ${dict} \\
        --TMP_DIR . \\
        ${args_file} \\
        ${task.ext.args}"

    touch ${task.ext.prefix}.intervallist
    """
}
