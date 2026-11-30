nextflow.enable.types = true

process PICARD_COLLECTHSMETRICS {
    tag "${id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/08/0861295baa7c01fc593a9da94e82b44a729dcaf8da92be8e565da109aa549b25/data' :
        'community.wave.seqera.io/library/picard:3.4.0--e9963040df0a9bf6' }"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { picard_collecthsmetrics_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        bam: Path,
        bai: Path,
        bait_intervals: Path,
        target_intervals: Path,
        fasta: Path?,
        fai: Path?,
        dict: Path?,
        gzi: Path?, // only required if the reference is gzipped
        picard_collecthsmetrics_args: String?,
        output_prefix: String?
    )

    stage:
    stageAs bait_intervals, 'baits/*'
    stageAs target_intervals, 'targets/*'

    output:
    record(
        id               : id,
        meta             : meta,
        picard_hsmetrics : file("*_metrics")
    )

    topic:
    record(process: "${task.process}", tool: 'picard', version: eval("picard CollectHsMetrics --version 2>&1 | sed -n 's/.*Version://p'")) >> 'versions'

    script:
    def reference = fasta ? "--REFERENCE_SEQUENCE ${fasta}" : ""

    def avail_mem = 3072
    if (!task.memory) {
        log.info '[Picard CollectHsMetrics] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.toMega() * 0.8).intValue()
    }

    def bait_interval_list = "${bait_intervals}"
    def bait_intervallist_cmd = ""
    if (bait_intervals.name =~ /.(bed|bed.gz)$/){
        bait_interval_list = "${bait_intervals}".replaceAll(/.(bed|bed.gz)$/, ".interval_list")
        bait_intervallist_cmd = "picard -Xmx${avail_mem}M BedToIntervalList --INPUT ${bait_intervals} --OUTPUT ${bait_interval_list} --SEQUENCE_DICTIONARY ${dict} --TMP_DIR ."
    }

    def target_interval_list = "${target_intervals}"
    def target_intervallist_cmd = ""
    if (target_intervals.name =~ /.(bed|bed.gz)$/){
        target_interval_list = "${target_intervals}".replaceAll(/.(bed|bed.gz)$/, ".interval_list")
        target_intervallist_cmd = "picard -Xmx${avail_mem}M BedToIntervalList --INPUT ${target_intervals} --OUTPUT ${target_interval_list} --SEQUENCE_DICTIONARY ${dict} --TMP_DIR ."
    }


    """

    $bait_intervallist_cmd
    $target_intervallist_cmd

    picard \\
        -Xmx${avail_mem}M \\
        CollectHsMetrics \\
        ${task.ext.args} \\
        $reference \\
        --BAIT_INTERVALS $bait_interval_list \\
        --TARGET_INTERVALS $target_interval_list \\
        --INPUT $bam \\
        --OUTPUT ${task.ext.prefix}.CollectHsMetrics.coverage_metrics

    """

    stub:
    """
    touch ${task.ext.prefix}.CollectHsMetrics.coverage_metrics
    """
}
