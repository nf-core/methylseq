nextflow.enable.types = true

process CAT_FASTQ {
    tag "${id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"
    ext [ prefix: { output_prefix ?: "${id}" } ]

    input:
    record(
        id: String,
        meta: Record?,
        single_end: Boolean,
        reads: List<Path>,
        output_prefix: String?
    )

    stage:
    stageAs reads, 'input*/*'

    output:
    record(
        id    : id,
        meta  : meta,
        reads : files("*.merged.fastq.gz").toSorted()
    )

    topic:
    record(process: "${task.process}", tool: 'cat', version: eval("cat --version 2>&1 | head -n 1 | sed 's/^.*coreutils) //; s/ .*\$//'")) >> 'versions'

    script:
    def readList = reads
    if (single_end) {
        if (readList.size() >= 1) {
            """
            cat ${readList.join(' ')} > ${task.ext.prefix}.merged.fastq.gz
            """
        } else {
            error("Could not find any FASTQ files to concatenate in the process input")
        }
    }
    else {
        if (readList.size() >= 2) {
            def read1 = readList.collate(2).collect { pair -> pair[0] }
            def read2 = readList.collate(2).collect { pair -> pair[1] }
            """
            cat ${read1.join(' ')} > ${task.ext.prefix}_1.merged.fastq.gz
            cat ${read2.join(' ')} > ${task.ext.prefix}_2.merged.fastq.gz
            """
        } else {
            error("Could not find any FASTQ file pairs to concatenate in the process input")
        }
    }

    stub:
    def readList = reads
    if (single_end) {
        if (readList.size() >= 1) {
            """
            echo '' | gzip > ${task.ext.prefix}.merged.fastq.gz
            """
        } else {
            error("Could not find any FASTQ files to concatenate in the process input")
        }
    }
    else {
        if (readList.size() >= 2) {
            """
            echo '' | gzip > ${task.ext.prefix}_1.merged.fastq.gz
            echo '' | gzip > ${task.ext.prefix}_2.merged.fastq.gz
            """
        } else {
            error("Could not find any FASTQ file pairs to concatenate in the process input")
        }
    }
}
