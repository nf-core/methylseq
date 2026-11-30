// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAMEM3_MEM {
    tag "${id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/42/422b80bc94f6f4edc5ffb4278dad266325ee5c42393d1f59b6723fbd1b3c7f93/data'
        : 'community.wave.seqera.io/library/bwa-mem3_htslib_samtools_findutils:f285d7570c11554b'}"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { bwamem3_mem_args ?: '' }, args2: { samtools_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        reads: List<Path>,
        bwamem3_index: Set<Path>,
        fasta: Path?,
        sort_bam: Boolean?,
        index_format: String?,
        bwamem3_mem_args: String?,
        samtools_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id      : id,
        meta    : meta,
        aligned : file("*.{sam,bam,cram}"),
        index   : file("*.{bai,csi,crai}", optional: true)
    )

    topic:
    record(process: "${task.process}", tool: 'bwamem3', version: eval("bwa-mem3 version | sed -nE '1 s/^([0-9]+(\\.[0-9]+)+).*/\\1/p'")) >> 'versions'
    record(process: "${task.process}", tool: 'samtools', version: eval("samtools version | sed '1!d;s/.* //'")) >> 'versions'

    script:
    def samtools_command = sort_bam ? 'sort' : 'view'

    def extension_pattern = /(--output-fmt|-O)+\s+(\S+)/
    def extension_matcher = (task.ext.args2 =~ extension_pattern)
    def extension = extension_matcher.getCount() > 0 ? extension_matcher[0][2].toLowerCase() : "bam"
    def reference = fasta && extension == "cram" ? "--reference ${fasta}" : ""
    if (!fasta && extension == "cram") {
        error("Fasta reference is required for CRAM output")
    }
    // samtools picks the index format from the index file name given after `##idx##`
    def output_file = "${task.ext.prefix}.${extension}"
    def write_index = ""
    if (index_format) {
        if (!sort_bam) {
            error("index_format requires sort_bam = true: only coordinate-sorted output can be indexed")
        }
        if (!(extension == "bam" && index_format in ['bai', 'csi']) && !(extension == "cram" && index_format == 'crai')) {
            error("index_format '${index_format}' is not valid for ${extension} output: use bai or csi for BAM, crai for CRAM")
        }
        output_file = "${task.ext.prefix}.${extension}##idx##${task.ext.prefix}.${extension}.${index_format}"
        write_index = task.ext.args2.contains('--write-index') ? "" : "--write-index"
    }
    """
    # Skip the `index --meth` seed index: `mem --meth` derives it from the plain prefix.
    INDEX=`find -L ./ -name "*.amb" ! -name "*.meth.amb" | sed 's/\\.amb\$//'`

    bwa-mem3 \\
        mem \\
        ${task.ext.args} \\
        -t ${task.cpus} \\
        \$INDEX \\
        ${reads.join(" ")} \\
        | samtools ${samtools_command} ${task.ext.args2} ${write_index} -@ ${task.cpus} ${reference} -o '${output_file}' -
    """

    stub:
    def extension_pattern = /(--output-fmt|-O)+\s+(\S+)/
    def extension_matcher = (task.ext.args2 =~ extension_pattern)
    def extension = extension_matcher.getCount() > 0 ? extension_matcher[0][2].toLowerCase() : "bam"
    if (!fasta && extension == "cram") {
        error("Fasta reference is required for CRAM output")
    }

    def create_index = ""
    if (index_format) {
        create_index = "touch ${task.ext.prefix}.${extension}.${index_format}"
    }
    else if (task.ext.args2.contains('--write-index') && extension in ['bam', 'cram']) {
        create_index = "touch ${task.ext.prefix}.${extension}.${extension == 'cram' ? 'crai' : 'csi'}"
    }
    """
    touch ${task.ext.prefix}.${extension}
    ${create_index}
    """
}
