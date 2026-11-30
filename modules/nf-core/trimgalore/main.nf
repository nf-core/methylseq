// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process TRIMGALORE {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f661248fb4305d2f4481faed98af6fff222a2ee73b23fe8518244d82aaf151e6/data'
        : 'community.wave.seqera.io/library/trim-galore:2.6.0--da99b872b7cff766'}"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { trimgalore_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        single_end: Boolean,
        reads: List<Path>,
        trimgalore_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id            : id,
        meta          : meta,
        trim_reads    : files("*{3prime,5prime,trimmed,val}{,_1,_2}.fq.gz").toSorted(),
        trim_log      : files("*report.txt", optional: true).toSorted(),
        trim_json     : files("*report.json", optional: true).toSorted(),
        trim_unpaired : files("*unpaired{,_1,_2}.fq.gz", optional: true).toSorted(),
        trim_html     : files("*.html", optional: true).toSorted(),
        trim_zip      : files("*.zip", optional: true).toSorted()
    )

    topic:
    record(process: "${task.process}", tool: 'trimgalore', version: eval('trim_galore --version | grep -Eo "[0-9]+(\\.[0-9]+)+"')) >> 'versions'

    script:
    // Calculate number of --cores for TrimGalore based on value of task.cpus
    // See: https://github.com/FelixKrueger/TrimGalore/blob/master/CHANGELOG.md#version-060-release-on-1-mar-2019
    // See: https://github.com/nf-core/atacseq/pull/65
    def cores = 1
    if (task.cpus) {
        cores = (task.cpus as int) - 4
        if (single_end) {
            cores = (task.cpus as int) - 3
        }
        if (cores < 1) {
            cores = 1
        }
        if (cores > 8) {
            cores = 8
        }
    }

    // Added soft-links to original fastqs for consistent naming in MultiQC
    if (single_end) {
        def args_se = task.ext.args.replaceAll(/(?i)--\S*_r2\s+\S+/, '').trim()
        """
        [ ! -f  ${task.ext.prefix}.fastq.gz ] && ln -s ${reads[0]} ${task.ext.prefix}.fastq.gz
        trim_galore \\
            ${args_se} \\
            --cores ${cores} \\
            --gzip \\
            ${task.ext.prefix}.fastq.gz
        """
    }
    else {
        """
        [ ! -f  ${task.ext.prefix}_1.fastq.gz ] && ln -s ${reads[0]} ${task.ext.prefix}_1.fastq.gz
        [ ! -f  ${task.ext.prefix}_2.fastq.gz ] && ln -s ${reads[1]} ${task.ext.prefix}_2.fastq.gz
        trim_galore \\
            ${task.ext.args} \\
            --cores ${cores} \\
            --paired \\
            --gzip \\
            ${task.ext.prefix}_1.fastq.gz \\
            ${task.ext.prefix}_2.fastq.gz
        """
    }

    stub:
    if (single_end) {
        output_command = "echo '' | gzip > ${task.ext.prefix}_trimmed.fq.gz ;"
        output_command += "touch ${task.ext.prefix}.fastq.gz_trimming_report.txt ;"
        output_command += "touch ${task.ext.prefix}.fastq.gz_trimming_report.json"
    }
    else {
        output_command = "echo '' | gzip > ${task.ext.prefix}_1_trimmed.fq.gz ;"
        output_command += "touch ${task.ext.prefix}_1.fastq.gz_trimming_report.txt ;"
        output_command += "touch ${task.ext.prefix}_1.fastq.gz_trimming_report.json ;"
        output_command += "echo '' | gzip > ${task.ext.prefix}_2_trimmed.fq.gz ;"
        output_command += "touch ${task.ext.prefix}_2.fastq.gz_trimming_report.txt ;"
        output_command += "touch ${task.ext.prefix}_2.fastq.gz_trimming_report.json"
    }
    """
    ${output_command}
    """
}
