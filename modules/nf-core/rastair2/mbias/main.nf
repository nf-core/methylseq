nextflow.enable.types = true

process RASTAIR2_MBIAS {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/50/50c87ecbec7ea76f99ff4ad84e16f083c0b74651bf813d9158b1004234f6feca/data'
        : 'community.wave.seqera.io/library/htslib_rastair:4ffd26b40813e268'}"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { rastair_per_read_args ?: '' }, args2: { rastair_mbias_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        single_end: Boolean,
        bam: Path,
        bai: Path,
        fasta: Path,
        fai: Path,
        rastair_per_read_args: String?,
        rastair_mbias_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id            : id,
        meta          : meta,
        mbias_html    : file("*.mbias.html"),
        mbias_cutoffs : files("*.cutoffs.txt", optional: true).toSorted()
    )

    topic:
    record(process: "${task.process}", tool: 'rastair', version: eval("rastair --version | sed 's/^rastair //'")) >> 'versions'

    script:
    // The report tells read 1 from read 2 and OT from OB with read-pair flags, so it needs paired-end reads.
    if (single_end) {
        error("rastair2 mbias needs paired-end reads: it assigns strands and read ends from read-pair flags")
    }
    // `rastair mbias --bam` resolves symlinks and misses the staged .bai/.fai, so per-read runs here
    """
    rastair per-read \\
        ${task.ext.args} \\
        --threads ${task.cpus} \\
        --fasta-file ${fasta} \\
        --bed ${task.ext.prefix}.per_read.bed.gz \\
        ${bam}

    # The report fails on an empty table, so reads without CpGs mean no estimate rather than an error
    reads_with_cpgs=\$(gzip -dc ${task.ext.prefix}.per_read.bed.gz | awk -F '\\t' '!/^#/ && \$10 > 0 { n++ } END { print n + 0 }')
    if [ "\$reads_with_cpgs" -gt 0 ]; then
        # rastair looks for its R scripts next to the binary, but conda installs them under share/
        rastair mbias \\
            ${task.ext.args2} \\
            --r-script-dir \$(dirname \$(which rastair))/../share/rastair/scripts \\
            --no-vbias \\
            --no-gc \\
            --threads ${task.cpus} \\
            --bed ${task.ext.prefix}.per_read.bed.gz \\
            --output-prefix .
        mv qc_report.html ${task.ext.prefix}.mbias.html
    else
        echo "<html><body><p>${task.ext.prefix}: no reads with CpGs in range, so no M-bias estimate.</p></body></html>" > ${task.ext.prefix}.mbias.html
    fi

    rm ${task.ext.prefix}.per_read.bed.gz ${task.ext.prefix}.per_read.bed.gz.tbi
    for cutoffs in *_cutoffs.txt; do
        [ -e "\$cutoffs" ] || continue
        mv "\$cutoffs" "${task.ext.prefix}.\${cutoffs%_cutoffs.txt}.cutoffs.txt"
    done
    """

    stub:
    """
    touch ${task.ext.prefix}.mbias.html
    touch ${task.ext.prefix}.chr1.cutoffs.txt
    """
}
