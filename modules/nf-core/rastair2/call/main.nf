nextflow.enable.types = true

process RASTAIR2_CALL {
    tag "${id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/50/50c87ecbec7ea76f99ff4ad84e16f083c0b74651bf813d9158b1004234f6feca/data'
        : 'community.wave.seqera.io/library/htslib_rastair:4ffd26b40813e268'}"

    input:
    record(
        id: String,
        meta: Record?,
        single_end: Boolean,
        bam: Path,
        bai: Path,
        mbias_cutoffs: List<Path>?,
        fasta: Path,
        fai: Path
    )

    output:
    record(
        id      : id,
        meta    : meta,
        vcf     : file("*.vcf.gz"),
        tbi     : file("*.vcf.gz.tbi"),
        bed     : file("*.bed.gz"),
        bed_tbi : file("*.bed.gz.tbi")
    )

    topic:
    record(process: "${task.process}", tool: 'rastair', version: eval("rastair --version | sed 's/^rastair //'")) >> 'versions'
    record(process: "${task.process}", tool: 'tabix', version: eval("tabix --version 2>&1 | sed -n '1s/^tabix (htslib) //p'")) >> 'versions'

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${id}"
    // Single-end reads carry no pairing flags: strand comes from the alignment direction alone.
    def unpaired = single_end ? '--unpaired' : ''
    // Bases to ignore at read ends, as suggested by rastair2/mbias: line 1 is --nOT, line 2 --nOB
    def cutoffs_files = mbias_cutoffs ?: []
    if (cutoffs_files.size() > 1) {
        error("rastair2/call takes one M-bias cutoffs file per sample, got ${cutoffs_files.size()}: restrict rastair2/mbias to one contig with --region")
    }
    // rastair2/mbias writes one line per strand with data, so a region covering one strand gives a
    // one-line file: --nOB would get no value. Call such a sample without trims rather than failing.
    def cutoffs = cutoffs_files ? "${cutoffs_files[0]}" : ''
    """
    trim=""
    if [ -n "${cutoffs}" ]; then
        if [ "\$(grep -c . "${cutoffs}")" -eq 2 ]; then
            trim="--nOT \$(sed -n 1p "${cutoffs}") --nOB \$(sed -n 2p "${cutoffs}")"
        else
            echo "WARN: ${cutoffs} does not have M-bias cutoffs for both strands (OT and OB): calling without trims" >&2
        fi
    fi

    rastair call \\
        ${args} \\
        ${unpaired} \\
        \$trim \\
        --threads ${task.cpus} \\
        --fasta-file ${fasta} \\
        --vcf ${prefix}.vcf.gz \\
        --bed ${prefix}.bed.gz \\
        ${bam}

    tabix -p vcf ${prefix}.vcf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${id}"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    echo "" | gzip > ${prefix}.bed.gz
    touch ${prefix}.bed.gz.tbi
    """
}
