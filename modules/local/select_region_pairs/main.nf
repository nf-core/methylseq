/*
 * Keep every read pair with a primary alignment overlapping a region of interest, both mates included,
 * name-grouped for methylsieve. The region is a BED file, or with meta.contig a whole contig.
 * Also emits the number of templates kept.
 */
process SELECT_REGION_PAIRS {
    tag "${meta.id} ${meta.region}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    tuple val(meta), path(bam), path(bai), path(regions)

    output:
    tuple val(meta), path("${prefix}.bam"), env('TEMPLATES'), emit: bam
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'"), topic: versions, emit: versions_samtools

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.${meta.region}"
    def region_bed = regions ?: 'region.bed'
    def contig_bed = regions ? '' : "printf '%s\\t0\\t%s\\n' '${meta.contig}' '${meta.contig_length}' > region.bed"
    """
    ${contig_bed}
    # Names of the templates with a primary, non-duplicate alignment in the region
    samtools view --threads ${task.cpus} -F 0xD04 -M -L ${region_bed} ${bam} \\
        | cut -f 1 \\
        | LC_ALL=C sort -u -T . -S 1G \\
        > names.txt
    TEMPLATES=\$(wc -l < names.txt | tr -d ' ')
    samtools view --threads ${task.cpus} -P -L ${region_bed} -F 0xD00 -N names.txt -u ${bam} \\
        | samtools collate -T collate_tmp -o ${prefix}.bam -
    rm names.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.${meta.region}"
    """
    touch ${prefix}.bam
    TEMPLATES=0
    """
}
