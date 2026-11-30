// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BAM_SORT_STATS_SAMTOOLS       } from '../../nf-core/bam_sort_stats_samtools/main'
include { FASTQ_ALIGN_BWA               } from '../../nf-core/fastq_align_bwa/main'
include { PICARD_ADDORREPLACEREADGROUPS } from '../../../modules/nf-core/picard/addorreplacereadgroups/main'
include { PICARD_MARKDUPLICATES         } from '../../../modules/nf-core/picard/markduplicates/main'
include { PARABRICKS_FQ2BAM             } from '../../../modules/nf-core/parabricks/fq2bam/main'
include { SAMTOOLS_INDEX                } from '../../../modules/nf-core/samtools/index/main'

workflow FASTQ_ALIGN_DEDUP_BWAMEM {
    take:
    ch_reads: Channel<Sample>
    val_fasta: Value<Path>
    val_fasta_index: Value<Path>
    val_bwamem_index: Value<Path>
    skip_deduplication: Boolean // whether to deduplicate alignments
    use_gpu: Boolean            // whether to use GPU accelerated alignment
    output_fmt: String          // output format for parabricks fq2bam (e.g., 'bam' or 'cram')
    interval_file: Set<Path>?
    known_sites: Set<Path>?
    known_sites_index: Set<Path>?
    picard_addorreplacereadgroups_args: String?
    picard_markduplicates_args: String?

    main:
    /*
    Align with parabricks GPU enabled fq2bam implementation of bwa-mem
    */
    if (use_gpu) {
        ch_fq2bam = PARABRICKS_FQ2BAM(
            ch_reads
                .map { r -> r + record(intervals: interval_file, known_sites: known_sites, known_sites_index: known_sites_index, output_fmt: output_fmt) }
                .combine(fasta: val_fasta, bwa_index: val_bwamem_index)
        )
            .map { r -> record(id: r.id, meta: r.meta, bam: r.bam) }
        ch_alignment = BAM_SORT_STATS_SAMTOOLS(ch_fq2bam, val_fasta, val_fasta_index)
        ch_align_bam = ch_fq2bam
    }
    else {
        bwa = FASTQ_ALIGN_BWA(ch_reads, val_bwamem_index, true, val_fasta, val_fasta_index)
        ch_alignment = bwa.results
        ch_align_bam = bwa.bam_orig
    }

    if (!skip_deduplication) {
        /*
         * Run Picard AddOrReplaceReadGroups to add read group (RG) to reads in bam file
         */
        ch_readgroups = PICARD_ADDORREPLACEREADGROUPS(
            ch_alignment
                .map { r -> record(id: r.id, meta: r.meta, bam: r.bam, picard_addorreplacereadgroups_args: picard_addorreplacereadgroups_args) }
                .combine(fasta: val_fasta, fai: val_fasta_index)
        )
        /*
         * Run Picard MarkDuplicates to mark duplicates
         */
        ch_markdup = PICARD_MARKDUPLICATES(
            ch_readgroups
                .map { r -> record(id: r.id, meta: r.meta, bam: r.bam, picard_markduplicates_args: picard_markduplicates_args, output_prefix: "${r.id}.markdup.sorted") }
                .combine(fasta: val_fasta, fai: val_fasta_index)
        )
            .map { r -> record(id: r.id, meta: r.meta, bam: r.bam, picard_metrics: r.picard_metrics) }
        /*
         * Run samtools index on deduplicated alignment
         */
        ch_dedup = ch_markdup.join(SAMTOOLS_INDEX(ch_markdup.map { r -> record(id: r.id, meta: r.meta, bam: r.bam) }), by: 'id')
    }
    else {
        ch_dedup = ch_alignment.map { r -> record(id: r.id, meta: r.meta, bam: r.bam, bai: r.bai, picard_metrics: null) }
    }

    ch_results = ch_alignment
        .map { r -> record(id: r.id, samtools_stats: r.samtools_stats, samtools_flagstat: r.samtools_flagstat, samtools_idxstats: r.samtools_idxstats) }
        .join(ch_align_bam.map { r -> record(id: r.id, align_bam: r.bam) }, by: 'id')
        .join(ch_dedup, by: 'id')

    /*
     * Collect MultiQC inputs
     */
    ch_multiqc_files = ch_results.flatMap { r -> [r.picard_metrics, r.samtools_flagstat, r.samtools_stats, r.samtools_idxstats] }
        .filter { f -> f != null }

    emit:
    results : Channel<BwamemResult> = ch_results
    multiqc : Channel<Path>         = ch_multiqc_files
}

record BwamemResult {
    id: String
    meta: Record?
    bam: Path
    bai: Path
    align_bam: Path
    samtools_flagstat: Path
    samtools_stats: Path
    samtools_idxstats: Path
    picard_metrics: Path?
}

record Sample {
    id: String
    meta: Record?
    single_end: Boolean
    reads: List<Path>
}
