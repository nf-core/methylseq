// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

//
// Align reads with bwa-mem3 (plain, bisulfite/EM-seq `--meth` or TAPS `--meth=taps`, set via the per-sample bwamem3_mem_args),
// coordinate-sort and index, optionally mark duplicates, and collect samtools stats
//

nextflow.enable.types = true

include { BWAMEM3_MEM           } from '../../../modules/nf-core/bwamem3/mem/main'
include { PICARD_MARKDUPLICATES } from '../../../modules/nf-core/picard/markduplicates/main'
include { SAMTOOLS_INDEX        } from '../../../modules/nf-core/samtools/index/main'
include { BAM_STATS_SAMTOOLS    } from '../../nf-core/bam_stats_samtools/main'

workflow FASTQ_ALIGN_DEDUP_BWAMEM3 {
    take:
    ch_reads: Channel<Sample>
    val_fasta: Value<Path>
    val_fasta_index: Value<Path>
    val_bwamem3_index: Value<Set<Path>>
    skip_deduplication: Boolean // whether to skip marking duplicates
    picard_markduplicates_args: String?

    main:
    // Align, coordinate-sort and write a BAI in one step
    ch_aligned = BWAMEM3_MEM(
        ch_reads
            .map { r -> record(id: r.id, meta: r.meta, reads: r.reads, sort_bam: true, index_format: 'bai', bwamem3_mem_args: r.bwamem3_mem_args, output_prefix: "${r.id}.sorted") }
            .combine(bwamem3_index: val_bwamem3_index, fasta: val_fasta)
    )
        .map { r -> record(id: r.id, meta: r.meta, bam: r.aligned, bai: r.index) }

    if (!skip_deduplication) {
        ch_markdup = PICARD_MARKDUPLICATES(
            ch_aligned
                .map { r -> record(id: r.id, meta: r.meta, bam: r.bam, picard_markduplicates_args: picard_markduplicates_args, output_prefix: "${r.id}.markdup.sorted") }
                .combine(fasta: val_fasta, fai: val_fasta_index)
        )
            .map { r -> record(id: r.id, meta: r.meta, bam: r.bam, picard_metrics: r.picard_metrics) }
        ch_alignment = ch_markdup.join(SAMTOOLS_INDEX(ch_markdup.map { r -> record(id: r.id, meta: r.meta, bam: r.bam) }), by: 'id')
    }
    else {
        ch_alignment = ch_aligned.map { r -> r + record(picard_metrics: null) }
    }

    // samtools stats, flagstat and idxstats on the final BAM
    ch_stats = BAM_STATS_SAMTOOLS(
        ch_alignment.map { r -> record(id: r.id, meta: r.meta, bam: r.bam, bai: r.bai) },
        val_fasta,
        val_fasta_index,
    )

    ch_results = ch_alignment
        .join(ch_stats, by: 'id')
        .join(ch_aligned.map { r -> record(id: r.id, sorted_bam: r.bam, sorted_bai: r.bai) }, by: 'id')

    ch_multiqc_files = ch_results.flatMap { r -> [r.picard_metrics, r.samtools_stats, r.samtools_flagstat, r.samtools_idxstats] }
        .filter { f -> f != null }

    emit:
    results : Channel<Bwamem3Result> = ch_results
    multiqc : Channel<Path>          = ch_multiqc_files
}

record Bwamem3Result {
    id: String
    meta: Record?
    bam: Path
    bai: Path
    samtools_flagstat: Path
    samtools_stats: Path
    samtools_idxstats: Path
    picard_metrics: Path?
    sorted_bam: Path
    sorted_bai: Path?
}

record Sample {
    id: String
    meta: Record?
    single_end: Boolean
    reads: List<Path>
    bwamem3_mem_args: String?
}
