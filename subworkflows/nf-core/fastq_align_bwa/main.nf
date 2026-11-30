// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

//
// Alignment with BWA
//

nextflow.enable.types = true

include { BWA_MEM                 } from '../../../modules/nf-core/bwa/mem/main'
include { BAM_SORT_STATS_SAMTOOLS } from '../bam_sort_stats_samtools/main'

workflow FASTQ_ALIGN_BWA {
    take:
    ch_reads: Channel<Sample>
    val_index: Value<Path>
    sort_bam: Boolean
    val_fasta: Value<Path>
    val_fasta_index: Value<Path>

    main:
    //
    // Map reads with BWA
    //
    ch_bam = BWA_MEM(
        ch_reads
            .map { r -> record(id: r.id, meta: r.meta, reads: r.reads, sort_bam: sort_bam) }
            .combine(bwa_index: val_index, fasta: val_fasta)
    )
        .map { r -> record(id: r.id, meta: r.meta, bam: r.bam) }

    //
    // Sort, index BAM file and run samtools stats, flagstat and idxstats
    //
    ch_results = BAM_SORT_STATS_SAMTOOLS(ch_bam, val_fasta, val_fasta_index)

    emit:
    bam_orig : Channel<Bam>             = ch_bam
    results  : Channel<SortedAlignment> = ch_results
}

record Sample {
    id: String
    meta: Record?
    single_end: Boolean
    reads: List<Path>
}

record Bam {
    id: String
    meta: Record?
    bam: Path
}

record SortedAlignment {
    id: String
    meta: Record?
    bam: Path
    bai: Path
    samtools_stats: Path
    samtools_flagstat: Path
    samtools_idxstats: Path
}
