// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

//
// Sort, index BAM file and run samtools stats, flagstat and idxstats
//

nextflow.enable.types = true

include { SAMTOOLS_SORT      } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX     } from '../../../modules/nf-core/samtools/index/main'
include { BAM_STATS_SAMTOOLS } from '../bam_stats_samtools/main'

workflow BAM_SORT_STATS_SAMTOOLS {
    take:
    ch_bam: Channel<Alignment>
    val_fasta: Value<Path>
    val_fasta_index: Value<Path>

    main:
    ch_sorted = SAMTOOLS_SORT(
        ch_bam
            .map { r -> r + record(output_prefix: "${r.id}.sorted") }
            .combine(fasta: val_fasta, fai: val_fasta_index)
    )
        .map { r -> record(id: r.id, meta: r.meta, bam: r.bam) }

    ch_bam_bai = ch_sorted.join(SAMTOOLS_INDEX(ch_sorted), by: 'id')

    ch_stats = BAM_STATS_SAMTOOLS(ch_bam_bai, val_fasta, val_fasta_index)

    emit:
    results : Channel<SortedAlignment> = ch_bam_bai.join(ch_stats, by: 'id')
}

record Alignment {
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
