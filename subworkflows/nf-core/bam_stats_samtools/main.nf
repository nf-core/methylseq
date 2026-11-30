// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

//
// Run SAMtools stats, flagstat and idxstats
//

nextflow.enable.types = true

include { SAMTOOLS_STATS    } from '../../../modules/nf-core/samtools/stats/main'
include { SAMTOOLS_IDXSTATS } from '../../../modules/nf-core/samtools/idxstats/main'
include { SAMTOOLS_FLAGSTAT } from '../../../modules/nf-core/samtools/flagstat/main'

workflow BAM_STATS_SAMTOOLS {
    take:
    ch_bam_bai: Channel<AlignedSample>
    val_fasta: Value<Path>
    val_fasta_index: Value<Path>

    main:
    ch_stats = SAMTOOLS_STATS(ch_bam_bai.combine(fasta: val_fasta, fai: val_fasta_index))

    ch_flagstat = SAMTOOLS_FLAGSTAT(ch_bam_bai)

    ch_idxstats = SAMTOOLS_IDXSTATS(ch_bam_bai)

    ch_results = ch_stats
        .join(ch_flagstat, by: 'id')
        .join(ch_idxstats, by: 'id')

    emit:
    results : Channel<SamtoolsStats> = ch_results
}

record AlignedSample {
    id: String
    meta: Record?
    bam: Path
    bai: Path
}

record SamtoolsStats {
    id: String
    meta: Record?
    samtools_stats: Path
    samtools_flagstat: Path
    samtools_idxstats: Path
}
