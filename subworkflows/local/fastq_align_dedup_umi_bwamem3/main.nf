//
// UMI libraries with bwa-mem3: fgumi runall extracts the UMIs, aligns, restores the UMI tags and sorts by template
// coordinate in one process; fgumi dedup then marks duplicates per UMI family and strand
//

nextflow.enable.types = true

include { SAMTOOLS_DICT      } from '../../../modules/nf-core/samtools/dict/main'
include { FGUMI_RUNALL       } from '../../../modules/nf-core/fgumi/runall/main'
include { FGUMI_DEDUP        } from '../../../modules/nf-core/fgumi/dedup/main'
include { FGUMI_SORT         } from '../../../modules/nf-core/fgumi/sort/main'
include { BAM_STATS_SAMTOOLS } from '../../nf-core/bam_stats_samtools/main'

workflow FASTQ_ALIGN_DEDUP_UMI_BWAMEM3 {
    take:
    ch_reads: Channel<Sample>   // with the per-sample fgumi runall args
    val_fasta: Value<Path>
    val_fasta_index: Value<Path>
    val_bwamem3_index: Value<Set<Path>>
    skip_deduplication: Boolean // whether to skip marking duplicates
    fgumi_dedup_args: String?
    fgumi_sort_args: String?

    main:
    val_dict = SAMTOOLS_DICT(val_fasta.map { fasta -> record(id: fasta.baseName, fasta: fasta) }).map { r -> r.dict }

    ch_runall = FGUMI_RUNALL(
        ch_reads
            .map { r ->
                record(
                    id: r.id,
                    meta: r.meta,
                    reads: r.reads,
                    library: r.id,
                    start_from: 'extract',
                    stop_after: 'sort',
                    fgumi_runall_args: r.fgumi_runall_args,
                    output_prefix: "${r.id}.template"
                )
            }
            .combine(fasta: val_fasta, fai: val_fasta_index, dict: val_dict, bwamem3_index: val_bwamem3_index)
    )

    if (!skip_deduplication) {
        ch_alignment = FGUMI_DEDUP(ch_runall.map { r -> r + record(fgumi_dedup_args: fgumi_dedup_args, output_prefix: "${r.id}.umi_dedup") })
    }
    else {
        ch_alignment = ch_runall.map { r -> r + record(fgumi_metrics: null, fgumi_family_size_histogram: null) }
    }

    // Coordinate-sort and index
    ch_sorted = FGUMI_SORT(
        ch_alignment.map { r ->
            record(
                id: r.id,
                meta: r.meta,
                bam: r.bam,
                fgumi_sort_args: fgumi_sort_args,
                output_prefix: skip_deduplication ? "${r.id}.sorted" : "${r.id}.markdup.sorted"
            )
        }
    )

    ch_stats = BAM_STATS_SAMTOOLS(ch_sorted, val_fasta, val_fasta_index)

    ch_results = ch_sorted
        .join(ch_alignment.map { r -> record(id: r.id, fgumi_metrics: r.fgumi_metrics, fgumi_family_size_histogram: r.fgumi_family_size_histogram) }, by: 'id')
        .join(ch_stats, by: 'id')

    ch_multiqc_files = ch_stats.flatMap { r -> [r.samtools_stats, r.samtools_flagstat, r.samtools_idxstats] }

    emit:
    results : Channel<UmiResult> = ch_results
    multiqc : Channel<Path>      = ch_multiqc_files
}

record UmiResult {
    id: String
    meta: Record?
    bam: Path
    bai: Path
    fgumi_metrics: Path?
    fgumi_family_size_histogram: Path?
    samtools_flagstat: Path
    samtools_stats: Path
    samtools_idxstats: Path
}

record Sample {
    id: String
    meta: Record?
    single_end: Boolean
    reads: List<Path>
    fgumi_runall_args: String?
}
