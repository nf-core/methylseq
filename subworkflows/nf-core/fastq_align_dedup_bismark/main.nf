// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { BISMARK_ALIGN                } from '../../../modules/nf-core/bismark/align/main'
include { BISMARK_DEDUPLICATE          } from '../../../modules/nf-core/bismark/deduplicate/main'
include { SAMTOOLS_SORT                } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX               } from '../../../modules/nf-core/samtools/index/main'
include { BISMARK_METHYLATIONEXTRACTOR } from '../../../modules/nf-core/bismark/methylationextractor/main'
include { BISMARK_COVERAGE2CYTOSINE    } from '../../../modules/nf-core/bismark/coverage2cytosine/main'
include { BISMARK_REPORT               } from '../../../modules/nf-core/bismark/report/main'
include { BISMARK_SUMMARY              } from '../../../modules/nf-core/bismark/summary/main'

workflow FASTQ_ALIGN_DEDUP_BISMARK {
    take:
    ch_reads: Channel<Sample>               // with the per-sample bismark align and methylation extractor args
    val_fasta: Value<Path>
    val_bismark_index: Value<Path>?         // null for 5-Base/TAPS with val_bwamem3_index
    val_bwamem3_index: Value<Set<Path>>?    // bwa-mem3 --meth index for 5-Base/TAPS, or null
    skip_deduplication: Boolean             // whether to deduplicate alignments
    cytosine_report: Boolean                // whether the run coverage2cytosine
    bismark_coverage2cytosine_args: String?

    main:

    /*
     * Align with bismark
     */
    if (val_bwamem3_index) {
        ch_alignment = BISMARK_ALIGN(ch_reads.combine(fasta: val_fasta, bwamem3_index: val_bwamem3_index))
        ch_index = ch_reads.map { r -> record(id: r.id, single_end: r.single_end, bismark_methylationextractor_args: r.bismark_methylationextractor_args) }
    }
    else {
        ch_alignment = BISMARK_ALIGN(ch_reads.combine(fasta: val_fasta, bismark_index: val_bismark_index))
        ch_index = ch_reads
            .map { r -> record(id: r.id, single_end: r.single_end, bismark_methylationextractor_args: r.bismark_methylationextractor_args) }
            .combine(bismark_index: val_bismark_index)
    }

    if (!skip_deduplication) {
        /*
        * Run deduplicate_bismark
        */
        ch_dedup = BISMARK_DEDUPLICATE(
            ch_alignment.join(ch_index, by: 'id').map { r -> record(id: r.id, meta: r.meta, single_end: r.single_end, bam: r.bam) }
        )
        ch_alignment_dedup = ch_alignment
            .map { r -> record(id: r.id, meta: r.meta, align_report: r.align_report, unmapped: r.unmapped) }
            .join(ch_dedup, by: 'id')
    }
    else {
        ch_alignment_dedup = ch_alignment.map { r -> r + record(dedup_report: null) }
    }

    /*
     * MODULE: Run samtools sort on aligned or deduplicated bam
     */
    ch_bam = SAMTOOLS_SORT(
        ch_alignment_dedup
            .map { r -> record(id: r.id, meta: r.meta, bam: r.bam, output_prefix: skip_deduplication ? "${r.id}.sorted" : "${r.id}.deduplicated.sorted") }
            .combine(fasta: val_fasta)
    )
        .map { r -> record(id: r.id, bam: r.bam) }

    /*
     * MODULE: Run samtools index on aligned or deduplicated bam
     */
    ch_bai = SAMTOOLS_INDEX(ch_bam)

    /*
     * Run bismark_methylation_extractor
     */
    ch_methylation = BISMARK_METHYLATIONEXTRACTOR(
        ch_alignment_dedup.map { r -> record(id: r.id, meta: r.meta, bam: r.bam) }.join(ch_index, by: 'id')
    )

    /*
     * Run bismark coverage2cytosine
     */
    if (cytosine_report) {
        ch_coverage2cytosine_inputs = ch_methylation.map { r -> record(id: r.id, meta: r.meta, methylation_coverage: r.methylation_coverage, bismark_coverage2cytosine_args: bismark_coverage2cytosine_args) }
        ch_coverage2cytosine = BISMARK_COVERAGE2CYTOSINE(
            val_bismark_index
                ? ch_coverage2cytosine_inputs.combine(fasta: val_fasta, bismark_index: val_bismark_index)
                : ch_coverage2cytosine_inputs.combine(fasta: val_fasta)
        )
    }
    else {
        ch_coverage2cytosine = channel.empty()
    }

    /*
     * Generate bismark sample reports
     */
    ch_bismark_report = BISMARK_REPORT(
        ch_alignment_dedup
            .map { r -> record(id: r.id, meta: r.meta, align_report: r.align_report, dedup_report: r.dedup_report) }
            .join(ch_methylation.map { r -> record(id: r.id, methylation_report: r.methylation_report, methylation_mbias: r.methylation_mbias) }, by: 'id')
    )

    /*
     * Collect per-sample results
     */
    ch_results = ch_alignment_dedup
        .map { r -> record(id: r.id, meta: r.meta, align_report: r.align_report, unmapped: r.unmapped, dedup_report: r.dedup_report) }
        .join(ch_alignment.map { r -> record(id: r.id, align_bam: r.bam) }, by: 'id')
        .join(ch_bam, by: 'id')
        .join(ch_bai, by: 'id')
        .join(ch_methylation, by: 'id')
        .join(ch_coverage2cytosine, by: 'id', remainder: true)
        .join(ch_bismark_report, by: 'id')

    /*
     * Generate bismark summary report
     */
    ch_bam_name = ch_alignment.map { r -> record(id: r.id, bam_name: r.bam.name) }

    val_bismark_summary = BISMARK_SUMMARY(
        ch_alignment_dedup
            .join(ch_methylation, by: 'id')
            .join(ch_bam_name, by: 'id')
            .collect()
            .map { rs ->
                record(
                    id: 'bismark_summary',
                    bam: rs.collect { r -> r.bam_name }.toSet(),
                    align_report: rs.collect { r -> r.align_report }.toSet(),
                    dedup_report: rs.collect { r -> r.dedup_report }.findAll { v -> v != null }.toSet(),
                    methylation_report: rs.collect { r -> r.methylation_report }.toSet(),
                    methylation_mbias: rs.collect { r -> r.methylation_mbias }.toSet()
                )
            }
    )
        .map { r -> r.bismark_summary }

    /*
     * Collect MultiQC inputs
     */
    ch_multiqc_files = val_bismark_summary.flatMap { files -> files }
        .mix(ch_alignment_dedup.flatMap { r -> [r.align_report, r.dedup_report] }.filter { f -> f != null })
        .mix(ch_methylation.flatMap { r -> [r.methylation_report, r.methylation_mbias] })
        .mix(ch_bismark_report.flatMap { r -> r.bismark_report })

    emit:
    results         : Channel<BismarkResult> = ch_results
    bam_aligned     : Channel<Bam>           = ch_alignment.map { r -> record(id: r.id, meta: r.meta, bam: r.bam) } // unsorted, before deduplication
    bismark_summary : Value<List<Path>>      = val_bismark_summary
    multiqc         : Channel<Path>          = ch_multiqc_files
}

record BismarkResult {
    id: String
    meta: Record?
    bam: Path
    bai: Path
    align_bam: Path
    align_report: Path
    unmapped: List<Path>?
    dedup_report: Path?
    methylation_bedgraph: Path
    methylation_calls: List<Path>
    methylation_coverage: Path
    methylation_report: Path
    methylation_mbias: Path
    coverage2cytosine_coverage: List<Path>?
    coverage2cytosine_report: List<Path>?
    coverage2cytosine_summary: Path?
    bismark_report: List<Path>
}

record Bam {
    id: String
    meta: Record?
    bam: Path
}

record Sample {
    id: String
    meta: Record?
    single_end: Boolean
    reads: List<Path>
    bismark_align_args: String?
    bismark_methylationextractor_args: String?
}
