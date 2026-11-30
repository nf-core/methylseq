// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

/*
 * TAPS methylation conversion subworkflow
 *
 * Uses rastair to assess C->T conversion as a readout for methylation in a genome-wide basis.
 * By default runs rastair 0.8 (mbias -> mbiasparser -> call -> methylkit). With `use_rastair2`,
 * runs rastair version 2 instead (mbias -> call), which writes a VCF (methylation, SNVs) and a CpG BED, plus
 * bcftools stats. rastair2 mbias needs paired-end reads, so single-end samples are called without trimming.
 * With `trims`, both callers use those bases to ignore and the M-bias steps are skipped.
 * Note: rastair version 2 is free for non-commercial use only (University of Oxford licence).
 */

nextflow.enable.types = true

include { RASTAIR_MBIAS             } from '../../../modules/nf-core/rastair/mbias/main'
include { RASTAIR_MBIASPARSER       } from '../../../modules/nf-core/rastair/mbiasparser/main'
include { RASTAIR_CALL              } from '../../../modules/nf-core/rastair/call/main'
include { RASTAIR_METHYLKIT         } from '../../../modules/nf-core/rastair/methylkit/main'
include { RASTAIR2_MBIAS            } from '../../../modules/nf-core/rastair2/mbias/main'
include { RASTAIR2_CALL             } from '../../../modules/nf-core/rastair2/call/main'
include { BCFTOOLS_STATS            } from '../../../modules/nf-core/bcftools/stats/main'
include { WRITE_FILE as WRITE_FILE_TRIMS } from '../../../modules/local/writefile/main'

workflow BAM_TAPS_CONVERSION {

    take:
    ch_bam_bai: Channel<AlignedSample>  // BAM and BAI from alignment
    val_fasta: Value<Path>
    val_fasta_index: Value<Path>
    use_rastair2: Boolean               // run rastair version 2 instead of rastair 0.8
    trims: List<String>                 // [ nOT, nOB ] bases to ignore, each 'r1_start,r1_end,r2_start,r2_end'; [] to use the M-bias estimate
    val_rastair_per_read_args: Value<String> // rastair2 mbias: args of `rastair per-read`
    rastair2_call_args: String?

    main:

    if (trims && !(trims.size() == 2 && trims.every { trim -> trim ==~ /\d+,\d+,\d+,\d+/ })) {
        error("bam_taps_conversion: trims must be [] or [ nOT, nOB ], each as 'r1_start,r1_end,r2_start,r2_end' (got ${trims})")
    }

    ch_inputs = ch_bam_bai.combine(fasta: val_fasta, fai: val_fasta_index)

    def ch_results: Channel<TapsResult> = channel.empty()
    if (use_rastair2) {
        if (trims) {
            ch_rastair2_mbias = channel.empty()
            val_trims_file = WRITE_FILE_TRIMS(channel.value(record(name: 'trims.cutoffs.txt', items: trims, newLine: true)))
            ch_call_cutoffs = ch_bam_bai
                .map { r -> record(id: r.id) }
                .combine(trims_file: val_trims_file)
                .map { r -> record(id: r.id, mbias_cutoffs: [r.trims_file]) }
        }
        else {
            // rastair2 mbias needs paired-end reads, so single-end samples are called without trimming
            ch_rastair2_mbias = RASTAIR2_MBIAS(ch_inputs.filter { r -> !r.single_end }.combine(rastair_per_read_args: val_rastair_per_read_args))
            // Without --region, mbias writes cutoffs for every contig with enough data: use the longest contig
            ch_call_cutoffs = ch_rastair2_mbias
                .filter { r -> r.mbias_cutoffs != null }
                .combine(fai: val_fasta_index)
                .map { r ->
                    def contigs = r.fai.readLines().collect { line -> line.tokenize('\t') }
                    def longest = r.mbias_cutoffs.max { cutoffs_file ->
                        def matches = contigs.findAll { fields -> cutoffs_file.name.endsWith(".${fields[0]}.cutoffs.txt") }
                        matches ? matches.max { fields -> fields[0].length() }[1].toLong() : 0L
                    }
                    record(id: r.id, mbias_cutoffs: [longest])
                }
        }

        ch_rastair2_call = RASTAIR2_CALL(
            ch_inputs
                .join(ch_call_cutoffs, by: 'id', remainder: true)
                .map { r -> r + record(rastair2_call_args: rastair2_call_args) }
        )

        ch_bcftools_stats = BCFTOOLS_STATS(ch_rastair2_call.map { r -> record(id: r.id, meta: r.meta, vcf: r.vcf, tbi: r.tbi) })

        ch_results = ch_rastair2_call
            .join(ch_bcftools_stats, by: 'id')
            .join(ch_rastair2_mbias.map { r -> record(id: r.id, mbias_html: r.mbias_html, mbias_cutoffs: r.mbias_cutoffs) }, by: 'id', remainder: true)
    }
    else {
        if (trims) {
            ch_rastair_mbias = channel.empty()
            ch_trims = ch_bam_bai.map { r -> record(id: r.id, trim_OT: trims[0], trim_OB: trims[1]) }
        }
        else {
            ch_rastair_mbias = RASTAIR_MBIAS(ch_inputs)
            ch_trims = RASTAIR_MBIASPARSER(ch_rastair_mbias)
        }

        ch_rastair_call = RASTAIR_CALL(ch_inputs.join(ch_trims, by: 'id'))

        ch_rastair_methylkit = RASTAIR_METHYLKIT(ch_rastair_call)

        ch_results = ch_rastair_call
            .join(ch_rastair_methylkit, by: 'id')
            .join(ch_trims, by: 'id')
            .join(ch_rastair_mbias, by: 'id', remainder: true)
    }

    emit:
    results : Channel<TapsResult> = ch_results
}

record AlignedSample {
    id: String
    meta: Record?
    single_end: Boolean
    bam: Path
    bai: Path
}

record TapsResult {
    id: String
    meta: Record?

    // rastair 0.8
    rastair_mbias: Path?
    rastair_mbias_pdf: Path?
    rastair_mbias_csv: Path?
    trim_OT: String?
    trim_OB: String?
    rastair_call: Path?
    rastair_methylkit: Path?

    // rastair version 2
    vcf: Path?
    tbi: Path?
    bed: Path?
    bed_tbi: Path?
    bcftools_stats: Path?
    mbias_html: Path?
    mbias_cutoffs: List<Path>?
}
