// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { METHYLDACKEL_EXTRACT } from '../../../modules/nf-core/methyldackel/extract/main'
include { METHYLDACKEL_MBIAS   } from '../../../modules/nf-core/methyldackel/mbias/main'

workflow BAM_METHYLDACKEL {

    take:
    ch_bam: Channel<AlignedSample>
    val_fasta: Value<Path>
    val_fasta_index: Value<Path>
    methyldackel_extract_args: String?
    methyldackel_mbias_args: String?

    main:

    /*
     * Extract per-base methylation and plot methylation bias
     */
    ch_inputs = ch_bam.combine(fasta: val_fasta, fai: val_fasta_index)

    ch_extract = METHYLDACKEL_EXTRACT(ch_inputs.map { r -> r + record(methyldackel_extract_args: methyldackel_extract_args) })

    ch_mbias = METHYLDACKEL_MBIAS(ch_inputs.map { r -> r + record(methyldackel_mbias_args: methyldackel_mbias_args) })

    ch_results = ch_extract.join(ch_mbias, by: 'id')

    /*
     * Collect MultiQC inputs
     */
    ch_multiqc_files = ch_results.flatMap { r -> (r.methyldackel_bedgraph ?: []) + (r.methyldackel_methylkit ?: []) + [r.methyldackel_mbias] }

    emit:
    results : Channel<MethyldackelResult> = ch_results
    multiqc : Channel<Path>               = ch_multiqc_files
}

record MethyldackelResult {
    id: String
    meta: Record?
    methyldackel_bedgraph: List<Path>?
    methyldackel_methylkit: List<Path>?
    methyldackel_mbias: Path
}

record AlignedSample {
    id: String
    meta: Record?
    bam: Path
    bai: Path
}
