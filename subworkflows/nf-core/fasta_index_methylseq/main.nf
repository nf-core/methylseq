// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

include { UNTAR as UNTAR_BISMARK    } from '../../../modules/nf-core/untar/main'
include { UNTAR as UNTAR_BWAMETH    } from '../../../modules/nf-core/untar/main'
include { UNTAR as UNTAR_BWAMEM     } from '../../../modules/nf-core/untar/main'
include { GUNZIP                    } from '../../../modules/nf-core/gunzip/main'
include { BISMARK_GENOMEPREPARATION as BISMARK_GENOMEPREPARATION_BOWTIE } from '../../../modules/nf-core/bismark/genomepreparation/main'
include { BISMARK_GENOMEPREPARATION as BISMARK_GENOMEPREPARATION_HISAT } from '../../../modules/nf-core/bismark/genomepreparation/main'
include { BWAMETH_INDEX             } from '../../../modules/nf-core/bwameth/index/main'
include { BWA_INDEX                 } from '../../../modules/nf-core/bwa/index/main'
include { BWAMEM3_INDEX             } from '../../../modules/nf-core/bwamem3/index/main'
include { SAMTOOLS_FAIDX            } from '../../../modules/nf-core/samtools/faidx/main'

def isGzipped(file: Path) -> Boolean {
    return file.name.endsWith('.gz')
}

workflow FASTA_INDEX_METHYLSEQ {

    take:
    fasta: Path
    fasta_index: Path?
    bismark_index: Path?
    bwameth_index: Path?
    bwamem_index: Path?
    bwamem3_index: Set<Path>?   // bwa-mem3 `--meth` index: a directory, a .tar.gz archive or the files of an index prefix
    aligner: String             // bismark, bismark_hisat, bwameth, bwamem or bwamem3
    collecthsmetrics: Boolean   // whether a step needs the fasta index (picard collecthsmetrics, riker, targeted analysis)
    methurator: Boolean         // whether to run methurator
    use_mem2: Boolean           // generate mem2 index if no index provided, and bwameth is selected
    bismark_genomepreparation_args: String?
    bwamem3_index_args: String? // e.g. `--meth` for a methylation index

    main:

    val_fasta_index   = null
    val_bismark_index = null
    val_bwameth_index = null
    val_bwamem_index  = null
    val_bwamem3_index = null
    ch_built = channel.empty() // indices built here, for publishing

    // Check if fasta file is gzipped and decompress if needed
    val_fasta = isGzipped(fasta)
        ? GUNZIP(channel.value(record(id: fasta.baseName, archive: fasta))).map { r -> r.gunzip }
        : channel.value(fasta)

    val_fasta_record = val_fasta.map { f -> record(id: f.baseName, fasta: f) }

    // Aligner: bismark or bismark_hisat
    if( aligner =~ /bismark/ ){
        /*
         * Generate bismark index if not supplied
         */
        if (bismark_index) {
            val_bismark_index = isGzipped(bismark_index)
                ? UNTAR_BISMARK(channel.value(record(id: bismark_index.baseName, archive: bismark_index))).map { r -> r.untar }
                : channel.value(bismark_index)
        } else if( aligner == "bismark_hisat") {
            val_bismark_index = BISMARK_GENOMEPREPARATION_HISAT(val_fasta_record.map { r -> r + record(bismark_genomepreparation_args: bismark_genomepreparation_args) })
                .map { r -> r.bismark_index }
            ch_built = ch_built.mix(val_bismark_index)
        } else {
            val_bismark_index = BISMARK_GENOMEPREPARATION_BOWTIE(val_fasta_record.map { r -> r + record(bismark_genomepreparation_args: bismark_genomepreparation_args) })
                .map { r -> r.bismark_index }
            ch_built = ch_built.mix(val_bismark_index)
        }
    }

    // Aligner: bwameth
    else if ( aligner == 'bwameth' ){
        /*
         * Generate bwameth index if not supplied
         */
        if (bwameth_index) {
            val_bwameth_index = isGzipped(bwameth_index)
                ? UNTAR_BWAMETH(channel.value(record(id: bwameth_index.baseName, archive: bwameth_index))).map { r -> r.untar }
                : channel.value(bwameth_index)
        } else {
            val_bwameth_index = BWAMETH_INDEX(val_fasta_record.map { r -> r + record(use_mem2: use_mem2) }).map { r -> r.bwameth_index }
            ch_built = ch_built.mix(val_bwameth_index)
        }
    }

    else if ( aligner == 'bwamem' ){
        /*
         * Use the supplied BWA index, or generate one from the FASTA file
         */
        if (bwamem_index) {
            val_bwamem_index = isGzipped(bwamem_index)
                ? UNTAR_BWAMEM(channel.value(record(id: bwamem_index.baseName, archive: bwamem_index))).map { r -> r.untar }
                : channel.value(bwamem_index)
        } else {
            log.info "BWA index not provided. Generating BWA index from FASTA file."
            val_bwamem_index = BWA_INDEX(val_fasta_record).map { r -> r.bwa_index }
            ch_built = ch_built.mix(val_bwamem_index)
        }
    }

    else if ( aligner == 'bwamem3' ){
        /*
         * Use the supplied bwa-mem3 index, or generate one from the FASTA file
         */
        if (bwamem3_index) {
            def archive: Path? = bwamem3_index.size() == 1 ? bwamem3_index.toList()[0] : null
            val_bwamem3_index = archive && isGzipped(archive)
                ? UNTAR_BWAMEM(channel.value(record(id: archive.baseName, archive: archive))).map { r -> [r.untar].toSet() }
                : channel.value(bwamem3_index)
        } else {
            log.info "bwa-mem3 index not provided. Generating bwa-mem3 index from FASTA file."
            val_bwamem3_built = BWAMEM3_INDEX(val_fasta_record.map { r -> r + record(bwamem3_index_args: bwamem3_index_args) }).map { r -> r.bwamem3_index }
            val_bwamem3_index = val_bwamem3_built.map { index -> [index].toSet() }
            ch_built = ch_built.mix(val_bwamem3_built)
        }
    }

    /*
    * Generate fasta index if not supplied for bwameth workflow or picard collecthsmetrics tool or methurator tool
    */
    if (aligner in ['bwameth', 'bwamem', 'bwamem3'] || collecthsmetrics || methurator) {
        if (fasta_index) {
            val_fasta_index = channel.value(fasta_index)
        } else {
            log.info "Fasta index not provided. Generating fasta index from FASTA file."
            val_fasta_index = SAMTOOLS_FAIDX(val_fasta_record.map { r -> r + record(get_sizes: false) }).map { r -> r.fai }
            ch_built = ch_built.mix(val_fasta_index)
        }
    }

    emit:
    fasta         : Value<Path>       = val_fasta
    fasta_index   : Value<Path>?      = val_fasta_index
    bismark_index : Value<Path>?      = val_bismark_index
    bwameth_index : Value<Path>?      = val_bwameth_index
    bwamem_index  : Value<Path>?      = val_bwamem_index
    bwamem3_index : Value<Set<Path>>? = val_bwamem3_index
    built         : Channel<Path>     = ch_built // indices built from the FASTA (not the supplied ones)
}
