/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { paramsSummaryMap              } from 'plugin/nf-schema'
include { FASTQC                        } from '../../modules/nf-core/fastqc/main'
include { TRIMGALORE                    } from '../../modules/nf-core/trimgalore/main'
include { QUALIMAP_BAMQC                } from '../../modules/nf-core/qualimap/bamqc/main'
include { RIKER_MULTI                   } from '../../modules/nf-core/riker/multi/main'
include { SAMTOOLS_COLLATE              } from '../../modules/nf-core/samtools/collate/main'
include { METHYLSIEVE                   } from '../../modules/nf-core/methylsieve/main'
include { METHYLSIEVE as METHYLSIEVE_REGIONS } from '../../modules/nf-core/methylsieve/main'
include { PRESEQ_LCEXTRAP               } from '../../modules/nf-core/preseq/lcextrap/main'
include { MULTIQC                       } from '../../modules/nf-core/multiqc/main'
include { CAT_FASTQ                     } from '../../modules/nf-core/cat/fastq/main'
include { FASTQ_ALIGN_DEDUP_BISMARK     } from '../../subworkflows/nf-core/fastq_align_dedup_bismark/main'
include { FASTQ_ALIGN_DEDUP_BWAMETH     } from '../../subworkflows/nf-core/fastq_align_dedup_bwameth/main'
include { FASTQ_ALIGN_DEDUP_BWAMEM      } from '../../subworkflows/nf-core/fastq_align_dedup_bwamem/main'
include { FASTQ_ALIGN_DEDUP_BWAMEM3     } from '../../subworkflows/nf-core/fastq_align_dedup_bwamem3/main'
include { PICARD_MARKDUPLICATES         } from '../../modules/nf-core/picard/markduplicates/main'
include { PICARD_ADDORREPLACEREADGROUPS } from '../../modules/nf-core/picard/addorreplacereadgroups/main'
include { SAMTOOLS_INDEX                } from '../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_PRESEQ } from '../../modules/nf-core/samtools/sort/main'
include { paramsSummaryMultiqc          } from '../../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML        } from '../../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText        } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { validateInputSamplesheet      } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { isTaps                        } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { bismarkBwamem3                } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { targetPanels                  } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { targetPanelsMultiqcConfig     } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { checkUmiInput                 } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { checkControlContigs           } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { fgumiDedupRow                 } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { fgumiDedupMqcHeader           } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { dedupTool                     } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { dupblasterRow                 } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { dupblasterMqcHeader           } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { BAM_TAPS_CONVERSION           } from '../../subworkflows/nf-core/bam_taps_conversion'
include { RASTAIR2_SUMMARY              } from '../../modules/local/rastair2_summary/main'
include { METHYLATION_SUMMARY           } from '../../modules/local/methylation_summary/main'
include { METHYLATION_SUMMARY as METHYLATION_SUMMARY_TARGETS } from '../../modules/local/methylation_summary/main'
include { BAM_METHYLDACKEL              } from '../../subworkflows/nf-core/bam_methyldackel/main'
include { TARGETED_SEQUENCING           } from '../../subworkflows/local/targeted_sequencing'
include { MERGE_TARGETS                 } from '../../modules/local/merge_targets/main'
include { SELECT_REGION_PAIRS           } from '../../modules/local/select_region_pairs/main'
include { METHYLSIEVE_SUMMARY           } from '../../modules/local/methylsieve_summary/main'
include { FASTQ_ALIGN_DEDUP_UMI_BWAMEM3 } from '../../subworkflows/local/fastq_align_dedup_umi_bwamem3'
include { FASTQ_EXTRACT_UMI_FGUMI       } from '../../subworkflows/local/fastq_extract_umi_fgumi'
include { BAM_DEDUP_UMI_FGUMI           } from '../../subworkflows/local/bam_dedup_umi_fgumi'
include { BWAMETH_ALIGN                 } from '../../modules/nf-core/bwameth/align/main'
include { BWA_MEM                       } from '../../modules/nf-core/bwa/mem/main'
include { METHURATOR_GTESTIMATOR        } from '../../modules/nf-core/methurator/gtestimator/main'
include { METHURATOR_PLOT               } from '../../modules/nf-core/methurator/plot/main'
include { FASTQ_CONTROLS_BISMARK        } from '../../subworkflows/local/fastq_controls_bismark'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow METHYLSEQ {
    take:
    samplesheet // channel: [ path(samplesheet.csv) ]
    ch_versions // channel: [ path(versions.yml)    ]
    ch_fasta // channel: [ path(fasta)           ]
    ch_fasta_index // channel: [ path(fasta index)     ]
    ch_or_val_fasta_dict // channel: [ val(meta), path(dict) ], or [] to build it
    ch_bismark_index // channel: [ path(bismark index)   ]
    ch_bwameth_index // channel: [ path(bwameth index)   ]
    ch_bwamem_index // channel: [ path(bwamem_index)    ]

    main:
    ch_fastq = channel.empty()
    ch_fastqc_html = channel.empty()
    ch_fastqc_zip = channel.empty()
    ch_reads = channel.empty()
    ch_bam = channel.empty()
    ch_bai = channel.empty()
    // No GZI: the FASTA reaching CollectHsMetrics is uncompressed. An empty channel here would make the targeted subworkflow's .combine() emit nothing
    ch_gzi = channel.value([[:], []])
    ch_bedgraph = channel.empty()
    ch_coverage = channel.empty()
    ch_aligner_mqc = channel.empty()
    ch_fgumi_dedup_metrics = channel.empty()
    ch_dupblaster_metrics = channel.empty()
    ch_rastair_mbias = channel.empty()
    ch_rastair_call = channel.empty()
    ch_rastair2_vcf = channel.empty()
    ch_rastair2_bed = channel.empty()
    ch_rastair2_mqc = channel.empty()
    ch_methylation_summary_mqc = channel.empty()
    ch_methylsieve_mqc = channel.empty()
    ch_control_calls = channel.empty()
    // --control_fasta: spike-in controls aligned on their own, on the bisulfite Bismark routes only
    def control_fasta = params.control_fasta && params.aligner =~ /bismark/ && !params.nomeseq && !bismarkBwamem3()
    ch_methylkit = channel.empty()
    ch_mbias = channel.empty()
    ch_qualimap = channel.empty()
    ch_riker = channel.empty()
    ch_preseq = channel.empty()
    ch_multiqc_files = channel.empty()
    // One [ meta, bed ] per --target_regions_file BED; the panel goes into file names only when there are several
    def target_panels = params.run_targeted_sequencing ? targetPanels() : []
    ch_target_regions = channel.fromList(
        target_panels.collect { panel -> [[panel: panel.name, multi_panel: target_panels.size() > 1], file(panel.bed, checkIfExists: true)] }
    )

    //
    // Check the --control_contigs names against the FASTA index; routes without one only get a warning
    //
    if (params.control_contigs) {
        ch_fasta_index
            .map { _meta, fai -> checkControlContigs(fai) }
            .ifEmpty {
                log.warn("--control_contigs can't be checked against the reference without a FASTA index (--aligner ${params.aligner} builds none by default). A name that is not in the FASTA is only reported in the summary task log, and that control is missing from the report.")
                false
            }
            .subscribe { _checked -> }
    }

    //
    // Branch channels from input samplesheet channel
    //
    ch_samplesheet = samplesheet.branch { meta, fastqs ->
        single: fastqs.size() == 1
        return [meta, fastqs.flatten()]
        multiple: fastqs.size() > 1
        return [meta, fastqs.flatten()]
    }

    //
    // MODULE: Concatenate FastQ files from same sample if required
    //
    CAT_FASTQ(
        ch_samplesheet.multiple
    )
    ch_fastq = CAT_FASTQ.out.reads.mix(ch_samplesheet.single)

    if (params.with_umi && params.umi_read_structure) {
        ch_fastq = ch_fastq.map { meta, reads ->
            checkUmiInput(meta, reads)
            [meta, reads]
        }
    }
    ch_versions = ch_versions.mix(CAT_FASTQ.out.versions)

    //
    // MODULE: Run FastQC (with trimming, Trim Galore writes the raw and trimmed reports)
    //
    if (!params.skip_fastqc && params.skip_trimming) {
        FASTQC(
            ch_fastq
        )
        ch_fastqc_html = FASTQC.out.html
        ch_fastqc_zip = FASTQC.out.zip
    }
    else {
        ch_fastqc_html = channel.empty()
        ch_fastqc_zip = channel.empty()
    }

    //
    // SUBWORKFLOW: Move UMIs from the reads (or read names) into an unmapped BAM, before trimming can clip them.
    // bwa-mem3 does this itself, after trimming (fgumi runall)
    //
    // bwa-meth and bwa-mem get fgumi dedup after alignment, also for RRBS; Bismark deduplicates on the UMI itself
    def umi_dedup_fgumi = params.with_umi && !params.skip_deduplication && params.aligner in ['bwameth', 'bwamem']
    ch_umi_ubam = channel.empty()
    if (params.with_umi && params.aligner != 'bwamem3') {
        FASTQ_EXTRACT_UMI_FGUMI(ch_fastq)
        ch_fastq = FASTQ_EXTRACT_UMI_FGUMI.out.reads
        ch_umi_ubam = FASTQ_EXTRACT_UMI_FGUMI.out.ubam
    }

    //
    // MODULE: Run TrimGalore!
    //
    if (!params.skip_trimming) {
        TRIMGALORE(
            ch_fastq
        )
        ch_reads = TRIMGALORE.out.reads
    }
    else {
        ch_reads = ch_fastq
    }

    //
    // SUBWORKFLOW: Align reads, deduplicate and extract methylation with Bismark
    //

    // Aligner: bismark or bismark_hisat
    if (params.aligner =~ /bismark/) {
        //
        // Run Bismark alignment + downstream processing
        //
        // Bismark's 5-Base/TAPS mode takes the bwa-mem3 index (in the bwamem slot) and no Bismark index
        ch_bismark_inputs = ch_reads
            .combine(ch_fasta)
            .combine(bismarkBwamem3() ? ch_bwamem_index : ch_bismark_index)
            .multiMap { meta, reads, meta_fasta, fasta, meta_index, index ->
                reads: [meta, reads]
                fasta_fai: [meta_fasta, fasta, []]
                bismark_index: bismarkBwamem3() ? [[:], []] : [meta_index, index]
                bwamem3_index: bismarkBwamem3() ? [meta_index, index] : [[:], []]
            }

        FASTQ_ALIGN_DEDUP_BISMARK(
            ch_bismark_inputs.reads,
            ch_bismark_inputs.fasta_fai,
            ch_bismark_inputs.bismark_index,
            ch_bismark_inputs.bwamem3_index,
            params.skip_deduplication || (params.rrbs && !params.with_umi),
            params.cytosine_report || params.nomeseq,
        )
        ch_bam = FASTQ_ALIGN_DEDUP_BISMARK.out.bam
        ch_bai = FASTQ_ALIGN_DEDUP_BISMARK.out.index
        ch_bedgraph = FASTQ_ALIGN_DEDUP_BISMARK.out.methylation_bedgraph
        ch_coverage = FASTQ_ALIGN_DEDUP_BISMARK.out.methylation_coverage
        ch_aligner_mqc = FASTQ_ALIGN_DEDUP_BISMARK.out.multiqc
        // One row per sample: the alignment mode its Bismark report records. Reports are named after the R1 file.
        if (!bismarkBwamem3()) {
            def report_suffix = /_bismark_(bt2|hisat2)_(SE|PE)_report\.txt$/
            ch_report_modes = FASTQ_ALIGN_DEDUP_BISMARK.out.multiqc
                .flatten()
                .filter { report -> report.name =~ report_suffix }
                .map { report -> [report.name.replaceFirst(report_suffix, ''), report.text.contains('Combined-index mode') ? 'combined index' : 'per strand'] }
            ch_aligner_mqc = ch_aligner_mqc.mix(
                ch_bismark_inputs.reads
                    .map { meta, reads -> [[reads].flatten()[0].name.replaceFirst(/\.(fq|fastq)(\.gz)?$/, ''), meta.id] }
                    .join(ch_report_modes)
                    .map { _stem, id, mode -> "${id}\t${mode}" }
                    .collectFile(
                        name: 'bismark_alignment_mode_mqc.tsv',
                        newLine: true,
                        sort: true,
                        seed: "# id: 'bismark_alignment_mode'\n# section_name: 'Bismark alignment mode'\n# description: 'Whether Bismark aligned each sample against the combined CT+GA index or per strand (--combined_index).'\n# plot_type: 'table'\nSample\tAlignment mode",
                    )
            )
        }

        //
        // SUBWORKFLOW: Align the first reads to the spike-in controls of --control_fasta, for the methylation summary
        //
        if (control_fasta) {
            FASTQ_CONTROLS_BISMARK(
                ch_reads,
                channel.of([[id: 'controls'], file(params.control_fasta, checkIfExists: true)]),
                bismarkBwamem3(),
            )
            ch_control_calls = FASTQ_CONTROLS_BISMARK.out.cx_report
                .join(FASTQ_CONTROLS_BISMARK.out.align_report)
                .map { meta, cx_report, align_report -> [meta.id, [cx_report, align_report]] }
        }
    }
    else if (params.aligner == 'bwameth') {

        ch_bwameth_inputs = ch_reads
            .combine(ch_fasta)
            .combine(ch_fasta_index)
            .combine(ch_bwameth_index)
            .multiMap { meta, reads, meta_fasta, fasta, _meta_fasta_index, fasta_index, meta_bwameth, bwameth_index ->
                reads: [meta, reads]
                fasta_fai: [meta_fasta, fasta, fasta_index]
                bwameth_index: [meta_bwameth, bwameth_index]
            }

        // fgumi zipper takes the unsorted alignments, in input read order
        if (umi_dedup_fgumi) {
            BWAMETH_ALIGN(
                ch_bwameth_inputs.reads,
                ch_bwameth_inputs.fasta_fai.map { meta, fasta, _fai -> [meta, fasta] },
                ch_bwameth_inputs.bwameth_index,
            )
            ch_bam = BWAMETH_ALIGN.out.bam
        }
        else {
            FASTQ_ALIGN_DEDUP_BWAMETH(
                ch_bwameth_inputs.reads,
                ch_bwameth_inputs.fasta_fai,
                ch_bwameth_inputs.bwameth_index,
                params.skip_deduplication || params.rrbs,
                workflow.profile.tokenize(',').intersect(['gpu']).size() >= 1,
            )
            ch_bam = FASTQ_ALIGN_DEDUP_BWAMETH.out.bam
            ch_bai = FASTQ_ALIGN_DEDUP_BWAMETH.out.bai
            ch_aligner_mqc = FASTQ_ALIGN_DEDUP_BWAMETH.out.multiqc
        }
    }
    else if (params.aligner == 'bwamem') {

        ch_bwamem_inputs = ch_reads
            .combine(ch_fasta)
            .combine(ch_fasta_index)
            .combine(ch_bwamem_index)
            .multiMap { meta, reads, meta_fasta, fasta, _meta_fasta_index, fasta_index, meta_bwamem, bwamem_index ->
                reads: [meta, reads]
                fasta_fai: [meta_fasta, fasta, fasta_index]
                bwamem_index: [meta_bwamem, bwamem_index]
            }

        if (umi_dedup_fgumi) {
            BWA_MEM(
                ch_bwamem_inputs.reads,
                ch_bwamem_inputs.bwamem_index,
                ch_bwamem_inputs.fasta_fai.map { meta, fasta, _fai -> [meta, fasta] },
                false,
            )
            ch_bam = BWA_MEM.out.bam
        }
        else {
            FASTQ_ALIGN_DEDUP_BWAMEM(
                ch_bwamem_inputs.reads,
                ch_bwamem_inputs.fasta_fai,
                ch_bwamem_inputs.bwamem_index,
                params.skip_deduplication || params.rrbs,
                workflow.profile.tokenize(',').intersect(['gpu']).size() >= 1,
                'bam',
                [[:], []],
                [[:], [], []],
            )

            ch_bam = FASTQ_ALIGN_DEDUP_BWAMEM.out.bam
            ch_bai = FASTQ_ALIGN_DEDUP_BWAMEM.out.index
            ch_aligner_mqc = FASTQ_ALIGN_DEDUP_BWAMEM.out.multiqc
        }
    }
    else if (params.aligner == 'bwamem3') {

        ch_bwamem3_inputs = ch_reads
            .combine(ch_fasta)
            .combine(ch_fasta_index)
            .combine(ch_bwamem_index)
            .multiMap { meta, reads, meta_fasta, fasta, _meta_fasta_index, fasta_index, meta_bwamem3, bwamem3_index ->
                reads: [meta, reads]
                fasta_fai: [meta_fasta, fasta, fasta_index]
                bwamem3_index: [meta_bwamem3, bwamem3_index]
            }

        if (params.with_umi) {
            // fgumi runall extracts the UMIs and aligns in one step; fgumi dedup replaces Picard MarkDuplicates.
            // --rrbs does not skip it: with UMIs, reads sharing a restriction site are no longer all duplicates
            FASTQ_ALIGN_DEDUP_UMI_BWAMEM3(
                ch_bwamem3_inputs.reads,
                ch_bwamem3_inputs.fasta_fai,
                ch_bwamem3_inputs.bwamem3_index,
                ch_or_val_fasta_dict,
                params.skip_deduplication,
            )
            ch_bam = FASTQ_ALIGN_DEDUP_UMI_BWAMEM3.out.bam
            ch_bai = FASTQ_ALIGN_DEDUP_UMI_BWAMEM3.out.index
            ch_aligner_mqc = FASTQ_ALIGN_DEDUP_UMI_BWAMEM3.out.multiqc
            ch_fgumi_dedup_metrics = FASTQ_ALIGN_DEDUP_UMI_BWAMEM3.out.metrics
        }
        else {
            FASTQ_ALIGN_DEDUP_BWAMEM3(
                ch_bwamem3_inputs.reads,
                ch_bwamem3_inputs.fasta_fai,
                ch_bwamem3_inputs.bwamem3_index,
                params.skip_deduplication || params.rrbs,
                dedupTool(),
            )
            ch_bam = FASTQ_ALIGN_DEDUP_BWAMEM3.out.bam
            ch_bai = FASTQ_ALIGN_DEDUP_BWAMEM3.out.index
            ch_aligner_mqc = FASTQ_ALIGN_DEDUP_BWAMEM3.out.multiqc
            ch_dupblaster_metrics = FASTQ_ALIGN_DEDUP_BWAMEM3.out.dupblaster_metrics
        }
    }
    else {
        error("ERROR: Invalid aligner '${params.aligner}'. Valid options are: 'bismark', 'bismark_hisat', 'bwameth', 'bwamem' or 'bwamem3'.")
    }

    //
    // SUBWORKFLOW: UMI-aware duplicate marking with fgumi (bwameth, bwamem)
    //
    if (umi_dedup_fgumi) {
        BAM_DEDUP_UMI_FGUMI(
            ch_bam,
            ch_umi_ubam,
            ch_fasta.combine(ch_fasta_index).map { meta, fasta, _meta_fai, fai -> [meta, fasta, fai] },
            ch_or_val_fasta_dict,
        )
        ch_bam = BAM_DEDUP_UMI_FGUMI.out.bam
        ch_bai = BAM_DEDUP_UMI_FGUMI.out.index
        // samtools stats from the deduplicated BAM, as on the bwa-mem3 UMI route
        ch_aligner_mqc = BAM_DEDUP_UMI_FGUMI.out.multiqc
        ch_fgumi_dedup_metrics = BAM_DEDUP_UMI_FGUMI.out.metrics
    }

    //
    // Subworkflow: Count positive mC->T conversion rates as a readout for DNA methylation (TAPS, caller set by --taps_caller)
    //
    if (isTaps()) {
        ch_taps_bam_bai = ch_bam.join(ch_bai)

        if (params.taps_caller == 'rastair') {
            ch_taps_bam_bai
                .filter { meta, _bam, _bai -> meta.single_end }
                .map { meta, _bam, _bai -> meta.id }
                .collect()
                .subscribe { ids ->
                    log.warn("rastair 0.8 (--taps_caller rastair) only calls properly paired reads, so these single-end samples get no methylation calls: ${ids.join(', ')}. Use --taps_caller rastair2 for single-end TAPS data.")
                }
        }

        ch_taps_inputs = ch_taps_bam_bai
            .combine(ch_fasta)
            .combine(ch_fasta_index)
            .multiMap { meta, bam, bai, _meta_fasta, fasta, _meta_fai, fai ->
                bam: [meta, bam]
                bai: [meta, bai]
                fasta: [meta, fasta]
                fasta_index: [meta, fai]
            }

        // --trim_OT/--trim_OB replace the M-bias estimate for both callers; an unset one means no trimming
        def taps_trims = (params.trim_OT || params.trim_OB)
            ? [params.trim_OT ?: '0,0,0,0', params.trim_OB ?: '0,0,0,0']
            : []

        BAM_TAPS_CONVERSION(
            ch_taps_inputs.bam,
            ch_taps_inputs.bai,
            ch_taps_inputs.fasta,
            ch_taps_inputs.fasta_index,
            params.taps_caller == 'rastair2',
            taps_trims,
        )
        ch_rastair_mbias = BAM_TAPS_CONVERSION.out.mbias
        ch_rastair_call = BAM_TAPS_CONVERSION.out.call
        ch_rastair2_vcf = BAM_TAPS_CONVERSION.out.vcf
        ch_rastair2_bed = BAM_TAPS_CONVERSION.out.bed

        if (params.taps_caller == 'rastair2') {
            //
            // MultiQC: variant QC (bcftools stats) and CpG methylation summary of the rastair 2 output
            //
            RASTAIR2_SUMMARY(BAM_TAPS_CONVERSION.out.bed)
            ch_rastair2_mqc = BAM_TAPS_CONVERSION.out.bcftools_stats
                .mix(RASTAIR2_SUMMARY.out.mqc)
                .map { _meta, files -> files }
                .flatten()
        }

        //
        // MODULE: methylsieve conversion and M-bias metrics on the BAM rastair reads, skipped by default (--run_methylsieve)
        // Its masked BAM is not used
        //
        if (params.run_methylsieve) {
            ch_methylsieve_reference = ch_fasta.combine(ch_fasta_index).map { meta, fasta, _meta_fai, fai -> [meta, fasta, fai] }.first()
            SAMTOOLS_COLLATE(ch_bam, [[:], [], []])
            METHYLSIEVE(
                SAMTOOLS_COLLATE.out.bam,
                ch_methylsieve_reference,
            )

            //
            // methylsieve again on each region of interest (every --target_regions_file panel and --control_contigs contig),
            // over the read pairs that overlap it, so each gets its own conversion, M-bias and mask
            //
            ch_methylsieve_regions = ch_target_regions.map { meta, bed -> [[region: meta.panel.replaceAll(/[^A-Za-z0-9._-]/, '_'), region_type: 'panel'], bed] }
            if (params.control_contigs) {
                def controls = params.control_contigs.tokenize(',').unique()
                ch_methylsieve_regions = ch_methylsieve_regions.mix(
                    ch_fasta_index.flatMap { _meta, fai ->
                        fai.readLines()
                            .collect { line -> line.tokenize('\t') }
                            .findAll { fields -> fields[0] in controls }
                            .collect { fields -> [[region: fields[0].replaceAll(/[^A-Za-z0-9._-]/, '_'), region_type: 'control', contig: fields[0], contig_length: fields[1]], []] }
                    }
                )
            }
            SELECT_REGION_PAIRS(
                ch_bam.join(ch_bai)
                    .combine(ch_methylsieve_regions)
                    .map { meta, bam, bai, region_meta, bed -> [meta + region_meta, bam, bai, bed] }
            )
            // methylsieve writes no M-bias plot without reads, and the task would fail
            ch_region_pairs = SELECT_REGION_PAIRS.out.bam.branch { meta, bam, templates ->
                empty: templates as int == 0
                return meta
                reads: true
                return [meta, bam]
            }
            ch_region_pairs.empty.subscribe { meta ->
                log.warn("--run_methylsieve: no read pairs of sample ${meta.id} overlap the ${meta.region_type} ${meta.region}, so it gets no methylsieve metrics for it.")
            }
            METHYLSIEVE_REGIONS(
                ch_region_pairs.reads,
                ch_methylsieve_reference,
            )

            METHYLSIEVE_SUMMARY(
                METHYLSIEVE.out.summary.join(METHYLSIEVE.out.mbias)
                    .mix(METHYLSIEVE_REGIONS.out.summary.join(METHYLSIEVE_REGIONS.out.mbias))
            )
            ch_methylsieve_mqc = METHYLSIEVE_SUMMARY.out.mqc
                .map { _meta, files -> files }
                .flatten()
        }
    }
    else if (params.aligner in ['bwameth', 'bwamem3']) {

        ch_bam_bai = ch_bam.join(ch_bai)
        ch_methyldackel_inputs = ch_bam_bai
            .combine(ch_fasta)
            .combine(ch_fasta_index)
            .multiMap { meta, bam, bai, _meta_fasta, fasta, _meta_fai, fai ->
                bam: [meta, bam, bai]
                fasta: [meta, fasta, fai]
            }

        BAM_METHYLDACKEL(
            ch_methyldackel_inputs.bam,
            ch_methyldackel_inputs.fasta,
        )
        ch_bedgraph = BAM_METHYLDACKEL.out.methydackel_extract_bedgraph
        // channel: [ val(meta), [ bedgraph ]  ]
        ch_methylkit = BAM_METHYLDACKEL.out.methydackel_extract_methylkit
        // channel: [ val(meta), [ methylkit ] ]
        ch_mbias = BAM_METHYLDACKEL.out.methydackel_mbias
    }

    //
    // MODULE: Per-sample CpG (and CHG/CHH) methylation summary for MultiQC, with spike-in and control contigs
    // skipped by default. to use run with `--run_methylation_summary`, `--control_contigs` or `--control_fasta`.
    // Bismark --CX (--nomeseq) coverage files mix the cytosine contexts, so they are not summarised.
    // rastair version 2 calls get RASTAIR2_SUMMARY instead.
    //
    if ((params.run_methylation_summary || params.control_contigs || control_fasta) && !(isTaps() && params.taps_caller == 'rastair2') && !(params.aligner =~ /bismark/ && params.nomeseq)) {
        ch_summary_calls = isTaps() ? ch_rastair_call : params.aligner =~ /bismark/ ? ch_coverage : ch_bedgraph
        if (control_fasta) {
            // The control CX report and alignment report join the sample's coverage file
            ch_summary_calls = ch_coverage
                .map { meta, coverage -> [meta.id, meta, coverage] }
                .join(ch_control_calls, remainder: true)
                .filter { row -> row[1] != null }
                .map { id, meta, coverage, control_files ->
                    if (control_files == null) {
                        log.warn("No spike-in control calls for sample ${id}: its methylation summary has no controls.")
                    }
                    [meta, [coverage] + (control_files ?: [])]
                }
        }
        METHYLATION_SUMMARY(ch_summary_calls)
        ch_methylation_summary_mqc = METHYLATION_SUMMARY.out.mqc
            .map { _meta, files -> files }
            .flatten()
    }

    //
    // MODULE: Qualimap BamQC
    // skipped by default. to use run with `--run_qualimap` param.
    //
    if (params.run_qualimap) {
        QUALIMAP_BAMQC(
            ch_bam,
            params.bamqc_regions_file ? channel.fromPath(params.bamqc_regions_file, checkIfExists: true).toList() : [],
        )
        ch_qualimap = QUALIMAP_BAMQC.out.results
        ch_versions = ch_versions.mix(QUALIMAP_BAMQC.out.versions)
    }

    //
    // MODULE: riker multi
    // skipped by default. to use run with `--run_riker` param.
    //
    if (params.run_riker) {
        // Targets double as baits, as for Picard CollectHsMetrics. riker runs once per BAM, so several panels go in as their union.
        ch_riker_input = ch_bam.join(ch_bai).map { meta, bam, bai -> [meta, bam, bai, []] }
        if (params.run_targeted_sequencing) {
            ch_riker_targets = ch_target_regions.map { _meta, bed -> bed }.first()
            if (target_panels.size() > 1) {
                MERGE_TARGETS(ch_target_regions.map { _meta, bed -> bed }.collect())
                ch_riker_targets = MERGE_TARGETS.out.targets
                ch_versions = ch_versions.mix(MERGE_TARGETS.out.versions)
            }
            ch_riker_input = ch_bam.join(ch_bai).combine(ch_riker_targets)
        }
        RIKER_MULTI(
            ch_riker_input.map { meta, bam, bai, targets -> [meta, bam, bai, [], [], [], [], targets, targets, [], [], []] },
            ch_fasta.combine(ch_fasta_index).map { meta, fasta, _meta_fai, fai -> [meta, fasta, fai] }.first(),
        )
        ch_riker = RIKER_MULTI.out.alignment_metrics.mix(
            RIKER_MULTI.out.base_dist,
            RIKER_MULTI.out.mean_qual,
            RIKER_MULTI.out.qual_dist,
            RIKER_MULTI.out.isize_metrics,
            RIKER_MULTI.out.isize_histogram,
            RIKER_MULTI.out.wgs_metrics,
            RIKER_MULTI.out.wgs_coverage,
            RIKER_MULTI.out.gcbias_detail,
            RIKER_MULTI.out.gcbias_summary,
            RIKER_MULTI.out.hybcap_metrics,
        )
    }

    //
    // MODULE: Targeted sequencing analysis
    // skipped by default. to use run with `--run_targeted_sequencing` param.
    //
    if (params.run_targeted_sequencing) {
        TARGETED_SEQUENCING(
            isTaps() ? ch_rastair2_bed.mix(ch_rastair_call) : ch_bedgraph,
            ch_coverage,
            ch_target_regions,
            ch_fasta,
            ch_fasta_index,
            ch_or_val_fasta_dict,
            ch_bam,
            ch_bai,
            ch_gzi,
            params.collecthsmetrics,
            isTaps(),
        )
        ch_versions = ch_versions.mix(TARGETED_SEQUENCING.out.versions)

        // One methylation summary per panel, from its filtered calls
        if ((params.run_methylation_summary || params.control_contigs) && !(params.aligner =~ /bismark/ && params.nomeseq)) {
            METHYLATION_SUMMARY_TARGETS(
                params.aligner =~ /bismark/
                    ? TARGETED_SEQUENCING.out.coverage_filtered
                    // One bedGraph per MethylDackel context; a known size lets each sample go once its own are filtered
                    : TARGETED_SEQUENCING.out.bedgraph_filtered.groupTuple(size: !isTaps() && params.all_contexts ? 3 : 1, remainder: true)
            )
            ch_methylation_summary_mqc = ch_methylation_summary_mqc.mix(
                METHYLATION_SUMMARY_TARGETS.out.mqc
                    .map { _meta, files -> files }
                    .flatten()
            )
        }
    }

    //
    // MODULE: Preseq LCEXTRAP
    // skipped by default. to use run with `--run_preseq` param.
    //
    if (params.run_preseq) {
        // Preseq estimates complexity from duplicate counts, so it needs the BAM before deduplication.
        // Bismark removes duplicates, so sort its raw alignments; the other aligners only mark duplicates.
        ch_preseq_bam = ch_bam
        if (params.aligner =~ /bismark/ && !(params.skip_deduplication || (params.rrbs && !params.with_umi))) {
            SAMTOOLS_SORT_PRESEQ(
                FASTQ_ALIGN_DEDUP_BISMARK.out.bam_aligned,
                [[:], [], []],
                '',
            )
            ch_preseq_bam = SAMTOOLS_SORT_PRESEQ.out.bam
        }
        PRESEQ_LCEXTRAP(
            ch_preseq_bam
        )
        ch_preseq = PRESEQ_LCEXTRAP.out.lc_extrap
        ch_versions = ch_versions.mix(PRESEQ_LCEXTRAP.out.versions)
    }

    //
    // MODULE: methurator gtestimator
    // skipped by default. to use run with `--run_methurator` param.
    //
    if (params.run_methurator) {
        ch_methurator_inputs = ch_bam
            .join(ch_bai)
            .combine(ch_fasta.map { meta, fasta -> fasta })
            .combine(ch_fasta_index.map { meta, index -> index })
        METHURATOR_GTESTIMATOR(
            ch_methurator_inputs
        )
        ch_methurator_gtestimator = METHURATOR_GTESTIMATOR.out.summary_report

        METHURATOR_PLOT(
            ch_methurator_gtestimator
        )
    }

    //
    // Collate and save software versions
    //
    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_' + 'methylseq_software_' + 'mqc_' + 'versions.yml',
            sort: true,
            newLine: true,
        )
        .set { ch_collated_versions }

    //
    // Topic channel versions - collected below (after MULTIQC) and written to a
    // separate file, then merged into the main versions file on workflow completion.
    // MULTIQC's own version is mixed in explicitly because the nf-core module no
    // longer publishes to the `versions` topic (avoids a self-dependency hang).
    //
    ch_topic_versions = channel.topic("versions")

    //
    // MODULE: MultiQC
    //
    if (!params.skip_multiqc) {
        summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
        ch_workflow_summary = channel.value(paramsSummaryMultiqc(summary_params))

        ch_multiqc_custom_methods_description = params.multiqc_methods_description
            ? file(params.multiqc_methods_description, checkIfExists: true)
            : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
        ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))

        ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
        ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
        ch_multiqc_files = ch_multiqc_files.mix(
            ch_methods_description.collectFile(
                name: 'methods_description_mqc.yaml',
                sort: true,
            )
        )

        if (params.run_qualimap) {
            ch_multiqc_files = ch_multiqc_files.mix(QUALIMAP_BAMQC.out.results.collect { it[1] }.ifEmpty([]))
        }
        // Parsed from MultiQC 1.35 on
        ch_multiqc_files = ch_multiqc_files.mix(ch_riker.collect { it[1] }.ifEmpty([]))
        if (params.run_preseq) {
            ch_multiqc_files = ch_multiqc_files.mix(PRESEQ_LCEXTRAP.out.log.collect { it[1] }.ifEmpty([]))
        }
        ch_multiqc_files = ch_multiqc_files.mix(ch_aligner_mqc.ifEmpty([]))
        // The FGUMI_DEDUP and DUPBLASTER stubs write empty metrics files
        if (!workflow.stubRun) {
            ch_multiqc_files = ch_multiqc_files.mix(
                ch_fgumi_dedup_metrics
                    .map { meta, metrics -> fgumiDedupRow(meta, metrics) }
                    .collectFile(
                        name: 'fgumi_dedup_mqc.tsv',
                        newLine: true,
                        sort: true,
                        seed: fgumiDedupMqcHeader(),
                    )
            )
            ch_multiqc_files = ch_multiqc_files.mix(
                ch_dupblaster_metrics
                    .map { meta, metrics -> dupblasterRow(meta, metrics) }
                    .collectFile(
                        name: 'dupblaster_mqc.tsv',
                        newLine: true,
                        sort: true,
                        seed: dupblasterMqcHeader(),
                    )
            )
        }
        ch_multiqc_files = ch_multiqc_files.mix(ch_rastair2_mqc.collect().ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(ch_methylation_summary_mqc.collect().ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(ch_methylsieve_mqc.collect().ifEmpty([]))
        if (!params.skip_trimming) {
            ch_multiqc_files = ch_multiqc_files.mix(TRIMGALORE.out.json.collect { _meta, reports -> reports }.ifEmpty([]))
            if (!params.skip_fastqc) {
                ch_multiqc_files = ch_multiqc_files.mix(TRIMGALORE.out.zip.collect { _meta, zips -> zips }.ifEmpty([]))
            }
        }
        if (params.run_targeted_sequencing) {
            if (params.collecthsmetrics) {
                ch_multiqc_files = ch_multiqc_files.mix(TARGETED_SEQUENCING.out.picard_metrics.collect { it[1] }.ifEmpty([]))
            }
        }
        ch_multiqc_files = ch_multiqc_files.mix(ch_fastqc_zip.collect { _meta, zips -> zips }.ifEmpty([]))

        // The raw/trimmed FastQC sections apply only when Trim Galore writes both reports
        multiqc_configs = [file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)] +
            (!params.skip_trimming && !params.skip_fastqc ? [file("${projectDir}/assets/multiqc_config_trimgalore_fastqc.yml", checkIfExists: true)] : []) +
            (params.multiqc_config ? [file(params.multiqc_config, checkIfExists: true)] : [])

        ch_multiqc_configs = channel.value(multiqc_configs)
        if (params.run_targeted_sequencing && params.collecthsmetrics && target_panels.size() > 1) {
            ch_multiqc_configs = channel.value(targetPanelsMultiqcConfig(target_panels.collect { panel -> panel.name }, multiqc_configs))
                .collectFile(name: 'multiqc_config_target_panels.yml')
                .map { panels_config -> multiqc_configs + [panels_config] }
        }

        // New nf-core MULTIQC (v4.0.2 template): single meta-based tuple input,
        // config passed as a list, logo/replace/sample resolved as values.
        MULTIQC(
            ch_multiqc_files.flatten().collect().map { files -> [files] }.combine(ch_multiqc_configs.map { configs -> [configs] }).map { files, configs ->
                [
                    [id: 'multiqc'],
                    files,
                    configs,
                    params.multiqc_logo ? file(params.multiqc_logo, checkIfExists: true) : [],
                    [],
                    [],
                ]
            }
        )
        // Keep the report path UNWRAPPED (flat) — PIPELINE_COMPLETION consumes it via getVal().
        ch_multiqc_report = MULTIQC.out.report.map { _meta, report -> report }.toList()
        // MULTIQC now emits its version via `emit: versions` (topic-shaped tuple); fold it into the topic file.
        ch_topic_versions = ch_topic_versions.mix(MULTIQC.out.versions)
    }
    else {
        ch_multiqc_report = channel.empty()
    }

    //
    // Collate topic-channel versions (including MULTIQC) into a separate file.
    // Group by process so a process that reports several tools (e.g. BWAMEM3_MEM: bwamem3 and
    // samtools) gets one YAML key with every tool under it; one key per tool would be a
    // duplicate key, and YAML parsers keep only the last one.
    //
    ch_topic_versions
        .distinct()
        .filter { entry -> !(entry instanceof Path) }
        .map { process, tool, version -> [process[process.lastIndexOf(':') + 1..-1], [tool, version]] }
        .groupTuple()
        .map { processName, toolVersions ->
            def tools = toolVersions.unique().sort { toolVersion -> toolVersion[0] }
            "${processName}:\n" + tools.collect { tool, version -> "  ${tool}: ${version}" }.join('\n')
        }
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_methylseq_topic_versions.yml',
            sort: true,
            newLine: true,
        )

    emit:
    bam            = ch_bam // channel: [ val(meta), path(bam) ]
    bai            = ch_bai // channel: [ val(meta), path(bai) ]
    rastair_mbias  = ch_rastair_mbias // channel: [ val(meta), path(rastair_mbias) ]
    rastair_call   = ch_rastair_call // channel: [ val(meta), path(rastair_call) ]
    rastair2_vcf   = ch_rastair2_vcf // channel: [ val(meta), path(vcf.gz) ]
    rastair2_bed   = ch_rastair2_bed // channel: [ val(meta), path(bed.gz) ]
    methylkit      = ch_methylkit // channel: [ val(meta), path(methylkit) ]
    mbias          = ch_mbias // channel: [ val(meta), path(mbias) ]
    bedgraph       = ch_bedgraph // channel: [ val(meta), path(bedgraph) ]
    qualimap       = ch_qualimap // channel: [ val(meta), path(qualimap) ]
    preseq         = ch_preseq // channel: [ val(meta), path(preseq) ]
    multiqc_report = ch_multiqc_report // channel: [ path(multiqc_report.html )  ]
    versions       = ch_versions // channel: [ path(versions.yml) ]
}
