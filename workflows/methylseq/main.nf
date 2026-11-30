/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.types = true

include { FASTQC                        } from '../../modules/nf-core/fastqc/main'
include { TRIMGALORE                    } from '../../modules/nf-core/trimgalore/main'
include { QUALIMAP_BAMQC                } from '../../modules/nf-core/qualimap/bamqc/main'
include { RIKER_MULTI                   } from '../../modules/nf-core/riker/multi/main'
include { SAMTOOLS_COLLATE              } from '../../modules/nf-core/samtools/collate/main'
include { METHYLSIEVE                   } from '../../modules/nf-core/methylsieve/main'
include { PRESEQ_LCEXTRAP               } from '../../modules/nf-core/preseq/lcextrap/main'
include { MULTIQC                       } from '../../modules/nf-core/multiqc/main'
include { CAT_FASTQ                     } from '../../modules/nf-core/cat/fastq/main'
include { WRITE_FILE                    } from '../../modules/local/writefile/main'
include { WRITE_FILE as WRITE_FILE_MULTIQC } from '../../modules/local/writefile/main'
include { WRITE_FILE as WRITE_FILE_MULTIQC_PANELS } from '../../modules/local/writefile/main'
include { FASTQ_ALIGN_DEDUP_BISMARK     } from '../../subworkflows/nf-core/fastq_align_dedup_bismark/main'
include { FASTQ_ALIGN_DEDUP_BWAMETH     } from '../../subworkflows/nf-core/fastq_align_dedup_bwameth/main'
include { FASTQ_ALIGN_DEDUP_BWAMEM      } from '../../subworkflows/nf-core/fastq_align_dedup_bwamem/main'
include { FASTQ_ALIGN_DEDUP_BWAMEM3     } from '../../subworkflows/nf-core/fastq_align_dedup_bwamem3/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_PRESEQ } from '../../modules/nf-core/samtools/sort/main'
include { softwareVersionsToYAML        } from '../../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText        } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { workflowSummaryMultiqc        } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { isTaps                        } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { bismarkBwamem3                } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { targetPanels                  } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { targetPanelsMultiqcConfig     } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { checkUmiInput                 } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { checkControlContigs           } from '../../subworkflows/local/utils_nfcore_methylseq_pipeline'
include { BAM_TAPS_CONVERSION           } from '../../subworkflows/nf-core/bam_taps_conversion'
include { RASTAIR2_SUMMARY              } from '../../modules/local/rastair2_summary/main'
include { METHYLATION_SUMMARY           } from '../../modules/local/methylation_summary/main'
include { METHYLATION_SUMMARY as METHYLATION_SUMMARY_TARGETS } from '../../modules/local/methylation_summary/main'
include { BAM_METHYLDACKEL              } from '../../subworkflows/nf-core/bam_methyldackel/main'
include { TARGETED_SEQUENCING           } from '../../subworkflows/local/targeted_sequencing'
include { MERGE_TARGETS                 } from '../../modules/local/merge_targets/main'
include { FASTQ_ALIGN_DEDUP_UMI_BWAMEM3 } from '../../subworkflows/local/fastq_align_dedup_umi_bwamem3'
include { METHURATOR_GTESTIMATOR        } from '../../modules/nf-core/methurator/gtestimator/main'
include { METHURATOR_PLOT               } from '../../modules/nf-core/methurator/plot/main'
include { FASTQ_CONTROLS_BISMARK        } from '../../subworkflows/local/fastq_controls_bismark'
include { fastqcArgs                    } from './args'
include { trimgaloreArgs                } from './args'
include { bismarkAlignArgs              } from './args'
include { bismarkMethylationExtractorArgs } from './args'
include { bismarkCoverage2cytosineArgs  } from './args'
include { parabricksFq2bammethArgs      } from './args'
include { picardAddOrReplaceReadGroupsArgs } from './args'
include { picardMarkDuplicatesArgs      } from './args'
include { bwamem3MemArgs                } from './args'
include { fgumiRunallArgs               } from './args'
include { fgumiDedupArgs                } from './args'
include { fgumiSortArgs                 } from './args'
include { methyldackelExtractArgs       } from './args'
include { methyldackelMbiasArgs         } from './args'
include { rastair2PerReadArgs           } from './args'
include { rastair2CallArgs              } from './args'
include { samtoolsCollateArgs           } from './args'
include { methylsieveArgs               } from './args'
include { methylationSummaryArgs        } from './args'
include { methylationSummaryTargetsArgs } from './args'
include { rastair2SummaryArgs           } from './args'
include { qualimapBamqcArgs             } from './args'
include { rikerMultiArgs                } from './args'
include { picardCollectHsMetricsArgs    } from './args'
include { preseqLcextrapArgs            } from './args'
include { methuratorGtestimatorArgs     } from './args'
include { multiqcArgs                   } from './args'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow METHYLSEQ {
    take:
    ch_samples: Channel<Sample>
    val_fasta: Value<Path>
    val_fasta_index: Value<Path>?
    val_bismark_index: Value<Path>?
    val_bwameth_index: Value<Path>?
    val_bwamem_index: Value<Path>?
    val_bwamem3_index: Value<Set<Path>>?
    params: MethylseqParams

    main:
    def ch_aligner_results: Channel<AlignerResult> = channel.empty()

    // --control_fasta: spike-in controls aligned on their own, on the bisulfite Bismark routes only
    def control_fasta = params.control_fasta && params.aligner =~ /bismark/ && !params.nomeseq && !bismarkBwamem3(params)
    // One targets record per --target_regions_file BED; the panel goes into file names only when there are several
    def target_panels = params.run_targeted_sequencing ? targetPanels(params.target_regions_file) : []
    ch_target_regions = channel.fromList(
        target_panels.collect { panel -> record(panel: panel.name, multi_panel: target_panels.size() > 1, targets: file(panel.bed, checkIfExists: true)) }
    )

    //
    // Check the --control_contigs names against the FASTA index; routes without one only get a warning
    //
    if (params.control_contigs) {
        if (val_fasta_index) {
            val_fasta_index.subscribe { fai -> checkControlContigs(fai, params.control_contigs) }
        }
        else {
            log.warn("--control_contigs can't be checked against the reference without a FASTA index (--aligner ${params.aligner} builds none by default). A name that is not in the FASTA is only reported in the summary task log, and that control is missing from the report.")
        }
    }

    //
    // MODULE: Concatenate FastQ files from same sample if required
    //
    ch_samples_multiple = ch_samples.filter { s -> s.reads.size() > (s.single_end ? 1 : 2) }
    ch_samples_single = ch_samples.filter { s -> s.reads.size() <= (s.single_end ? 1 : 2) }

    ch_fastq = ch_samples_multiple
        .map { s -> record(id: s.id, meta: s.meta, single_end: s.single_end) }
        .join(CAT_FASTQ(ch_samples_multiple).map { r -> record(id: r.id, reads: r.reads) }, by: 'id')
        .mix(ch_samples_single)

    if (params.with_umi) {
        ch_fastq = ch_fastq.map { s ->
            checkUmiInput(s.meta, s.reads, params)
            s
        }
    }

    //
    // MODULE: Run FastQC (with trimming, Trim Galore writes the raw and trimmed reports)
    //
    if (!params.skip_fastqc && params.skip_trimming) {
        ch_fastqc = FASTQC(ch_fastq.map { s -> record(id: s.id, meta: s.meta, reads: s.reads, fastqc_args: fastqcArgs()) })
    }
    else {
        ch_fastqc = channel.empty()
    }

    //
    // MODULE: Run TrimGalore!
    //
    if (!params.skip_trimming) {
        ch_trimmed = TRIMGALORE(ch_fastq.map { s -> s + record(trimgalore_args: trimgaloreArgs(s.single_end, params)) })
        ch_reads = ch_fastq
            .map { s -> record(id: s.id, meta: s.meta, single_end: s.single_end) }
            .join(ch_trimmed.map { r -> record(id: r.id, reads: r.trim_reads) }, by: 'id')
    }
    else {
        ch_trimmed = channel.empty()
        ch_reads = ch_fastq
    }

    //
    // SUBWORKFLOW: Align reads, deduplicate and extract methylation with Bismark
    //

    def use_gpu = workflow.profile.tokenize(',').intersect(['gpu']).size() >= 1

    // Aligner: bismark or bismark_hisat
    if (params.aligner =~ /bismark/) {
        //
        // Run Bismark alignment + downstream processing
        // Bismark's 5-Base/TAPS mode takes the bwa-mem3 index and no Bismark index
        //
        bismark = FASTQ_ALIGN_DEDUP_BISMARK(
            ch_reads.map { r ->
                r + record(
                    bismark_align_args: bismarkAlignArgs(r.single_end, false, params),
                    bismark_methylationextractor_args: bismarkMethylationExtractorArgs(r.single_end, false, params)
                )
            },
            val_fasta,
            val_bismark_index,
            val_bwamem3_index,
            params.skip_deduplication || params.rrbs,
            params.cytosine_report || params.nomeseq,
            bismarkCoverage2cytosineArgs(params),
        )
        ch_aligner_results = bismark.results
        ch_aligner_mqc = bismark.multiqc
        val_bismark_summary = bismark.bismark_summary
    }
    else if (params.aligner == 'bwameth') {
        bwameth = FASTQ_ALIGN_DEDUP_BWAMETH(
            ch_reads,
            val_fasta,
            val_fasta_index,
            val_bwameth_index,
            params.skip_deduplication || params.rrbs,
            use_gpu,
            parabricksFq2bammethArgs(),
            picardMarkDuplicatesArgs(),
        )
        ch_aligner_results = bwameth.results
        ch_aligner_mqc = bwameth.multiqc
        val_bismark_summary = null
    }
    else if (params.aligner == 'bwamem') {
        bwamem = FASTQ_ALIGN_DEDUP_BWAMEM(
            ch_reads,
            val_fasta,
            val_fasta_index,
            val_bwamem_index,
            params.skip_deduplication || params.rrbs,
            use_gpu,
            'bam',
            null,
            null,
            null,
            picardAddOrReplaceReadGroupsArgs(),
            picardMarkDuplicatesArgs(),
        )
        ch_aligner_results = bwamem.results
        ch_aligner_mqc = bwamem.multiqc
        val_bismark_summary = null
    }
    else if (params.aligner == 'bwamem3') {
        if (params.with_umi) {
            // fgumi runall extracts the UMIs and aligns in one step; fgumi dedup replaces Picard MarkDuplicates.
            // --rrbs does not skip it: with UMIs, reads sharing a restriction site are no longer all duplicates
            umi = FASTQ_ALIGN_DEDUP_UMI_BWAMEM3(
                ch_reads.map { r -> r + record(fgumi_runall_args: fgumiRunallArgs(r.id, r.single_end, params)) },
                val_fasta,
                val_fasta_index,
                val_bwamem3_index,
                params.skip_deduplication,
                fgumiDedupArgs(params),
                fgumiSortArgs(),
            )
            ch_aligner_results = umi.results
            ch_aligner_mqc = umi.multiqc
            val_bismark_summary = null
        }
        else {
            bwamem3 = FASTQ_ALIGN_DEDUP_BWAMEM3(
                ch_reads.map { r -> r + record(bwamem3_mem_args: bwamem3MemArgs(r.id, params)) },
                val_fasta,
                val_fasta_index,
                val_bwamem3_index,
                params.skip_deduplication || params.rrbs,
                picardMarkDuplicatesArgs(),
            )
            ch_aligner_results = bwamem3.results
            ch_aligner_mqc = bwamem3.multiqc
            val_bismark_summary = null
        }
    }
    else {
        error("ERROR: Invalid aligner '${params.aligner}'. Valid options are: 'bismark', 'bismark_hisat', 'bwameth', 'bwamem' or 'bwamem3'.")
    }

    // Module outputs don't carry single_end: add it back once, for the steps that run on alignments
    ch_alignment = ch_reads
        .map { r -> record(id: r.id, single_end: r.single_end) }
        .join(ch_aligner_results.map { r -> record(id: r.id, meta: r.meta, bam: r.bam, bai: r.bai) }, by: 'id')

    //
    // SUBWORKFLOW: Align the first reads to the spike-in controls of --control_fasta, for the methylation summary
    //
    if (control_fasta) {
        controls = FASTQ_CONTROLS_BISMARK(
            ch_reads.map { r ->
                r + record(
                    bismark_align_args: bismarkAlignArgs(r.single_end, true, params),
                    bismark_methylationextractor_args: bismarkMethylationExtractorArgs(r.single_end, true, params)
                )
            },
            params.control_fasta,
            bismarkBwamem3(params),
            params.control_reads,
        )
        ch_controls = controls.results
        ch_control_calls = controls.cx_report.join(controls.align_report, by: 'id')
    }
    else {
        ch_controls = channel.empty()
        ch_control_calls = channel.empty()
    }

    //
    // Methylation calls: rastair (TAPS, caller set by --taps_caller), MethylDackel (bwameth, bwa-mem3) or Bismark
    //
    if (isTaps(params)) {
        if (params.taps_caller == 'rastair') {
            ch_alignment
                .filter { r -> r.single_end }
                .map { r -> r.id }
                .collect()
                .subscribe { ids ->
                    if (ids) {
                        log.warn("rastair 0.8 (--taps_caller rastair) only calls properly paired reads, so these single-end samples get no methylation calls: ${ids.join(', ')}. Use --taps_caller rastair2 for single-end TAPS data.")
                    }
                }
        }

        // --trim_OT/--trim_OB replace the M-bias estimate for both callers; an unset one means no trimming
        def taps_trims = (params.trim_OT || params.trim_OB)
            ? [params.trim_OT ?: '0,0,0,0', params.trim_OB ?: '0,0,0,0']
            : []

        // Count positive mC->T conversion rates as a readout for DNA methylation
        ch_taps = BAM_TAPS_CONVERSION(
            ch_alignment,
            val_fasta,
            val_fasta_index,
            params.taps_caller == 'rastair2',
            taps_trims,
            val_fasta_index.map { fai -> rastair2PerReadArgs(fai.name, params) },
            rastair2CallArgs(params),
        )
        ch_methyldackel = channel.empty()
        // rastair 0.8 calls, or rastair 2 CpG BEDs
        ch_calls = ch_taps
            .filter { r -> r.rastair_call != null || r.bed != null }
            .map { r -> record(id: r.id, meta: r.meta, calls: [r.rastair_call ?: r.bed]) }
        ch_coverage = channel.empty()
    }
    else if (params.aligner in ['bwameth', 'bwamem3']) {
        ch_taps = channel.empty()
        methyldackel = BAM_METHYLDACKEL(
            ch_alignment,
            val_fasta,
            val_fasta_index,
            methyldackelExtractArgs(params),
            methyldackelMbiasArgs(params),
        )
        ch_methyldackel = methyldackel.results
        // MethylDackel writes no bedGraphs with --methyl_kit
        ch_calls = ch_methyldackel
            .filter { r -> r.methyldackel_bedgraph }
            .map { r -> record(id: r.id, meta: r.meta, calls: r.methyldackel_bedgraph) }
        ch_coverage = channel.empty()
    }
    else {
        // Bismark
        ch_taps = channel.empty()
        ch_methyldackel = channel.empty()
        ch_calls = ch_aligner_results.map { r -> record(id: r.id, meta: r.meta, calls: [r.methylation_bedgraph]) }
        ch_coverage = ch_aligner_results.map { r -> record(id: r.id, meta: r.meta, coverage: r.methylation_coverage) }
    }

    //
    // MultiQC: variant QC (bcftools stats) and CpG methylation summary of the rastair 2 output
    //
    if (isTaps(params) && params.taps_caller == 'rastair2') {
        ch_rastair2_summary = RASTAIR2_SUMMARY(
            ch_taps.map { r -> record(id: r.id, meta: r.meta, bed: r.bed, methylation_summary_args: rastair2SummaryArgs(params)) }
        )
        ch_rastair2_mqc = ch_taps.map { r -> r.bcftools_stats }
            .mix(ch_rastair2_summary.flatMap { r -> r.mqc ?: [] })
    }
    else {
        ch_rastair2_mqc = channel.empty()
    }

    //
    // MODULE: methylsieve conversion and M-bias metrics on the BAM rastair reads, skipped by default (--run_methylsieve)
    // Its masked BAM is not used
    //
    if (isTaps(params) && params.run_methylsieve) {
        ch_collated = SAMTOOLS_COLLATE(
            ch_alignment.map { r ->
                record(id: r.id, meta: r.meta, bam: r.bam, samtools_collate_args: samtoolsCollateArgs(), output_prefix: "${r.id}.collated")
            }
        )
        ch_methylsieve = METHYLSIEVE(
            ch_collated
                .map { r -> record(id: r.id, meta: r.meta, bam: r.bam, methylsieve_args: methylsieveArgs(r.id, params)) }
                .combine(fasta: val_fasta, fai: val_fasta_index)
        )
            .map { r ->
                record(
                    id: r.id,
                    methylsieve_summary: r.methylsieve_summary,
                    methylsieve_mbias: r.methylsieve_mbias,
                    methylsieve_conversion_matrix: r.methylsieve_conversion_matrix,
                    methylsieve_pdf: r.methylsieve_pdf
                )
            }
    }
    else {
        ch_methylsieve = channel.empty()
    }

    //
    // MODULE: Per-sample CpG (and CHG/CHH) methylation summary for MultiQC, with spike-in and control contigs
    // skipped by default. to use run with `--run_methylation_summary`, `--control_contigs` or `--control_fasta`.
    // Bismark --CX (--nomeseq) coverage files mix the cytosine contexts, so they are not summarised.
    // rastair version 2 calls get RASTAIR2_SUMMARY instead.
    //
    if ((params.run_methylation_summary || params.control_contigs || control_fasta) && !(isTaps(params) && params.taps_caller == 'rastair2') && !(params.aligner =~ /bismark/ && params.nomeseq)) {
        if (control_fasta) {
            // The control CX report and alignment report join the sample's coverage file
            ch_summary_calls = ch_coverage
                .join(ch_control_calls, by: 'id', remainder: true)
                .filter { r -> r.coverage != null }
                .map { r ->
                    if (r.cx_report == null) {
                        log.warn("No spike-in control calls for sample ${r.id}: its methylation summary has no controls.")
                    }
                    record(id: r.id, meta: r.meta, calls: [r.coverage] + (r.cx_report != null ? r.cx_report + [r.align_report] : []))
                }
        }
        else if (params.aligner =~ /bismark/) {
            ch_summary_calls = ch_coverage.map { r -> record(id: r.id, meta: r.meta, calls: [r.coverage]) }
        }
        else {
            ch_summary_calls = ch_calls
        }
        ch_methylation_summary_mqc = METHYLATION_SUMMARY(
            ch_summary_calls.map { r -> record(id: r.id, meta: r.meta, calls: r.calls.toSet(), methylation_summary_args: methylationSummaryArgs(params)) }
        )
            .flatMap { r -> r.mqc ?: [] }
    }
    else {
        ch_methylation_summary_mqc = channel.empty()
    }

    //
    // MODULE: Qualimap BamQC
    // skipped by default. to use run with `--run_qualimap` param.
    //
    if (params.run_qualimap) {
        ch_qualimap = QUALIMAP_BAMQC(
            ch_alignment.map { r ->
                record(id: r.id, meta: r.meta, single_end: r.single_end, bam: r.bam, gff: params.bamqc_regions_file, qualimap_bamqc_args: qualimapBamqcArgs(params))
            }
        )
    }
    else {
        ch_qualimap = channel.empty()
    }

    //
    // MODULE: riker multi
    // skipped by default. to use run with `--run_riker` param.
    //
    if (params.run_riker) {
        // Targets double as baits, as for Picard CollectHsMetrics. riker runs once per BAM, so several panels go in as their union.
        ch_riker_input = ch_alignment
            .map { r -> record(id: r.id, meta: r.meta, bam: r.bam, bai: r.bai, riker_multi_args: rikerMultiArgs(r.single_end, params)) }
            .combine(fasta: val_fasta, fai: val_fasta_index)
        if (params.run_targeted_sequencing) {
            val_riker_targets = target_panels.size() > 1
                ? MERGE_TARGETS(ch_target_regions.map { r -> r.targets }.collect().map { beds -> record(id: 'targets', beds: beds.toSet()) }).map { r -> r.targets }
                : channel.value(file(target_panels[0].bed, checkIfExists: true))
            ch_riker = RIKER_MULTI(ch_riker_input.combine(hybcap_baits: val_riker_targets, hybcap_targets: val_riker_targets))
        }
        else {
            ch_riker = RIKER_MULTI(ch_riker_input)
        }
        // Parsed from MultiQC 1.35 on
        ch_riker_mqc = ch_riker
            .flatMap { r ->
                [
                    r.alignment_metrics, r.base_dist, r.mean_qual, r.qual_dist, r.isize_metrics, r.isize_histogram,
                    r.wgs_metrics, r.wgs_coverage, r.gcbias_detail, r.gcbias_summary, r.hybcap_metrics,
                ]
            }
            .filter { f -> f != null }
    }
    else {
        ch_riker = channel.empty()
        ch_riker_mqc = channel.empty()
    }

    //
    // MODULE: Targeted sequencing analysis
    // skipped by default. to use run with `--run_targeted_sequencing` param.
    //
    if (params.run_targeted_sequencing) {
        targeted = TARGETED_SEQUENCING(
            ch_calls,
            ch_coverage,
            ch_target_regions,
            val_fasta,
            val_fasta_index,
            ch_alignment,
            params.collecthsmetrics,
            isTaps(params),
            picardCollectHsMetricsArgs(),
        )
        ch_targeted = targeted.results
        ch_targeted_mqc = targeted.multiqc
        ch_intervallist = targeted.intervallist
        ch_reference = targeted.reference_dict

        // One methylation summary per panel, from its filtered calls
        if ((params.run_methylation_summary || params.control_contigs) && !(params.aligner =~ /bismark/ && params.nomeseq)) {
            ch_summary_targets = params.aligner =~ /bismark/ ? targeted.panel_coverage : targeted.panel_calls
            ch_methylation_summary_targets_mqc = METHYLATION_SUMMARY_TARGETS(
                ch_summary_targets.map { r -> record(id: r.id, meta: r.meta, calls: r.calls.toSet(), methylation_summary_args: methylationSummaryTargetsArgs(r.meta.panel, params)) }
            )
                .flatMap { r -> r.mqc ?: [] }
        }
        else {
            ch_methylation_summary_targets_mqc = channel.empty()
        }
    }
    else {
        ch_targeted = channel.empty()
        ch_targeted_mqc = channel.empty()
        ch_methylation_summary_targets_mqc = channel.empty()
        ch_intervallist = channel.empty()
        ch_reference = channel.empty()
    }

    //
    // MODULE: Preseq LCEXTRAP
    // skipped by default. to use run with `--run_preseq` param.
    //
    if (params.run_preseq) {
        // Preseq estimates complexity from duplicate counts, so it needs the BAM before deduplication.
        // Bismark removes duplicates, so sort its raw alignments; the other aligners only mark duplicates.
        ch_preseq_bam = params.aligner =~ /bismark/ && !(params.skip_deduplication || params.rrbs)
            ? SAMTOOLS_SORT_PRESEQ(ch_aligner_results.map { r -> record(id: r.id, meta: r.meta, bam: r.align_bam, output_prefix: "${r.id}.preseq.sorted") })
                .map { r -> record(id: r.id, meta: r.meta, bam: r.bam) }
                .join(ch_alignment.map { r -> record(id: r.id, single_end: r.single_end) }, by: 'id')
            : ch_alignment.map { r -> record(id: r.id, meta: r.meta, single_end: r.single_end, bam: r.bam) }
        ch_preseq = PRESEQ_LCEXTRAP(ch_preseq_bam.map { r -> r + record(preseq_lcextrap_args: preseqLcextrapArgs()) })
    }
    else {
        ch_preseq = channel.empty()
    }

    //
    // MODULE: methurator gtestimator
    // skipped by default. to use run with `--run_methurator` param.
    //
    if (params.run_methurator) {
        ch_methurator_gtestimator = METHURATOR_GTESTIMATOR(
            ch_alignment
                .map { r -> record(id: r.id, meta: r.meta, bam: r.bam, bai: r.bai, methurator_gtestimator_args: methuratorGtestimatorArgs(params)) }
                .combine(fasta: val_fasta, fai: val_fasta_index)
        )
        ch_methurator = ch_methurator_gtestimator.join(METHURATOR_PLOT(ch_methurator_gtestimator), by: 'id')
    }
    else {
        ch_methurator = channel.empty()
    }

    //
    // Collect per-sample results
    //
    ch_results = ch_aligner_results
        .join(ch_fastqc, by: 'id', remainder: true)
        .join(ch_trimmed, by: 'id', remainder: true)
        .join(ch_controls, by: 'id', remainder: true)
        .join(ch_taps, by: 'id', remainder: true)
        .join(ch_methylsieve, by: 'id', remainder: true)
        .join(ch_methyldackel, by: 'id', remainder: true)
        .join(ch_qualimap, by: 'id', remainder: true)
        .join(ch_riker, by: 'id', remainder: true)
        .join(ch_targeted, by: 'id', remainder: true)
        .join(ch_preseq, by: 'id', remainder: true)
        .join(ch_methurator, by: 'id', remainder: true)

    //
    // Collate software versions
    //
    val_versions = WRITE_FILE(
        softwareVersionsToYAML(channel.topic('versions'))
            .collect()
            .map { items -> record(name: 'nf_core_methylseq_software_mqc_versions.yml', items: items.toSorted(), newLine: true) }
    )

    //
    // MODULE: MultiQC
    //
    if (!params.skip_multiqc) {
        workflow_summary = record(
            name: 'workflow_summary_mqc.yaml',
            items: [workflowSummaryMultiqc()]
        )

        multiqc_custom_methods_description = params.multiqc_methods_description
            ?: file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
        methods_description = record(
            name: 'methods_description_mqc.yaml',
            items: [methodsDescriptionText(multiqc_custom_methods_description, params.with_umi)]
        )

        ch_multiqc_files = WRITE_FILE_MULTIQC(channel.of(workflow_summary, methods_description))
            .mix(val_versions)
            .mix(ch_qualimap.map { r -> r.qualimap_bamqc })
            .mix(ch_riker_mqc)
            .mix(ch_preseq.map { r -> r.lc_log })
            .mix(ch_aligner_mqc)
            .mix(ch_rastair2_mqc)
            .mix(ch_methylation_summary_mqc)
            .mix(ch_methylation_summary_targets_mqc)
            .mix(ch_trimmed.flatMap { r -> r.trim_json ?: [] })
            .mix(ch_targeted_mqc)
            .mix(ch_fastqc.flatMap { r -> r.fastqc_zip })
        if (!params.skip_fastqc) {
            ch_multiqc_files = ch_multiqc_files.mix(ch_trimmed.flatMap { r -> r.trim_zip ?: [] })
        }

        // The raw/trimmed FastQC sections apply only when Trim Galore writes both reports
        def multiqc_configs = [file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)] +
            (!params.skip_trimming && !params.skip_fastqc ? [file("${projectDir}/assets/multiqc_config_trimgalore_fastqc.yml", checkIfExists: true)] : []) +
            (params.multiqc_config ? [params.multiqc_config] : [])

        val_multiqc_configs = params.run_targeted_sequencing && params.collecthsmetrics && target_panels.size() > 1
            ? WRITE_FILE_MULTIQC_PANELS(
                channel.value(record(
                    name: 'multiqc_config_target_panels.yml',
                    items: [targetPanelsMultiqcConfig(target_panels.collect { panel -> panel.name }, multiqc_configs)]
                ))
            )
                .map { panels_config -> multiqc_configs + [panels_config] }
            : channel.value(multiqc_configs)

        val_multiqc = MULTIQC(
            ch_multiqc_files
                .filter { f -> f != null }
                .collect()
                .map { files -> record(id: 'multiqc', multiqc_files: files.toSet(), multiqc_logo: params.multiqc_logo, multiqc_args: multiqcArgs(params)) }
                .combine(multiqc_config: val_multiqc_configs)
        )
        val_multiqc_report = val_multiqc.map { r -> r.report }
    }
    else {
        val_multiqc = null
        val_multiqc_report = null
    }

    emit:
    samples         : Channel<MethylseqResult> = ch_results
    bismark_summary : Value<List<Path>>?       = val_bismark_summary
    reference       : Channel<Path>            = ch_reference
    intervallist    : Channel<Path>            = ch_intervallist
    multiqc         : Value<MultiqcResult>?    = val_multiqc
    multiqc_report  : Value<Path>?             = val_multiqc_report
    versions        : Channel<Path>            = val_versions
}

record Sample {
    id: String
    meta: Record?
    single_end: Boolean
    reads: List<Path>
}

record MethylseqParams {
    aligner: String
    control_fasta: Path?
    control_contigs: String?
    control_reads: Integer
    nomeseq: Boolean
    with_umi: Boolean
    skip_fastqc: Boolean
    skip_trimming: Boolean
    skip_deduplication: Boolean
    rrbs: Boolean
    cytosine_report: Boolean
    taps_caller: String
    trim_OT: String?
    trim_OB: String?
    run_methylsieve: Boolean
    run_methylation_summary: Boolean
    run_qualimap: Boolean
    bamqc_regions_file: Path?
    run_riker: Boolean
    run_targeted_sequencing: Boolean
    target_regions_file: String?
    collecthsmetrics: Boolean
    run_preseq: Boolean
    run_methurator: Boolean
    skip_multiqc: Boolean
    multiqc_config: Path?
    multiqc_logo: Path?
    multiqc_methods_description: Path?

    // tool arguments (args.nf)
    genome: String?
    taps: Boolean
    illumina_5base: Boolean
    pbat: Boolean
    em_seq: Boolean
    single_cell: Boolean
    accel: Boolean
    zymo: Boolean
    non_directional: Boolean
    clip_r1: Integer
    clip_r2: Integer
    three_prime_clip_r1: Integer
    three_prime_clip_r2: Integer
    nextseq_trim: Integer
    length_trim: Integer?
    skip_trimming_presets: Boolean
    unmapped: Boolean
    five_base_baseq: Integer
    known_splices: Path?
    combined_index: Boolean
    local_alignment: Boolean
    relax_mismatches: Boolean
    num_mismatches: Float
    minins: Integer?
    maxins: Integer?
    comprehensive: Boolean
    meth_cutoff: Integer?
    no_overlap: Boolean
    ignore_r1: Integer
    ignore_r2: Integer?
    ignore_3prime_r1: Integer
    ignore_3prime_r2: Integer?
    all_contexts: Boolean
    merge_context: Boolean
    ignore_flags: Boolean
    methyl_kit: Boolean
    min_depth: Integer
    rastair2_mbias_region: String?
    umi_read_structure: String?
    umi_dedup_strategy: String
    methurator_compute_ci: Boolean
    methurator_minimum_coverage: String?
    methurator_t_max: Integer?
    multiqc_title: String?
}

record MultiqcResult {
    report: Path
    data: Path
    plots: Path?
}

record AlignerResult {
    id: String
    meta: Record?
    bam: Path
    bai: Path
    align_bam: Path?
    sorted_bam: Path?
    sorted_bai: Path?
    align_report: Path?
    unmapped: List<Path>?
    dedup_report: Path?
    methylation_bedgraph: Path?
    methylation_calls: List<Path>?
    methylation_coverage: Path?
    methylation_report: Path?
    methylation_mbias: Path?
    coverage2cytosine_coverage: List<Path>?
    coverage2cytosine_report: List<Path>?
    coverage2cytosine_summary: Path?
    bismark_report: List<Path>?
    samtools_flagstat: Path?
    samtools_stats: Path?
    samtools_idxstats: Path?
    picard_metrics: Path?
    fgumi_metrics: Path?
    fgumi_family_size_histogram: Path?
}

record MethylseqResult {
    id: String
    meta: Record?

    // alignment (bismark / bwameth / bwamem / bwamem3)
    bam: Path
    bai: Path
    align_bam: Path?
    sorted_bam: Path?
    sorted_bai: Path?

    // fastqc
    fastqc_html: List<Path>?
    fastqc_zip: List<Path>?

    // trimgalore
    trim_reads: List<Path>?
    trim_log: List<Path>?
    trim_json: List<Path>?
    trim_unpaired: List<Path>?
    trim_html: List<Path>?
    trim_zip: List<Path>?

    // bismark
    align_report: Path?
    unmapped: List<Path>?
    dedup_report: Path?
    methylation_bedgraph: Path?
    methylation_calls: List<Path>?
    methylation_coverage: Path?
    methylation_report: Path?
    methylation_mbias: Path?
    coverage2cytosine_coverage: List<Path>?
    coverage2cytosine_report: List<Path>?
    coverage2cytosine_summary: Path?
    bismark_report: List<Path>?

    // spike-in controls (--control_fasta)
    control_bam: Path?
    control_align_report: Path?
    control_splitting_report: Path?
    control_cx_report: List<Path>?
    control_cytosine_summary: Path?

    // samtools / picard / fgumi
    samtools_flagstat: Path?
    samtools_stats: Path?
    samtools_idxstats: Path?
    picard_metrics: Path?
    fgumi_metrics: Path?
    fgumi_family_size_histogram: Path?

    // methyldackel
    methyldackel_bedgraph: List<Path>?
    methyldackel_methylkit: List<Path>?
    methyldackel_mbias: Path?

    // rastair 0.8 (taps)
    rastair_mbias: Path?
    rastair_mbias_pdf: Path?
    rastair_mbias_csv: Path?
    rastair_call: Path?
    rastair_methylkit: Path?

    // rastair version 2 (taps)
    vcf: Path?
    tbi: Path?
    bed: Path?
    bed_tbi: Path?
    bcftools_stats: Path?
    mbias_html: Path?
    mbias_cutoffs: List<Path>?

    // methylsieve
    methylsieve_summary: Path?
    methylsieve_mbias: Path?
    methylsieve_conversion_matrix: Path?
    methylsieve_pdf: List<Path>?

    // qualimap
    qualimap_bamqc: Path?

    // riker
    alignment_metrics: Path?
    base_dist: Path?
    error_indel: Path?
    error_mismatch: Path?
    error_overlap: Path?
    gcbias_detail: Path?
    gcbias_summary: Path?
    hybcap_metrics: Path?
    hybcap_per_base: Path?
    hybcap_per_target: Path?
    isize_histogram: Path?
    isize_metrics: Path?
    mean_qual: Path?
    pdf: List<Path>?
    qual_dist: Path?
    wgs_coverage: Path?
    wgs_metrics: Path?

    // targeted sequencing
    bedgraph_intersect: List<Path>?
    coverage_intersect: List<Path>?
    picard_hsmetrics: List<Path>?

    // preseq
    lc_extrap: Path?
    lc_log: Path?

    // methurator
    methurator_summary: Path?
    methurator_plots: List<Path>?
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
