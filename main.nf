#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/methylseq
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/methylseq
    Website: https://nf-co.re/methylseq
    Slack  : https://nfcore.slack.com/channels/methylseq
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.types = true

include { FASTA_INDEX_METHYLSEQ     } from './subworkflows/nf-core/fasta_index_methylseq/main'
include { PIPELINE_INITIALISATION   } from './subworkflows/local/utils_nfcore_methylseq_pipeline'
include { PIPELINE_COMPLETION       } from './subworkflows/local/utils_nfcore_methylseq_pipeline'
include { getGenomeAttribute        } from './subworkflows/local/utils_nfcore_methylseq_pipeline'
include { bwamem3IndexFiles         } from './subworkflows/local/utils_nfcore_methylseq_pipeline'
include { bismarkBwamem3            } from './subworkflows/local/utils_nfcore_methylseq_pipeline'
include { isTaps                    } from './subworkflows/local/utils_nfcore_methylseq_pipeline'
include { METHYLSEQ                 } from './workflows/methylseq/'
include { MethylseqParams           } from './workflows/methylseq/'
include { MethylseqResult           } from './workflows/methylseq/'
include { MultiqcResult             } from './workflows/methylseq/'
include { Sample                    } from './workflows/methylseq/'
include { bismarkGenomePreparationArgs } from './workflows/methylseq/args'
include { bwamem3IndexArgs          } from './workflows/methylseq/args'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PIPELINE PARAMETERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

params {

    /// Input/output options

    // Path to comma-separated file containing information about the samples in the experiment.
    input: Path?

    // The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure.
    outdir: String?

    // Email address for completion summary.
    email: String?

    // MultiQC report title. Printed as page header, used for filename if not otherwise specified.
    multiqc_title: String?

    /// Save intermediate files

    // Save reference(s) to results directory
    save_reference: Boolean

    // Save aligned intermediates to results directory
    save_align_intermeds: Boolean

    // Bismark only - Save unmapped reads to FastQ files
    unmapped: Boolean

    // Save trimmed reads to results directory.
    save_trimmed: Boolean

    /// Reference genome options

    // Name of iGenomes reference.
    genome: String?

    // Path to the genome FASTA; required unless --genome provides one.
    fasta: Path?

    // Path to Fasta index file.
    fasta_index: Path?

    // Path to a directory containing a Bismark reference index.
    bismark_index: Path?

    // bwameth index filename base
    bwameth_index: Path?

    // Path to the BWA-MEM index filename base
    bwamem_index: Path?

    // Path to a bwa-mem3 methylation index (built with `bwa-mem3 index --meth`): a directory, a .tar.gz, or an index prefix.
    bwamem3_index: String?

    // Comma-separated spike-in or control contigs (for example lambda or pUC19) to report on their own in the MultiQC methylation summary.
    control_contigs: String?

    // FASTA of spike-in or control sequences (for example lambda and pUC19) that are not in the reference, to align and report on their own.
    control_fasta: Path?

    // Reads (read pairs for paired-end data) per sample to align to `--control_fasta`, from the start of the file; 0 aligns all of them.
    control_reads: Integer = 2000000

    /// Alignment options

    // Alignment tool to use. Defaults to `bwamem3` when `--taps` is given on the command line or in `-params-file`; `--illumina_5base` keeps `bismark`.
    aligner: String = 'bismark'

    // Use BWA-MEM2 algorithm for BWA-Meth indexing and alignment.
    use_mem2: Boolean

    /// Special library types

    // Preset for working with TET-assisted pyridine borane sequencing (TAPS) libraries.
    taps: Boolean

    // Preset for Illumina 5-Base libraries (methylated C reads as T).
    illumina_5base: Boolean

    // Preset for working with PBAT libraries.
    pbat: Boolean

    // Turn on if dealing with MspI digested material.
    rrbs: Boolean

    // Removed in 5.0.0; setting it stops the run.
    slamseq: Boolean

    // Preset for EM-seq libraries.
    em_seq: Boolean

    // Trimming preset for single-cell bisulfite libraries.
    single_cell: Boolean

    // Trimming preset for the Accel kit.
    accel: Boolean

    // Trimming preset for the Zymo kit.
    zymo: Boolean

    /// Adapter Trimming

    // Trim bases from the 5' end of read 1 (or single-end reads).
    clip_r1: Integer = 0

    // Trim bases from the 5' end of read 2 (paired-end only).
    clip_r2: Integer = 0

    // Trim bases from the 3' end of read 1 AFTER adapter/quality trimming.
    three_prime_clip_r1: Integer = 0

    // Trim bases from the 3' end of read 2 AFTER adapter/quality trimming
    three_prime_clip_r2: Integer = 0

    // Trim bases below this quality value from the 3' end of the read, ignoring high-quality G bases
    nextseq_trim: Integer = 0

    // Discard reads that become shorter than INT because of either quality or adapter trimming.
    length_trim: Integer?

    // Skip presetting trimming parameters entirely
    skip_trimming_presets: Boolean

    /// Bismark options

    // Run alignment against all four possible strands.
    non_directional: Boolean

    // Output stranded cytosine report, following Bismark's bismark_methylation_extractor step.
    cytosine_report: Boolean

    // Turn on to relax stringency for alignment (set allowed penalty with --num_mismatches).
    relax_mismatches: Boolean

    // 0.6 will allow a penalty of bp * -0.6 - for 100bp reads (bismark default is 0.2)
    num_mismatches: Float = 0.6

    // Specify a minimum read coverage to report a methylation call
    meth_cutoff: Integer?

    // Ignore read 2 methylation when it overlaps read 1
    no_overlap: Boolean = true

    // Ignore methylation in first n bases of 5' end of R1
    ignore_r1: Integer = 0

    // Ignore methylation in first n bases of 5' end of R2
    ignore_r2: Integer?

    // Ignore methylation in last n bases of 3' end of R1
    ignore_3prime_r1: Integer = 0

    // Ignore methylation in last n bases of 3' end of R2
    ignore_3prime_r2: Integer?

    // Supply a .gtf file containing known splice sites (bismark_hisat only).
    known_splices: Path?

    // Allow soft-clipping of reads (potentially useful for single-cell experiments).
    local_alignment: Boolean

    // Align against a single combined (CT+GA) Bismark index instead of the classic per-strand model.
    combined_index: Boolean

    // The minimum insert size for valid paired-end alignments.
    minins: Integer?

    // The maximum insert size for valid paired-end alignments.
    maxins: Integer?

    // Sample is NOMe-seq or NMT-seq. Runs coverage2cytosine.
    nomeseq: Boolean

    // Merges methylation calls for every strand into a single, context dependent file.
    comprehensive: Boolean

    // Minimum base quality (Phred) for a methylation call in Bismark's 5-Base/TAPS mode; 0 is off.
    five_base_baseq: Integer = 0

    /// MethylDackel options

    // Call methylation in all three CpG, CHG and CHH contexts.
    all_contexts: Boolean

    // Merges methylation metrics of the Cytosines in a given context.
    merge_context: Boolean

    // Specify a minimum read coverage for MethylDackel to report a methylation call.
    min_depth: Integer = 0

    // MethylDackel - ignore SAM flags
    ignore_flags: Boolean

    // Save files for use with methylKit
    methyl_kit: Boolean

    /// rastair options

    // Methylation caller for TAPS data.
    taps_caller: String = 'rastair'

    // Confirm that your use of rastair version 2 complies with its non-commercial license.
    accept_rastair2_license: Boolean

    // Bases to ignore on Original Top (OT) reads in TAPS methylation calls: R1 start, R1 end, R2 start, R2 end. Replaces the M-bias estimate.
    trim_OT: String?

    // Bases to ignore on Original Bottom (OB) reads in TAPS methylation calls: R1 start, R1 end, R2 start, R2 end. Replaces the M-bias estimate.
    trim_OB: String?

    // Region used to estimate M-bias trims with rastair version 2 (for example a methylated spike-in contig).
    rastair2_mbias_region: String?

    /// methurator options

    // Minimum CpGs coverage to consider for the saturation analysis. Can be a single integer or a list (e.g. 1,3,5).
    methurator_minimum_coverage: String = '1,10,15'

    // Compute confidence intervals using bootstrap replicates.
    methurator_compute_ci: Boolean

    // Maximum extrapolation factor.
    methurator_t_max: Integer = 10

    /// Qualimap Options

    // A GFF or BED file containing the target regions which will be passed to Qualimap/Bamqc.
    bamqc_regions_file: Path?

    /// Targeted Sequencing Analysis Options

    // A BED file containing the target regions, or a comma-separated list of BED files (one per panel)
    target_regions_file: String?

    // Run Picard CollectHsMetrics in the targeted analysis
    collecthsmetrics: Boolean

    /// UMI options

    // Use UMIs to mark duplicates.
    with_umi: Boolean

    // Read structure of each FASTQ file, when the UMIs are inline in the reads.
    umi_read_structure: String?

    // UMI grouping strategy for `fgumi dedup`.
    umi_dedup_strategy: String = 'adjacency'

    /// Skip pipeline steps

    // Skip read trimming.
    skip_trimming: Boolean

    // Skip deduplication step after alignment.
    skip_deduplication: Boolean

    // Skip all FastQC reports, including Trim Galore's raw and trimmed ones
    skip_fastqc: Boolean

    // Skip MultiQC
    skip_multiqc: Boolean

    /// Run pipeline steps

    // Run preseq/lcextrap tool
    run_preseq: Boolean

    // Run methurator/gtestimator tool
    run_methurator: Boolean

    // Add a per-sample methylation summary of the MethylDackel, Bismark or rastair 0.8 calls to the MultiQC report
    run_methylation_summary: Boolean

    // Run qualimap/bamqc tool
    run_qualimap: Boolean

    // Run riker multi for alignment, insert size, coverage and GC bias metrics
    run_riker: Boolean

    // Run methylsieve next to rastair for conversion and M-bias metrics on TAPS and 5-Base data
    run_methylsieve: Boolean

    // Run advanced analysis for targeted methylation kits with enrichment of specific regions
    run_targeted_sequencing: Boolean

    /// Generic options

    // Display version and exit.
    version: Boolean

    // Email address for completion summary, only when pipeline fails.
    email_on_fail: String?

    // Send plain-text email instead of HTML.
    plaintext_email: Boolean

    // File size limit when attaching MultiQC reports to summary emails.
    max_multiqc_email_size: String = '25.MB'

    // Do not use coloured log outputs.
    monochrome_logs: Boolean

    // Custom config file to supply to MultiQC.
    multiqc_config: Path?

    // Custom logo file to supply to MultiQC. File name must also be set in the MultiQC config file
    multiqc_logo: Path?

    // Custom MultiQC yaml file containing HTML including a methods description.
    multiqc_methods_description: Path?

    // Boolean whether to validate parameters against the schema at runtime
    validate_params: Boolean = true

    // Display the help message.
    help: String?

    // Display the full detailed help message.
    help_full: Boolean

    // Display hidden parameters in the help message (only works when --help or --help_full are provided).
    show_hidden: Boolean
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow NFCORE_METHYLSEQ {

    take:
    ch_samples: Channel<Sample>
    params_index: IndexParams
    params_methylseq: MethylseqParams

    main:

    //
    // Initialize reference files from params or iGenomes
    //
    fasta         = params_index.fasta         ?: genomeFile('fasta')
    fasta_index   = params_index.fasta_index   ?: genomeFile('fasta_index')
    bismark_index = params_index.bismark_index ?: genomeFile(params_methylseq.aligner == 'bismark_hisat' ? 'bismark_hisat2' : 'bismark')
    bwameth_index = params_index.bwameth_index ?: genomeFile('bwameth')
    bwamem_index  = params_index.bwamem_index  ?: genomeFile('bwa')
    // A directory, a .tar.gz archive or the files of an index prefix
    bwamem3_index = bwamem3IndexFiles(params_index.bwamem3_index ?: getGenomeAttribute('bwamem3'))

    if (!fasta) {
        error("ERROR: A reference genome must be provided with --fasta or --genome")
    }

    // Bismark's 5-Base/TAPS mode aligns with bwa-mem3, so it gets the bwa-mem3 index and no Bismark genome preparation
    index_aligner = bismarkBwamem3(params_methylseq) ? 'bwamem3' : params_methylseq.aligner

    //
    // SUBWORKFLOW: Prepare any required reference genome indices
    //
    indices = FASTA_INDEX_METHYLSEQ(
        fasta,
        fasta_index,
        bismark_index,
        bwameth_index,
        bwamem_index,
        bwamem3_index,
        index_aligner,
        // Picard, riker and the targeted analysis need the FASTA index
        params_methylseq.collecthsmetrics || params_methylseq.run_riker || params_methylseq.run_targeted_sequencing,
        params_methylseq.run_methurator,
        params_index.use_mem2,
        bismarkGenomePreparationArgs(params_methylseq),
        bwamem3IndexArgs(),
    )

    //
    // WORKFLOW: Run pipeline
    //
    methylseq = METHYLSEQ(
        ch_samples,
        indices.fasta,
        indices.fasta_index,
        indices.bismark_index,
        indices.bwameth_index,
        indices.bwamem_index,
        indices.bwamem3_index,
        params_methylseq
    )

    emit:
    reference       = indices.built.mix(methylseq.reference)
    samples         = methylseq.samples
    bismark_summary = methylseq.bismark_summary
    intervallist    = methylseq.intervallist
    multiqc         = methylseq.multiqc
    multiqc_report  = methylseq.multiqc_report
    versions        = methylseq.versions
}

record IndexParams {
    fasta: Path?
    fasta_index: Path?
    bismark_index: Path?
    bwameth_index: Path?
    bwamem_index: Path?
    bwamem3_index: String?
    use_mem2: Boolean
}

def isDeduplicated(params: DedupParams) -> Boolean {
    // --rrbs skips deduplication, except for UMI libraries (fgumi)
    return !(params.skip_deduplication || (params.rrbs && !(params.aligner == 'bwamem3' && params.with_umi)))
}

record DedupParams {
    aligner: String
    skip_deduplication: Boolean
    rrbs: Boolean
    with_umi: Boolean
}

// riker text metrics and plots
def rikerFiles(r: MethylseqResult) -> List<Path> {
    def files = [
        r.alignment_metrics, r.base_dist, r.error_indel, r.error_mismatch, r.error_overlap, r.gcbias_detail,
        r.gcbias_summary, r.hybcap_metrics, r.hybcap_per_base, r.hybcap_per_target, r.isize_histogram,
        r.isize_metrics, r.mean_qual, r.qual_dist, r.wgs_coverage, r.wgs_metrics,
    ] + (r.pdf ?: [])
    return files.findAll { f -> f != null && f.name ==~ /.*\.(txt|pdf)/ }.toList()
}

def genomeFile(attribute: String) -> Path? {
    def path = getGenomeAttribute(attribute)
    return path ? file(path) : null
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    ch_samples = PIPELINE_INITIALISATION(
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    methylseq = NFCORE_METHYLSEQ(
        ch_samples,
        params,
        params
    )

    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION(
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        methylseq.multiqc_report
    )

    publish:
    reference       = methylseq.reference
    samples         = methylseq.samples
    bismark_summary = methylseq.bismark_summary
    intervallist    = methylseq.intervallist
    multiqc         = methylseq.multiqc
    versions        = methylseq.versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW OUTPUTS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

output {
    reference: Channel<Path> {
        path "${params.aligner}/reference_genome"
        enabled params.save_reference
    }

    samples: Channel<MethylseqResult> {
        path { r ->
            // fastqc (FastQC, or Trim Galore's raw reads report)
            r.fastqc_html >> "fastqc/"
            r.fastqc_zip  >> "fastqc/zips/"
            r.trim_html?.findAll { f -> f.name.contains('_raw_fastqc') } >> "fastqc/"
            r.trim_zip?.findAll { f -> f.name.contains('_raw_fastqc') }  >> "fastqc/zips/"

            // trimgalore
            r.trim_reads    >> (params.save_trimmed ? "trimgalore/" : null)
            r.trim_unpaired >> (params.save_trimmed ? "trimgalore/" : null)
            r.trim_log      >> "trimgalore/logs/"
            r.trim_json     >> "trimgalore/logs/"
            r.trim_html?.findAll { f -> !f.name.contains('_raw_fastqc') } >> "trimgalore/fastqc/"
            r.trim_zip?.findAll { f -> !f.name.contains('_raw_fastqc') }  >> "trimgalore/fastqc/zips/"

            // alignment: the raw and sorted BAMs are intermediates, unless there is no deduplication
            r.align_bam  >> (params.save_align_intermeds || (params.aligner =~ /bismark/ && !isDeduplicated(params)) ? "${params.aligner}/alignments/" : null)
            r.sorted_bam >> (params.save_align_intermeds && isDeduplicated(params) ? "${params.aligner}/alignments/" : null)
            r.sorted_bai >> (params.save_align_intermeds && isDeduplicated(params) ? "${params.aligner}/alignments/" : null)
            r.bam        >> (isDeduplicated(params) ? "${params.aligner}/deduplicated/" : "${params.aligner}/alignments/")
            r.bai        >> (isDeduplicated(params) ? "${params.aligner}/deduplicated/" : "${params.aligner}/alignments/")

            // bismark
            r.align_report         >> "${params.aligner}/alignments/logs/"
            r.unmapped             >> (params.unmapped ? "${params.aligner}/alignments/unmapped/" : null)
            r.dedup_report         >> "${params.aligner}/deduplicated/logs/"
            r.methylation_bedgraph >> "${params.aligner}/methylation_calls/bedGraph/"
            r.methylation_calls    >> "${params.aligner}/methylation_calls/methylation_calls/"
            r.methylation_coverage >> "${params.aligner}/methylation_calls/methylation_coverage/"
            r.methylation_report   >> "${params.aligner}/methylation_calls/splitting_report/"
            r.methylation_mbias    >> "${params.aligner}/methylation_calls/mbias/"
            r.bismark_report?.findAll { f -> f.name.endsWith('.html') } >> "${params.aligner}/reports/"

            // bismark coverage2cytosine
            r.coverage2cytosine_coverage >> "${params.aligner}/coverage2cytosine/coverage/"
            r.coverage2cytosine_report   >> "${params.aligner}/coverage2cytosine/reports/"
            r.coverage2cytosine_summary  >> "${params.aligner}/coverage2cytosine/summaries/"

            // spike-in controls
            r.control_bam              >> (params.save_align_intermeds ? "controls/alignments/" : null)
            r.control_align_report     >> "controls/alignments/"
            r.control_splitting_report >> "controls/methylation_calls/"
            r.control_cx_report        >> "controls/methylation_calls/"
            r.control_cytosine_summary >> "controls/methylation_calls/"

            // samtools / picard / fgumi
            r.samtools_flagstat           >> "${params.aligner}/alignments/samtools_stats/"
            r.samtools_stats              >> "${params.aligner}/alignments/samtools_stats/"
            r.samtools_idxstats           >> "${params.aligner}/alignments/samtools_stats/"
            r.picard_metrics              >> "${params.aligner}/deduplicated/picard_metrics/"
            r.fgumi_metrics               >> "${params.aligner}/deduplicated/fgumi_metrics/"
            r.fgumi_family_size_histogram >> "${params.aligner}/deduplicated/fgumi_metrics/"

            // methyldackel
            r.methyldackel_bedgraph  >> "methyldackel/"
            r.methyldackel_methylkit >> "methyldackel/"
            r.methyldackel_mbias     >> "methyldackel/mbias/"

            // rastair 0.8 (taps)
            r.rastair_mbias     >> "rastair/mbias/"
            r.rastair_mbias_pdf >> "rastair/mbiasparser/"
            r.rastair_mbias_csv >> "rastair/mbiasparser/"
            r.rastair_call      >> "rastair/call/"
            r.rastair_methylkit >> "rastair/methylkit/"

            // rastair version 2 (taps)
            r.vcf            >> "rastair2/call/"
            r.tbi            >> "rastair2/call/"
            r.bed            >> "rastair2/call/"
            r.bed_tbi        >> "rastair2/call/"
            r.bcftools_stats >> "rastair2/bcftools_stats/"
            r.mbias_html     >> "rastair2/mbias/"
            r.mbias_cutoffs  >> "rastair2/mbias/"

            // methylsieve
            r.methylsieve_summary           >> "methylsieve/"
            r.methylsieve_mbias             >> "methylsieve/"
            r.methylsieve_conversion_matrix >> "methylsieve/"
            r.methylsieve_pdf               >> "methylsieve/"

            // qualimap
            r.qualimap_bamqc >> "${params.aligner}/qualimap/bamqc/"

            // riker (text metrics and plots)
            rikerFiles(r) >> "riker/"

            // targeted sequencing
            r.bedgraph_intersect >> (isTaps(params) ? "${params.taps_caller}/call/" : params.aligner =~ /bismark/ ? "${params.aligner}/methylation_calls/bedGraph/" : "methyldackel/")
            r.coverage_intersect >> "${params.aligner}/methylation_calls/methylation_coverage/"
            r.picard_hsmetrics   >> "enrichment_metrics/"

            // preseq
            r.lc_extrap >> "${params.aligner}/preseq/"
            r.lc_log    >> "${params.aligner}/preseq/log/"

            // methurator
            r.methurator_summary >> "methurator/summaries/"
            r.methurator_plots   >> "methurator/"
        }
    }

    bismark_summary: List<Path> {
        path "${params.aligner}/summary"
    }

    intervallist: Channel<Path> {
        path "enrichment_metrics"
    }

    multiqc: MultiqcResult {
        path "multiqc/${params.aligner}"
    }

    versions: Channel<Path> {
        path "pipeline_info"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
