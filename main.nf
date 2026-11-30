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
include { METHYLSEQ                 } from './workflows/methylseq/'
include { MethylseqParams           } from './workflows/methylseq/'
include { Sample                    } from './workflows/methylseq/'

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
        params_index.use_mem2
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
    methylseq.multiqc_report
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
    val_multiqc_report = NFCORE_METHYLSEQ(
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
        val_multiqc_report
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
