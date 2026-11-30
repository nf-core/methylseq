/*
 * targeted_sequencing subworkflow
 *
 * Filters bedGraph and coverage files to each target regions BED file (panel), keeping both strands of a CpG cut by a target edge.
 * If specified, it also generates some performance metrics with Picard CollectHsMetrics, such as Fold-80 Base Penalty,
 * HS Library Size, Percent Duplicates, and Percent Off Bait. This is relevant for methylome experiments with targeted seq.
 */

nextflow.enable.types = true

include { WIDEN_TARGETS_CPG                            } from '../../../modules/local/widen_targets_cpg/main'
include { FILTER_BEDGRAPH_TARGETS                      } from '../../../modules/local/filter_bedgraph_targets/main'
include { FILTER_COV_TARGETS                           } from '../../../modules/local/filter_cov_targets/main'
include { PICARD_CREATESEQUENCEDICTIONARY              } from '../../../modules/nf-core/picard/createsequencedictionary/main'
include { PICARD_BEDTOINTERVALLIST                     } from '../../../modules/nf-core/picard/bedtointervallist/main'
include { PICARD_COLLECTHSMETRICS                      } from '../../../modules/nf-core/picard/collecthsmetrics/main'

workflow TARGETED_SEQUENCING {
    take:
    ch_calls: Channel<Calls>            // bedGraph(s) (Bismark, MethylDackel) or rastair calls (TAPS)
    ch_coverage: Channel<Coverage>      // coverage files from the Bismark methylation extractor (empty otherwise)
    ch_target_regions: Channel<Targets> // one per target regions BED (panel)
    val_fasta: Value<Path>
    val_fasta_index: Value<Path>
    ch_bam_bai: Channel<AlignedSample>  // BAM and BAI from alignment
    collecthsmetrics: Boolean           // whether to run Picard CollectHsMetrics
    taps: Boolean                       // TAPS run (ch_calls holds rastair CpG calls)
    picard_collecthsmetrics_args: String?

    main:
    // rastair calls carry their strand, so TAPS runs filter against the targets as given
    if (!taps) {
        ch_widen = WIDEN_TARGETS_CPG(
            ch_target_regions
                .map { r -> record(id: r.panel, meta: record(panel: r.panel, multi_panel: r.multi_panel), targets: r.targets) }
                .combine(fasta: val_fasta, fai: val_fasta_index)
        )
        ch_filter_targets = ch_widen.map { r -> record(panel: r.id, multi_panel: r.meta.multi_panel, targets: r.targets) }
        ch_widen
            .filter { r -> r.issues.size() > 0 }
            .subscribe { r ->
                def lines = r.issues.readLines()
                def contigs = lines.collect { line -> line.tokenize('\t')[1] }.toSet().toList()
                log.warn(
                    "--target_regions_file${r.meta.multi_panel ? " (${r.meta.panel})" : ''}: ${lines.size()} target(s) skipped or clipped to fit the FASTA, on contig(s) ${contigs.take(10).join(', ')}${contigs.size() > 10 ? ', ...' : ''}. First ${Math.min(5, lines.size())}:\n" + lines.take(5).join('\n')
                )
            }
    }
    else {
        ch_filter_targets = ch_target_regions
    }

    // One task per sample, call file and panel
    ch_bedgraph_filtered = FILTER_BEDGRAPH_TARGETS(
        ch_calls
            .flatMap { r -> r.calls.collect { bedgraph -> record(id: r.id, meta: r.meta, bedgraph: bedgraph) } }
            .combine(ch_filter_targets)
            .map { r, t ->
                record(
                    id: r.id,
                    meta: r.meta + record(panel: t.panel, multi_panel: t.multi_panel),
                    bedgraph: r.bedgraph,
                    targets: t.targets,
                    output_prefix: callsName(r.bedgraph) + panelSuffix(t)
                )
            }
    )

    // Bismark coverage files, for methylKit, bsseq and DSS
    ch_coverage_filtered = FILTER_COV_TARGETS(
        ch_coverage
            .combine(ch_filter_targets)
            .map { r, t ->
                record(
                    id: r.id,
                    meta: r.meta + record(panel: t.panel, multi_panel: t.multi_panel),
                    coverage: r.coverage,
                    targets: t.targets,
                    output_prefix: r.coverage.baseName + panelSuffix(t)
                )
            }
    )

    /*
     * Run Picard CollectHSMetrics
     */
    if (collecthsmetrics) {
        /*
         * Creation of a dictionary for the reference genome
         */
        val_dict = PICARD_CREATESEQUENCEDICTIONARY(val_fasta.map { fasta -> record(id: fasta.baseName, fasta: fasta) })
            .map { r -> r.dict }

        /*
         * Conversion of the covered targets BED file to an interval list
         */
        ch_intervals = PICARD_BEDTOINTERVALLIST(
            ch_target_regions
                .map { r -> record(id: r.targets.baseName, meta: record(panel: r.panel, multi_panel: r.multi_panel), bed: r.targets) }
                .combine(dict: val_dict)
        )

        /*
         * Generation of the metrics
         * Note: Using the same intervals for both target and bait as they are typically
         * the same for targeted methylation sequencing experiments
         */
        ch_picard_metrics = PICARD_COLLECTHSMETRICS(
            ch_bam_bai
                .combine(ch_intervals)
                .map { r, i ->
                    record(
                        id: r.id,
                        meta: r.meta + i.meta,
                        bam: r.bam,
                        bai: r.bai,
                        bait_intervals: i.intervallist,
                        target_intervals: i.intervallist,
                        picard_collecthsmetrics_args: picard_collecthsmetrics_args,
                        output_prefix: i.meta.multi_panel ? "${r.id}.${i.meta.panel}" : r.id
                    )
                }
                .combine(fasta: val_fasta, fai: val_fasta_index, dict: val_dict)
        )

        ch_intervallist = ch_intervals.map { r -> r.intervallist }
        ch_reference_dict = channel.empty().mix(val_dict)
    }
    else {
        ch_picard_metrics = channel.empty()
        ch_intervallist = channel.empty()
        ch_reference_dict = channel.empty()
    }

    // Several files per sample: one per panel (and call file)
    ch_results = ch_bedgraph_filtered
        .map { r -> tuple(r.id, r.bedgraph_intersect) }
        .groupBy()
        .map { id, files -> record(id: id, bedgraph_intersect: files.toList()) }
        .join(
            ch_coverage_filtered
                .map { r -> tuple(r.id, r.coverage_intersect) }
                .groupBy()
                .map { id, files -> record(id: id, coverage_intersect: files.toList()) },
            by: 'id',
            remainder: true
        )
        .join(
            ch_picard_metrics
                .map { r -> tuple(r.id, r.picard_hsmetrics) }
                .groupBy()
                .map { id, files -> record(id: id, picard_hsmetrics: files.toList()) },
            by: 'id',
            remainder: true
        )

    // Filtered calls per sample and panel, for a methylation summary per panel (one bedGraph per MethylDackel context)
    ch_panel_calls = ch_bedgraph_filtered
        .map { r -> tuple(record(id: r.id, meta: r.meta), r.bedgraph_intersect) }
        .groupBy()
        .map { key, files -> key + record(calls: files.toList()) }
    ch_panel_coverage = ch_coverage_filtered.map { r -> record(id: r.id, meta: r.meta, calls: [r.coverage_intersect]) }

    emit:
    results        : Channel<TargetedResult> = ch_results        // per sample: *.targeted.{bedGraph,bed,cov} and *_metrics of every panel
    panel_calls    : Channel<Calls>          = ch_panel_calls    // per sample and panel: filtered bedGraph(s) or rastair calls
    panel_coverage : Channel<Calls>          = ch_panel_coverage // per sample and panel: filtered Bismark coverage file
    multiqc        : Channel<Path>           = ch_picard_metrics.map { r -> r.picard_hsmetrics }
    intervallist   : Channel<Path>           = ch_intervallist   // *.intervallist, one per panel
    reference_dict : Channel<Path>           = ch_reference_dict // sequence dictionary of the reference
}

// File name of a calls file without its extension
def callsName(calls: Path) -> String {
    def name = calls.name
    return name ==~ /.*\.(bed\.gz|rastair_call\.txt)$/ ? name.replaceAll(/\.(bed\.gz|rastair_call\.txt)$/, '') : calls.baseName
}

// The panel goes into file names only when there are several
def panelSuffix(t: Targets) -> String {
    return t.multi_panel ? ".${t.panel}" : ''
}

record Calls {
    id: String
    meta: Record?
    calls: List<Path>
}

record Coverage {
    id: String
    meta: Record?
    coverage: Path
}

record Targets {
    panel: String
    multi_panel: Boolean
    targets: Path
}

record AlignedSample {
    id: String
    meta: Record?
    bam: Path
    bai: Path
}

record TargetedResult {
    id: String
    bedgraph_intersect: List<Path>
    coverage_intersect: List<Path>?
    picard_hsmetrics: List<Path>?
}
