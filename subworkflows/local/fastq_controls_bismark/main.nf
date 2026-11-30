//
// Align the first reads of each sample to a separate spike-in control FASTA with Bismark, and call every context
//

nextflow.enable.types = true

include { GUNZIP                       } from '../../../modules/nf-core/gunzip/main'
include { BISMARK_GENOMEPREPARATION    } from '../../../modules/nf-core/bismark/genomepreparation/main'
include { BWAMEM3_INDEX                } from '../../../modules/nf-core/bwamem3/index/main'
include { BISMARK_ALIGN                } from '../../../modules/nf-core/bismark/align/main'
include { BISMARK_METHYLATIONEXTRACTOR } from '../../../modules/nf-core/bismark/methylationextractor/main'
include { BISMARK_COVERAGE2CYTOSINE    } from '../../../modules/nf-core/bismark/coverage2cytosine/main'

workflow FASTQ_CONTROLS_BISMARK {
    take:
    ch_reads: Channel<Sample> // with the per-sample bismark align and methylation extractor args for the controls
    control_fasta: Path // one FASTA, plain or gzipped
    bwamem3: Boolean    // Bismark's 5-Base/TAPS mode, which aligns with bwa-mem3
    control_reads: Integer // --control_reads, for the too-few-reads warning

    main:
    val_fasta = control_fasta.name.endsWith('.gz')
        ? GUNZIP(channel.value(record(id: 'controls', archive: control_fasta))).map { r -> r.gunzip }
        : channel.value(control_fasta)
    val_fasta = val_fasta.map { fasta ->
        checkControlFasta(fasta)
        fasta
    }

    // Bismark names its control alignments controls.* (--prefix)
    ch_inputs = ch_reads.map { r -> r + record(output_prefix: 'controls') }

    // 5-Base/TAPS: bwa-mem3 aligns, and the extractor and coverage2cytosine need no Bismark index
    // No deduplication: the controls are covered so deeply that most duplicates are not PCR copies
    if (bwamem3) {
        val_bismark_index = null
        val_bwamem3_index = BWAMEM3_INDEX(val_fasta.map { fasta -> record(id: 'controls', fasta: fasta, bwamem3_index_args: '--meth') }).map { r -> [r.bwamem3_index].toSet() }
        ch_alignment = BISMARK_ALIGN(ch_inputs.combine(fasta: val_fasta, bwamem3_index: val_bwamem3_index))
        ch_methylation = BISMARK_METHYLATIONEXTRACTOR(
            ch_alignment
                .map { r -> record(id: r.id, meta: r.meta, single_end: false, bam: r.bam) }
                .join(ch_inputs.map { r -> record(id: r.id, bismark_methylationextractor_args: r.bismark_methylationextractor_args) }, by: 'id')
        )
    }
    else {
        val_bismark_index = BISMARK_GENOMEPREPARATION(val_fasta.map { fasta -> record(id: 'controls', fasta: fasta, bismark_genomepreparation_args: '--bowtie2') }).map { r -> r.bismark_index }
        ch_alignment = BISMARK_ALIGN(ch_inputs.combine(fasta: val_fasta, bismark_index: val_bismark_index))
        ch_methylation = BISMARK_METHYLATIONEXTRACTOR(
            ch_alignment
                .map { r -> record(id: r.id, meta: r.meta, bam: r.bam) }
                .join(ch_inputs.map { r -> record(id: r.id, single_end: r.single_end, bismark_methylationextractor_args: r.bismark_methylationextractor_args) }, by: 'id')
                .combine(bismark_index: val_bismark_index)
        )
    }
    ch_alignment.subscribe { r ->
        def message = controlReadsWarning(r.id, r.align_report, control_reads)
        if (message) {
            log.warn(message)
        }
    }

    ch_coverage2cytosine_inputs = ch_methylation.map { r ->
        record(id: r.id, meta: r.meta, methylation_coverage: r.methylation_coverage, bismark_coverage2cytosine_args: '--CX', output_prefix: "${r.id}.controls")
    }
    ch_coverage2cytosine = BISMARK_COVERAGE2CYTOSINE(
        val_bismark_index
            ? ch_coverage2cytosine_inputs.combine(fasta: val_fasta, bismark_index: val_bismark_index)
            : ch_coverage2cytosine_inputs.combine(fasta: val_fasta)
    )

    ch_results = ch_alignment
        .map { r -> record(id: r.id, control_bam: r.bam, control_align_report: r.align_report) }
        .join(ch_methylation.map { r -> record(id: r.id, control_splitting_report: r.methylation_report) }, by: 'id')
        .join(ch_coverage2cytosine.map { r -> record(id: r.id, control_cx_report: r.coverage2cytosine_report, control_cytosine_summary: r.coverage2cytosine_summary) }, by: 'id')

    emit:
    results          : Channel<ControlResult> = ch_results
    cx_report        : Channel<CxReport> = ch_coverage2cytosine.map { r -> record(id: r.id, cx_report: r.coverage2cytosine_report) } // <id>.controls.CX_report.txt.gz
    align_report     : Channel<AlignReport> = ch_alignment.map { r -> record(id: r.id, align_report: r.align_report) }                  // controls.*_report.txt
    splitting_report : Channel<SplittingReport> = ch_methylation.map { r -> record(id: r.id, splitting_report: r.methylation_report) }      // controls.*_splitting_report.txt
}

record ControlResult {
    id: String
    control_bam: Path
    control_align_report: Path
    control_splitting_report: Path
    control_cx_report: List<Path>
    control_cytosine_summary: Path
}

record CxReport {
    id: String
    cx_report: List<Path>
}

record AlignReport {
    id: String
    align_report: Path
}

record SplittingReport {
    id: String
    splitting_report: Path
}

record Sample {
    id: String
    meta: Record?
    single_end: Boolean
    reads: List<Path>
    bismark_align_args: String?
    bismark_methylationextractor_args: String?
}

// Warning for a sample whose control alignment has no or too few uniquely aligned reads, or null
def controlReadsWarning(id, report, control_reads) {
    try {
        def keys = [
            'Sequences analysed in total:': 'analysed',
            'Sequence pairs analysed in total:': 'analysed',
            'Number of alignments with a unique best hit from the different alignments:': 'unique',
            'Number of paired-end alignments with a unique best hit:': 'unique',
        ]
        def parsed = [report].collect { report_file ->
            def found = [:]
            report_file.eachLine { line ->
                def fields = line.split('\t', 2)
                def key = keys[fields[0]]
                if (key && fields.size() == 2 && fields[1].trim() ==~ /\d+/) {
                    found[key] = (found[key] ?: 0L) + (fields[1].trim() as long)
                    if (fields[0].startsWith('Sequence pairs')) {
                        found.pairs = true
                    }
                }
            }
            found
        }
        if (!parsed || parsed.any { found -> !found.containsKey('analysed') || !found.containsKey('unique') }) {
            return null
        }
        def analysed = parsed.sum { found -> found.analysed }
        def unique = parsed.sum { found -> found.unique }
        def unit = parsed.any { found -> found.pairs } ? 'read pairs' : 'reads'
        if (analysed == 0 || unique >= 100) {
            return null
        }
        def subsampled = control_reads > 0 && parsed.any { found -> found.analysed >= control_reads }
        def first = subsampled ? 'the first ' : 'the '
        def head = "--control_fasta: ${unique == 0 ? 'none' : "only ${unique}"} of ${first}${analysed} ${unit} of sample ${id} aligned uniquely to the controls"
        if (unique == 0) {
            return subsampled
                ? "${head}. Either the library has none of these controls, or its FASTQ is not in sequencer order (e.g. regenerated from a sorted BAM, as some SRA runs are); --control_reads 0 aligns every read."
                : "${head}; the library may have none of these controls."
        }
        return subsampled
            ? "${head}, too few for reliable control figures. Raise --control_reads, or use --control_reads 0 if the FASTQ is not in sequencer order (e.g. regenerated from a sorted BAM)."
            : "${head}, too few for reliable control figures."
    }
    catch (Exception _e) {
        return null
    }
}

// The control names become MultiQC columns and are matched against the reference contigs
def checkControlFasta(fasta) {
    if (fasta.size() > 10_000_000) {
        log.warn("--control_fasta ${fasta.name} is ${Math.round(fasta.size() / 1e6)} MB: it is meant for small spike-in sequences such as lambda and pUC19. Its names and sequences are not checked.")
        return
    }
    def ids = []
    def empty = []
    def bases = 0
    fasta.eachLine { line ->
        if (line.startsWith('>')) {
            if (ids && !bases) {
                empty << ids.last()
            }
            // Bismark names a sequence by the first word after '>'
            ids << (line.substring(1).tokenize() ?: [''])[0]
            if (line.length() > 1 && Character.isWhitespace(line.charAt(1))) {
                ids[-1] = line
            }
            bases = 0
        }
        else {
            bases += line.trim().length()
        }
    }
    if (ids && !bases) {
        empty << ids.last()
    }
    if (!ids) {
        error("--control_fasta ${fasta.name} holds no sequences.")
    }
    if (empty) {
        error("--control_fasta: these records have no sequence: ${empty.join(', ')}")
    }
    def invalid = ids.findAll { id -> !(id ==~ /[A-Za-z0-9._:|+@~-]+/) }
    if (invalid) {
        error("--control_fasta: sequence names may only hold letters, digits and ._:|+@~-, got: ${invalid.collect { id -> "'${id}'" }.join(', ')}")
    }
    def duplicated = ids.findAll { id -> ids.findAll { other -> other == id }.size() > 1 }.toSet()
    if (duplicated) {
        error("--control_fasta names these sequences more than once: ${duplicated.join(', ')}")
    }
}
