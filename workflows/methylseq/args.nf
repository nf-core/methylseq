/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    TOOL ARGUMENTS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Pipeline-specific command-line arguments for each tool, computed from the pipeline
    params (and the sample, where they depend on it). Callers pass them to the modules
    through the `<tool>_args` input fields. Users can still override any of them with
    `ext.args` in a config file, which takes precedence over these values.
----------------------------------------------------------------------------------------
*/

nextflow.enable.types = true

def fastqcArgs() -> String {
    return '--quiet'
}

def trimgaloreArgs(single_end: Boolean, p: TrimgaloreParams) -> String {
    def presets = !p.skip_trimming_presets
    return [
        p.skip_fastqc ? '' : '--fastqc_raw --fastqc',
        p.rrbs ? '--rrbs' : '',
        (p.rrbs && p.non_directional) ? '--non_directional' : '',
        p.nextseq_trim > 0 ? "--nextseq ${p.nextseq_trim}" : '',
        p.length_trim ? "--length ${p.length_trim}" : '',
        p.clip_r1 > 0 ? "--clip_r1 ${p.clip_r1}" : (
            !presets ? '' :
            p.pbat ? '--clip_r1 8' :
            p.single_cell ? '--clip_r1 6' :
            (p.accel || p.zymo || p.em_seq) ? '--clip_r1 10' : ''
        ),
        single_end ? '' : (
            p.clip_r2 > 0 ? "--clip_r2 ${p.clip_r2}" : (
                !presets ? '' :
                p.pbat ? '--clip_r2 8' :
                p.single_cell ? '--clip_r2 6' :
                (p.zymo || p.em_seq) ? '--clip_r2 10' :
                p.accel ? '--clip_r2 15' : ''
            )
        ),
        p.three_prime_clip_r1 > 0 ? "--three_prime_clip_r1 ${p.three_prime_clip_r1}" : (
            !presets ? '' :
            p.pbat ? '--three_prime_clip_r1 8' :
            p.single_cell ? '--three_prime_clip_r1 6' :
            (p.accel || p.zymo || p.em_seq) ? '--three_prime_clip_r1 10' : ''
        ),
        single_end ? '' : (
            p.three_prime_clip_r2 > 0 ? "--three_prime_clip_r2 ${p.three_prime_clip_r2}" : (
                !presets ? '' :
                p.pbat ? '--three_prime_clip_r2 8' :
                p.single_cell ? '--three_prime_clip_r2 6' :
                (p.accel || p.zymo || p.em_seq) ? '--three_prime_clip_r2 10' : ''
            )
        ),
    ].join(' ').trim()
}

/*
 * Bismark
 */

def bismarkGenomePreparationArgs(p: BismarkParams) -> String {
    return [
        (p.aligner == 'bismark_hisat') ? ' --hisat2' : ' --bowtie2',
        (p.combined_index && !p.local_alignment && (p.aligner =~ /^bismark/)) ? ' --combined_genome' : ''
    ].join(' ').trim()
}

// `controls`: alignment of the spike-in controls of --control_fasta (FASTQ_CONTROLS_BISMARK)
def bismarkAlignArgs(single_end: Boolean, controls: Boolean, p: BismarkParams) -> String {
    def use_combined = (p.aligner =~ /^bismark/) && p.combined_index && !p.local_alignment
    def non_directional = p.single_cell || p.non_directional || p.zymo
    def upto = controls && p.control_reads ? "--upto ${p.control_reads}" : ''
    if (p.aligner == 'bismark' && (p.taps || p.illumina_5base)) {
        return [
            p.taps ? '--taps --bwamem3' : '--illumina_5base --bwamem3',
            p.five_base_baseq ? "--five_base_baseq ${p.five_base_baseq}" : '',
            p.unmapped && !controls ? '--unmapped' : '',
            upto,
        ].findAll { a -> a }.join(' ')
    }
    return [
        (p.aligner == 'bismark_hisat' && !controls) ? ' --hisat2' : ' --bowtie2',
        (p.aligner == 'bismark_hisat' && p.known_splices && !controls) ? " --known-splicesite-infile <(hisat2_extract_splice_sites.py ${p.known_splices})" : '',
        p.pbat ? ' --pbat' : '',
        non_directional ? ' --non_directional' : '',
        use_combined && !controls ? ' --combined_index' : '',
        (use_combined && !controls && non_directional) ? ' --combined_index_sequential' : '',
        p.unmapped && !controls ? ' --unmapped' : '',
        p.relax_mismatches ? " --score_min L,0,-${p.num_mismatches}" : '',
        p.local_alignment && !controls ? ' --local' : '',
        !single_end && p.minins ? " --minins ${p.minins}" : '',
        single_end ? '' : (
            p.maxins ? " --maxins ${p.maxins}" : (
                p.em_seq ? ' --maxins 1000' : ''
            )
        ),
        upto,
    ].join(' ').trim()
}

def bismarkMethylationExtractorArgs(single_end: Boolean, controls: Boolean, p: BismarkParams) -> String {
    def presets = !p.skip_trimming_presets && (p.pbat || p.single_cell || p.zymo || p.em_seq || p.accel)
    def r2_5p_handled = !p.skip_trimming && (p.clip_r2 > 0 || presets || p.rrbs)
    def r2_3p_handled = !p.skip_trimming && (p.three_prime_clip_r2 > 0 || presets || p.rrbs)
    def ignore_r2: Integer = p.ignore_r2 != null ? p.ignore_r2 : (r2_5p_handled ? 0 : 2)
    def ignore_3prime_r2: Integer = p.ignore_3prime_r2 != null ? p.ignore_3prime_r2 : (r2_3p_handled ? 0 : 2)
    return [
        p.comprehensive ? ' --comprehensive' : '',
        p.meth_cutoff ? " --cutoff ${p.meth_cutoff}" : '',
        p.nomeseq ? '--CX' : '',
        p.ignore_r1 > 0 ? "--ignore ${p.ignore_r1}" : '',
        p.ignore_3prime_r1 > 0 ? "--ignore_3prime ${p.ignore_3prime_r1}" : '',
        single_end ? '' : (p.no_overlap ? ' --no_overlap' : '--include_overlap'),
        single_end ? '' : (ignore_r2 > 0 ? "--ignore_r2 ${ignore_r2}" : ''),
        single_end ? '' : (ignore_3prime_r2 > 0 ? "--ignore_3prime_r2 ${ignore_3prime_r2}" : ''),
        controls ? '--CX' : '',
    ].join(' ').trim()
}

def bismarkCoverage2cytosineArgs(p: BismarkParams) -> String {
    return p.nomeseq ? '--nome-seq' : ''
}

/*
 * bwa-meth, bwa-mem and bwa-mem3
 */

def parabricksFq2bammethArgs() -> String {
    return '--low-memory'
}

def picardAddOrReplaceReadGroupsArgs() -> String {
    return '--RGID 1 --RGLB lib1 --RGPL illumina --RGPU unit1 --RGSM sample1'
}

def picardMarkDuplicatesArgs() -> String {
    return "--ASSUME_SORTED true --REMOVE_DUPLICATES false --VALIDATION_STRINGENCY LENIENT --PROGRAM_RECORD_ID 'null' --TMP_DIR tmp"
}

def bwamem3IndexArgs() -> String {
    return '--meth'
}

def bwamem3MemArgs(id: String, p: Bwamem3Params) -> String {
    return "${p.taps || p.illumina_5base ? '--meth=taps' : '--meth'} -K 150000000 -R '@RG\\tID:${id}\\tSM:${id}\\tLB:${id}\\tPL:ILLUMINA'"
}

/*
 * UMIs (fgumi)
 */

def fgumiRunallArgs(id: String, single_end: Boolean, p: UmiParams) -> String {
    return [
        "--extract::read-group-id ${id} --extract::platform ILLUMINA",
        p.umi_read_structure
            ? "--extract::read-structures ${p.umi_read_structure.tokenize(' ').take(single_end ? 1 : 2).join(' ')}"
            : "--extract::read-structures ${single_end ? '+T' : '+T +T'} --extract::extract-umis-from-read-names",
        "--aligner::command \"bwa-mem3 mem --bam=0 ${p.taps || p.illumina_5base ? '--meth=taps' : '--meth'} ${single_end ? '' : '-p'} -K 150000000 -t {threads} {ref} /dev/stdin\"",
        '--sort::tmp-dir .',
    ].join(' ')
}

def fgumiDedupArgs(p: UmiParams) -> String {
    return "--strategy ${p.umi_dedup_strategy} --include-unmapped --include-non-pf-reads"
}

def fgumiSortArgs() -> String {
    return '--order coordinate --write-index --tmp-dir .'
}

/*
 * Methylation calling
 */

def methyldackelExtractArgs(p: MethyldackelParams) -> String {
    return [
        p.all_contexts ? ' --CHG --CHH' : '',
        p.merge_context ? ' --mergeContext' : '',
        p.ignore_flags ? ' --ignoreFlags' : '',
        p.methyl_kit ? ' --methylKit' : '',
        p.min_depth > 0 ? " --minDepth ${p.min_depth}" : ''
    ].join(' ').trim()
}

def methyldackelMbiasArgs(p: MethyldackelParams) -> String {
    return [
        p.all_contexts ? ' --CHG --CHH' : '',
        p.ignore_flags ? ' --ignoreFlags' : ''
    ].join(' ').trim()
}

// `fai`: file name of the staged FASTA index, to pick the longest contig when no region is given
def rastair2PerReadArgs(fai: String, p: RastairParams) -> String {
    return [
        p.rastair2_mbias_region
            ? "--region '${p.rastair2_mbias_region}'"
            : "--region \$(sort -k2,2nr ${fai} | awk 'NR == 1 { print \$1 \":1-\" (\$2 < 10000000 ? \$2 : 10000000) }')",
        guessReadOrientation(p) ? '--guess-read-orientation' : '',
    ].join(' ').trim()
}

def rastair2CallArgs(p: RastairParams) -> String {
    return guessReadOrientation(p) ? '--guess-read-orientation' : ''
}

def guessReadOrientation(p: RastairParams) -> Boolean {
    return p.non_directional || p.pbat || p.zymo || p.single_cell
}

def samtoolsCollateArgs() -> String {
    return "--input-fmt-option 'filter=!(flag & 0x400)' -T collate_tmp"
}

def methylsieveArgs(id: String, p: RastairParams) -> String {
    def contigs = p.control_contigs ? p.control_contigs.tokenize(',') : []
    return [
        "--chemistry ${p.illumina_5base ? 'illumina-5base' : 'taps'}",
        "--sample ${id}",
        '--mbias-mask',
        '--compression-level 1',
        contigs.withIndex().findAll { contig, i -> contigs.indexOf(contig) == i }.collect { contig, _i -> "--control-contig '${contig}'" }.join(' '),
    ].findAll { a -> a }.join(' ')
}

/*
 * Methylation summaries (MultiQC)
 */

def methylationSummaryArgs(p: SummaryParams) -> String {
    def rastair = (p.taps || p.illumina_5base || p.aligner == 'bwamem') && !p.aligner.startsWith('bismark')
    return [
        rastair ? '-f rastair -n rastair' : p.aligner =~ /bismark/ ? '-n bismark' : '-n methyldackel',
        p.control_contigs ? "-c '${p.control_contigs}'" : '',
    ].join(' ').trim()
}

def methylationSummaryTargetsArgs(panel: String, p: SummaryParams) -> String {
    def tool = p.aligner.startsWith('bismark') ? 'bismark' : (p.taps || p.illumina_5base || p.aligner == 'bwamem') ? p.taps_caller : 'methyldackel'
    return [
        tool.startsWith('rastair') ? "-f ${tool}" : '',
        "-n ${tool}",
        "-l '${panel.replaceAll(/[^A-Za-z0-9._-]/, '_')}'",
        '-H',
        p.control_contigs ? "-c '${p.control_contigs}'" : '',
    ].findAll { a -> a }.join(' ')
}

def rastair2SummaryArgs(p: SummaryParams) -> String {
    return p.control_contigs ? "-c '${p.control_contigs}'" : ''
}

/*
 * QC
 */

def qualimapBamqcArgs(p: QcParams) -> String {
    return [
        p.genome?.startsWith('GRCh') ? '-gd HUMAN' : '',
        p.genome?.startsWith('GRCm') ? '-gd MOUSE' : ''
    ].join(' ').trim()
}

def rikerMultiArgs(single_end: Boolean, p: QcParams) -> String {
    return [
        "--tools alignment basic${single_end ? '' : ' isize'} wgs gcbias${p.run_targeted_sequencing ? ' hybcap' : ''}",
        single_end ? '--wgs::include-unpaired-reads' : '',
        p.run_targeted_sequencing ? '--hybcap::near-distance 500' : '',
    ].findAll { a -> a }.join(' ')
}

def picardCollectHsMetricsArgs() -> String {
    return '--MINIMUM_MAPPING_QUALITY 20 --COVERAGE_CAP 1000  --NEAR_DISTANCE 500'
}

def preseqLcextrapArgs() -> String {
    return ' -verbose -bam'
}

def methuratorGtestimatorArgs(p: QcParams) -> String {
    return [
        p.methurator_compute_ci ? ' --compute_ci' : '',
        p.rrbs ? ' --rrbs' : '',
        p.methurator_minimum_coverage ? " --minimum-coverage ${p.methurator_minimum_coverage}" : '',
        p.methurator_t_max ? " --t-max ${p.methurator_t_max}" : ''
    ].join(' ').trim()
}

def multiqcArgs(p: QcParams) -> String {
    return p.multiqc_title ? "--title \"${p.multiqc_title}\"" : ''
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PARAMS USED BY EACH GROUP OF TOOLS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

record TrimgaloreParams {
    skip_fastqc: Boolean
    rrbs: Boolean
    non_directional: Boolean
    nextseq_trim: Integer
    length_trim: Integer?
    clip_r1: Integer
    clip_r2: Integer
    three_prime_clip_r1: Integer
    three_prime_clip_r2: Integer
    skip_trimming_presets: Boolean
    pbat: Boolean
    single_cell: Boolean
    accel: Boolean
    zymo: Boolean
    em_seq: Boolean
}

record BismarkParams {
    aligner: String
    taps: Boolean
    illumina_5base: Boolean
    five_base_baseq: Integer
    known_splices: Path?
    pbat: Boolean
    single_cell: Boolean
    non_directional: Boolean
    zymo: Boolean
    em_seq: Boolean
    accel: Boolean
    rrbs: Boolean
    combined_index: Boolean
    local_alignment: Boolean
    unmapped: Boolean
    relax_mismatches: Boolean
    num_mismatches: Float
    minins: Integer?
    maxins: Integer?
    control_reads: Integer
    skip_trimming: Boolean
    skip_trimming_presets: Boolean
    clip_r2: Integer
    three_prime_clip_r2: Integer
    comprehensive: Boolean
    meth_cutoff: Integer?
    nomeseq: Boolean
    ignore_r1: Integer
    ignore_3prime_r1: Integer
    no_overlap: Boolean
    ignore_r2: Integer?
    ignore_3prime_r2: Integer?
}

record Bwamem3Params {
    taps: Boolean
    illumina_5base: Boolean
}

record UmiParams {
    taps: Boolean
    illumina_5base: Boolean
    umi_read_structure: String?
    umi_dedup_strategy: String
}

record MethyldackelParams {
    all_contexts: Boolean
    merge_context: Boolean
    ignore_flags: Boolean
    methyl_kit: Boolean
    min_depth: Integer
}

record RastairParams {
    illumina_5base: Boolean
    non_directional: Boolean
    pbat: Boolean
    zymo: Boolean
    single_cell: Boolean
    rastair2_mbias_region: String?
    control_contigs: String?
}

record SummaryParams {
    aligner: String
    taps: Boolean
    illumina_5base: Boolean
    taps_caller: String
    control_contigs: String?
}

record QcParams {
    genome: String?
    rrbs: Boolean
    run_targeted_sequencing: Boolean
    methurator_compute_ci: Boolean
    methurator_minimum_coverage: String?
    methurator_t_max: Integer?
    multiqc_title: String?
}
