# nf-core/methylseq Output

## Introduction

This document describes the output produced by the methylseq pipeline.

Most of the plots are taken from the MultiQC report, which summarizes results at the end of the pipeline.

> NOTE: nf-core/methylseq contains three alignment workflows - one for Bismark, one for bwa-meth and one for bwa-mem. On top of that, there is an extra workflow to process conversion rates from TAPS data (protocol for positive methylation reading) through Rastair. The results files produced will vary depending on which variant is run.

The output directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [FastQC](#fastqc) - Raw read QC
- [TrimGalore](#trimgalore) - Adapter trimming
- [Alignment](#alignment) - Aligning reads to reference genome
- [Deduplication](#deduplication) - Deduplicating reads
- [Methylation Extraction](#methylation-extraction) - Calling cytosine methylation steps
- [Bismark Reports](#bismark-reports) - Single-sample and summary analysis reports
- [Qualimap](#qualimap) - Tool for genome alignments QC [OPTIONAL]
- [riker](#riker) - Alignment, insert size, coverage and GC bias metrics in one BAM pass [OPTIONAL]
- [methylsieve](#methylsieve) - Conversion and M-bias metrics for TAPS and 5-Base data
- [Preseq](#preseq) - Tool for estimating sample complexity [OPTIONAL]
- [HS Metrics](#hs-metrics) - Assessing performance on target-capture sequencing experiments [OPTIONAL]
- [Reference Genome Preparation](#reference-genome-preparation) - Preparing indices for alignment [OPTIONAL]
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### Example output directories of nf-core/methylseq `-test` profile run

#### Bismark

```
bismark/
├── bismark
│   ├── alignments
│   ├── deduplicated
│   ├── methylation_calls
│   ├── reports
│   └── summary
├── fastqc
│   ├── Ecoli_10K_methylated_1_raw_fastqc.html
│   ├── Ecoli_10K_methylated_2_raw_fastqc.html
│   └── zips
├── multiqc
│   └── bismark
├── pipeline_info
│   ├── execution_report_2024-12-13_05-38-05.html
│   ├── execution_timeline_2024-12-13_05-38-05.html
│   ├── execution_trace_2024-12-13_05-38-05.txt
│   ├── nf_core_methylseq_software_mqc_versions.yml
│   ├── params_2024-12-13_05-38-14.json
│   └── pipeline_dag_2024-12-13_05-38-05.html
└── trimgalore
    ├── fastqc
    └── logs
```

#### bwa-meth

```
bwameth/
├── bwameth
│   ├── alignments
│   └── deduplicated
├── fastqc
│   ├── Ecoli_10K_methylated_1_raw_fastqc.html
│   ├── Ecoli_10K_methylated_2_raw_fastqc.html
│   └── zips
├── methyldackel
│   ├── Ecoli_10K_methylated.markdup.sorted_CpG.bedGraph
│   └── mbias
├── multiqc
│   └── bwameth
├── pipeline_info
│   ├── execution_report_2024-12-13_05-36-34.html
│   ├── execution_timeline_2024-12-13_05-36-34.html
│   ├── execution_trace_2024-12-13_05-36-34.txt
│   ├── nf_core_methylseq_software_mqc_versions.yml
│   ├── params_2024-12-13_05-36-43.json
│   └── pipeline_dag_2024-12-13_05-36-34.html
└── trimgalore
    ├── fastqc
    └── logs
```

#### bwa-mem

```
bwamem/
├── bwamem
│   ├── alignments
│   │   └── samtools_stats
│   └── deduplicated
│       └── picard_metrics
├── fastqc
│   ├── Ecoli_10K_methylated_1_raw_fastqc.html
│   ├── Ecoli_10K_methylated_2_raw_fastqc.html
│   └── zips
├── multiqc
│   └── bwamem
├── pipeline_info
│   ├── execution_report_2024-12-13_05-36-34.html
│   ├── execution_timeline_2024-12-13_05-36-34.html
│   ├── execution_trace_2024-12-13_05-36-34.txt
│   ├── nf_core_methylseq_software_mqc_versions.yml
│   ├── params_2024-12-13_05-36-43.json
│   └── pipeline_dag_2024-12-13_05-36-34.html
├── rastair
│   ├── call
│   │   └── Ecoli_10K_methylated.rastair_call.txt
│   ├── mbias
│   │   └── Ecoli_10K_methylated.rastair_mbias.txt
│   ├── mbiasparser
│   │   └── Ecoli_10K_methylated.rastair_mbias_processed.csv
│   └── methylkit
│       └── Ecoli_10K_methylated.rastair_methylkit.txt.gz
└── trimgalore
    ├── fastqc
    └── logs
```

### Detailed Output Descriptions

### Reference Genome Preparation

Unless you give a pre-built index, the pipeline builds the reference files for your chosen aligner from the FASTA (`--fasta` or `--genome`), and saves them with `--save_reference`.

**Output directory: `results/<aligner>/reference_genome/`**

- This directory contains the aligner-specific index files: `BismarkIndex/` for Bismark (with the combined CT+GA index in `BismarkIndex/Bisulfite_Genome/Combined/` unless `--combined_index false` or `--local_alignment`), `BwamethIndex/` for bwa-meth, `bwa/` for bwa-mem and `bwamem3/` for bwa-mem3 (also under `results/bismark/reference_genome/` for Bismark's 5-Base/TAPS mode, which builds no `BismarkIndex/`). The bwa-mem3 index is a `bwa-mem3 index --meth` index: `genome.fa.{amb,ann,pac}` and the converted seed index `genome.fa.meth.{amb,ann,bwt.2bit.64,pac}`, which serves both TAPS and bisulfite data.
- The FASTA sequence dictionary (`.dict`), built with GATK CreateSequenceDictionary when fgumi or Picard CollectHsMetrics need one and `--fasta_dict` is not given.

> **NB:** These files are only built when no pre-built index is given, and only saved with `--save_reference`.

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/`
  - `*_raw_fastqc.html`: FastQC report on the input reads.
  - `zips/*_raw_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

When trimming runs, Trim Galore writes these reports with its bundled FastQC engine ([FastQC-Rust](https://github.com/ewels/FastQC-Rust) 1.1.1 in Trim Galore 2.7.0) before trimming, and their names end in `_raw_fastqc`. With `--skip_trimming`, the pipeline runs FastQC itself and the names end in `_fastqc`. `--skip_fastqc` skips all FastQC reports, including Trim Galore's.

![MultiQC - FastQC sequence counts plot](images/mqc_fastqc_counts.png)

![MultiQC - FastQC mean quality scores plot](images/mqc_fastqc_quality.png)

![MultiQC - FastQC adapter content plot](images/mqc_fastqc_adapter.png)

**NB:** The FastQC reports in this directory are for the raw input reads. They may contain adapter sequence and regions of low quality. The reports on the trimmed reads are in `trimgalore/fastqc/`.

## TrimGalore

The nf-core/methylseq pipeline uses [Trim Galore](https://github.com/FelixKrueger/TrimGalore) for removal of adapter contamination and trimming of low quality regions. Trim Galore also runs FastQC on the reads before trimming (see [FastQC](#fastqc)) and after it.

MultiQC reads Trim Galore's JSON reports for its Trim Galore section.

**Output directory: `results/trimgalore`**

Contains FastQ files with quality and adapter trimmed reads for each sample, along with reports describing the trimming.

- `sample_1_val_1.fq.gz`, `sample_2_val_2.fq.gz`
  - Trimmed FastQ data, reads 1 and 2.
  - **NB:** Only saved if `--save_trimmed` has been specified.
- `logs/sample_1.fastq.gz_trimming_report.txt`, `logs/sample_1.fastq.gz_trimming_report.json`
  - Trimming report as text and JSON (describes which parameters were used)
- `fastqc/sample_1_val_1_fastqc.html`, `fastqc/zips/sample_1_val_1_fastqc.zip`
  - FastQC report for trimmed reads

Single-end data will have slightly different file names and only one FastQ file per sample.

### Alignment

Bismark and bwa-meth convert all Cytosines contained within the sequenced reads to Thymine _in-silico_ and then align against a three-letter reference genome. This method avoids methylation-specific alignment bias. The alignment produces a BAM file of genomic alignments.

**Bismark output directory: `results/bismark/alignments/`**
_Note that bismark can use either use Bowtie2 (default) or HISAT2 as alignment tool and the output file names will not differ between the options._
_With `--illumina_5base` or `--taps` and `--aligner bismark`, Bismark aligns with bwa-mem3: the alignment files are named `*_bismark_bwamem3_pe*`, the report names the bwa-mem3 version (and `Library chemistry: TAPS (mC->T)` for `--taps`), and `--unmapped` saves the pairs Bismark counts as having no alignment, keeping their read names as in the input._

- `sample.bam`
  - Aligned reads in BAM format.
  - **NB:** Only saved if `--save_align_intermeds`, `--skip_deduplication` or `--rrbs` (without `--with_umi`) is specified when running the pipeline.
- `sample.sorted.bam`
  - Aligned reads in a sorted BAM file.
  - **NB:** Only saved if `--skip_deduplication` or `--rrbs` (without `--with_umi`) is specified.
- `logs/sample_PE_report.txt`
  - Log file giving summary statistics about alignment. With combined-index alignment it has a `Combined-index mode` line, and the MultiQC report's "Bismark alignment mode" table lists the mode of each sample.
- `unmapped/<input>_unmapped_reads.fq.gz` (single-end) or `unmapped/<input>_unmapped_reads_1.fq.gz`, `unmapped/<input>_unmapped_reads_2.fq.gz` (paired-end), each named after the FastQ file given to Bismark, e.g. `sample_1_val_1.fq.gz_unmapped_reads_1.fq.gz` and `sample_2_val_2.fq.gz_unmapped_reads_2.fq.gz`
  - Unmapped reads in FastQ format.
  - Only saved if `--unmapped` specified when running the pipeline.

**bwa-meth output directory: `results/bwameth/alignments/`**

- `sample.bam`
  - Aligned reads in BAM format.
  - **NB:** Only saved if `--save_align_intermeds` is used
- `sample.sorted.bam`
  - Aligned reads in a sorted BAM file.
  - **NB:** Only saved if `--save_align_intermeds`, `--skip_deduplication` or `--rrbs` is specified when running the pipeline.
- `sample.sorted.bam.bai`
  - Index of sorted BAM file
  - **NB:** Only saved if `--save_align_intermeds`, `--skip_deduplication` or `--rrbs` is specified when running the pipeline.
- `logs/samtools_stats/sample_flagstat.txt`
  - Summary file describing the number of reads which aligned in different ways.
- `logs/samtools_stats/sample_stats.txt`
  - Summary file giving lots of metrics about the aligned BAM file.

**bwa-mem / bwa-mem3 output directory: `results/bwamem/alignments/` or `results/bwamem3/alignments/`**

- `sample.bam` (bwa-mem only)
  - Aligned reads as written by bwa-mem (or Parabricks `fq2bam` with `-profile gpu`).
  - **NB:** Only saved if `--save_align_intermeds` is specified.
- `sample.sorted.bam`
  - Sorted aligned reads in BAM format.
  - **NB:** Only saved if `--skip_deduplication` or `--rrbs` (without `--with_umi`) is specified, and for bwa-mem3 also with `--save_align_intermeds`.
- `sample.sorted.bam.bai`
  - Index of sorted BAM file.
  - **NB:** Saved with `sample.sorted.bam`.
- `samtools_stats/sample.flagstat`
  - Summary file describing the number of reads which aligned in different ways.
- `samtools_stats/sample.stats`
  - Summary file giving lots of metrics about the aligned BAM file.
- `samtools_stats/sample.idxstats`
  - Summary file with alignment statistics per reference sequence.

### Deduplication

This step removes alignments with identical mapping position to avoid technical duplication in the results. Note that it is skipped if `--skip_deduplication` or `--rrbs` (without `--with_umi`) is specified when running the pipeline.

**Bismark output directory: `results/bismark/deduplicated/`**

- `deduplicated.bam`
  - BAM file with only unique alignments.
- `logs/deduplication_report.txt`
  - Log file giving summary statistics about deduplication.

**bwa-meth output directory: `results/bwameth/deduplicated/`**

> **NB:** The bwa-meth step doesn't remove duplicate reads from the BAM file, it just labels them.

- `sample.sorted.markDups.bam`
  - BAM file with only unique alignments.
- `sample.sorted.markDups.bam.bai`
  - Index for markDups BAM file.
- `logs/sample.sorted.markDups_metrics.txt`
  - Log file giving summary statistics about deduplication.

**bwa-mem, or bwa-mem3 with `--dedup_tool picard`: `results/bwamem/deduplicated/` or `results/bwamem3/deduplicated/`**

- `sample.markdup.sorted.bam`
  - Sorted BAM file with duplicated reads marked.
- `sample.markdup.sorted.bam.bai`
  - Index for the markdup BAM file.
- `picard_metrics/sample.markdup.sorted.metrics.txt`
  - Log file giving summary statistics about deduplication.

**With `--with_umi` (bwa-meth, bwa-mem and bwa-mem3): `results/<aligner>/deduplicated/`**

`fgumi dedup` replaces Picard MarkDuplicates. Bismark runs `deduplicate_bismark --barcode` with `--umi_mismatches 1` (`0` with `--umi_dedup_strategy identity`), also with `--rrbs`, and writes the same files as a non-RRBS run without UMIs.

On the bwa-meth and bwa-mem route the aligner output stays in read order for `fgumi zipper`, so `alignments/` has no `sample.sorted.bam`, also with `--rrbs`. With `--save_align_intermeds` it holds the unsorted `sample.aligned.bam`. The samtools stats in `alignments/samtools_stats/` (`sample.flagstat`, `sample.stats`, `sample.idxstats`) are from the deduplicated BAM.

- `sample.markdup.sorted.bam`
  - Sorted BAM file with duplicated reads marked. Each read has its UMI in the `RX` tag and its molecule ID in the `MI` tag.
- `sample.markdup.sorted.bam.bai`
  - Index for the markdup BAM file.
- `fgumi_metrics/sample.umi_dedup.metrics.txt`
  - Duplicate counts and rates. The `filtered_missing_umi` and `filtered_ns_in_umi` columns count the read pairs removed because their UMI was missing or had an `N` in it.
- `fgumi_metrics/sample.umi_dedup.family_size_histogram.txt`
  - Number of UMI families of each size.

The MultiQC report's "fgumi dedup" table lists the counts from `sample.umi_dedup.metrics.txt` for each sample. Its % duplication is `percent_duplication`, computed over mapped reads as Picard MarkDuplicates does; the template counts include unmapped templates.

**bwa-mem3 (default `--dedup_tool dupblaster`): `results/bwamem3/deduplicated/`**

dupblaster replaces Picard MarkDuplicates, and mako sorts and indexes the BAM. dupblaster takes bwa-mem3's unsorted output, so `alignments/` has no `sample.sorted.bam`. With `--save_align_intermeds` it holds the unsorted `sample.unsorted.bam`.

- `sample.markdup.sorted.bam`
  - Sorted BAM file with duplicated reads marked.
- `sample.markdup.sorted.bam.bai`
  - Index for the markdup BAM file.
- `dupblaster_metrics/sample.markdup.duplicate-metrics.tsv`
  - Duplicate counts and rates for the sample's library, the estimated library size for paired-end samples with duplicates, and with `--dupblaster_sequencing_duplicates` the sequencing (optical) duplicates.
- `dupblaster_metrics/sample.markdup.duplication-sampled.{tsv,pdf}`
  - Duplication rate sampled every million templates along the input. The TSV is empty when no reads map, and then there is no PDF.
- `dupblaster_metrics/sample.markdup.sequencing-units.tsv`
  - Duplicate counts per flowcell and lane, split into sequencing (optical) and library duplicates. Only written with `--dupblaster_sequencing_duplicates`.

The MultiQC report's "dupblaster" table lists the counts from `sample.markdup.duplicate-metrics.tsv` for each sample. Its % duplicates is `frac_duplicates`, Picard's `PERCENT_DUPLICATION`: duplicate reads over mapped reads.

### Methylation Extraction

The methylation extractor step takes a BAM file with aligned reads and generates files containing cytosine methylation calls. It produces a few different output formats, described below.

Note that the output may vary a little depending on whether you specify `--comprehensive`, `--non_directional`, `--all_contexts` or `--run_targeted_sequencing` when running the pipeline.

Filename abbreviations stand for the following reference alignment strands:

- `OT` - original top strand
- `OB` - original bottom strand
- `CTOT` - complementary to original top strand
- `CTOB` - complementary to original bottom strand

**Bismark output directory: `results/bismark/methylation_calls/`**

> **NB:** `CTOT` and `CTOB` are not aligned unless `--non_directional` specified.

- `methylation_calls/XXX_context_sample.txt.gz`
  - Individual methylation calls, sorted into files according to cytosine context.
- `methylation_coverage/sample.bismark.cov.gz`
  - Coverage text file summarising cytosine methylation values. Available only for CpG context.
- `bedGraph/sample.bedGraph.gz`
  - Methylation statuses in [bedGraph](http://genome.ucsc.edu/goldenPath/help/bedgraph.html) format, with 0-based genomic start and 1- based end coordinates. Available only for CpG context.
- `m-bias/sample.M-bias.txt`
  - QC data showing methylation bias across read lengths. See the [bismark documentation](https://rawgit.com/FelixKrueger/Bismark/master/Docs/Bismark_User_Guide.html#m-bias-plot) for more information.
- `logs/sample_splitting_report.txt`
  - Log file giving summary statistics about methylation extraction.

**bwa-meth and bwa-mem3 (bisulfite/EM-seq) output directory: `results/methyldackel/`**

> **NB:** `CHG` and `CHH` contexts are not provided unless `--all_contexts` specified.

- `sample.bedGraph`
  - Methylation statuses in [bedGraph](http://genome.ucsc.edu/goldenPath/help/bedgraph.html) format.

**TAPS output directory (`--aligner bwamem`, or `--taps` with `--aligner bwamem3` or `bwameth`): `results/rastair/`**

- `call/sample.rastair_call.txt`
  - Individual methylation calls file sorted by genomic coordinates and including cytosine context.
- `mbias/sample.rastair_mbias.txt`
  - Average conversion rate per position on the read per read pair (R1 and R2) original strand (OT, OB).
- `mbiasparser/sample.rastair_mbias_processed.csv`
  - Trims estimated from the M-bias and passed to `rastair call` (line 1 `--nOT`, line 2 `--nOB`). Not produced when `--trim_OT`/`--trim_OB` are set.
- `methylkit/sample.rastair_methylkit.txt.gz`
  - Individual methylation calls in a format digestible by MethylKit R package.

**rastair version 2 output directory (`--taps_caller rastair2`): `results/rastair2/call/`**

- `sample.vcf.gz`, `sample.vcf.gz.tbi`
  - bgzipped VCF with variant genotypes (`GT`/`GQ`/`PL`) and per-CpG methylation (`M5mC`, `DPM5mC`, `ADM5mC`), and its tabix index. By default it holds CpG positions only (`rastair call --cpgs-only`), so it is not for variant calling: see `--rastair2_all_sites` in the [usage docs](https://nf-co.re/methylseq/usage#rastair-version-2---taps_caller-rastair2).
- `sample.bed.gz`, `sample.bed.gz.tbi`
  - bgzipped BED of per-position CpG methylation (beta estimate, modified and unmodified read counts, genotype), and its tabix index.

**`results/rastair2/mbias/`** (paired-end samples, unless `--trim_OT`/`--trim_OB` are set)

- `sample.mbias.html`
  - rastair version 2 M-bias report: methylation by position in read for each contig in `--rastair2_mbias_region`, with the suggested trims drawn on the plots.
- `sample.<contig>.cutoffs.txt`
  - Suggested trims for that contig, passed to `rastair call`: line 1 is `--nOT`, line 2 is `--nOB`, each as `R1 start,R1 end,R2 start,R2 end` bases to ignore. The trims count soft-clipped bases. With several contigs, the longest one is used. No file means the trims could not be estimated, so nothing was trimmed; a file with one line (reads from one strand only in the region) is not used either, and the call task logs a warning.

**`results/rastair2/bcftools_stats/`**

- `sample.bcftools_stats.txt`
  - `bcftools stats` of the rastair version 2 VCF (SNV and indel counts, transitions/transversions), shown in the MultiQC report.

The MultiQC report also gets rastair version 2 CpG methylation, CpGs covered and mean CpG depth in the General Statistics table, a per-CpG methylation distribution, and CpG methylation per contig. Genome-wide figures use chromosome-like contigs (`chr1`, `2L`, `chrIV`, ...), or every contig for references without chromosome-like names, and leave out organelles, decoys, EBV and any `--control_contigs`, so spike-in controls (shown in the per-contig table) do not skew them. The contigs used are listed in the `RASTAIR2_SUMMARY` task log; a sample with no covered CpGs on them gets no General Statistics row.

#### Methylation summary (optional)

With `--run_methylation_summary` or `--control_contigs`, the MultiQC report gets the same summary for bisulfite and EM-seq data, from the MethylDackel bedGraphs or the Bismark coverage files, and for rastair 0.8 calls (`--taps_caller rastair`): CpG methylation, CpGs covered and mean CpG depth in the General Statistics table (plus CHG and CHH methylation with MethylDackel and `--all_contexts`), a per-CpG methylation distribution, and CpG methylation per contig. The genome-wide figures leave out the same contigs as for rastair version 2. Read the conversion efficiency of a spike-in control off the per-contig table: for an unmethylated control such as lambda, its CpG methylation is the non-conversion rate. The contigs used are listed in the `METHYLATION_SUMMARY` task log. These files are only in the MultiQC report, not in the results directory.

With `--control_fasta`, the per-contig table also has CpG, CHG and CHH methylation for each control, and General Statistics the % of the first `--control_reads` reads (read pairs) with a unique alignment to the controls.

<details markdown="1">
<summary>Output files</summary>

- `controls/alignments/`
  - `controls.*_report.txt`: Bismark alignment report of the reads aligned to `--control_fasta`.
  - `controls.*.bam`: the control alignments, with `--save_align_intermeds`.
- `controls/methylation_calls/`
  - `<sample>.controls.CX_report.txt.gz`: methylation calls for every cytosine of the controls.
  - `<sample>.controls.cytosine_context_summary.txt`: methylation by cytosine context.
  - `controls.*_splitting_report.txt`: Bismark methylation extractor report of the control alignments.

</details>

With `--run_targeted_sequencing`, each target panel gets the same summary of its filtered calls, in sections titled after the tool and the panel, for example `MethylDackel (promoters)`. Their General Statistics columns start hidden.

### Targeted Sequencing

If `--run_targeted_sequencing` is set to `true`, the pipeline performs additional analysis for targeted sequencing experiments.

#### Filtered Methylation Calls

BedGraph files, and for Bismark the coverage files, are filtered using the BED file passed to `--target_regions_file`, or each of them when it lists several. On the rastair route (TAPS or 5-Base data with `--aligner bwamem3`, `bwameth` or `bwamem`) the rastair CpG calls are filtered instead (`*.rastair_call.txt` from `--taps_caller rastair`, the CpG BED from `--taps_caller rastair2`). A CpG that a target edge cuts is kept on both strands; calls in other contexts are kept only inside a target.

**Bismark output directory: `results/bismark/methylation_calls/bedGraph/` (or `results/bismark_hisat/...`)**
**bwa-meth and bwa-mem3 (bisulfite) output directory: `results/methyldackel/`**
**TAPS output directory: `results/rastair/call/` (`--taps_caller rastair`) or `results/rastair2/call/` (`--taps_caller rastair2`)**

- `*.targeted.bedGraph`
  - Methylation statuses in [bedGraph](http://genome.ucsc.edu/goldenPath/help/bedgraph.html) format, limited to the target regions and the CpGs their edges cut.
- `*.targeted.bed` (TAPS)
  - The rastair CpG calls, with their columns and `#` header, limited to the target regions.

**Bismark coverage output directory: `results/bismark/methylation_calls/methylation_coverage/` (or `results/bismark_hisat/...`)**

- `*.targeted.cov`
  - The Bismark coverage file, limited to the target regions and the CpGs their edges cut.

With several BED files, each file above is written once per panel, with the panel name before `.targeted`, for example `*.promoters.targeted.bedGraph`.

#### Hybrid-selection (HS) Metrics

[Picard CollectHsMetrics](https://gatk.broadinstitute.org/hc/en-us/articles/360036856051-CollectHsMetrics-Picard) provides useful metrics to understand how well a targeted enrichment protocol performed, such as the library size or the fold-80 penalty. [Here](https://broadinstitute.github.io/picard/picard-metric-definitions.html#HsMetrics) you can find a detailed list with all of them.

**Output directory: `results/enrichment_metrics`**

- `*.CollectHsMetrics.coverage_metrics`
  - Text-based statistics showed also in the MultiQC report. With several BED files there is one file per panel, `<sample>.<panel>.CollectHsMetrics.coverage_metrics`, and one MultiQC section per panel, titled `HsMetrics: <panel>`.

### Bismark Reports

Bismark generates a HTML reports describing results for each sample, as well as a summary report for the whole run.

**Output directory: `results/bismark/reports/`**

**Output directory: `results/bismark/summary/`**

## Qualimap

[Qualimap BamQC](http://qualimap.bioinfo.cipf.es/doc_html/analysis.html#bam-qc) is a general-use quality-control tool that generates a number of statistics about aligned BAM files. It's not specific to bisulfite data, but it produces several useful stats - for example, insert size and coverage statistics.

**Output directory: `results/qualimap`**

- `sample/qualimapReport.html`
  - Qualimap HTML report
- `sample/genome_results.txt`, `sample/raw_data_qualimapReport/*.txt`
  - Text-based statistics that can be loaded into downstream programs

## riker

[riker](https://github.com/fulcrumgenomics/riker) collects several sets of sequencing QC metrics in one pass over each final BAM file. It ports the matching Picard collectors, with lower-case column names in its tables. The pipeline runs it with `--run_riker`. The metrics are not shown in the MultiQC report yet: riker support starts with MultiQC 1.35.

Some metrics need care on converted reads:

- The `error` collector is not run: it would count conversions as mismatches.
- The mismatch rate of the `alignment` collector comes from the `NM` tag. Where the aligner counts conversions in `NM`, as Bismark does, the rate includes every conversion.
- Bismark BAM files contain no unmapped reads, so the aligned fraction is close to 100 %.
- The `wgs` collector counts coverage over the whole reference, so its metrics are of little use for targeted and RRBS data.
- The `hybcap` collector has no coverage cap, unlike Picard CollectHsMetrics here (`--COVERAGE_CAP 1000`), so coverage figures can differ on deep panels.

**Output directory: `results/riker`**

- `*.alignment-metrics.txt`
  - Alignment summary metrics, per read and per pair.
- `*.base-distribution-by-cycle.txt`, `*.mean-quality-by-cycle.txt`, `*.quality-score-distribution.txt`
  - Base composition and base quality metrics.
- `*.isize-metrics.txt`, `*.isize-histogram.txt`
  - Insert size metrics and histogram. Paired-end samples only.
- `*.wgs-metrics.txt`, `*.wgs-coverage.txt`
  - Genome-wide coverage metrics and histogram.
- `*.gcbias-summary.txt`, `*.gcbias-detail.txt`
  - GC bias metrics.
- `*.hybcap-metrics.txt`
  - Hybrid capture metrics, as an alternative to Picard CollectHsMetrics. Only with `--run_targeted_sequencing`. The target regions are used as both baits and targets.
- `*.pdf`
  - Plots of the metrics above.

## methylsieve

[methylsieve](https://github.com/fulcrumgenomics/methylsieve) runs with `--run_methylsieve` on TAPS and 5-Base data, on the same final BAM files as rastair. It learns which read ends are biased (M-bias) and reports conversion without them. It leaves out duplicates, but its other read filters differ from rastair's. Its masked BAM files are not kept.

It also runs once per region of interest: each `--target_regions_file` panel (with `--run_targeted_sequencing`) and each `--control_contigs` contig. Each run takes the read pairs with a primary alignment in the region, with both mates, so it learns its own mask and reports the region's own conversion and M-bias. A panel run counts every base of those reads, including any part outside the targets. A control run learns its mask from the control's reads alone, so its figures can differ slightly from the control row of the whole-BAM summary, whose mask is learned on the genome.

The MultiQC report has a conversion table and a CpG M-bias plot for the whole BAM, and one of each per panel and per control.

**Output directory: `results/methylsieve`**

- `*.summary.tsv`
  - Conversion per context (CpA, CpC, CpG, CpT), one row for the genome and one per contig in `--control_contigs`. The `r1_mask_5p`, `r2_mask_5p`, `se_mask_5p` and `se_mask_3p` columns give the learned mask lengths in read cycles. `CpG_meth_rate` is the CpG methylation level.
- `*.mbias.tsv`, `*.mbias.pdf`
  - Methylation per read cycle (M-bias).
- `*.conversion-matrix.tsv`, `*.conversion-matrix.pdf`
  - Conversion per read pair for each control contig. Only with `--control_contigs`.
- `panels/<sample>.<panel>.*`, `controls/<sample>.<contig>.*`
  - The same files for each panel and control contig. Their summary has one row, `genome`, for the reads of that region.

## Preseq

[Preseq](http://smithlabresearch.org/software/preseq/) estimates the complexity of a library, showing how many additional unique reads are sequenced for increasing the total read count. A shallow curve indicates that the library has reached complexity saturation and further sequencing would likely not add further unique reads. The dashed line shows a perfectly complex library where total reads = unique reads.

Note that these are predictive numbers only, not absolute. The MultiQC plot can sometimes give extreme sequencing depth on the X axis - click and drag from the left side of the plot to zoom in on more realistic numbers.

**Output directory: `results/preseq`**

- `sample_ccurve.txt`
  - This file contains plot values for the complexity curve, plotted in the MultiQC report.

## methurator

[methurator](https://vibtobilab.github.io/methurator/latest/) methurator is a Python package to estimate CpG sequencing saturation for DNA methylation sequencing data.

**Output directory: `results/methurator`**

- `summaries/sample.yml`
  - This file contains metadata, model parameters, and extrapolation results per sample analysed.
- `plots/sample.html`
  - This interactive, HTML file contains a saturation curve per sample analysed.

methurator runs MethylDackel on the deduplicated alignments and only counts the reads covering each CpG, not their methylation calls, so it works for bisulfite, EM-seq, TAPS and Illumina 5-Base data with every aligner.

:::note
On TAPS and 5-Base data, the CpG depth that methurator counts differs from the rastair calls: MethylDackel keeps reads with MAPQ 10 or more and bases with quality 5 or more, and doesn't apply `--trim_OT`/`--trim_OB`, while rastair keeps reads with MAPQ 1 or more and bases with quality 10 or more, after those trims. With read-end trimming, methurator can count more CpGs than the rastair calls cover.
:::

### MultiQC

![MultiQC - FastQC sequence counts plot](images/mqc_fastqc_counts.png)

![MultiQC - FastQC mean quality scores plot](images/mqc_fastqc_quality.png)

![MultiQC - FastQC adapter content plot](images/mqc_fastqc_adapter.png)

:::note
With trimming, the MultiQC report has two FastQC sections: _FastQC (raw)_ for the input reads and _FastQC (trimmed)_ for the reads after Trim Galore. With `--skip_trimming` it has one, for the input reads. A `--multiqc_config` that sets its own `module_order` replaces the pipeline's, and with it the split into two sections.
:::

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
