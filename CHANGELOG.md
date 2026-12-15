# nf-core/methylseq

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v5.1.0dev

### Pipeline Updates

- ✨ Add `--genome hg38_analysisset` and `hg38_analysisset_lambda_pUC19` from nf-core/references, with the hidden `--references_base` ([#719](https://github.com/nf-core/methylseq/pull/719))
- ✨ Add `--fasta_dict`, set by `--genome`; otherwise `samtools dict` builds the sequence dictionary once ([#723](https://github.com/nf-core/methylseq/pull/723))

### Bug fixes & refactoring

- 🔧 nf-tests follow the template again: conda and singularity, CPU and GPU, on PRs to `master` only; local module and subworkflow tests included ([#724](https://github.com/nf-core/methylseq/pull/724))

## [v5.0.0](https://github.com/nf-core/methylseq/releases/tag/5.0.0) - Cabbage Hulk - [2026-12-07]

### Pipeline Updates

- ⚠️ **Breaking:** `--slamseq` now stops the run at launch, as Bismark 3.x has no SLAM-seq mode ([#679](https://github.com/nf-core/methylseq/pull/679))
- ✨ Add `--control_fasta` to align the first reads of each sample to spike-in controls that are not in the reference, and report their CpG, CHG and CHH methylation in the methylation summary, for `--aligner bismark` and `bismark_hisat` (not in Bismark's 5-Base/TAPS mode), with a warning for a sample with fewer than 100 reads aligned uniquely to the controls ([#394](https://github.com/nf-core/methylseq/issues/394))
- ✨ Add `--run_methylation_summary` and `--control_contigs` (which replaces the unreleased `--rastair2_control_contigs`) for a per-sample methylation summary of the MethylDackel, Bismark or rastair calls in MultiQC, with spike-in controls reported on their own ([#601](https://github.com/nf-core/methylseq/issues/601), [#673](https://github.com/nf-core/methylseq/pull/673))
- ✨ `--target_regions_file` takes a comma-separated list of BED files, and each panel gets its own filtered calls, Picard HsMetrics file, MultiQC section and (with `--run_methylation_summary` or `--control_contigs`) methylation summary, while riker uses their union ([#573](https://github.com/nf-core/methylseq/issues/573), [#675](https://github.com/nf-core/methylseq/pull/675))
- ✨ Add `--illumina_5base` for Illumina 5-Base libraries, and let `--aligner bismark` align and call 5-Base and TAPS data with bwa-mem3, so a config that sets `taps = true` without an aligner now runs Bismark's TAPS mode instead of stopping (see the [usage docs](https://nf-co.re/methylseq/usage#illumina-5-base-and-taps-rastair-or-bismark)) ([#619](https://github.com/nf-core/methylseq/issues/619), [#672](https://github.com/nf-core/methylseq/pull/672))
- ✨ `--unmapped` saves the unmapped read pairs in Bismark's 5-Base/TAPS mode (`--illumina_5base` or `--taps` with `--aligner bismark`) ([#683](https://github.com/nf-core/methylseq/pull/683), [#684](https://github.com/nf-core/methylseq/pull/684))
- ✨ Add `--with_umi` to mark duplicates with UMIs for `--aligner bwamem3`, using [fgumi](https://github.com/fulcrumgenomics/fgumi) `runall` and `dedup` ([#651](https://github.com/nf-core/methylseq/pull/651), [#692](https://github.com/nf-core/methylseq/pull/692), [#694](https://github.com/nf-core/methylseq/pull/694), [#695](https://github.com/nf-core/methylseq/pull/695))
- ✨ Extend `--with_umi` to `--aligner bwameth` and `bwamem` (`fgumi zipper` and `dedup`) and to the Bismark aligners, for RRBS too (`deduplicate_bismark --barcode`, one UMI mismatch unless `--umi_dedup_strategy identity`) ([#650](https://github.com/nf-core/methylseq/pull/650), [#689](https://github.com/nf-core/methylseq/pull/689), [#692](https://github.com/nf-core/methylseq/pull/692), [#694](https://github.com/nf-core/methylseq/pull/694), [#695](https://github.com/nf-core/methylseq/pull/695))
- 🔧 UMI tests use paired-end test reads with UMIs and known PCR copies (`testdata/umi` in nf-core/test-datasets), check that the copies are marked as duplicates on the bwa-mem3, bwa-meth, bwa-mem and Bismark routes, and run Bismark and bwa-mem3 with read-name UMIs ([#671](https://github.com/nf-core/methylseq/issues/671), [#715](https://github.com/nf-core/methylseq/pull/715), [nf-core/test-datasets#2421](https://github.com/nf-core/test-datasets/pull/2421))
- ✨ Add `--aligner bwamem3`: [bwa-mem3](https://github.com/fg-labs/bwa-mem3) 0.18.0 aligns TAPS (`--taps`) and directional bisulfite/EM-seq reads against a `bwa-mem3 index --meth --meth-only` index, built from `--fasta` or given with `--bwamem3_index` (see the [usage docs](https://nf-co.re/methylseq/usage#bwa-mem3-taps-and-bisulfite)) ([#638](https://github.com/nf-core/methylseq/pull/638), [#663](https://github.com/nf-core/methylseq/pull/663))
- ✨ Add `--taps_caller rastair2` to call SNVs, indels and CpG methylation with rastair version 2, which is free for non-commercial use only and needs `--accept_rastair2_license` (see the [usage docs](https://nf-co.re/methylseq/usage#rastair-version-2---taps_caller-rastair2)) ([#638](https://github.com/nf-core/methylseq/pull/638))
- ✨ Add `--rastair2_no_ml` and `--rastair2_ml_threshold` to call with rastair version 2's hard thresholds only, or set its machine learning score threshold ([#700](https://github.com/nf-core/methylseq/pull/700))
- ✨ rastair version 2 now reports CpGs only by default (`rastair call --cpgs-only`), with the same CpG calls in about two thirds of the time on rastair 2.2.0. `--rastair2_all_sites` reports every position, for variant calling ([#704](https://github.com/nf-core/methylseq/pull/704))
- 🔧 Give `RASTAIR2_CALL` 12 CPUs and 12 GB, `RASTAIR2_MBIAS` 2 CPUs and 4 GB, and `SAMTOOLS_FLAGSTAT` 4 CPUs, from a thread sweep on a mouse TAPS library ([#704](https://github.com/nf-core/methylseq/pull/704))
- 🔧 Give FastQC 2 CPUs and 8 GB instead of process_low's 12 GB ([#709](https://github.com/nf-core/methylseq/pull/709))
- ✨ Estimate TAPS read-end trims from each sample's M-bias for both rastair callers. `--trim_OT`/`--trim_OB` are now unset by default and, when set, replace the estimate: on earlier releases they never reached rastair, so a params file that sets them now changes the results (see the [usage docs](https://nf-co.re/methylseq/usage#taps-read-end-trimming-m-bias)) ([#638](https://github.com/nf-core/methylseq/pull/638))
- ⚠️ Warn when `--taps_caller rastair` (rastair 0.8) gets single-end samples, which it can't call ([#638](https://github.com/nf-core/methylseq/pull/638))
- ✨ `--run_targeted_sequencing` now supports TAPS data with `--taps_caller rastair2`: it filters the rastair version 2 CpG BED to the targets and runs Picard CollectHsMetrics with `--collecthsmetrics` ([#653](https://github.com/nf-core/methylseq/pull/653))
- ✨ `--run_targeted_sequencing` on TAPS data also works with `--taps_caller rastair` (rastair 0.8): it filters the rastair call output to the targets ([#666](https://github.com/nf-core/methylseq/pull/666))
- ⚠️ **Breaking:** `--taps` now defaults to `--aligner bwamem3` instead of Bismark; `--aligner bwameth` and `--aligner bwamem` still work with it ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🔧 Use the nf-core `fastq_align_dedup_bwamem3` and `bam_taps_conversion` subworkflows ([nf-core/modules#13640](https://github.com/nf-core/modules/pull/13640), [nf-core/modules#13641](https://github.com/nf-core/modules/pull/13641), [nf-core/modules#13678](https://github.com/nf-core/modules/pull/13678)) and update `fasta_index_methylseq` ([nf-core/modules#13622](https://github.com/nf-core/modules/pull/13622), [#638](https://github.com/nf-core/methylseq/pull/638))
- ✨ `--aligner bwamem3` marks duplicates by default with [dupblaster](https://github.com/fulcrumgenomics/dupblaster) 0.3.1 and sorts with [mako](https://github.com/fg-labs/mako) 0.1.8, instead of Picard MarkDuplicates (`--dedup_tool picard`), with a dupblaster table in MultiQC and `--dupblaster_sequencing_duplicates` for the sequencing (optical) duplicate split ([#643](https://github.com/nf-core/methylseq/issues/643), [#701](https://github.com/nf-core/methylseq/pull/701), [#705](https://github.com/nf-core/methylseq/pull/705))
- ⚠️ Warn when `--dedup_tool` or `--dupblaster_sequencing_duplicates` is set but not used: with `--with_umi`, `--skip_deduplication`, `--rrbs` without `--with_umi`, the Bismark aligners, or (for `--dupblaster_sequencing_duplicates`) `--dedup_tool picard` and the other bwa aligners ([#706](https://github.com/nf-core/methylseq/pull/706))
- ✨ Add `--run_methylsieve` to collect conversion and M-bias metrics with [methylsieve](https://github.com/fulcrumgenomics/methylsieve) 0.3.0 next to rastair on TAPS and 5-Base data ([#643](https://github.com/nf-core/methylseq/issues/643), [#674](https://github.com/nf-core/methylseq/pull/674))
- ✨ `--run_methylsieve` also reports conversion and M-bias for each `--target_regions_file` panel and `--control_contigs` contig, from the read pairs that overlap it, and puts the methylsieve metrics in MultiQC: a conversion table and a CpG M-bias plot for the whole BAM, each panel and each control ([#698](https://github.com/nf-core/methylseq/pull/698), [#707](https://github.com/nf-core/methylseq/pull/707))
- ✨ Add `--run_riker` to collect alignment, insert size, coverage and GC bias metrics, plus hybrid capture metrics with `--run_targeted_sequencing`, with [riker](https://github.com/fulcrumgenomics/riker) 0.5.0 in one pass over each final BAM file ([#645](https://github.com/nf-core/methylseq/pull/645))
- ✨ Add `-profile test_taps`: mouse TAPS reads against mm10 chr19 plus methylated and unmodified spike-ins ([nf-core/test-datasets#2370](https://github.com/nf-core/test-datasets/pull/2370), [#638](https://github.com/nf-core/methylseq/pull/638))
- 🔧 Sync the `bismark/*` modules so Bismark alignment uses intra-instance Bowtie 2/HISAT2 `-p` threading instead of the `--multicore` fork model; Bowtie 2 output is unchanged, but `--aligner bismark_hisat` results shift because HISAT2 is thread-count dependent ([#615](https://github.com/nf-core/methylseq/issues/615), [#622](https://github.com/nf-core/methylseq/pull/622))
- ⚠️ **Breaking:** Bismark aligns with a combined CT+GA index by default when the pipeline builds the index or the index has one, which with Bowtie 2 raises mapping efficiency by about 0.9 percentage points; `--combined_index false` aligns per strand (on Nextflow 26, in a params file; see `docs/usage.md`) ([#615](https://github.com/nf-core/methylseq/issues/615), [#616](https://github.com/nf-core/methylseq/pull/616), [#682](https://github.com/nf-core/methylseq/pull/682), [#710](https://github.com/nf-core/methylseq/pull/710))
- 🔧 Bismark alignment requests 32 GB of memory (was 72 GB), the methylation extractor requests `process_medium` resources (72 GB of memory with `--nomeseq`), deduplication runs up to 8 threads, and `--aligner bismark_hisat` runs HISAT2 with 12 threads per task whatever its CPUs, keeping 12 CPUs on a retry ([#682](https://github.com/nf-core/methylseq/pull/682), [#691](https://github.com/nf-core/methylseq/pull/691))
- 🔧 Update Bismark from 0.25.1 to 3.6.0, the Rust rewrite, and refresh the bismark, samtools, bwa, bwameth, methyldackel and parabricks modules; MAPQ with `--local_alignment` now follows the aligner's own normalisation (Bowtie 2 and HISAT2), Bowtie 2 alignment streams the converted reads to the aligner instead of writing temporary files, and an alignment task whose aligner runs out of memory is retried with more resources ([#610](https://github.com/nf-core/methylseq/pull/610), [#614](https://github.com/nf-core/methylseq/pull/614), [#660](https://github.com/nf-core/methylseq/pull/660), [#670](https://github.com/nf-core/methylseq/pull/670), [#681](https://github.com/nf-core/methylseq/pull/681), [#682](https://github.com/nf-core/methylseq/pull/682))
- 🔧 Update Trim Galore from 0.6.10 to 2.7.0, the Rust rewrite without Cutadapt and with bundled FastQC, whose trimming and FastQC outputs differ (including an R2 3' poly-G fix), so alignment, methylation and MultiQC results shift; trimmed FastQ is written at gzip level 2 (about a third smaller) and TRIMGALORE requests 12 CPUs and 4 GB, with FastQC on every TRIMGALORE CPU ([#617](https://github.com/nf-core/methylseq/pull/617), [nf-core/modules#13831](https://github.com/nf-core/modules/pull/13831), [#648](https://github.com/nf-core/methylseq/pull/648), [#682](https://github.com/nf-core/methylseq/pull/682), [#693](https://github.com/nf-core/methylseq/pull/693))
- 🔧 Add [methurator](https://vibtobilab.github.io/methurator/latest/) as an opt-in QC tool (`--run_methurator`) for both the Bismark and bwa-meth subworkflows ([#609](https://github.com/nf-core/methylseq/pull/609))
- ✨ `--run_methurator` now also runs on TAPS and Illumina 5-Base data (`--taps`, `--illumina_5base` or `--aligner bwamem`) with `--aligner bwamem`, `bwamem3` and `bwameth`, and in Bismark's 5-Base/TAPS mode: methurator only counts the reads covering each CpG, which the conversion doesn't change ([#697](https://github.com/nf-core/methylseq/pull/697))
- 🔧 Update the `bwameth/align` and `bwameth/index` modules to bwa-meth 0.2.10 (consistent read-name handling and FASTQ comment-tag propagation upstream) and samtools 1.25 ([#637](https://github.com/nf-core/methylseq/pull/637))
- 🔧 Update Parabricks to 4.8.0-1, samtools to 1.25 and Picard to 3.5.0, with the nf-core modules and subworkflows that use them; alignments are unchanged apart from the `MC` tag that Parabricks 4.8 `fq2bam` adds to unmapped reads with a mapped mate, while samtools `stats` output changes with samtools 1.25 ([#638](https://github.com/nf-core/methylseq/pull/638), [#641](https://github.com/nf-core/methylseq/pull/641))
- 🔄 Update template to nf-core/tools v4.2.2 (includes v4.1.0 and v4.2.1); minimum Nextflow version is now 25.10.4 and nf-schema is bumped to 2.7.3 ([#623](https://github.com/nf-core/methylseq/pull/623), [#634](https://github.com/nf-core/methylseq/pull/634), [#640](https://github.com/nf-core/methylseq/pull/640))
- 🔄 Merge the nf-core/tools v4.0.2 template; drops the Slack/Teams webhook notification feature (`imNotification`/`hook_url`) in line with the template ([#606](https://github.com/nf-core/methylseq/pull/606))
- ⚠️ **Breaking:** With trimming, Trim Galore writes the raw and trimmed FastQC reports (the raw ones now named `*_raw_fastqc`) and the FastQC process runs only with `--skip_trimming`; MultiQC shows them as FastQC (raw) and FastQC (trimmed) ([#657](https://github.com/nf-core/methylseq/pull/657))
- 🔧 Update MultiQC to 1.35, which reads Trim Galore's JSON reports ([#657](https://github.com/nf-core/methylseq/pull/657))
- ⚠️ `--skip_fastqc` now also skips Trim Galore's FastQC reports ([#657](https://github.com/nf-core/methylseq/pull/657))
- ✨ `--run_targeted_sequencing` also writes target-filtered Bismark coverage files (`*.targeted.cov`), and the targeted bedGraphs now keep CpGs that straddle a target boundary ([#604](https://github.com/nf-core/methylseq/pull/604))

### Bug fixes & refactoring

- 🐛 `--combined_index false|true` and `--local_alignment false` typed on the command line work on Nextflow 26, which passes them as text ([#708](https://github.com/nf-core/methylseq/pull/708))
- 🐛 `--methurator_minimum_coverage` accepts a single whole number such as `1` ([#696](https://github.com/nf-core/methylseq/pull/696))
- 🐛 `--run_methylsieve` no longer stops on duplicates with a supplementary alignment: the filter before methylsieve now also drops secondary and supplementary records ([#686](https://github.com/nf-core/methylseq/issues/686))
- 🐛 `--run_targeted_sequencing` keeps both strands of a CpG cut by a target edge and drops CpGs just outside a target, in bedGraphs and Bismark coverage files, and stops a bisulfite run when no target fits the FASTA ([#669](https://github.com/nf-core/methylseq/pull/669))
- 🐛 `--ignore_r2` and `--ignore_3prime_r2` now default to 0 for an R2 end that Trim Galore already handles (trimming presets, `--clip_r2`/`--three_prime_clip_r2`, `--rrbs`) instead of ignoring 2 more bp, so such paired-end runs gain R2 calls compared with 4.x, and `--rrbs --non_directional` now passes `--non_directional` to Trim Galore ([#647](https://github.com/nf-core/methylseq/issues/647), [#654](https://github.com/nf-core/methylseq/pull/654))
- 🐛 rastair 0.8 now calls each sample with its own M-bias trims: `bam_taps_conversion` paired BAMs and trims by arrival order, so a sample could be called with another sample's trims ([nf-core/modules#13785](https://github.com/nf-core/modules/pull/13785), [#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 `--collecthsmetrics` now runs Picard CollectHsMetrics: an empty GZI channel made the targeted analysis drop it ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 `--aligner bwamem` without GPU now emits the BAM index and samtools stats from alignment, so `--skip_deduplication` no longer leaves TAPS calling without input and MultiQC gets the samtools sections ([nf-core/modules#13786](https://github.com/nf-core/modules/pull/13786), [#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 `--rrbs` skips deduplication for `--aligner bwamem` and `bwamem3` too, as it already did for bismark and bwameth ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 `--taps` with `--aligner bismark_hisat` now stops with an error; it used to produce no methylation calls without saying why ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 `--aligner bwamem3` stops with an error on `--pbat`, `--non_directional`, `--zymo` or `--single_cell`, which it can't align. bwa-meth and rastair 0.8 warn that they ignore them, and rastair version 2 guesses read orientation for all of them ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 `--methyl_kit` with `--run_targeted_sequencing` (bwa-meth, bwa-mem3) stops with an error, since the targeted analysis needs the bedGraphs it replaces ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 `--run_targeted_sequencing` on TAPS data, and `--run_targeted_sequencing` without `--target_regions_file`, now stop at launch; they used to stop only once the workflow reached them, after index building had started ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 `--bwamem3_index` stops at launch with a clear message for an archive other than `.tar.gz`, a URL with a query string, or an index prefix with missing files ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 The large-genome memory warning for `--aligner bwamem3` without `--bwamem3_index` now also appears with `--genome`, and gives the memory the index build requests (about 175 GB for hg38) ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 rastair 0.8 stops with an error for a sample without a BAI or M-bias trims, instead of dropping it silently ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 The rastair version 2 MultiQC summary finds the BED columns by name and fails on a BED without them, skips samples with no covered CpG, caps the per-contig table at 50 contigs, formats numbers independently of the locale, and runs in a small gawk image instead of the rastair 2 image ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 Warn about options that have no effect in the current run instead of ignoring them silently (`--trim_OT/--trim_OB` and `--rastair2_mbias_region` outside TAPS or rastair version 2, `--collecthsmetrics` without targeted sequencing, `--bamqc_regions_file` without Qualimap, and an index option for another aligner, such as `--bwamem_index` with `--aligner bwamem3`) ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 Publishing: `bismark_hisat` coverage2cytosine and targeted outputs go to `bismark_hisat/` instead of `bismark/` or `methyldackel/`; GPU `--aligner bwamem` no longer publishes the raw Parabricks BAMs to `parabricks/` (only with `--save_align_intermeds`, under `alignments/`) or stray indexes to `deduplicated/` ([#638](https://github.com/nf-core/methylseq/pull/638))
- 📖 Update the README metro map for 5.0.0: UMIs, Bismark's bwa-mem3 mode, spike-in controls, methylsieve, the methylation summary, targeted analysis on TAPS, riker, dupblaster and mako. The map's source moves to `assets/metro_map.mmd`, which renders light, dark and animated versions; the custom logo PNGs, overwritten by a template update, are restored ([#688](https://github.com/nf-core/methylseq/pull/688))
- 📖 Fix the swapped `--ignore_3prime_r1`/`--ignore_3prime_r2` help texts, the bwa-mem/bwa-mem3 alignment outputs in `docs/output.md`, and the TAPS aligner advice in `docs/usage.md`; the `index_downloads` test now really uses a pre-built HISAT2 index ([#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 `bwameth/align` no longer writes the FASTA link into the staged index, which concurrent tasks share and may be read-only; the local patch is replaced by the nf-core module ([nf-core/modules#13642](https://github.com/nf-core/modules/pull/13642), [#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 Make `.hooks/block_pipeline_outdir.sh` executable again (as in the nf-core template); the template sync dropped the bit, so the `block-pipeline-outdir` pre-commit hook failed on every commit ([#639](https://github.com/nf-core/methylseq/pull/639))
- 🐛 The software versions list every tool of a process (for example bwa-mem3 and samtools for `BWAMEM3_MEM`, bwa-meth and samtools for `BWAMETH_ALIGN`); each tool was written as its own copy of the process key, so only the last one was kept ([#638](https://github.com/nf-core/methylseq/pull/638), [#644](https://github.com/nf-core/methylseq/pull/644))
- 🐛 rastair version 2 calls a sample without M-bias trims when its M-bias region only has reads from one strand, instead of failing on an empty `--nOB` (local patch to `rastair2/call` from [nf-core/modules#13820](https://github.com/nf-core/modules/pull/13820)) ([#638](https://github.com/nf-core/methylseq/pull/638), [#644](https://github.com/nf-core/methylseq/pull/644))
- 🐛 rastair version 2 M-bias trims count soft-clipped bases, as `rastair call --nOT/--nOB` applies them: `rastair per-read` now runs with `--count-clipped` ([#699](https://github.com/nf-core/methylseq/pull/699))
- 🐛 `bam_taps_conversion` combines one FASTA with one index, instead of every per-sample copy with every other, which grew with the square of the number of samples ([nf-core/modules#13821](https://github.com/nf-core/modules/pull/13821), [#638](https://github.com/nf-core/methylseq/pull/638), [#644](https://github.com/nf-core/methylseq/pull/644))
- 🐛 The rastair version 2 MultiQC summary leaves organelles, decoys and EBV out of the genome-wide figures, recognises fly, worm and yeast chromosome names and Ensembl/NCBI unplaced contigs, logs the contigs it used, and picks the 50 contigs for the per-contig table in linear time. A sample whose only covered CpGs are on organelles or controls now gets no General Statistics row instead of the controls' methylation ([#638](https://github.com/nf-core/methylseq/pull/638), [#644](https://github.com/nf-core/methylseq/pull/644))
- 📖 Explain that `--taps` set in a config file or profile doesn't change the default aligner, and that several `--rastair2_mbias_region` contigs use the trims from the longest; the large-genome warning estimates the uncompressed size of a gzipped FASTA ([#638](https://github.com/nf-core/methylseq/pull/638), [#644](https://github.com/nf-core/methylseq/pull/644))
- 🐛 Run Preseq on the pre-deduplication BAM for `--aligner bismark` / `bismark_hisat`; it was given the deduplicated BAM. The `fastq_align_dedup_bismark` subworkflow now emits the raw aligned BAM (`bam_aligned`, from [nf-core/modules#13643](https://github.com/nf-core/modules/pull/13643)), which is sorted by `SAMTOOLS_SORT_PRESEQ` before Preseq ([#632](https://github.com/nf-core/methylseq/issues/632), [#633](https://github.com/nf-core/methylseq/pull/633))
- 🐛 Remove the `aws_batch` profile, which referenced a deleted config file and broke config parsing (and linting) on recent Nextflow versions ([#610](https://github.com/nf-core/methylseq/pull/610))
- 🐛 Fix `RASTAIR_MBIASPARSER` strict-parser error: the rastair 0.8 modules are updated to nf-core master, which quotes the `env()` outputs and reports versions through topic channels (the local patch is dropped); the pipeline now lints cleanly under Nextflow's strict parser (≥25.10) ([#618](https://github.com/nf-core/methylseq/pull/618), [#638](https://github.com/nf-core/methylseq/pull/638))
- 🐛 Stop at launch when `--relax_mismatches` is combined with `--local_alignment` for `--aligner bismark`, which Bowtie 2 rejects ([#472](https://github.com/nf-core/methylseq/issues/472), [#646](https://github.com/nf-core/methylseq/pull/646))
- 🐛 Fix the unmapped-read file names in `docs/output.md` and test `--unmapped` ([#595](https://github.com/nf-core/methylseq/issues/595), [#646](https://github.com/nf-core/methylseq/pull/646))
- 📖 The trimming preset table in the parameter docs gives 10 bp for `--zymo` 5' R2 clipping, as the pipeline applies, and lists `--em_seq` ([#591](https://github.com/nf-core/methylseq/issues/591), [#655](https://github.com/nf-core/methylseq/pull/655))
- 🐛 A filled-in samplesheet `genome` column stops the run saying the column isn't used, instead of "Invalid reference genome name" ([#587](https://github.com/nf-core/methylseq/issues/587), [#656](https://github.com/nf-core/methylseq/pull/656))
- 🐛 Stop at launch when there is no reference FASTA from `--fasta` or `--genome`, even with a pre-built index, instead of finishing without aligning anything ([#589](https://github.com/nf-core/methylseq/issues/589), [#588](https://github.com/nf-core/methylseq/issues/588), [#658](https://github.com/nf-core/methylseq/pull/658))
- 📖 The `--input` help names the samplesheet columns and links to the methylseq usage docs ([#662](https://github.com/nf-core/methylseq/pull/662))
- 🐛 `--aligner bwamem3` aligns with a fixed batch size (`-K 150000000`), so its output no longer depends on `task.cpus` ([#668](https://github.com/nf-core/methylseq/pull/668))
- 📖 The bwa-mem3 index docs give bwa-mem3's memory estimate for hg38 (about 144 GiB) and say a `process.resourceLimits` cap at or above it still builds the index, while one below it makes the build fail ([#668](https://github.com/nf-core/methylseq/pull/668))
- 🐛 The methods text cites Picard only when it runs ([#671](https://github.com/nf-core/methylseq/issues/671), [#692](https://github.com/nf-core/methylseq/pull/692))

## [v4.2.0](https://github.com/nf-core/methylseq/releases/tag/4.2.0) - [2025-12-05]

### Bug fixes & refactoring

- 🐛 Fix error in `picard_bedtointervallist.config` [#566](https://github.com/nf-core/methylseq/pull/566)
- 🐛 Fix error when using --aligner bwameth with samtools sort, the output bams will be labeled with prefix "${meta.id}.deduplicated.sorted" and published in the deduplication folder [#580](https://github.com/nf-core/methylseq/pull/581)
- 🐛 Fix publishing of bam files in the alignments folder when using --skip_deduplication or --rrbs [#579](https://github.com/nf-core/methylseq/pull/583)
- 🔧 Update Bismark to v0.25.1 [#569](https://github.com/nf-core/methylseq/pull/569)
- 🔧 Update MultiQC module

### Pipeline Updates

- ✨ Added TAPS (TET-assisted pyridine borane sequencing) analysis workflow [#574](https://github.com/nf-core/methylseq/pull/574)
  - Added rastair modules
  - Removed methyldackel modules from fastq_align_dedup_bwameth subworkflow
  - Added bam_methyldackel subworkflow which runs methyldackel modules
  - Added fasta_index_methylseq subworkflow which indexes genomes for bismark, bwa-meth or bwa mem
  - Added bam_taps_conversion to run rastair modules for TAPS data
  - Added fastq_align_dedup_bwamem subworkflow to run bwa mem (+ gpu parabricks), dedup and run stats
  - Updated bismark modules
- 🔄 Updated template to nf-core/tools v3.5.1 [#577](https://github.com/nf-core/methylseq/pull/577)

### Testing Updates

- 🧪 Updated nf-test GPU configuration

## [v4.1.0](https://github.com/nf-core/methylseq/releases/tag/4.1.0) - [2025-08-10]

### Bug fixes & refactoring

- 🐛 Fix bug where fastqc output is added to multiqc_ch twice [#546](https://github.com/nf-core/methylseq/pull/554)
- 🐛 Fix broken doc links [#547](https://github.com/nf-core/methylseq/pull/554)
- 🐛 Update bwameth container to fix bwa-mem2 install [#550](https://github.com/nf-core/methylseq/pull/554)

### Pipeline Updates

- ✨ Add `--use_mem2` parameter to enable BWA-MEM2 algorithm for BWA-Meth indexing and alignment (https://github.com/nf-core/methylseq/pull/561)
  - 🔄 Updated BWA-Meth modules to support BWA-MEM2 indexing with `use_mem2` parameter
  - 🔄 Updated `fasta_index_bismark_bwameth` subworkflow to pass `use_mem2` parameter to BWA-Meth indexing
- 🔄 Updated template to nf-core/tools v3.3.2 [#549](https://github.com/nf-core/methylseq/pull/549)
- 🔄 modules update [#550](https://github.com/nf-core/methylseq/pull/554)
- 🔧 Raised Nextflow version requirement to `24.10.5` [#549](https://github.com/nf-core/methylseq/pull/554)
- 🔧 Add GitHub Actions CI for GPU tests snapshot update (https://github.com/nf-core/methylseq/pull/554)
- 🔧 Update AWS megatests workflow to use new CE org variables (https://github.com/nf-core/methylseq/pull/553)
- 🔧 Add wave to ARM Megatests (https://github.com/nf-core/methylseq/pull/556)

### Testing Updates

- Add new test for BWA-MEM2 indexing and alignment

## [v4.0.0](https://github.com/nf-core/methylseq/releases/tag/4.0.0) - [2025-07-04]

### Bug fixes & refactoring

- 🔙 Reverted PR #523 which changes subworkflows directly in the pipeline.
- 🔄 Updated template to nf-core/tools v3.2.0 [#504](https://github.com/nf-core/methylseq/pull/504)
- 🔄 Updated template to nf-core/tools v3.3.1 [#538](https://github.com/nf-core/methylseq/pull/538)
- 🐛 bumped the minimum for `PARABRICKS_FQ2BAMMETH` to 100.GB as suggested by the docs [#528](https://github.com/nf-core/methylseq/issues/528)
- 🐛 fix parabricks/fq2bammeth failure on AWS Batch like executors where symlinks don't exist [#536](https://github.com/nf-core/methylseq/issues/536)
- 🔧 FASTA Index Subworkflow Refactoring - remove implicit params [#539](https://github.com/nf-core/methylseq/pull/539)
- 🔧 Improved channel handling for FASTA files with better branching logic for gzipped vs unzipped files [#539](https://github.com/nf-core/methylseq/pull/539)
- 🔧 Refactored input handling to use channels instead of direct file paths [#539](https://github.com/nf-core/methylseq/pull/539)
- 🔧 Updated multiple nf-core modules to latest versions [#539](https://github.com/nf-core/methylseq/pull/539)
- 🔧 Fix workflow versions collection and improve conditional logic for FastQC and MultiQC execution [#539](https://github.com/nf-core/methylseq/pull/539)

### Pipeline Updates

- ✨ Add `--run_targeted_sequencing` to enable further analysis of targeted methylation experiments [#511](https://github.com/nf-core/methylseq/pull/516)
- 🔧 Add `--all_contexts` param in bwameth workflow [#460](https://github.com/nf-core/methylseq/pull/516)
- 🔧 Add `--merge_context` param in bwameth workflow [#460](https://github.com/nf-core/methylseq/pull/516)
- 🔧 Decouple `--merge_non_CpG` from `--comprehensive` in Bismark's workflow [#388](https://github.com/nf-core/methylseq/pull/516)
- 🔧 Removed `--comprehensive` parameter from the `bwameth` workflow [#511](https://github.com/nf-core/methylseq/pull/516)
- 🔧 Install `bedtools/intersect` module from nf-core/modules
- 🔧 Install `picard/collecthsmetrics` module from nf-core/modules
- 🔧 Added new flag `skip_trimming_presets` to overwrite any preset trimming options [#560](https://github.com/nf-core/methylseq/pull/506)
- 🔧 Update `--pbat` trimming options to 8|8|8|8 [#560](https://github.com/nf-core/methylseq/pull/506)
- 🔄 Removed `--cegx` and `--epignome` preset trimming options (kits discontinued) [#560](https://github.com/nf-core/methylseq/pull/506)
- 🔧 Removed parameter `use_gpu`. Adding the `gpu` profile with `--profile gpu` is adequate to activate the GPU-based pathways [#520](https://github.com/nf-core/methylseq/pull/520)
- ✨ Targeted Sequencing subworkflow with improved parameter handling and region-specific analysis capabilities [#539](https://github.com/nf-core/methylseq/pull/539)
- ✨ Added `--collecthsmetrics` parameter to allow collection of Picard HS metrics [#539](https://github.com/nf-core/methylseq/pull/539)
- ✨ Added `--skip_fastqc` parameter to allow skipping FastQC quality control step [#539](https://github.com/nf-core/methylseq/pull/539)
- ✨ Added `--skip_multiqc` parameter to allow skipping MultiQC quality control step [#539](https://github.com/nf-core/methylseq/pull/539)

### Testing Updates

- 🧪 Test Suite Consolidation - Removed 19 individual test files and replaced comprehensive test suites [#539](https://github.com/nf-core/methylseq/pull/539)
- 🧪 Created `bismark_variants.nf.test` for comprehensive Bismark testing [#539](https://github.com/nf-core/methylseq/pull/539)
- 🧪 Created `bismark_hisat_variants.nf.test` for comprehensive Bismark testing [#539](https://github.com/nf-core/methylseq/pull/539)
- 🧪 Created `bwameth_variants.nf.test` for comprehensive Bwameth testing [#539](https://github.com/nf-core/methylseq/pull/539)
- 🧪 Added `targeted_sequencing_variants.nf.test` for targeted sequencing workflow testing [#539](https://github.com/nf-core/methylseq/pull/539)
- 🧪 Added `index_downloads.nf.test` for testing index download scenarios [#539](https://github.com/nf-core/methylseq/pull/539)

## [v3.0.0](https://github.com/nf-core/methylseq/releases/tag/3.0.0) - [2024-12-16]

### Bug fixes & refactoring

- 🐛 fix fasta gunzip output [#462](https://github.com/nf-core/methylseq/pull/457)
- 🐛 fix `bismark/align` not resuming from cache [#461](https://github.com/nf-core/methylseq/pull/457)
- 🐛 uncompressed files won't be saved (https://github.com/nf-core/methylseq/pull/474)
- Updated `conf/modules/samtools_index.config` publishDir configuration to dynamically enable `.bai` file publishing based on whether deduplication is skipped (`--skip_dedup` parameter). This publishing of index files now happens by default as compared to previous, when with `--save_align_intermeds` param.
- 🔄 Updated template to nf-core/tools v3.1.0 [#490](https://github.com/nf-core/methylseq/pull/490)

> Note: `bwameth/align` module still needs fixing for not resuming from cache. So, its cache has been made **`lenient`** (Minimal input file metadata (name and size only) are included in the cache keys) in its [config](./conf/modules/bwameth_align.config). This strategy provides a workaround for caching invalidation by current `bwameth/align` module requirement to touch the index files before alignment. An issue we hope to have fixed in a release soon.

### Pipeline Updates

- 🔧 Install `fastq_align_dedup_bismark` subworkflow from nf-core/subworkflows [#453](https://github.com/nf-core/methylseq/pull/457)
- 🔧 Install `fasta_index_bismark_bwameth` subworkflow from nf-core/subworkflows [#466](https://github.com/nf-core/methylseq/pull/468)
- 🔧 Install `fastq_align_dedup_bwameth` subworkflow from nf-core/subworkflows & introduce `use_gpu` param [#467](https://github.com/nf-core/methylseq/pull/475)
- 🔧 Re-organise & split `conf/modules.config` to `conf/modules/` & `conf/subworkflows/` individual named configs [#459](https://github.com/nf-core/methylseq/pull/469)
- 🔧 `run_preseq` param + skip preseq/lcextrap module by default [#458](https://github.com/nf-core/methylseq/pull/470)
- 🔧 `run_qualimap` param + skip qualimap module by default [#367](https://github.com/nf-core/methylseq/pull/471)
- 🔧 Raised Nextflow version requirement to `24.10.2`
- 🔧 Add CI support for pipeline-level bwameth GPU Tests [#481](https://github.com/nf-core/methylseq/pull/478)
- 🔧 create a test for samplesheet with technical replicates [#477](https://github.com/nf-core/methylseq/pull/486)
- 🔧 Update README, docs/usage and docs/output docs [#487](https://github.com/nf-core/methylseq/pull/489)
- 🔧 Add Bisulfite Sequencing & Three-Base Aligners primer doc [#405](https://github.com/nf-core/methylseq/pull/494)

## [v2.7.1](https://github.com/nf-core/methylseq/releases/tag/2.7.1) - [2024-10-27]

### Bug fixes & refactoring

- 🐛 fix fasta symlink in bismark & bwameth align modules [#448](https://github.com/nf-core/methylseq/pull/448)

### Pipeline Updates

## [v2.7.0](https://github.com/nf-core/methylseq/releases/tag/2.7.0) - [2024-10-25]

### Bug fixes & refactoring

- 🔄 Updated template to nf-core/tools v2.12 [#377](https://github.com/nf-core/methylseq/pull/377)
- 🔄 Updated template to nf-core/tools v2.13 [#380](https://github.com/nf-core/methylseq/pull/380)
- 🔄 Updated template to nf-core/tools v2.13.1 [#384](https://github.com/nf-core/methylseq/pull/384)
- 🔄 Updated template to nf-core/tools v2.14.1 [#399](https://github.com/nf-core/methylseq/pull/399)
- 🔄 Updated template to nf-core/tools v3.0.2 [#426](https://github.com/nf-core/methylseq/pull/426)
- 🐛 fix sample/replicate merge [#401](https://github.com/nf-core/methylseq/pull/401)
- 🐛 fix fasta reference usage [#403](https://github.com/nf-core/methylseq/pull/403)
- 🐛 fix missing type field in nextflow_schema.json (issue-#361) [#417](https://github.com/nf-core/methylseq/pull/417)
- 🐛 fix samtools sort overwrites (issue-#328) [#414](https://github.com/nf-core/methylseq/pull/414)
- 🐛 fix bwameth pipeline skipping all bwameth steps when --fasta, --fasta_index, and --bwa_meth_index are provided. (issue-#396) [#414](https://github.com/nf-core/methylseq/pull/414)
- 🐛 fix typo in samplesheet in README and usage doc (issue-#391) [#414](https://github.com/nf-core/methylseq/pull/418)
- 🐛 stage fasta separately from the index folders for bismark & bwameth. Fixes issue with using a local copy of fasta (issue-#305) [#428](https://github.com/nf-core/methylseq/pull/428)
- 🐛 fix bismark, bwameth align modules + other module updates + update snaps [#432](https://github.com/nf-core/methylseq/pull/432)

### Pipeline Updates

- 🔧 Updated nf-core modules for preseq [#390](https://github.com/nf-core/methylseq/pull/390)
- 🔧 Added new trimgalore length_trim param [#416](https://github.com/nf-core/methylseq/pull/416)
- 🔧 Updated nf-core modules [#414](https://github.com/nf-core/methylseq/pull/414)
- 🔧 Updated nf-core sub-workflows [#414](https://github.com/nf-core/methylseq/pull/414)
- 🔧 Removed `conf/modules.config` and introduce separate `nextflow.config` [#414](https://github.com/nf-core/methylseq/pull/414)
- 🔧 Added sub-workflow & pipeline level nf-tests [#414](https://github.com/nf-core/methylseq/pull/414)
- 🔧 Pipeline metro map added by @Shaun-Regenbaum , @FelixKrueger , @ewels [#438](https://github.com/nf-core/methylseq/pull/438)
- 🔧 Add Bismark HISAT2 index to igenomes [#444](https://github.com/nf-core/methylseq/pull/444)

## [v2.6.0](https://github.com/nf-core/methylseq/releases/tag/2.6.0) - 2024-01-05

### Bug fixes & refactoring

- 🛠 Copy methylKit-compatible files to publishDir [#357](https://github.com/nf-core/methylseq/pull/357)
- 🐛 fix `ignore_r1` and `ignore_3prime_r1` variable expansion [#359](https://github.com/nf-core/methylseq/pull/359)

## [v2.5.0](https://github.com/nf-core/methylseq/releases/tag/2.5.0) - 2023-10-18

### Pipeline Updates

- 🔄 Updated template to nf-core/tools v2.9
- 🔄 Updated template to nf-core/tools v2.10
- 🔧 Updated nf-core modules for FastQC, samtools sort, samtools flagstat
  - ❌ Removes problematic `-m` memory assignment for samtools sort [#81](https://github.com/nf-core/methylseq/issues/81)
- 🧾 Use `fromSamplesheet` from nf-validation [#341](https://github.com/nf-core/methylseq/pull/341)
- 🚀 Update Maintainers and add CODEOWNERS [#345](https://github.com/nf-core/methylseq/pull/345)
- ⚙️ Update schema to utilize exists and add more patterns [#342](https://github.com/nf-core/methylseq/pull/342)
- 📁 Support pipeline-specific configs [#343](https://github.com/nf-core/methylseq/pull/343)

### Bug fixes & refactoring

- 🛠️ Added publishing of coverage (`*cov.gz`) files for NOMe-seq filtered reads for `coverage2cytosine`
- 🛠️ Wrong display values for "zymo" and "em_seq" presets on help page [#335](https://github.com/nf-core/methylseq/pull/335)
- 📚 Use new Citation tools functions [#336](https://github.com/nf-core/methylseq/issues/336)

## [v2.4.0](https://github.com/nf-core/methylseq/releases/tag/2.4.0) - 2023-06-02

### Pipeline Updates

- Updated template to nf-core/tools v2.8
- Add `--bamqc_regions_file` parameter for targeted methylation sequencing data #302
- ✨ Add NF-TEST tests and snapshots for the pipeline test profile #310

### Bug fixes & refactoring

- 🛠️ update index file channels to explicit value channels #310
- 🐛 fix `params.test_data_base` in test and test_full configs #310
- 🤖 GitHub Actions CI - pull_request to `dev` tests with NXF_VER `latest-everything` #310
- 🤖 GitHub Actions CI - pull_request to `master` tests with NXF_VER `22.10.1` & `latest-everything` #310
- 🤖 GitHub Actions CI - `fail-fast` set to false #310
- 🐛 get to the bottom of index tests #278
- ✨ Support for Bismark methylation extraction `ignore` and `ignore_3prime` parameters when `ignore_r1` or `ignore_3prime_r1` are greater than 0. #322
- 🛠️ rename `ignore` -> `ignore_r1` and `ignore_3prime` -> `ignore_3prime_r1` params #322
- 🐛 fix `ignore_3prime_r2` param #299
- 🐛 removed unused directory #297

## [v2.3.0](https://github.com/nf-core/methylseq/releases/tag/2.3.0) - 2022-12-16

### Pipeline Updates

- ⚙️ Dramatically increase the default process time config requests for Bismark and bwa meth alignment
- ✨ Add a `tower.yml` file to enable Reports in Nextflow Tower
- 🤖 GitHub Actions CI - download the test data prior to running tests

### Bug fixes & refactoring

- 🧹 Refactor genome indices preparation into a separate workflow
- 🧹 Refactor subworkflow logic out of alignment subworkflows, for later sharing
- 🐛 Fix a bug with using a local genome reference FASTA file
- 🐛 Fix a bunch of problems in the CI tests using nf-test ([#279](https://github.com/nf-core/methylseq/pull/279))

## [v2.2.0](https://github.com/nf-core/methylseq/releases/tag/2.2.0) - 2022-11-29

### Pipeline Updates

- ✨ Updated the `bismark2summary` step so that it no longer stages the aligned BAM files into the working directory ([#268](https://github.com/nf-core/methylseq/pull/268))
  - Should be much faster / cheaper for running on the cloud.
- ✨ Added ability to merge FastQ files based on shared IDs in sample sheet ([#272](https://github.com/nf-core/methylseq/pull/272))

### Bug fixes & refactoring

- 🐛 Fixed typo in parameter handling for input reference indices ([#263](https://github.com/nf-core/methylseq/issues/263))
- 🧹 Removed orphaned `--bismark_align_cpu_per_multicore` and `--bismark_align_cpu_per_multicore` parameters.
  - Multi-core usage for Bismark alignment is now automatically set. If you would like to overwrite this, you can do so by setting `ext.args` for the process in a custom config.
- 🧹 Removed duplicate option `--coverage2cytosine` ([#273](https://github.com/nf-core/methylseq/issues/273))
  - Use the existing option `--cytosine_report` to launch the new `COVERAGE2CYTOSINE` process.
  - Removed option `--cytosine_report genome_index` from the Bismark methylation extractor.

## [v2.1.0](https://github.com/nf-core/methylseq/releases/tag/2.1.0) - 2022-11-10

### Pipeline Updates

- ✨ Added option to run the Bismark `coverage2cytosine` script using the `--coverage2cytosine` and `--nomeseq` parameters.
- 🐛 Fixed bad bug where trimming presets were not being applied ([#261](https://github.com/nf-core/methylseq/pull/261))

### Software Updates

- Update Bismark v0.23.0 to v0.24.0

## [v2.0.0](https://github.com/nf-core/methylseq/releases/tag/2.0.0) - 2022-11-09

### Pipeline Updates

Major pipeline rewrite to use DSL2 with shared [nf-core/modules](https://github.com/nf-core/modules).

> **Warning**: Breaking change! ⚠️

The pipeline now requires a sample sheet to be passed to the pipeline with `--input`:

| sample | fastq_1 | fastq_2 | genome |
| ------ | ------- | ------- | ------ |

See an example [here](https://github.com/nf-core/test-datasets/blob/methylseq/samplesheet.csv)

> **Note**: The `genome` column is not yet used but will give the ability to map to multiple genomes in a single run in a future release. See [#181](https://github.com/nf-core/methylseq/issues/181).

Supplying the reference geneome with `--genome` as before works as usual.

### Software Updates

Major updates in commands and software versions for nearly every tool.

Please treat this new version with a little more care than usual and let us know if you find any problems!

## [v1.6.1](https://github.com/nf-core/methylseq/releases/tag/1.6.1) - 2021-05-08

### Pipeline Updates

- Added new config profile to run minimal test paired-end dataset, with `-profile test_paired`. Added to the CI tests.

### Bug fixes

- Fixed silent bug in Bismark alignment command that had no effect on the output ([#210](https://github.com/nf-core/methylseq/issues/210))

### Software updates

- Picard `2.25.1` > `2.25.4`
- MultiQC `1.10` > `1.10.1`

## [v1.6](https://github.com/nf-core/methylseq/releases/tag/1.6) - 2021-03-26

**:warning: Breaking change!**

In line with a standardisation change across all of nf-core, we have changed the main parameter name for supplying files to the pipeline.
In this release, please use `--input` instead of `--reads`.
The parameter still works in the same way as before.

### Pipeline Updates

- Increased resources for `fastqc` process ([#143](https://github.com/nf-core/methylseq/issues/143))
- Raised Nextflow version requirement to `20.07.1`
- Updated template to nf-core/tools 1.13.3
- Renamed `--reads` to `--input`
- Added new `--maxins` and `--minins` parameters to pass on to Bismark
- New `--em_seq` preset
  - Sets `bismark_maxins = 1000`, `clip_r1 = 8`, `clip_r2 = 8`, `three_prime_clip_r1 = 8`, `three_prime_clip_r2 = 8`
- New `--publish_dir_mode` parameter to customise results folder behaviour
- Fix bug on AWS for `bismark_hisat` known splice file ([#177](https://github.com/nf-core/methylseq/issues/177))
- Moved parameter documentation into new `nextflow_schema.json` file
  - This improves web documentation and enables `nf-core launch` functionality. See <https://nf-co.re/launch?pipeline=methylseq>
- Added a `-profile test_full` config for running the pipeline with a full-size test dataset
  - See [the config file](https://github.com/nf-core/methylseq/blob/dev/conf/test_full.config) for details
  - This will be used for automated release tests on AWS, results browsable on the website

### Software updates

- Python base `3.7.3` > `3.8.8`
- markdown `3.1.1` > `3.3.4`
- pymdown-extensions `6.0` > `8.1.1`
- pygments `2.6.1` > `2.8.1`
- pigz `2.3.4` > `2.6`
- samtools `1.9` > `1.11`
- TrimGalore! `0.6.5` > `0.6.6`
- Bowtie2 `2.3.5` > `2.4.2`
- Hisat2 `2.2.0` > `2.2.1`
- Bismark `0.22.3` > `0.23.0`
- Picard `2.22.2` > `2.25.1`
- MethylDackel `0.5.0` > `0.5.2`
- MultiQC `1.8` > `1.10`

## [v1.5](https://github.com/nf-core/methylseq/releases/tag/1.5) - 2020-04-09

### New features

- Added multicore support for `TrimGalore!`
- Improved the multicore support for Bismark methXtract for more parallelisation ([#121](https://github.com/nf-core/methylseq/issues/121))
- Added `--cytosine_report` option to tell Bismark to give reports for all cytosines in the genome.
- Added options `--bismark_align_cpu_per_multicore` and `--bismark_align_cpu_per_multicore` to customise how Bismark align `--multicore` is decided ([#124](https://github.com/nf-core/methylseq/issues/124))
  The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
  and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

### Software updates

- _New_: pigz `2.3.4`
- Python base `2.7` > `3.7.3`
- FastQC `0.11.8` > `0.11.9`
- TrimGalore! `0.6.4` > `0.6.5`
- HiSAT2 `2.1.0` > `2.2.0`
- Bismark `0.22.2` > `0.22.3`
- Qualimap `2.2.2c` > `2.2.2d`
- Picard `2.21.3` > `2.22.2`
- MethylDackel `0.4.0` > `0.5.0`
- MultiQC `1.7` > `1.8`

### Pipeline Updates

- Fixed bug where the iGenomes config was loaded after the references were set ([#121](https://github.com/nf-core/methylseq/issues/121))
- Removed awsbatch config profile because it is now served by [nf-core/configs](https://github.com/nf-core/configs)
- Tidied up the summary log messages when starting the pipeline
  - Fewer messages saying what you're _not_ doing, sanitised the order of some logs and removed a few things
- Slightly refactored the code for trimming parameters
- Updated template to tools 1.9

### Bug fixes

- Fixed error where MethylDackel would consume the Nextflow channels and not work with more than one sample [#140](https://github.com/nf-core/methylseq/issues/140)

## [v1.4](https://github.com/nf-core/methylseq/releases/tag/1.4) - 2019-11-19

### New features

- Changed all parameter names to `snake_case`
- Added `--local_alignment` option to run Bismark with the `--local` flag to allow soft-clipping of reads.
- Added support for bismark's [SLAM-seq mode](https://github.com/FelixKrueger/Bismark/blob/master/CHANGELOG.md#slam-seq-mode)
- Added support for running bismark with HISAT2 as an aligner option [#85](https://github.com/nf-core/methylseq/issues/85)
- Added support for centralized configuration profiles [nf-core/configs](https://github.com/nf-core/configs)
- Add `--meth_cutoff` parameter to change default for `bismark_methylation_extractor`
  - eg. use `--meth_cutoff 5` on the command line or `params.meth_cutoff = 5` to require 5 overlapping reads to call a methylation site.
- Added `--methyl_kit` option to run MethylDackel with the `--methylKit` flag, producing output suitable for the methylKit R package.

### Software updates

- _new dependency_: hisat2 `2.1.0`
- _new dependency_: r-markdown `1.1`
- TrimGalore! `0.5.0` > `0.6.4`
- Bismark `0.20.0` > `0.22.2`
- Bowtie2 `2.3.4.3` > `2.3.5`
- Picard `2.18.21` > `2.21.3`
- Qualimap `2.2.2b` > `2.2.2c`
- MethylDackel `0.3.0` > `0.4.0`

### Pipeline updates

- Keep memory in GB for samtools, to avoid problems with unit conversion ([#99](https://github.com/nf-core/methylseq/issues/99))
- Changed `params.container` for `process.container`
- Synchronised with version 1.7 of the nf-core/tools template

### Bug fixes

- Fixed a bug that caused conda dependencies to be resolved very slowly
- Allowed some spare memory in the samtools sort steps, avoiding crashes for some users ([#81](https://github.com/nf-core/methylseq/issues/81))

## [v1.3](https://github.com/nf-core/methylseq/releases/tag/1.3) - 2019-02-01

### New features

- Added [preseq](http://smithlabresearch.org/software/preseq/) analysis to calculate sample complexity.
  - This new step can help decide sufficient sequencing depth has been reached.

### Bug fixes

- Fixed new bug that meant pipeline only worked with one sample at a time [#66](https://github.com/nf-core/methylseq/issues/66)
  - Introduced in previous release. TrimGalore onwards would only process one sample.

## [v1.2](https://github.com/nf-core/methylseq/releases/tag/1.2) - 2019-01-02

### New features

- Trim 9bp from both ends of both reads for PBAT mode.
- Save `where_are_my_files.txt` to results directory to inform the user about missing intermediate files [#42](https://github.com/nf-core/methylseq/issues/42)

### Software updates

- Fastqc `0.11.7` > `0.11.8`
- Bowtie2 `2.3.4.2` > `2.3.4.3`
- Bismark `0.19.1` > `0.20.0`
- Qualimap `2.2.2a` > `2.2.2b`
- Picard `2.18.11` > `2.18.21`
- MultiQC `1.6` > `1.7`

### Bug fixes

- Fixed error when running the pipeline with `--unmapped`
  - Previously, could result in error `Error ~ No such variable: bismark_unmapped`
- Fixed error where single-sample reports could mix up log files [#48](https://github.com/nf-core/methylseq/issues/48)
- Fixed bug in MultiQC process that skipped results from some tools
- Supply available memory as argument to Picard MarkDuplicates

## [v1.1](https://github.com/nf-core/methylseq/releases/tag/1.1) - 2018-08-09

- Tests simplified - now work by simply using the `test` config profile
  - eg: `nextflow run nf-core/methylseq -profile test,docker`
  - Removed previous `run_test.sh` script and data
- New `Singularity` build script for direct compatibility with [singularity-hub](https://singularity-hub.org/)
- Minor improvements to the docs
- A number of boilerplate nf-core code updates
- Updated `process$name` nextflow syntax to avoid warnings in new versions of nextflow
- Updated software tools
  - `trim-galore` `v0.4.5` update to `0.5.0`
  - `samtools` `v1.8` update to `1.9`
  - `bowtie2` `v2.3.4.1` update to `2.3.4.2`
  - `multiqc` `v1.5` update to `1.6`
  - `picard` `v2.18.2` update to `2.18.11`
  - `bwameth` `v0.2.0` update to `0.2.2`

## [v1.0](https://github.com/nf-core/methylseq/releases/tag/1.0) - 2018-04-17

Version 1.0 marks the first release of this pipeline under the nf-core flag. It also marks a significant step up in the maturity of the workflow, with everything now in a single script and both aligner workflows fully supported.

- Renamed and moved [SciLifeLab/NGI-MethylSeq](https://github.com/SciLifeLab/NGI-MethylSeq/) to [nf-core/methylseq](https://github.com/nf-core/methylseq/)
- Merged bwa-meth and bismark pipeline scripts, now chosen with `--aligner` flag
- Refactored multi-core parameters for Bismark alignment and methylation extraction
- Rewrote most of the documentation
- Changed the Docker container to use Bioconda installations

---

Previous to these releases, this pipeline was called [SciLifeLab/NGI-MethylSeq](https://github.com/SciLifeLab/NGI-MethylSeq):

## v0.4dev

- Fixed MultiQC channel bug
- Integrated config for QBiC Tuebingen
- Numerous small container bugfixes
- Refactored how the config is loaded
- Fix for resource limit function, improved resource request defaults
- Fix for iGenomes base path in configs

## [v0.3.1](https://github.com/SciLifeLab/NGI-MethylSeq/releases/tag/0.3.1) - 2017-09-05

- Include base profile name and documentation about Singularity.
- Testing automated docker hub image tagging for releases.

## [v0.3](https://github.com/SciLifeLab/NGI-MethylSeq/releases/tag/0.3) - 2017-09-01

- Fix `--rrbs` mode ([#24](https://github.com/SciLifeLab/NGI-MethylSeq/issues/24))
- Fixed fairly major bug where only a single sample would run past alignment
- Merged test scripts and rewrote to use command line flags / new travis script.
- Refactored software version collection code to be more resilient and cleaner / easier to maintain.
- Dropped support for environment modules and added support for use of Singularity on UPPMAX

## [v0.2](https://github.com/SciLifeLab/NGI-MethylSeq/releases/tag/0.2) - 2017-07-17

First (semi-) stable release of the new NGI-MethylSeq pipeline, as we head towards deployment in production.
