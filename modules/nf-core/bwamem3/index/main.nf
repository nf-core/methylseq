// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

nextflow.enable.types = true

process BWAMEM3_INDEX {
    tag "${id}"
    // NOTE bwa-mem3 builds an FM-index with libsais; peak memory scales with the reference size.
    // `--meth` also builds a converted seed index over twice the text, roughly doubling peak memory.
    memory 280.MB * Math.ceil(fasta.size() / 10000000) * ("${task.ext.args ?: ''}".contains('--meth') ? 2 : 1) * task.attempt

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d6/d69df8cc3749b0a3a3f687d76d9772beff6ef1aa75e2bcf47c451b6c86bbed88/data'
        : 'community.wave.seqera.io/library/bwa-mem3:0.18.0--a6470642c1454740'}"
    ext [ prefix: { output_prefix ?: "${fasta}" }, args: { bwamem3_index_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        fasta: Path,
        bwamem3_index_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id            : id,
        meta          : meta,
        bwamem3_index : file("bwamem3")
    )

    topic:
    record(process: "${task.process}", tool: 'bwamem3', version: eval("bwa-mem3 version | sed -nE '1 s/^([0-9]+(\\.[0-9]+)+).*/\\1/p'")) >> 'versions'

    script:
    // Without --max-memory, bwa-mem3 holds back max(2 GB, 5%) of the memory it detects, up to half,
    // which leaves too little of a small task's request (e.g. a --meth index of human chr21).
    def max_memory = task.memory && !task.ext.args.contains('--max-memory') ? "--max-memory ${task.memory.toMega()}M" : ''
    // A --meth build skips the plain FM-index, which `mem --meth` never reads, and writes its scratch FASTA to the work dir.
    def meth_only = task.ext.args.contains('--meth') && !task.ext.args.contains('--meth-only') ? '--meth-only' : ''
    def tmp_dir = task.ext.args.contains('--meth') && !task.ext.args.contains('--tmp-dir') ? '--tmp-dir .' : ''
    """
    mkdir bwamem3
    bwa-mem3 \\
        index \\
        ${task.ext.args} \\
        ${meth_only} \\
        ${tmp_dir} \\
        ${max_memory} \\
        -t ${task.cpus} \\
        -p bwamem3/${task.ext.prefix} \\
        $fasta
    """

    stub:
    def index_files = task.ext.args.contains('--meth') ? "{amb,ann,pac,meth.amb,meth.ann,meth.bwt.2bit.64,meth.pac}" : "{amb,ann,bwt.2bit.64,pac}"
    """
    mkdir bwamem3
    touch bwamem3/${task.ext.prefix}.${index_files}
    """
}
