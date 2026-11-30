nextflow.enable.types = true

process UNTAR {
    tag "${archive}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"
    ext [ prefix: { output_prefix ?: "${id}" }, args: { untar1_args ?: '' }, args2: { untar2_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        archive: Path,
        untar1_args: String?,
        untar2_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id    : id,
        meta  : meta,
        untar : file(task.ext.prefix)
    )

    topic:
    record(process: "${task.process}", tool: 'untar', version: eval('tar --version 2>&1 | head -1 | sed "s/tar (GNU tar) //; s/ Copyright.*//"')) >> 'versions'

    script:

    """
    mkdir ${task.ext.prefix}

    ## Ensures --strip-components only applied when top level of tar contents is a directory
    ## If just files or multiple directories, place all in prefix
    if [[ \$(tar -taf ${archive} | grep -o -P "^.*?\\/" | uniq | wc -l) -eq 1 ]]; then
        tar \\
            -C ${task.ext.prefix} --strip-components 1 \\
            -xavf \\
            ${task.ext.args} \\
            ${archive} \\
            ${task.ext.args2}
    else
        tar \\
            -C ${task.ext.prefix} \\
            -xavf \\
            ${task.ext.args} \\
            ${archive} \\
            ${task.ext.args2}
    fi

    """

    stub:
    """
    mkdir ${task.ext.prefix}
    ## Dry-run untaring the archive to get the files and place all in prefix
    if [[ \$(tar -taf ${archive} | grep -o -P "^.*?\\/" | uniq | wc -l) -eq 1 ]]; then
        for i in `tar -tf ${archive}`;
        do
            if [[ \$(echo "\${i}" | grep -E "/\$") == "" ]];
            then
                touch \${i}
            else
                mkdir -p \${i}
            fi
        done
    else
        for i in `tar -tf ${archive}`;
        do
            if [[ \$(echo "\${i}" | grep -E "/\$") == "" ]];
            then
                touch ${task.ext.prefix}/\${i}
            else
                mkdir -p ${task.ext.prefix}/\${i}
            fi
        done
    fi
    """
}
