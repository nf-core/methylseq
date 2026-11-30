nextflow.enable.types = true

process GUNZIP {
    tag "${archive}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/52/52ccce28d2ab928ab862e25aae26314d69c8e38bd41ca9431c67ef05221348aa/data'
        : 'community.wave.seqera.io/library/coreutils_grep_gzip_lbzip2_pruned:838ba80435a629f8'}"
    ext [ prefix: { output_prefix ?: file(archive.extension == 'gz' ? archive.baseName : archive.name).baseName }, args: { gunzip_args ?: '' } ]

    input:
    record(
        id: String,
        meta: Record?,
        archive: Path,
        gunzip_args: String?,
        output_prefix: String?
    )

    output:
    record(
        id     : id,
        meta   : meta,
        gunzip : file(gunzip)
    )

    topic:
    record(process: "${task.process}", tool: 'gunzip', version: eval('gunzip --version 2>&1 | head -1 | sed "s/^.*(gzip) //; s/ Copyright.*//"')) >> 'versions'

    script:
    def nameWithoutGz = archive.extension == 'gz' ? archive.baseName : archive.name
	def extension = file(nameWithoutGz).extension
    gunzip = task.ext.prefix + ".${extension}"
    """
    # Not calling gunzip itself because it creates files
    # with the original group ownership rather than the
    # default one for that user / the work directory
    gzip \\
        -cd \\
        ${task.ext.args} \\
        ${archive} \\
        > ${gunzip}
    """

    stub:
    def nameWithoutGz = archive.extension == 'gz' ? archive.baseName : archive.name
	def extension = file(nameWithoutGz).extension
    gunzip = task.ext.prefix + ".${extension}"
    """
    touch ${gunzip}
    """
}
