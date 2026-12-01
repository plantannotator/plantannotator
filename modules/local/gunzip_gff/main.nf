// AGAT 1.6.1 reads only the first member of a multi-member gzip (bgzip / BGZF output) and then
// exits 0 with a truncated GFF, so every gzipped GFF is decompressed before AGAT sees it.
process GUNZIP_GFF {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    tuple val(meta), path(gff, stageAs: 'input/*')

    output:
    tuple val(meta), path("*.gff3"), emit: gff
    path "versions.yml"          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.input"
    """
    set -euo pipefail
    gzip -dc ${gff} > ${prefix}.gff3

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        busybox: \$(busybox | head -n1 | sed 's/^BusyBox v\\([^ ]*\\).*/\\1/')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.input"
    """
    touch ${prefix}.gff3

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        busybox: \$(busybox | head -n1 | sed 's/^BusyBox v\\([^ ]*\\).*/\\1/')
    END_VERSIONS
    """
}
