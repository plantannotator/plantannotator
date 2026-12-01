process GUNZIP_FASTA {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    tuple val(meta), path(fasta, stageAs: 'input/*')

    output:
    tuple val(meta), path("*.fa"), emit: fasta
    path "versions.yml"          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.genome"
    """
    set -euo pipefail
    gzip -dc ${fasta} > ${prefix}.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        busybox: \$(busybox | head -n1 | sed 's/^BusyBox v\\([^ ]*\\).*/\\1/')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.genome"
    """
    touch ${prefix}.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        busybox: \$(busybox | head -n1 | sed 's/^BusyBox v\\([^ ]*\\).*/\\1/')
    END_VERSIONS
    """
}
