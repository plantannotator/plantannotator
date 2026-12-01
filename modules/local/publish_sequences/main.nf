process PUBLISH_SEQUENCES {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    // Runs only for samples whose post check is not FAIL; it is the single place that
    // writes <outdir>/<id>/sequences/, so a failed sample never gets that directory.
    input:
    tuple val(meta), path(cds, stageAs: 'in/cds.fna'), path(longest, stageAs: 'in/longest.faa'), path(annotation, stageAs: 'in/annotation.faa')

    output:
    tuple val(meta), path("${meta.id}.cds.fna")              , emit: cds
    tuple val(meta), path("${meta.id}.protein.longest.faa")   , emit: proteins_longest
    tuple val(meta), path("${meta.id}.protein.annotation.faa"), emit: proteins_for_annotation
    path "versions.yml"                                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    cp -L in/cds.fna        ${meta.id}.cds.fna
    cp -L in/longest.faa    ${meta.id}.protein.longest.faa
    cp -L in/annotation.faa ${meta.id}.protein.annotation.faa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        busybox: \$(busybox | head -n1 | sed 's/^BusyBox v\\([^ ]*\\).*/\\1/')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.cds.fna ${meta.id}.protein.longest.faa ${meta.id}.protein.annotation.faa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        busybox: \$(busybox | head -n1 | sed 's/^BusyBox v\\([^ ]*\\).*/\\1/')
    END_VERSIONS
    """
}
