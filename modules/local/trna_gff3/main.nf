process TRNA_GFF3 {
    tag "$meta.id"
    label 'process_single'

    // tRNAscan-SE writes a 0-byte --gff file when it finds no tRNA. Every ncRNA GFF3 the pipeline
    // publishes starts with `##gff-version 3` (a zero-hit result is a header-only GFF3), so the
    // header is added when it is missing; a file that already has it is copied unchanged.
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    tuple val(meta), path(gff, stageAs: 'trnascan_input.gff')

    output:
    tuple val(meta), path("${prefix}.tRNA.gff3"), emit: gff
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    {
        if [ "\$(head -n 1 ${gff})" != "##gff-version 3" ]; then echo '##gff-version 3'; fi
        cat ${gff}
    } > ${prefix}.tRNA.gff3

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '##gff-version 3\\n' > ${prefix}.tRNA.gff3

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
