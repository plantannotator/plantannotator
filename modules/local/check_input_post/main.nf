process CHECK_INPUT_POST {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    tuple val(meta), path(gff), path(extracted_faa), path(author_faa, stageAs: "author/*"), path(raw_json, stageAs: "raw/*")
    val min_map

    output:
    tuple val(meta), path("*.post_check.json"), emit: json
    path "versions.yml"                       , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def author = author_faa ? "--author-proteins ${author_faa}" : ''
    """
    check_input.py post \\
        --id ${meta.id} \\
        --gff ${gff} \\
        --extracted-proteins ${extracted_faa} \\
        ${author} \\
        --raw-report ${raw_json} \\
        --min-protein-map ${min_map} \\
        ${args} \\
        --out ${prefix}.post_check.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '{"id": "${meta.id}", "stage": "post", "status": "PASS", "checks": []}' > ${prefix}.post_check.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
