process CHECK_INPUT_RAW {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    tuple val(meta), path(fasta), path(gff), path(protein, stageAs: "protein/*")   // protein: author FASTA or []

    output:
    tuple val(meta), path("*.raw_check.json"), emit: json
    path "versions.yml"                      , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def prot   = protein ? "--protein ${protein}" : ''
    """
    check_input.py raw \\
        --id ${meta.id} \\
        --fasta ${fasta} \\
        --gff ${gff} \\
        ${prot} \\
        ${args} \\
        --out ${prefix}.raw_check.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '{"id": "${meta.id}", "stage": "raw", "status": "PASS", "checks": []}' > ${prefix}.raw_check.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
