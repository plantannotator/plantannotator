process FINAL_STATUS {
    tag 'all samples'
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    path(jsons, stageAs: 'status/*')   // raw, duplicates, post and metrics status JSONs
    val ids                             // every samplesheet id
    val done                            // `<kind>:<id>` for every finished downstream output; also orders this process last

    output:
    path "sample_status.tsv", emit: tsv
    path "versions.yml"     , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Always exits 0 so the TSV is published; FINAL_STATUS_EXIT turns a FAIL row into a non-zero run.
    def args = task.ext.args ?: ''
    """
    printf '%s\\n' ${ids.join(' ')} > ids.txt   # the schema allows only letters, digits, '.', '_', '-' in ids
    printf '%s\\n' ${done.join(' ')} > done.txt

    final_status.py summarize \\
        --ids-file ids.txt \\
        --out sample_status.tsv \\
        --done-file done.txt \\
        --exit-zero \\
        ${args} \\
        status/*

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    // The real summary is cheap and reads only the (stub) status JSONs: run it so -stub checks the wiring.
    def args = task.ext.args ?: ''
    """
    printf '%s\\n' ${ids.join(' ')} > ids.txt
    printf '%s\\n' ${done.join(' ')} > done.txt

    final_status.py summarize \\
        --ids-file ids.txt \\
        --out sample_status.tsv \\
        --done-file done.txt \\
        --exit-zero \\
        ${args} \\
        status/*

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
