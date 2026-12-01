process CHECK_DUPLICATES {
    tag 'all samples'
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    path(tsvs, stageAs: 'md5_??/*')
    val allow_duplicate

    output:
    path "duplicates.json", emit: json
    path "versions.yml"   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args  = task.ext.args ?: ''
    def allow = allow_duplicate ? '--allow-duplicate' : ''
    """
    cat md5_*/* > md5s.tsv

    check_duplicates.py \\
        --table md5s.tsv \\
        ${allow} \\
        ${args} \\
        --out duplicates.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    // Same shape as the real report (one entry per id); the stub md5s are all equal, so no real check.
    """
    python3 -c 'import glob, json
    ids = sorted({l.split("\\t")[0] for f in glob.glob("md5_*/*") for l in open(f) if l.strip()})
    json.dump({i: {"status": "PASS", "duplicates_with": []} for i in ids}, open("duplicates.json", "w"), indent=2, sort_keys=True)'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
