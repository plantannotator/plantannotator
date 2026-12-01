process MD5_INPUTS {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    tuple val(meta), path(fasta), path(gff), path(protein)

    output:
    path "*.md5.tsv"  , emit: tsv
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '%s\\t%s\\t%s\\n' '${meta.id}' fasta \$(zcat -f ${fasta} | md5sum | cut -d' ' -f1)  > ${prefix}.md5.tsv
    printf '%s\\t%s\\t%s\\n' '${meta.id}' gff   \$(zcat -f ${gff}   | md5sum | cut -d' ' -f1) >> ${prefix}.md5.tsv
    if [ -n "${protein}" ]; then
        printf '%s\\t%s\\t%s\\n' '${meta.id}' protein \$(zcat -f ${protein} | md5sum | cut -d' ' -f1) >> ${prefix}.md5.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '%s\\tfasta\\t%s\\n' '${meta.id}' d41d8cd98f00b204e9800998ecf8427e > ${prefix}.md5.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
