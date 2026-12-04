process RFAM_SELECT {
    tag "${set}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    path cm
    val set
    path custom_list   // pass [] when absent (nf-core convention for optional path inputs)

    output:
    path "models.txt"  , emit: models
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def custom = custom_list ? "--custom-list ${custom_list}" : ''
    """
    # the CM may be gzipped (Rfam.cm.gz); plain files are copied
    case "${cm}" in
        *.gz) gzip -cd ${cm} > full.cm ;;
        *)    cp ${cm} full.cm ;;
    esac

    rfam_subset.py \\
        --cm full.cm \\
        --set ${set} \\
        ${custom} \\
        ${args} \\
        --out models.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    touch models.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
