process RFAM_DOWNLOAD {
    tag "Rfam ${version}"
    label 'process_single'

    // curl 7.80.0 (biocontainers); gzip/md5sum come from the image
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/curl:7.80.0'
        : 'biocontainers/curl:7.80.0'}"

    input:
    val version

    output:
    path "Rfam.cm.gz"  , emit: cm
    path "Rfam.clanin" , emit: clanin
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    // only a pinned numeric release (e.g. 15.1) is accepted
    if (!(version.toString() ==~ /^[0-9]+\.[0-9]+$/)) {
        error "RFAM_DOWNLOAD: Rfam version must look like 15.1, got '${version}'"
    }
    def base = "https://ftp.ebi.ac.uk/pub/databases/Rfam/${version}"
    """
    curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 ${args} -o Rfam.cm.gz ${base}/Rfam.cm.gz
    curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 ${args} -o Rfam.clanin ${base}/Rfam.clanin
    gzip -t Rfam.cm.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        curl: \$(curl --version | head -n 1 | sed 's/^curl //; s/ .*//')
    END_VERSIONS
    """

    stub:
    """
    echo "" | gzip > Rfam.cm.gz
    touch Rfam.clanin

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        curl: stub
    END_VERSIONS
    """
}
