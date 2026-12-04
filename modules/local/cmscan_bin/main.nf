process CMSCAN_BIN {
    tag "${meta.id}:${bin_fa.baseName}"
    label 'process_single'
    time 168.h

    // Infernal 1.1.5, same image as nf-core infernal/cmscan
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/56/56cfd2ffd3ea93fb3611175e7383ca253108ad32e868bc08067bf9197da408af/data'
        : 'community.wave.seqera.io/library/infernal:1.1.5--8877beae3740ff72'}"

    input:
    tuple val(meta), path(bin_fa), val(zmb)
    path rfam_dir
    path clanin

    output:
    tuple val(meta), path("${bin_fa.baseName}.tbl"), emit: tbl
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def bin  = bin_fa.baseName
    // -Z is the genome size in Mb (the same for every bin of a genome); no --oclan; the full
    // text output is too large to keep (-o /dev/null); --cpu 1: cmscan does not scale with threads.
    // A subset without clan members (e.g. a custom list) has an empty filtered clanin, which
    // cmscan rejects ("no clans present in file"); then there is no clan competition to
    // resolve and --clanin is left out.
    """
    clanin_opt=""
    if grep -q '[^[:space:]]' ${clanin}; then clanin_opt="--clanin ${clanin}"; fi

    cmscan \\
        --cut_ga --rfam --nohmmonly --fmt 2 \\
        \$clanin_opt \\
        -Z ${zmb} \\
        --cpu 1 \\
        ${args} \\
        --tblout ${bin}.tbl \\
        -o /dev/null \\
        ${rfam_dir}/subset.cm \\
        ${bin_fa}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        infernal: \$(cmscan -h | sed -n '2s/^# INFERNAL //; 2s/ .*//p')
    END_VERSIONS
    """

    stub:
    def bin = bin_fa.baseName
    """
    printf '#\\n# [ok]\\n' > ${bin}.tbl

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        infernal: stub
    END_VERSIONS
    """
}
