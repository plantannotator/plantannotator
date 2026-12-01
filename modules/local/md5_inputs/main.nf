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
    set -euo pipefail

    # md5 of the decompressed content. gzip is detected by magic bytes (the image's
    # "zcat -f" does not pass plain files through). A file that cannot be read to the end
    # (e.g. a truncated download) is recorded as UNREADABLE, never as an md5 (in particular not
    # the empty-input md5): check_duplicates.py then FAILs that sample only (spec 5.1), and the
    # run goes on for the others.
    md5_of() {
        local m magic
        magic=\$(head -c 2 "\$1" | od -An -tx1 | tr -d ' \\n')
        if [ "\$magic" = "1f8b" ]; then
            m=\$(gzip -dc "\$1" | md5sum) || m=""
        else
            m=\$(md5sum < "\$1") || m=""
        fi
        m=\${m%% *}
        if [ -z "\$m" ]; then
            echo "WARNING: cannot read \$1 to the end (truncated or corrupt?); recorded as UNREADABLE" >&2
            m=UNREADABLE
        fi
        printf '%s\\t%s\\t%s\\n' '${meta.id}' "\$2" "\$m"
    }

    md5_of ${fasta} fasta  >  ${prefix}.md5.tsv
    md5_of ${gff}   gff    >> ${prefix}.md5.tsv
    if [ -n "${protein}" ]; then
        md5_of ${protein} protein >> ${prefix}.md5.tsv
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
