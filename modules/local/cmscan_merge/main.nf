process CMSCAN_MERGE {
    tag "$meta.id"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    tuple val(meta), path(tbls, stageAs: 'tbls/*')

    output:
    tuple val(meta), path("${meta.id}.cmscan.tbl.gz"), emit: tbl
    tuple val(meta), path("${meta.id}.rfam.gff3")    , emit: gff
    tuple val(meta), path("${meta.id}.miRNA.gff3")   , emit: mirna_gff
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # bin order comes from the file names (bin000.tbl, bin001.tbl, ...), not from channel order
    ls tbls | sort -V > bins.list

    # cmscan writes "# [ok]" as the last line only when it finished normally
    while read -r f; do
        if [ "\$(tail -n 1 "tbls/\$f")" != "# [ok]" ]; then
            echo "ERROR: tbl \$f is incomplete (last line is not '# [ok]')" >&2
            exit 1
        fi
    done < bins.list

    # header of the first bin (up to the #--- separator) and its footer (comment lines after it, minus run-specific ones), data rows of all bins in bin order
    first=\$(head -n 1 bins.list)
    {
        awk '{ print } /^#---/ { exit }' "tbls/\$first"
        while read -r f; do grep -v '^#' "tbls/\$f" || true; done < bins.list
        # footer: drop the run-specific lines (absolute work dir, date) and the per-bin query file name
        awk -v n="\$(wc -l < bins.list)" -v id="${prefix}" '
            sep && /^# Current dir:/ { next }
            sep && /^# Date:/ { next }
            sep && /^# Query file:/ { print "# Query file:      " id " (" n " bins merged)"; next }
            sep && /^#/ { print }
            /^#---/ { sep = 1 }' "tbls/\$first"
    } > ${prefix}.cmscan.tbl

    cmscan_tbl2gff3.py \\
        --tbl ${prefix}.cmscan.tbl \\
        --out-all ${prefix}.rfam.gff3 \\
        --out-mirna ${prefix}.miRNA.gff3 \\
        ${args}

    gzip -n ${prefix}.cmscan.tbl

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.cmscan.tbl.gz
    printf '##gff-version 3\\n' > ${prefix}.rfam.gff3
    printf '##gff-version 3\\n' > ${prefix}.miRNA.gff3

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
