process BARRNAP_EUK {
    tag "$meta.id"
    label 'process_single'

    // barrnap 0.9, same image as nf-core barrnap
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/46/46925ba4c44fde31056890ad1af51140c91616055f8b7ac073f51db21d321e32/data'
        : 'community.wave.seqera.io/library/barrnap:0.9--847dcfa21d3169b7'}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.rRNA.gff3"), emit: gff
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # A dummy ACGT sequence is prepended so the input is never empty for barrnap's nhmmer step;
    # its (never expected) features are deleted from the output again.
    { printf '>plantannotator_dummy_acgt\\nACGTACGTACGTACGTACGT\\n'; case "${fasta}" in *.gz) gzip -cd ${fasta} ;; *) cat ${fasta} ;; esac; } > input_with_dummy.fa

    barrnap \\
        --kingdom euk \\
        --threads ${task.cpus} \\
        ${args} \\
        input_with_dummy.fa > barrnap_raw.gff3

    # drop every line that mentions the dummy sequence (features and ##sequence-region)
    grep -v 'plantannotator_dummy_acgt' barrnap_raw.gff3 > ${prefix}.rRNA.gff3 || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        barrnap: \$(barrnap --version 2>&1 | sed 's/^barrnap //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '##gff-version 3\\n' > ${prefix}.rRNA.gff3

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        barrnap: stub
    END_VERSIONS
    """
}
