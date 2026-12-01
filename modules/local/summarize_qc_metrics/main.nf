process SUMMARIZE_QC_METRICS {
    tag "${meta.id}"
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    // tidk_svg is not read: it only makes a crashed TIDK_PLOT drop the sample (-> missing:metrics)
    tuple val(meta), path(busco_protein, stageAs: 'busco_protein/*'), path(genome_summary, stageAs: 'genome/*'), path(tidk_tsv, stageAs: 'tidk/*'), path(tidk_svg, stageAs: 'tidk_plot/*'), path(fcs_adaptor, stageAs: 'fcs_adaptor/*'), path(fcsgx, stageAs: 'fcsgx/*')
    val genome_tool          // compleasm | busco: format of genome_summary
    val min_busco_protein    // WARN below this protein C%
    val max_busco_gap        // WARN above this genome - protein C% gap
    val strict               // WARN -> FAIL

    output:
    tuple val(meta), path("*.metrics_check.json"), emit: json
    path "versions.yml"                          , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def fcs_a  = fcs_adaptor ? "--fcs-adaptor ${fcs_adaptor}" : ''
    def fcs_gx = fcsgx ? "--fcsgx ${fcsgx}" : ''
    """
    summarize_qc_metrics.py \\
        --id ${meta.id} \\
        --busco-protein ${busco_protein} \\
        --genome-completeness ${genome_summary} \\
        --tool ${genome_tool} \\
        --tidk ${tidk_tsv} \\
        --min-busco-protein ${min_busco_protein} \\
        --max-busco-gap ${max_busco_gap} \\
        ${fcs_a} \\
        ${fcs_gx} \\
        ${strict ? '--strict' : ''} \\
        ${args} \\
        --out ${prefix}.metrics_check.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '{"id": "${meta.id}", "stage": "metrics", "status": "PASS", "checks": []}' > ${prefix}.metrics_check.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
