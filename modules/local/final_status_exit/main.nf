process FINAL_STATUS_EXIT {
    tag 'all samples'
    label 'process_single'

    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'docker://quay.io/biocontainers/python:3.12.12'
        : 'biocontainers/python:3.12.12'}"

    input:
    path tsv        // sample_status.tsv from FINAL_STATUS
    val done        // everything that publishes (incl. MultiQC): only orders this process last

    output:
    path "status_ok.txt", emit: ok

    when:
    task.ext.when == null || task.ext.when

    script:
    // Exits 1 (failing the run) if any sample is FAIL. Its versions are not collected on purpose:
    // MultiQC must not wait on this process, because this process waits on MultiQC.
    """
    final_status.py check ${tsv}
    echo OK > status_ok.txt
    """

    stub:
    """
    echo OK > status_ok.txt
    """
}
