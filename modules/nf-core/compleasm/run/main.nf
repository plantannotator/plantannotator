// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process COMPLEASM_RUN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/93/9392dd488f3f8f78d5567bccb09a0dcf43e9b9ce301321014ba236f7a3c533a2/data'
        : 'community.wave.seqera.io/library/compleasm:0.2.9--52aa1279fc8cbd91'}"

    input:
    tuple val(meta), path(fasta)
    // Required:    lineage to check against, e.g. "bacteria", or "auto" for enabling auto-lineage
    val lineage
    // Recommended: directory holding downloaded BUSCO lineages - downloads if not set
    path library_path

    output:
    tuple val(meta), path("*/summary.txt"), emit: summary
    // PATCH (plantannotator): compleasm 0.2.9 skips full_table.tsv when miniprot finds no hit
    // (it still writes summary.txt with 0%), so a genome without BUSCO genes must not fail the task.
    tuple val(meta), path("*/*/full_table.tsv"), emit: full_table, optional: true
    tuple val(meta), path("*/*/full_table_busco_format.tsv"), emit: full_table_busco_format
    tuple val(meta), path("*/*/detected_genes.gff"), emit: gff
    tuple val(meta), path("*/*/gene_marker.fasta"), emit: gene_marker
    tuple val(meta), path("*/*/translated_protein.fasta"), emit: translated_protein
    tuple val(meta), path("mb_downloads"), emit: library, optional: true
    tuple val("${task.process}"), val('compleasm'), eval("compleasm --version | sed 's/compleasm //'"), emit: versions_compleasm, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}-${lineage}"
    def compleasm_lineage = lineage == 'auto' ? '--autolineage' : "--lineage ${lineage}"
    // PATCH (plantannotator): compleasm writes metadata into -L on every run (file_versions.tsv.hash
    // always; file_versions.tsv and *.tmp markers when the remote hash differs) and exits "another
    // process is downloading" while a *.tmp exists there. Parallel samples would race on the shared
    // library and one killed task would block it for good. So -L points at a per-task shim: every
    // entry of the supplied library is symlinked (lineage data stays shared and read-only),
    // file_versions.tsv is a real local copy, and *.tmp / file_versions.tsv.hash / directories
    // without a .done marker are not linked.
    // Without library_path compleasm downloads into the task directory as before.
    def compleasm_library = library_path ? '-L compleasm_library' : ''
    def library_shim = library_path ? """
    src=\$(readlink -f ${library_path})
    mkdir compleasm_library
    for f in "\$src"/*; do
        case "\$(basename "\$f")" in
            *.tmp|file_versions.tsv|file_versions.tsv.hash) ;;
            *) # a directory without its .done marker is incomplete: leave it out so that
               # compleasm re-downloads it into the shim instead of writing into the library
               if [ -d "\$f" ] && [ ! -e "\$f.done" ]; then continue; fi
               ln -s "\$(readlink -f "\$f")" compleasm_library/ ;;
        esac
    done
    if [ -f "\$src/file_versions.tsv" ]; then cp "\$src/file_versions.tsv" compleasm_library/; fi
    """ : ''
    // PATCH (plantannotator): compleasm 0.2.9 defines its own URLError class, so the
    // urllib.error.URLError raised when busco-data.ezlab.org is unreachable is not caught and an
    // offline run with a pre-staged -L library crashes. Upstream 0.2.10 imports
    // urllib.error.URLError instead; do the same here before calling compleasm's main().
    """
    ${library_shim}
    python3 -c 'import sys, urllib.error, compleasm; compleasm.URLError = urllib.error.URLError; sys.argv[0] = "compleasm"; sys.exit(compleasm.main())' run \\
        --threads ${task.cpus} \\
        --assembly_path ${fasta} \\
        --output_dir ${prefix} \\
        ${compleasm_lineage} \\
        ${compleasm_library} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}-${lineage}"
    """
    mkdir -p ${prefix}/${lineage}
    touch ${prefix}/summary.txt
    touch ${prefix}/${lineage}/full_table.tsv
    touch ${prefix}/${lineage}/full_table_busco_format.tsv
    touch ${prefix}/${lineage}/detected_genes.gff
    touch ${prefix}/${lineage}/gene_marker.fasta
    touch ${prefix}/${lineage}/translated_protein.fasta
    """
}
