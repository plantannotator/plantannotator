process RFAM_PREPARE {
    tag "${version_label}"
    label 'process_single'

    // Infernal 1.1.5, same image as nf-core infernal/cmscan (it has no python3: model selection
    // is done by RFAM_SELECT, whose models.txt is an input here)
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/56/56cfd2ffd3ea93fb3611175e7383ca253108ad32e868bc08067bf9197da408af/data'
        : 'community.wave.seqera.io/library/infernal:1.1.5--8877beae3740ff72'}"

    input:
    path cm
    path clanin
    path models, stageAs: 'selected_models.txt'
    val set
    val source          // 'download' | 'user'
    val version_label

    output:
    path "rfam_subset/", emit: rfam_dir
    path "subset.clanin", emit: clanin
    path "rfam_info.tsv", emit: info
    path "models.txt"   , emit: models_out
    path "versions.yml" , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    # md5s are of the raw (possibly gzipped) inputs
    cm_md5=\$(md5sum ${cm} | cut -d' ' -f1)
    clanin_md5=\$(md5sum ${clanin} | cut -d' ' -f1)

    case "${cm}" in
        *.gz) gzip -cd ${cm} > full.cm ;;
        *)    cp ${cm} full.cm ;;
    esac
    cmfetch --index full.cm
    mkdir -p rfam_subset
    cmfetch -f full.cm ${models} > rfam_subset/subset.cm
    cmpress rfam_subset/subset.cm

    n_models=\$(grep -c '^INFERNAL1' rfam_subset/subset.cm)
    n_names=\$(grep -c . ${models})
    if [ "\$n_models" != "\$n_names" ]; then
        echo "ERROR: cmfetch wrote \$n_models models, expected \$n_names" >&2
        exit 1
    fi

    # keep clan members that are in the subset; drop clans left without members
    awk -F'\\t' 'NR==FNR { keep[\$1] = 1; next }
        { out = \$1; n = 0
          for (i = 2; i <= NF; i++) if (\$i in keep) { out = out "\\t" \$i; n++ }
          if (n > 0) print out }' ${models} ${clanin} > subset.clanin

    # re-published as models.txt (the staged input has another name)
    cp ${models} models.txt
    models_md5=\$(md5sum ${models} | cut -d' ' -f1)

    printf 'rfam_version\\tsource\\tcm_md5\\tclanin_md5\\trfam_set\\tn_models\\tmodels_md5\\n' > rfam_info.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \\
        "${version_label}" "${source}" "\$cm_md5" "\$clanin_md5" "${set}" "\$n_models" "\$models_md5" >> rfam_info.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        infernal: \$(cmscan -h | sed -n '2s/^# INFERNAL //; 2s/ .*//p')
    END_VERSIONS
    """

    stub:
    """
    mkdir rfam_subset
    touch rfam_subset/subset.cm rfam_subset/subset.cm.i1f rfam_subset/subset.cm.i1i rfam_subset/subset.cm.i1m rfam_subset/subset.cm.i1p
    touch subset.clanin models.txt
    printf 'rfam_version\\tsource\\tcm_md5\\tclanin_md5\\trfam_set\\tn_models\\tmodels_md5\\nstub\\t${source}\\t-\\t-\\t${set}\\t0\\t-\\n' > rfam_info.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        infernal: stub
    END_VERSIONS
    """
}
