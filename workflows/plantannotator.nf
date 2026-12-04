/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { INPUT_QC               } from '../subworkflows/local/input_qc'
include { PREPARE_SEQUENCES      } from '../subworkflows/local/prepare_sequences'
include { QC_METRICS             } from '../subworkflows/local/qc_metrics'
include { NCRNA                  } from '../subworkflows/local/ncrna'
include { FINAL_STATUS           } from '../modules/local/final_status/main'
include { FINAL_STATUS_EXIT      } from '../modules/local/final_status_exit/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_plantannotator_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PLANTANNOTATOR {

    take:
    ch_samplesheet // channel: [ meta(id), fasta, gff, protein_or_empty_list ]
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // SUBWORKFLOW: structural input gate. Samples that FAIL stop here; the others continue.
    //
    INPUT_QC(ch_samplesheet)
    ch_versions = ch_versions.mix(INPUT_QC.out.versions)

    //
    // SUBWORKFLOW: longest-isoform CDS / proteins, post-extraction check, gated sequence publish
    //
    PREPARE_SEQUENCES(INPUT_QC.out.pass, INPUT_QC.out.status)
    ch_versions = ch_versions.mix(PREPARE_SEQUENCES.out.versions)

    //
    // SUBWORKFLOW: BUSCO protein, genome completeness, tidk, optional FCS. Report-only: nothing
    // waits for it except FINAL_STATUS / FINAL_STATUS_EXIT (and MultiQC for the BUSCO summaries).
    //
    QC_METRICS(
        INPUT_QC.out.pass.map { meta, fasta, _gff, _protein -> [ meta, fasta ] },
        PREPARE_SEQUENCES.out.proteins_longest
    )
    ch_versions = ch_versions.mix(QC_METRICS.out.versions)
    ch_multiqc_files = ch_multiqc_files.mix(QC_METRICS.out.busco_protein_txt.map { _meta, txt -> txt })

    //
    // SUBWORKFLOW: ncRNA (Rfam cmscan in parallel bins, tRNAscan-SE, barrnap) on every gate-passed
    // genome, in parallel with sequence preparation. Gate-FAIL samples never reach it.
    //
    NCRNA(INPUT_QC.out.pass.map { meta, fasta, _gff, _protein -> [ meta, fasta ] })
    ch_versions = ch_versions.mix(NCRNA.out.versions)

    //
    // MODULE: per-sample status table. toList() (not collect()) so it still fires when a channel
    // is empty, e.g. when every sample fails the gate. `done` holds every per-sample output so
    // this runs after all of them; later plans mix their outputs (and metrics JSONs) in here.
    //
    def ch_status_jsons = INPUT_QC.out.status.map { _meta, json -> json }
        .mix(INPUT_QC.out.duplicates)
        .mix(PREPARE_SEQUENCES.out.status.map { _meta, json -> json })
        .mix(QC_METRICS.out.metrics_json.map { _meta, json -> json })
        .toList()
    def ch_sample_ids = ch_samplesheet.map { meta, _fasta, _gff, _protein -> meta.id }.toList()
    // `<kind>:<id>` per finished output. FINAL_STATUS requires agat_stats, gfastats, sequences,
    // ncrna_rfam, trna and rrna for every sample that is not already FAIL, so a crashed (ignored)
    // task becomes missing:<kind>.
    // The metrics kinds only order FINAL_STATUS (and so FINAL_STATUS_EXIT) after every metrics
    // publish; a missing metrics JSON is caught by `--warn-if-missing metrics` instead.
    def ch_done = INPUT_QC.out.agat_stats.map { meta, _f -> "agat_stats:${meta.id}" }
        .mix(INPUT_QC.out.gfastats.map { meta, _f -> "gfastats:${meta.id}" })
        .mix(PREPARE_SEQUENCES.out.proteins_for_annotation.map { meta, _f -> "sequences:${meta.id}" })
        .mix(PREPARE_SEQUENCES.out.cds.map { meta, _f -> "cds:${meta.id}" })
        .mix(PREPARE_SEQUENCES.out.proteins_longest.map { meta, _f -> "proteins_longest:${meta.id}" })
        .mix(PREPARE_SEQUENCES.out.clean_reports.map { meta, _f -> "clean_report:${meta.id}" })
        .mix(QC_METRICS.out.metrics_json.map { meta, _f -> "metrics:${meta.id}" })
        .mix(QC_METRICS.out.busco_protein.map { meta, _f -> "busco_protein:${meta.id}" })
        .mix(QC_METRICS.out.genome_summary.map { meta, _f -> "genome_completeness:${meta.id}" })
        .mix(QC_METRICS.out.tidk_tsv.map { meta, _f -> "tidk:${meta.id}" })
        .mix(QC_METRICS.out.tidk_svg.map { meta, _f -> "tidk_plot:${meta.id}" })
        .mix(QC_METRICS.out.fcs_adaptor.map { meta, _f -> "fcs_adaptor:${meta.id}" })
        .mix(QC_METRICS.out.fcsgx.map { meta, _f -> "fcsgx:${meta.id}" })
        .mix(NCRNA.out.rfam_gff.map { meta, _f -> "ncrna_rfam:${meta.id}" })
        .mix(NCRNA.out.mirna_gff.map { meta, _f -> "mirna:${meta.id}" })
        .mix(NCRNA.out.trna_gff.map { meta, _f -> "trna:${meta.id}" })
        .mix(NCRNA.out.rrna_gff.map { meta, _f -> "rrna:${meta.id}" })
        .map { s -> s.toString() }
        .toList()
    FINAL_STATUS(ch_status_jsons, ch_sample_ids, ch_done)
    ch_versions = ch_versions.mix(FINAL_STATUS.out.versions)

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'plantannotator_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'plantannotator'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    //
    // MODULE: fail the run (exit 1) if any sample is FAIL. It waits for the status table and
    // MultiQC (which itself waits for every versions file), so everything is published first.
    //
    FINAL_STATUS_EXIT(
        FINAL_STATUS.out.tsv,
        MULTIQC.out.report.map { _meta, report -> report.name }.toList()
    )

    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
