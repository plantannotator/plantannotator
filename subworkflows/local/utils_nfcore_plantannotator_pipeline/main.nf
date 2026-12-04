//
// Subworkflow with functionality specific to the plantannotator/plantannotator pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Cross-parameter checks the JSON schema cannot express
    //
    validateInputParameters()

    //
    // Create channel from input file provided through params.input
    //

    // Element shape: [ meta(id), fasta, gff, protein_or_empty_list ]
    channel
        .fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
        .map { row ->
            // row = [ meta, fasta, gff, protein ]; protein is absent/empty when optional column is missing or blank
            def protein = (row.size() > 3 && row[3]) ? row[3] : []
            [ row[0], row[1], row[2], protein ]
        }
        .set { ch_samplesheet }

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Generate methods description for MultiQC
//
//
// Fail at startup on parameter combinations that would only break later
//
def validateInputParameters() {
    if (params.run_fcsgx && !params.fcsgx_db) {
        error("`--run_fcsgx` needs `--fcsgx_db` (a local FCS-GX database directory, about 470 GB). Provide it or drop `--run_fcsgx`.")
    }
    if (params.run_fcsgx && !params.fcsgx_taxid) {
        error("`--run_fcsgx` needs `--fcsgx_taxid` (NCBI taxonomy id of the sequenced organism, e.g. 4747 for Orchidaceae).")
    }
    validateNcrnaParameters()
}

//
// ncRNA (Rfam) parameters. The schema checks most of these too; repeating them here keeps
// direct callers (and runs with --validate_params false) from reaching any process.
//
def validateNcrnaParameters() {
    def rfam_set = params.rfam_set as String
    if (!(rfam_set in ['mirna', 'plant', 'all', 'custom'])) {
        error("`--rfam_set` must be mirna, plant, all or custom, got '${rfam_set}'.")
    }
    if (rfam_set == 'custom' && !params.rfam_custom_list) {
        error("`--rfam_set custom` needs `--rfam_custom_list` (a text file with one Rfam family name per line).")
    }
    if (rfam_set != 'custom' && params.rfam_custom_list) {
        error("`--rfam_custom_list` is only used with `--rfam_set custom` (got `--rfam_set ${rfam_set}`). Drop the list or set `--rfam_set custom`.")
    }
    if (!params.rfam_cm != !params.rfam_clanin) {
        error("`--rfam_cm` and `--rfam_clanin` go together: give both (local Rfam files, no download) or neither (download Rfam ${params.rfam_version}).")
    }
    // On the command line Nextflow turns `--rfam_version 15.1` into a number, and 14.10 into 14.1
    // (another release). A number is accepted only when it reads back as what was typed on the
    // command line. A number from anywhere else (an unquoted YAML/JSON params file, a config file)
    // cannot be checked against what was written, so it stops the run: give it as a quoted string.
    if (params.rfam_version instanceof Number) {
        def typed = (workflow.commandLine =~ /--rfam_version[= ]+['"]?([^\s'"]+)/)
        if (typed.find()) {
            if (typed.group(1) != params.rfam_version.toString()) {
                error("`--rfam_version ${typed.group(1)}` was read by Nextflow as the number ${params.rfam_version}, another Rfam release. " +
                    "Give the version as a string in a -params-file (rfam_version: \"${typed.group(1)}\").")
            }
        } else {
            error("`rfam_version` is the number ${params.rfam_version}, not a string: a release such as 14.10 would already have become 14.1. " +
                "Quote it in the params or config file (rfam_version: \"${params.rfam_version}\").")
        }
    }
    if (!(params.rfam_version.toString() ==~ /^[0-9]+\.[0-9]+$/)) {
        error("`--rfam_version` must be a pinned Rfam release such as 15.1, got '${params.rfam_version}' (CURRENT is not accepted: results would change with each new release).")
    }
    def bins = params.cmscan_bins
    if (!(bins instanceof Integer || bins instanceof Long || (bins instanceof String && bins ==~ /^[0-9]+$/)) || (bins as long) < 1) {
        error("`--cmscan_bins` must be an integer >= 1, got '${bins}'.")
    }
    if (rfam_set == 'all') {
        log.warn(
            "`--rfam_set all` scans every Rfam family (about 4,227 models in Rfam 15.1) against every genome. " +
            "cmscan run time grows with the number of models: a 2 Gb genome can take weeks even with `--cmscan_bins`. " +
            "Use `--rfam_set mirna` (313 models), `plant` (632) or `custom` unless you need every family."
        )
    }
}

def toolCitationText() {
    // TODO nf-core: Optionally add in-text citation tools to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // TODO nf-core: Optionally add bibliographic entries to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // TODO nf-core: Only uncomment below if logic in toolCitationText/toolBibliographyText has been filled!
    // meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    // meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
