//
// QC_METRICS: completeness, telomere and (optional) contamination metrics per sample.
//   proteins_longest            -> BUSCO_PROTEIN (proteins mode)
//   genome (params.genome_completeness_tool)
//                               -> COMPLEASM_RUN (default) or BUSCO_GENOME (genome mode)
//   genome                      -> TIDK_SEARCH (--string params.telomere_repeat) -> TIDK_PLOT
//   genome (params.run_fcs_adaptor) -> FCS_FCSADAPTOR (--euk)
//   genome (params.run_fcsgx)       -> FCSGX_RUNGX (params.fcsgx_db, params.fcsgx_taxid)
//   all of the above, inner-joined by id -> SUMMARIZE_QC_METRICS -> <id>.metrics_check.json
//
// Only samples present in both inputs (gate PASS/WARN and post PASS/WARN) are measured.
// Metrics never gate anything: their status only reaches FINAL_STATUS. Every process here runs
// under errorStrategy 'ignore' (conf/modules.config); a crashed tool drops the sample from the
// join, so it has no metrics JSON and FINAL_STATUS reports it as WARN (FAIL with --qc_strict)
// `missing:metrics` instead of a silent PASS.
//
include { BUSCO_BUSCO as BUSCO_PROTEIN } from '../../../modules/nf-core/busco/busco/main'
include { BUSCO_BUSCO as BUSCO_GENOME  } from '../../../modules/nf-core/busco/busco/main'
include { COMPLEASM_RUN                } from '../../../modules/nf-core/compleasm/run/main'
include { TIDK_SEARCH                  } from '../../../modules/nf-core/tidk/search/main'
include { TIDK_PLOT                    } from '../../../modules/nf-core/tidk/plot/main'
include { FCS_FCSADAPTOR               } from '../../../modules/nf-core/fcs/fcsadaptor/main'
include { FCSGX_RUNGX                  } from '../../../modules/nf-core/fcsgx/rungx/main'
include { SUMMARIZE_QC_METRICS         } from '../../../modules/local/summarize_qc_metrics/main'

// `embryophyta_odb12` -> [ 'embryophyta', 'odb12' ]: BUSCO takes the full name, compleasm the bare
// name plus `--odb odb12`. The schema pattern enforces the suffix; this guards direct callers.
def splitBuscoLineage(String lineage) {
    def i = lineage.lastIndexOf('_odb')
    if (i < 1 || !(lineage.substring(i + 4) ==~ /[0-9]+/)) {
        error("busco_lineage '${lineage}' must end in _odbNN (e.g. embryophyta_odb12)")
    }
    return [ lineage.substring(0, i), lineage.substring(i + 1) ]
}

// [ meta, file ] -> [ meta.id, file ] for joins on the sample id
def keyById(ch) {
    return ch.map { meta, f -> [ meta.id, f ] }
}

workflow QC_METRICS {

    take:
    ch_genome   // channel: [ val(meta), path(fasta) ]  plain FASTA of gate-passed samples
    ch_proteins // channel: [ val(meta), path(faa) ]    cleaned longest-isoform proteins (post-passed)

    main:
    def ch_versions = channel.empty()
    def lineage = params.busco_lineage as String
    def (lineage_bare, odb) = splitBuscoLineage(lineage)
    def lineages_path = params.busco_lineages_path ? file(params.busco_lineages_path, checkIfExists: true) : []
    def genome_tool = params.genome_completeness_tool as String

    // one genome per sample that also has proteins; meta from the protein side
    def ch_genome_in = ch_proteins
        .map { meta, _faa -> [ meta.id, meta ] }
        .join(ch_genome.map { meta, fasta -> [ meta.id, fasta ] })
        .map { _id, meta, fasta -> [ meta, fasta ] }

    BUSCO_PROTEIN(ch_proteins, 'proteins', lineage, lineages_path, [], true)

    def ch_genome_summary
    if (genome_tool == 'compleasm') {
        // meta.odb feeds COMPLEASM_RUN's ext.args (`--odb`); only this channel carries it
        COMPLEASM_RUN(ch_genome_in.map { meta, fasta -> [ meta + [ odb: odb ], fasta ] }, lineage_bare, lineages_path)
        ch_genome_summary = COMPLEASM_RUN.out.summary
    } else if (genome_tool == 'busco') {
        BUSCO_GENOME(ch_genome_in, 'genome', lineage, lineages_path, [], true)
        ch_genome_summary = BUSCO_GENOME.out.short_summaries_json
    } else {
        error("genome_completeness_tool must be compleasm or busco, got '${genome_tool}'")
    }

    TIDK_SEARCH(ch_genome_in, params.telomere_repeat)
    TIDK_PLOT(TIDK_SEARCH.out.tsv)

    def ch_summary_in = ch_proteins
        .map { meta, _faa -> [ meta.id, meta ] }
        .join(keyById(BUSCO_PROTEIN.out.short_summaries_json))
        .join(keyById(ch_genome_summary))
        .join(keyById(TIDK_SEARCH.out.tsv))
        .join(keyById(TIDK_PLOT.out.svg))

    // Optional screens: inner join when on (a crash drops the sample -> missing:metrics),
    // a [] placeholder when off (no contamination check is written).
    def ch_fcs_adaptor_report = channel.empty()
    if (params.run_fcs_adaptor) {
        FCS_FCSADAPTOR(ch_genome_in)
        ch_fcs_adaptor_report = FCS_FCSADAPTOR.out.adaptor_report
        ch_summary_in = ch_summary_in.join(keyById(ch_fcs_adaptor_report))
    } else {
        ch_summary_in = ch_summary_in.map { row -> row + [ [] ] }
    }
    def ch_fcsgx_report = channel.empty()
    if (params.run_fcsgx) {
        FCSGX_RUNGX(
            ch_genome_in.map { meta, fasta -> [ meta, params.fcsgx_taxid, fasta ] },
            file(params.fcsgx_db, checkIfExists: true),
            []
        )
        ch_fcsgx_report = FCSGX_RUNGX.out.fcsgx_report
        ch_summary_in = ch_summary_in.join(keyById(ch_fcsgx_report))
    } else {
        ch_summary_in = ch_summary_in.map { row -> row + [ [] ] }
    }

    SUMMARIZE_QC_METRICS(
        ch_summary_in.map { row -> row.drop(1) },   // drop the join key; row[1] is meta
        genome_tool,
        params.qc_min_busco_protein,
        params.qc_max_busco_gap,
        params.qc_strict
    )
    ch_versions = ch_versions.mix(SUMMARIZE_QC_METRICS.out.versions.first())

    emit:
    metrics_json      = SUMMARIZE_QC_METRICS.out.json       // [ meta, <id>.metrics_check.json ]
    busco_protein     = BUSCO_PROTEIN.out.short_summaries_json
    busco_protein_txt = BUSCO_PROTEIN.out.short_summaries_txt
    genome_summary    = ch_genome_summary
    tidk_tsv          = TIDK_SEARCH.out.tsv
    tidk_svg          = TIDK_PLOT.out.svg
    fcs_adaptor       = ch_fcs_adaptor_report
    fcsgx             = ch_fcsgx_report
    versions          = ch_versions                           // BUSCO/compleasm/tidk/FCS report via the versions topic
}
