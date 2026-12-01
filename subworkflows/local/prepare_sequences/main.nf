//
// PREPARE_SEQUENCES: longest isoform -> CDS + protein -> cleaned proteins -> post check -> gated publish.
//   AGAT_SPKEEPLONGESTISOFORM -> AGAT_EXTRACT_CDS / AGAT_EXTRACT_PROTEIN (AGAT_SPEXTRACTSEQUENCES)
//   CLEAN_LONGEST (extracted protein) ; CLEAN_AUTHOR (author protein, when given)
//   CHECK_INPUT_POST (normalized GFF, uncleaned extracted protein, author protein or [])
//   PUBLISH_SEQUENCES runs only for samples whose post status is not FAIL; it is the only
//   process that writes <outdir>/<id>/sequences/ and the source of every sequence emit.
//
include { AGAT_SPKEEPLONGESTISOFORM                         } from '../../../modules/nf-core/agat/spkeeplongestisoform/main'
include { AGAT_SPEXTRACTSEQUENCES as AGAT_EXTRACT_CDS       } from '../../../modules/nf-core/agat/spextractsequences/main'
include { AGAT_SPEXTRACTSEQUENCES as AGAT_EXTRACT_PROTEIN   } from '../../../modules/nf-core/agat/spextractsequences/main'
include { CLEAN_PROTEINS as CLEAN_LONGEST                   } from '../../../modules/local/clean_proteins/main'
include { CLEAN_PROTEINS as CLEAN_AUTHOR                    } from '../../../modules/local/clean_proteins/main'
include { CHECK_INPUT_POST                                  } from '../../../modules/local/check_input_post/main'
include { PUBLISH_SEQUENCES                                 } from '../../../modules/local/publish_sequences/main'

workflow PREPARE_SEQUENCES {

    take:
    ch_pass // channel: [ val(meta), path(fasta, plain), path(gff_normalized), path(protein) or [] ]  (INPUT_QC.out.pass)
    ch_raw  // channel: [ val(meta), path(raw_check.json) ]  (INPUT_QC.out.status; feature counts before normalisation)

    main:
    def ch_versions = channel.empty()

    // protein_source is set once, before any process, so every downstream meta carries it.
    def ch_in = ch_pass.map { meta, fasta, gff, protein ->
        [ meta + [ protein_source: protein ? 'author' : 'gff_longest_isoform' ], fasta, gff, protein ]
    }

    AGAT_SPKEEPLONGESTISOFORM(ch_in.map { meta, _fasta, gff, _protein -> [ meta, gff ] }, [])

    // AGAT_SPEXTRACTSEQUENCES takes the FASTA as a separate queue input: build both inputs from one
    // joined channel with multiMap so GFF and FASTA stay paired per sample.
    def ch_extract = AGAT_SPKEEPLONGESTISOFORM.out.gff
        .map { meta, gff -> [ meta.id, meta, gff ] }
        .join(ch_in.map { meta, fasta, _gff, _protein -> [ meta.id, fasta ] }, failOnDuplicate: true)
        .multiMap { _id, meta, gff, fasta ->
            gff:   [ meta, gff ]
            fasta: fasta
        }
    AGAT_EXTRACT_CDS(ch_extract.gff, ch_extract.fasta, [])
    AGAT_EXTRACT_PROTEIN(ch_extract.gff, ch_extract.fasta, [])

    CLEAN_LONGEST(AGAT_EXTRACT_PROTEIN.out.fasta)
    ch_versions = ch_versions.mix(CLEAN_LONGEST.out.versions.first())

    CLEAN_AUTHOR(ch_in.filter { _meta, _fasta, _gff, protein -> protein }.map { meta, _fasta, _gff, protein -> [ meta, protein ] })
    ch_versions = ch_versions.mix(CLEAN_AUTHOR.out.versions.first())

    // Post check: normalized (all-isoform) GFF + uncleaned extracted protein + author protein or []
    // + the raw-stage JSON (its feature inventory is compared with the normalized GFF).
    def ch_post_in = ch_in
        .map { meta, _fasta, gff, protein -> [ meta.id, meta, gff, protein ] }
        .join(AGAT_EXTRACT_PROTEIN.out.fasta.map { meta, faa -> [ meta.id, faa ] }, failOnDuplicate: true)
        .join(ch_raw.map { meta, json -> [ meta.id, json ] }, failOnDuplicate: true)
        .map { _id, meta, gff, protein, faa, raw -> [ meta, gff, faa, protein, raw ] }
    CHECK_INPUT_POST(ch_post_in, params.qc_min_protein_map)
    ch_versions = ch_versions.mix(CHECK_INPUT_POST.out.versions.first())

    def ch_post_ok = CHECK_INPUT_POST.out.json
        .map { meta, json -> [ meta.id, new groovy.json.JsonSlurper().parseText(json.text).status as String ] }
        .filter { _id, status -> status in ['PASS', 'WARN'] }

    // Protein for annotation: cleaned author protein when given, else cleaned longest-isoform protein.
    def ch_annotation = CLEAN_AUTHOR.out.faa
        .mix(CLEAN_LONGEST.out.faa.filter { meta, _faa -> meta.protein_source == 'gff_longest_isoform' })
        .map { meta, faa -> [ meta.id, faa ] }

    def ch_publish = ch_in
        .map { meta, _fasta, _gff, _protein -> [ meta.id, meta ] }
        .join(ch_post_ok)  // drops post-FAIL samples
        .join(AGAT_EXTRACT_CDS.out.fasta.map { meta, cds -> [ meta.id, cds ] }, failOnDuplicate: true)
        .join(CLEAN_LONGEST.out.faa.map { meta, faa -> [ meta.id, faa ] }, failOnDuplicate: true)
        .join(ch_annotation, failOnDuplicate: true)
        .map { _id, meta, _status, cds, longest, annotation -> [ meta, cds, longest, annotation ] }
    PUBLISH_SEQUENCES(ch_publish)
    ch_versions = ch_versions.mix(PUBLISH_SEQUENCES.out.versions.first())

    emit:
    proteins_for_annotation = PUBLISH_SEQUENCES.out.proteins_for_annotation // channel: [ val(meta), path(<id>.protein.annotation.faa) ]
    cds                     = PUBLISH_SEQUENCES.out.cds                     // channel: [ val(meta), path(<id>.cds.fna) ]
    proteins_longest        = PUBLISH_SEQUENCES.out.proteins_longest        // channel: [ val(meta), path(<id>.protein.longest.faa) ]
    status                  = CHECK_INPUT_POST.out.json                     // channel: [ val(meta), path(post_check.json) ] every input sample
    clean_reports           = CLEAN_LONGEST.out.report.mix(CLEAN_AUTHOR.out.report) // channel: [ val(meta), path(json) ]
    versions                = ch_versions                                   // channel: [ path(versions.yml) ]
}
