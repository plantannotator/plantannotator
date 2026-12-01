//
// INPUT_QC: structural input gate.
//   MD5_INPUTS -> collect -> CHECK_DUPLICATES  } combine per id (worst status) -> branch
//   CHECK_INPUT_RAW                            }
//   pass -> GUNZIP_FASTA, GUNZIP_GFF (gz only) -> AGAT_CONVERTSPGXF2GXF -> AGAT_SPSTATISTICS, GFASTATS
// A sample whose raw check or duplicate check is FAIL is dropped here; nothing downstream sees it.
//
include { MD5_INPUTS            } from '../../../modules/local/md5_inputs/main'
include { CHECK_DUPLICATES      } from '../../../modules/local/check_duplicates/main'
include { CHECK_INPUT_RAW       } from '../../../modules/local/check_input_raw/main'
include { GUNZIP_FASTA          } from '../../../modules/local/gunzip_fasta/main'
include { GUNZIP_GFF            } from '../../../modules/local/gunzip_gff/main'
include { AGAT_CONVERTSPGXF2GXF } from '../../../modules/nf-core/agat/convertspgxf2gxf/main'
include { AGAT_SPSTATISTICS     } from '../../../modules/nf-core/agat/spstatistics/main'
include { GFASTATS              } from '../../../modules/nf-core/gfastats/main'

// Worst of PASS < WARN < FAIL; anything else (missing/unknown) counts as FAIL.
def worstStatus(List statuses) {
    def severity = [PASS: 0, WARN: 1, FAIL: 2]
    if (statuses.any { s -> !severity.containsKey(s) }) {
        return 'FAIL'
    }
    return statuses.max { s -> severity[s] }
}

// gzip is detected by magic bytes, as in MD5_INPUTS and bin/check_input.py
def isGzipped(f) {
    def magic = f.withInputStream { s -> [ s.read(), s.read() ] }
    return magic == [ 0x1f, 0x8b ]
}

workflow INPUT_QC {

    take:
    ch_input // channel: [ val(meta), path(fasta), path(gff), path(protein) or [] ]

    main:
    def ch_versions = channel.empty()

    MD5_INPUTS(ch_input)
    ch_versions = ch_versions.mix(MD5_INPUTS.out.versions.first())

    CHECK_DUPLICATES(MD5_INPUTS.out.tsv.collect(), params.allow_duplicate)
    ch_versions = ch_versions.mix(CHECK_DUPLICATES.out.versions)

    CHECK_INPUT_RAW(ch_input.map { meta, fasta, gff, _protein -> [ meta, fasta, gff ] })
    ch_versions = ch_versions.mix(CHECK_INPUT_RAW.out.versions.first())

    // Gate status per sample = worst of the raw status and its duplicates.json entry.
    // Only plain strings leave the map closure (no JsonSlurper LazyMap in channels).
    def ch_gate = CHECK_INPUT_RAW.out.json
        .combine(CHECK_DUPLICATES.out.json)
        .map { meta, raw_json, dup_json ->
            def raw_status = new groovy.json.JsonSlurper().parseText(raw_json.text).status as String
            def dup_entry  = new groovy.json.JsonSlurper().parseText(dup_json.text)[meta.id]
            def dup_status = (dup_entry?.status ?: 'FAIL') as String  // missing entry = pipeline error -> FAIL
            def status = worstStatus([raw_status, dup_status]) as String
            [ meta.id, status ]
        }

    def ch_branched = ch_input
        .map { meta, fasta, gff, protein -> [ meta.id, meta, fasta, gff, protein ] }
        .join(ch_gate, failOnMismatch: true, failOnDuplicate: true)  // gate processes never ignore errors
        .map { _id, meta, fasta, gff, protein, status -> [ meta, fasta, gff, protein, status ] }
        .branch { _meta, _fasta, _gff, _protein, status ->
            pass: status != 'FAIL'
            fail: true
        }
    def ch_pass_raw = ch_branched.pass.map { meta, fasta, gff, protein, _status -> [ meta, fasta, gff, protein ] }

    // AGAT cannot index a gz FASTA: decompress passing samples so `pass` always carries plain FASTA.
    def ch_fasta = ch_pass_raw
        .map { meta, fasta, _gff, _protein -> [ meta, fasta ] }
        .branch { _meta, fasta ->
            gz: isGzipped(fasta)
            plain: true
        }
    GUNZIP_FASTA(ch_fasta.gz)
    ch_versions = ch_versions.mix(GUNZIP_FASTA.out.versions.first())
    def ch_fasta_plain = ch_fasta.plain.mix(GUNZIP_FASTA.out.fasta)

    // Always normalize the GFF (adds missing gene/mRNA parents, e.g. CDS-only models).
    // Per-sample processes from here on use errorStrategy 'ignore' (conf/modules.config): a sample
    // whose task crashes drops out of the joins below and FINAL_STATUS reports it (missing:<stage>).
    // AGAT 1.6.1 reads only the first member of a multi-member gz (bgzip/BGZF) and exits 0 with
    // a truncated GFF: decompress every gz GFF first so AGAT always reads plain text.
    def ch_gff = ch_pass_raw
        .map { meta, _fasta, gff, _protein -> [ meta, gff ] }
        .branch { _meta, gff ->
            gz: isGzipped(gff)
            plain: true
        }
    GUNZIP_GFF(ch_gff.gz)
    ch_versions = ch_versions.mix(GUNZIP_GFF.out.versions.first())

    AGAT_CONVERTSPGXF2GXF(ch_gff.plain.mix(GUNZIP_GFF.out.gff))

    def ch_pass = ch_pass_raw
        .map { meta, _fasta, _gff, protein -> [ meta.id, meta, protein ] }
        .join(ch_fasta_plain.map { meta, fasta -> [ meta.id, fasta ] }, failOnDuplicate: true)
        .join(AGAT_CONVERTSPGXF2GXF.out.output_gff.map { meta, gff -> [ meta.id, gff ] }, failOnDuplicate: true)
        .map { _id, meta, protein, fasta, gff -> [ meta, fasta, gff, protein ] }

    AGAT_SPSTATISTICS(ch_pass.map { meta, _fasta, gff, _protein -> [ meta, gff ] })

    GFASTATS(
        ch_pass.map { meta, fasta, _gff, _protein -> [ meta, fasta ] },
        '',          // out_fmt: summary only, no sequence output
        '',          // genome_size
        '',          // target
        [ [], [] ],  // agp
        [ [], [] ],  // include_bed
        [ [], [] ],  // exclude_bed
        [ [], [] ],  // swiss-army-knife instructions
    )

    emit:
    pass       = ch_pass                          // channel: [ val(meta), path(fasta, plain), path(gff_normalized), path(protein) or [] ]
    status     = CHECK_INPUT_RAW.out.json         // channel: [ val(meta), path(raw_check.json) ] every sample
    duplicates = CHECK_DUPLICATES.out.json        // channel: path(duplicates.json)
    agat_stats = AGAT_SPSTATISTICS.out.stats_txt  // channel: [ val(meta), path(txt) ]
    gfastats   = GFASTATS.out.assembly_summary    // channel: [ val(meta), path(assembly_summary) ]
    versions   = ch_versions                      // channel: [ path(versions.yml) ]
}
