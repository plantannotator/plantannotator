//
// NCRNA: Rfam (cmscan), tRNA (tRNAscan-SE -E) and rRNA (barrnap --kingdom euk) per genome.
//
//   run level, once:  Rfam.cm + Rfam.clanin (--rfam_cm/--rfam_clanin, or RFAM_DOWNLOAD of
//                     --rfam_version) -> RFAM_SELECT (--rfam_set) -> RFAM_PREPARE (cmfetch subset,
//                     cmpress, clanin filtered to the subset, rfam_info.tsv)
//   per genome:       SPLIT_FASTA_BINS (length-balanced bins, sequences never cut, -Z = genome Mb)
//                     -> one CMSCAN_BIN per bin -> CMSCAN_MERGE (bins in bin-number order)
//                     -> <id>.cmscan.tbl.gz, <id>.rfam.gff3, <id>.miRNA.gff3
//                     TRNASCANSE -> <id>.tRNA.stats; TRNA_GFF3 -> <id>.tRNA.gff3 (header added
//                     when tRNAscan-SE wrote a 0-byte file: zero tRNAs)
//                     BARRNAP_EUK -> <id>.rRNA.gff3
//
// Input is the plain FASTA of gate-passed samples only. The per-genome processes run under
// errorStrategy 'ignore' (conf/modules.config): a crash drops that sample's output, and
// FINAL_STATUS reports it as FAIL missing:<kind>. A sample is merged only when every one of its
// bins finished, so a crashed bin never yields a partial (silently incomplete) Rfam result.
// The run-level Rfam processes keep the aborting default: their failure is a pipeline error.
//
include { RFAM_DOWNLOAD    } from '../../../modules/local/rfam_download/main'
include { RFAM_SELECT      } from '../../../modules/local/rfam_select/main'
include { RFAM_PREPARE     } from '../../../modules/local/rfam_prepare/main'
include { SPLIT_FASTA_BINS } from '../../../modules/local/split_fasta_bins/main'
include { CMSCAN_BIN       } from '../../../modules/local/cmscan_bin/main'
include { CMSCAN_MERGE     } from '../../../modules/local/cmscan_merge/main'
include { TRNASCANSE       } from '../../../modules/nf-core/trnascanse/main'
include { BARRNAP_EUK      } from '../../../modules/local/barrnap_euk/main'
include { TRNA_GFF3        } from '../../../modules/local/trna_gff3/main'

workflow NCRNA {

    take:
    ch_genome // channel: [ val(meta), path(fasta) ]  plain FASTA of gate-passed samples

    main:
    def ch_versions = channel.empty()
    def rfam_set = params.rfam_set as String
    def custom_list = params.rfam_custom_list ? file(params.rfam_custom_list, checkIfExists: true) : []

    //
    // Rfam, prepared once per run. Every channel here is a value channel, so each CMSCAN_BIN
    // task gets the same subset.
    //
    def ch_cm
    def ch_clanin
    def source
    def version_label
    if (params.rfam_cm) {
        // user files: their release is not known to the pipeline, so none is claimed
        ch_cm         = channel.value(file(params.rfam_cm, checkIfExists: true))
        ch_clanin     = channel.value(file(params.rfam_clanin, checkIfExists: true))
        source        = 'user'
        version_label = 'unspecified'
    } else {
        RFAM_DOWNLOAD(params.rfam_version.toString())
        ch_cm         = RFAM_DOWNLOAD.out.cm
        ch_clanin     = RFAM_DOWNLOAD.out.clanin
        source        = 'download'
        version_label = params.rfam_version.toString()
        ch_versions   = ch_versions.mix(RFAM_DOWNLOAD.out.versions)
    }

    RFAM_SELECT(ch_cm, rfam_set, custom_list)
    ch_versions = ch_versions.mix(RFAM_SELECT.out.versions)

    RFAM_PREPARE(ch_cm, ch_clanin, RFAM_SELECT.out.models, rfam_set, source, version_label)
    ch_versions = ch_versions.mix(RFAM_PREPARE.out.versions)

    //
    // cmscan, one task per bin
    //
    SPLIT_FASTA_BINS(ch_genome, params.cmscan_bins)
    ch_versions = ch_versions.mix(SPLIT_FASTA_BINS.out.versions.first())

    // one bin is emitted as a bare path, several as a list
    def ch_split = SPLIT_FASTA_BINS.out.bins
        .map { meta, fas, zmb -> [ meta, [ fas ].flatten(), zmb.text.trim() ] }

    CMSCAN_BIN(
        ch_split.flatMap { meta, fas, zmb -> fas.collect { fa -> [ meta, fa, zmb ] } },
        RFAM_PREPARE.out.rfam_dir,
        RFAM_PREPARE.out.clanin
    )
    ch_versions = ch_versions.mix(CMSCAN_BIN.out.versions.first())

    // groupKey with the sample's bin count: a group is released as soon as all its bins are
    // done, and a group left incomplete by a crashed bin is dropped (no partial merge).
    def ch_merge_in = CMSCAN_BIN.out.tbl
        .map { meta, tbl -> [ meta.id, tbl ] }
        .combine(ch_split.map { meta, fas, _zmb -> [ meta.id, meta, fas.size() ] }, by: 0)
        .map { _id, tbl, meta, n -> [ groupKey(meta, n), tbl ] }
        .groupTuple()
        .map { key, tbls -> [ key.getGroupTarget(), tbls ] }

    CMSCAN_MERGE(ch_merge_in)
    ch_versions = ch_versions.mix(CMSCAN_MERGE.out.versions.first())

    //
    // tRNA and rRNA on the whole genome
    //
    TRNASCANSE(ch_genome, true, false, true, false)   // write_stats, write_fasta, write_gff, write_bed
    TRNA_GFF3(TRNASCANSE.out.gff)
    ch_versions = ch_versions.mix(TRNA_GFF3.out.versions.first())

    BARRNAP_EUK(ch_genome)
    ch_versions = ch_versions.mix(BARRNAP_EUK.out.versions.first())

    emit:
    rfam_gff   = CMSCAN_MERGE.out.gff        // channel: [ val(meta), path(<id>.rfam.gff3) ]
    mirna_gff  = CMSCAN_MERGE.out.mirna_gff  // channel: [ val(meta), path(<id>.miRNA.gff3) ]
    cmscan_tbl = CMSCAN_MERGE.out.tbl        // channel: [ val(meta), path(<id>.cmscan.tbl.gz) ]
    trna_gff   = TRNA_GFF3.out.gff           // channel: [ val(meta), path(<id>.tRNA.gff3) ]
    trna_stats = TRNASCANSE.out.stats        // channel: [ val(meta), path(<id>.stats) ]
    rrna_gff   = BARRNAP_EUK.out.gff         // channel: [ val(meta), path(<id>.rRNA.gff3) ]
    rfam_info  = RFAM_PREPARE.out.info       // channel: path(rfam_info.tsv)
    versions   = ch_versions                 // channel: [ path(versions.yml) ]
}
