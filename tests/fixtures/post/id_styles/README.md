# Author-protein ID styles

Small synthetic annotations written in the ID conventions of the three most common public
sources of plant annotations, used by `tests/bin/test_check_input_post.py`:

| style       | GFF3 transcript id              | peptide FASTA id         | link                          |
| ----------- | ------------------------------- | ------------------------ | ----------------------------- |
| `ensembl`   | `transcript:AT1G01010.1`        | `AT1G01010.1`            | `transcript_id`, `ID` prefix  |
| `refseq`    | `rna-XM_000001.1`               | `XP_000001.1`            | CDS `protein_id`              |
| `phytozome` | `Glyma.01G000100.1.Wm82.a4.v1`  | `Glyma.01G000100.1.p`    | mRNA `Name` + `.p` suffix     |

- `<style>.input.gff3`: the hand-written input GFF3 (gene / mRNA / exon / CDS lines in that
  source's attribute layout; ids, coordinates and sequences are invented).
- `<style>.agat.gff3`: `<style>.input.gff3` normalised by AGAT 1.6.1 exactly as the pipeline does
  (`agat_convert_sp_gxf2gxf.pl --gxf <in> --output <out> --locus_tag locus_tag,gene_id,ID`,
  container `community.wave.seqera.io/library/agat:1.6.1--1f8d94d325805bb4`), with the AGAT
  `# ` comment lines removed. This is what the post-extraction check reads, so it shows the
  attributes used for mapping (`Name`, `transcript_id`, `protein_id`) survive normalisation.
- `<style>.extracted.faa`: proteins named by transcript id, as AGAT extraction names them.
- `<style>.author.faa`: the proteins with that source's peptide FASTA headers.
- `unrelated.author.faa`: the same sequences under another annotation's ids; must not map.
