# `-profile test` dataset

Small, real plant data for `-profile test` and `tests/default.nf.test`. It covers
*Arabidopsis thaliana* TAIR10 chromosome 4, bases 1 to 1,500,000, with its Araport11 gene models
and their proteins. It is used as the `protein` column, so the author-protein path is exercised.
BUSCO and compleasm use the committed synthetic lineage in `busco_lineages/` (below), so nothing is
downloaded.
The run is fully offline only under docker, where compleasm runs with `--network none`; under
singularity or conda compleasm 0.2.9 still tries to reach busco-data.ezlab.org and, without network
access, waits for a connection timeout (about 2 minutes per task) before it continues.

| file | content |
|---|---|
| `genome.fa.gz` | chromosome `4`, bases 1 to 1,500,000 (one sequence, header `>4`) |
| `annotation.gff3.gz` | 487 top-level genes, each lying fully inside 1 to 1,500,000, with all their features (11,721 feature lines). These are 400 protein-coding `gene` and 87 `ncRNA_gene` (lncRNA, miRNA, ncRNA, snoRNA, snRNA, tRNA). |
| `proteins.faa.gz` | 400 proteins, one per protein-coding gene: the longest isoform (ties: Ensembl canonical, then smallest ID). Ensembl headers are kept verbatim. |
| `busco_lineages/` | the offline synthetic lineage `synthchr4_odb12` (10 BUSCOs, no BUSCO/OrthoDB data) |
| `make_test_data.py` | builds the three data files from the Ensembl Plants downloads |
| `make_test_lineage.py` | builds `busco_lineages/` and the metrics-test lineage from `proteins.faa.gz` and random sequence |

Expected test results: every check PASSES, and `sample_status.tsv` reads `test_genome PASS - -`.
These are the checks and their values:

- post: `n_genes` 400, `n_extracted_proteins` 400, `author_protein_map_rate` 1.0, `author_protein_seq_identical` 1.0.
- BUSCO protein: C 80% (8 of 10). compleasm: S 80%. `telomere_ends` 1.

## Source: Ensembl Plants release 63 (TAIR10 assembly, Araport11 gene annotation)

No login is needed. The files were downloaded on 2026-12-02 with these commands:

```bash
B=https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-63
curl -fLO $B/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.chromosome.4.fa.gz
curl -fLO $B/gff3/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.63.chromosome.4.gff3.gz
curl -fLO $B/fasta/arabidopsis_thaliana/pep/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz
```

| downloaded file | md5 | `sum` (matches Ensembl `CHECKSUMS`) |
|---|---|---|
| `Arabidopsis_thaliana.TAIR10.dna.chromosome.4.fa.gz` | `06f254cdc1b4ecdc06bcb11421838f69` | `59639 5521` |
| `Arabidopsis_thaliana.TAIR10.63.chromosome.4.gff3.gz` | `618b2070f7f515d88857e5f5898cfb28` | `35689 1431` |
| `Arabidopsis_thaliana.TAIR10.pep.all.fa.gz` | `bd35b7acf4fa1a9852a449e048bdf871` | `45574 9472` |

To extract, run this from the repository root (Python 3, standard library only). The output is
deterministic: gzip mtime is 0 and no file name is stored, so re-running gives the md5s below.

```bash
python3 assets/test_data/make_test_data.py \
    --dna Arabidopsis_thaliana.TAIR10.dna.chromosome.4.fa.gz \
    --gff Arabidopsis_thaliana.TAIR10.63.chromosome.4.gff3.gz \
    --pep Arabidopsis_thaliana.TAIR10.pep.all.fa.gz \
    --outdir assets/test_data
```

The script makes these changes to the source data:

- **Genome:** it keeps the first 1,500,000 bases of chromosome 4 under the header `>4`.
- **GFF selection:** it keeps every top-level feature lying fully inside 1 to 1,500,000, plus all
  of its descendants, in source order. A gene that crosses the 1.5 Mb boundary is dropped whole.
- **GFF header:** it drops the `chromosome` line and rewrites `##sequence-region` to 1 to 1,500,000.
- **GFF IDs:** it removes Ensembl's `gene:` and `transcript:` prefixes from `ID` and `Parent`
  values. This restores the native Araport11 IDs (`AT4G00005`, `AT4G00005.1`) that the peptide
  FASTA uses. `CDS:` IDs are left as they are, because a bare CDS ID would duplicate its mRNA ID.
  Without this step, no author protein maps: `AT4G00005.1` does not match `transcript:AT4G00005.1`,
  even after isoform-suffix normalisation.
- **Proteins:** it keeps one peptide per protein-coding gene in the subset, as described in the
  table above.

| committed file | md5 (gz) | md5 (uncompressed) |
|---|---|---|
| `genome.fa.gz` | `5c858ccdf33934daad31d81fc8db159e` | `af011d1c5b195aa5dd5ea21bc3f32db9` |
| `annotation.gff3.gz` | `bee0dff04028c7ed0f79b7c35e3fcbb4` | `0c2cd13320fb8f9c236ac512aa2ef1c8` |
| `proteins.faa.gz` | `a8d5a709729ab95a185622da4a89867e` | `3b327120a9fe37555cd0cebc976df067` |

### Attribution and terms

- **Assembly:** TAIR10, from The Arabidopsis Information Resource. Cite Lamesch et al. (2012)
  *Nucleic Acids Res* 40:D1202–D1210, doi:10.1093/nar/gkr1090.
- **Gene annotation:** Araport11. Cite Cheng et al. (2017) *Plant J* 89:789–804, doi:10.1111/tpj.13415.
- **Distribution:** Ensembl Plants release 63. Cite Yates et al. (2022) *Nucleic Acids Res*
  50:D996–D1003, doi:10.1093/nar/gkab1007. Ensembl's disclaimer
  (https://www.ensembl.org/info/about/legal/disclaimer.html) states: "Ensembl imposes no
  restrictions on access to, or use of, the data provided".

## `busco_lineages/` (`synthchr4_odb12`)

**`synthchr4_odb12` is a synthetic test fixture. It contains no BUSCO or OrthoDB data and is not a
lineage for assessing genomes.** It only has the file layout of a BUSCO odb12 lineage, so that BUSCO
and compleasm run for real, offline, on the test data. Every file is made by
`make_test_lineage.py` from two sources: Araport11 proteins in `proteins.faa.gz` (attribution
above), and pseudo-random protein sequences with fixed seeds.

busco-data.ezlab.org is not needed at test time. `conf/test.config` sets
`busco_lineage = 'synthchr4_odb12'` and `busco_lineages_path = assets/test_data/busco_lineages`.
BUSCO then runs with `--offline`, and compleasm reads the same directory through its per-task shim.

**The 10 BUSCOs:**

| BUSCO id | seed sequence | expected |
|---|---|---|
| `101at0` … `108at0` | Araport11 `AT4G00026.1`, `AT4G00030.1`, `AT4G00070.1`, `AT4G00080.1`, `AT4G00100.1`, `AT4G00140.1`, `AT4G00163.1`, `AT4G00170.1` | Complete, single copy |
| `109at0`, `110at0` | 250 aa random protein (Python `random.Random(109)` / `(110)`) | Missing |

- IDs are `<int>at0`: BUSCO 6.1.0 needs the `<int>at` prefix, and taxid 0 does not exist, so no ID
  can clash with an OrthoDB group.
- The 8 proteins are the first 8, in file order, of the 150–300 aa proteins whose HMM hits no other
  protein of `proteins.faa.gz` (hmmsearch, E ≤ 1e-3). The first 16 such proteins were checked, and
  BUSCO protein mode and compleasm called every one Complete single-copy.
- Each HMM is built by `hmmbuild` (HMMER 3.4) with `--amino --cpu 1 --seed 42 -n <int>`. The input
  is an ungapped alignment of the seed sequence plus 9 copies, each with 15% random substitutions
  (`random.Random(1000 + <int>)`). The `DATE` line is dropped so that rebuilds are byte-identical.
- `scores_cutoff` is half the score of each HMM against its own seed sequence. The script checks
  that no HMM reaches its cutoff on any protein of `proteins.faa.gz` or of
  `tests/fixtures/pipeline/author.expected.clean.faa`, except a present BUSCO on its own protein.
- There is no `lengths_cutoff`. Both tools then call a match Complete when it covers at least 80%
  of the HMM, the odb12 rule.

**Files, and why each is there.** This was established by reading the BUSCO 6.1.0 and compleasm
0.2.9 sources in the pipeline containers. It was then confirmed by ablation on the metrics lineage
(`tests/fixtures/metrics/busco_lineages/`): each file was deleted in turn, and BUSCO proteins, BUSCO
genome (miniprot) and the patched compleasm were re-run with `--network none`.

| file | read by | without it |
|---|---|---|
| `lineages/<name>/dataset.cfg` (`name`, `domain`, `creation_date`, `number_of_BUSCOs`, `number_of_species`) | BUSCO | BUSCO fails (no file, or any one of these 5 keys missing) |
| `lineages/<name>/hmms/<id>.hmm` | both | both fail |
| `lineages/<name>/scores_cutoff` | both | both fail |
| `lineages/<name>/refseq_db.faa.gz` (one `<id>_0` record per BUSCO: its seed) | BUSCO genome (miniprot), compleasm | both fail; BUSCO proteins unaffected |
| `lineages/<name>/ancestral_variants` (the seeds) | BUSCO tblastn steps only (not run here) | same results, but BUSCO warns that the dataset is an old version |
| `<name>` → `lineages/<name>` (symlink) | compleasm | compleasm fails |
| `<name>.done` | compleasm | compleasm tries to download the lineage and fails |
| `eukaryota_odb12.done` | compleasm | compleasm tries to download its default lineage and fails |
| `file_versions.tsv` (one row: name, date `2000-01-01`, md5 of the uncompressed `refseq_db`, `Eukaryota`, `lineages`) | compleasm | compleasm fails offline |
| `placement_files.done`, `placement_files/` | compleasm | same results; compleasm creates both in its `-L` directory (the pipeline's shim, not the library) |

`prfl/`, `info/`, `ancestral` and `links_to_ODB12.txt` are not needed in these modes, and they are
not written. BUSCO checks that `prfl/` is non-empty only if it exists; it is used only by Augustus.

Rebuild both lineages, plus `tests/fixtures/metrics/metrics_good.{fa,faa}`, from the repository root:

```bash
python3 assets/test_data/make_test_lineage.py
```

This needs Python 3 and HMMER 3.4. A local `hmmbuild` 3.4 is used if one is on `PATH`. Otherwise
HMMER runs in the pipeline's BUSCO container (`community.wave.seqera.io/library/busco:6.1.0--c502c35c2ab05540`,
HMMER 3.4) through docker. The committed files were built that way. Re-running gives byte-identical
files. This command checks that:

```bash
find assets/test_data/busco_lineages -type f | LC_ALL=C sort | xargs md5sum | md5sum
```

It must print `a742f5b8059dcd5d03163a41e2b06aff`, when run from the repository root.

The test therefore reports 8/10 = 80% from both BUSCO protein (C 80%, S 80%) and compleasm (S 80%).
80% equals the default `--qc_min_busco_protein`, so `busco_protein_complete` PASSES.

## `rfam/` (ncRNA test CM)

`rfam/Rfam.test.cm` holds 6 covariance models and `rfam/Rfam.test.clanin` the Rfam clan file restricted to
them, for the ncRNA module and subworkflow tests. They are not `cmpress`-ed (the pipeline does that).

- **Source:** Rfam 15.1, https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/ (licence CC0). Input md5s:
  `Rfam.cm` `07e11b5779200f3b7ea07fd3bd4f546a`, `Rfam.clanin` `9c526f544f0b2789f8e15f5de746f92a`.
- **Models** (in this order, fetched with `cmfetch` of Infernal 1.1.5): `MIR166`, `MIR5635` (hit in the test
  genome), `MIR159`, `MIR390` (no hit), `U2`, `snoR138` (non-miRNA, hit). The clanin keeps one clan,
  `CL00006 U2`; the other 5 models are in no clan.
- **Cite:** Ontiveros-Palacios N et al. (2025) Rfam 15: RNA families database in 2025. *Nucleic Acids Res*
  53:D258-D267, doi:10.1093/nar/gkae1023 (the latest paper listed on https://rfam.org).

| committed file | md5 |
|---|---|
| `rfam/Rfam.test.cm` | `de5f158b8f37cf2d67320813d4f40b93` |
| `rfam/Rfam.test.clanin` | `a5c5ec322e087794c44ae57cb4e79db2` |

Rebuild from the full Rfam 15.1 files (Python 3 and `cmfetch`, or docker for the infernal 1.1.5 container;
the inputs are only read, indexing happens on a temporary copy). Re-running gives byte-identical files:

```bash
python3 assets/test_data/make_test_rfam.py --cm Rfam.cm --clanin Rfam.clanin
```

Matching ncRNA fixtures (`multi.fa`, `rrna.fa`) and the results of running Infernal, barrnap and tRNAscan-SE
on them are in `tests/fixtures/ncrna/README.md`.
