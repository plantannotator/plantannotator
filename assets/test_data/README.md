# `-profile test` dataset

Small, real plant data for `-profile test` and `tests/default.nf.test`. It covers
*Arabidopsis thaliana* TAIR10 chromosome 4, bases 1 to 1,500,000, with its Araport11 gene models
and their proteins. It is used as the `protein` column, so the author-protein path is exercised.
BUSCO and compleasm use the committed lineage in `busco_lineages/` (below), so nothing is downloaded.
The run is fully offline only under docker, where compleasm runs with `--network none`; under
singularity or conda compleasm 0.2.9 still tries to reach busco-data.ezlab.org and, without network
access, waits for a connection timeout (about 2 minutes per task) before it continues.

| file | content |
|---|---|
| `genome.fa.gz` | chromosome `4`, bases 1 to 1,500,000 (one sequence, header `>4`) |
| `annotation.gff3.gz` | 487 top-level genes, each lying fully inside 1 to 1,500,000, with all their features (11,721 feature lines). These are 400 protein-coding `gene` and 87 `ncRNA_gene` (lncRNA, miRNA, ncRNA, snoRNA, snRNA, tRNA). |
| `proteins.faa.gz` | 400 proteins, one per protein-coding gene: the longest isoform (ties: Ensembl canonical, then smallest ID). Ensembl headers are kept verbatim. |
| `busco_lineages/` | the offline lineage `testchr4_odb12`, a 10-BUSCO subset of `liliopsida_odb12` |
| `make_test_data.py` | builds the three data files from the Ensembl Plants downloads |
| `make_test_lineage.py` | builds `busco_lineages/` from the BUSCO `liliopsida_odb12` dataset |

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

## `busco_lineages/` (`testchr4_odb12`)

busco-data.ezlab.org is not needed at test time. `conf/test.config` sets
`busco_lineage = 'testchr4_odb12'` and `busco_lineages_path = assets/test_data/busco_lineages`.
BUSCO then runs with `--offline`, and compleasm reads the same directory through its per-task shim.

The directory uses the same layout as `tests/fixtures/metrics/busco_lineages/` (see the README
there). It holds the BUSCO `lineages/testchr4_odb12/`, plus the compleasm symlink, `.done` markers
and `file_versions.tsv`.

**Source:** BUSCO `liliopsida_odb12.2026-05-22.tar.gz`, from busco-data.ezlab.org/v5/data/lineages/
(md5 `b863055c725d2d1d3a40cf53ea9e26f1`, per that server's `file_versions.tsv`). It was built with:

```bash
python3 assets/test_data/make_test_lineage.py --lineage-src <dir>/liliopsida_odb12
```

Re-running gives byte-identical files. This command checks that:

```bash
find assets/test_data/busco_lineages -type f | LC_ALL=C sort | xargs md5sum | md5sum
```

It must print `f3d3f1a2de446d30e974d026eb2267c7`, when run from the repository root.

**How the 10 BUSCOs were chosen:**

1. The full `liliopsida_odb12` (2,821 BUSCOs) was run offline on this test data with the
   pipeline's containers:
   - BUSCO 6.1.0 protein mode on `proteins.faa`:
     `busco -m proteins -l liliopsida_odb12 --offline`. Result: C 2.1% [S 58, D 2], F 0.2%.
   - compleasm 0.2.9 on `genome.fa`: `compleasm run --lineage liliopsida --odb odb12 -L <lib>`.
     Result: S 59, D 0, F 4.
2. 55 BUSCOs were Complete (single copy) in both runs. 2,754 were Missing in both.
3. From these, the script takes:
   - **present:** the 8 with the smallest `hmms/<id>.hmm` + `prfl/<id>.prfl`. These are
     `186298at4447`, `160957at4447`, `39648at4447`, `179215at4447`, `110322at4447`,
     `143793at4447`, `200698at4447` and `157904at4447`.
   - **absent:** the 2 smallest of the Missing set, `182422at4447` and `197999at4447`.

The test therefore reports a non-zero completeness of 8/10 = 80% from both BUSCO protein and
compleasm. 80% equals the default `--qc_min_busco_protein`, so `busco_protein_complete` PASSES.

`testchr4_odb12` is a test fixture. It is not a lineage for assessing genomes. BUSCO lineage
datasets are derived from OrthoDB (https://www.orthodb.org). Credit BUSCO and OrthoDB; the current
citations are at https://busco.ezlab.org.
