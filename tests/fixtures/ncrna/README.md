# ncRNA test fixtures

| file | content | md5 |
|---|---|---|
| `multi.fa` | `assets/test_data/genome.fa.gz` (chr 4, 1,500,000 bp) cut into `seg1`..`seg5`, 300,000 bp each (`seg2`..`seg5` carry the description `test description`) | `729054ec54a58c60ddfa533b2eb75144` |
| `rrna.fa` | `rrna_pos` (5,000 bp random + a plant 5.8S rRNA in the middle) and `telo_start` (3,000 bp: 2,000 bp `CCCTAAA` repeats, then random) | `adf3c5400727d97b70369d7d95e0d115` |
| `mini.cm`, `fmt2_sample.tbl` | synthetic unit-test inputs of `bin/cmscan_tbl2gff3.py` / `bin/rfam_subset.py` | |
| `make_ncrna_fixtures.py` | builds `multi.fa` and `rrna.fa` (fixed seed 20261204; byte-identical on re-run) | |
| `multi.plant.rfam.gff3`, `multi.plant.tbl_rows.txt` | golden NCRNA output for `multi.fa`, `plant` subset of the test CM: the GFF3 and the tblout data rows (no `#` lines, sorted). Both the 1-bin and the 3-bin subworkflow test must reproduce them exactly (binning equivalence). Taken from a 1-bin run whose 4 hits match the table below; regenerate only that way | |
| `custom_mir159_mir390.txt` | custom list of two families with no hit in `multi.fa` | |
| `crash_cmscan_merge.config`, `crash_cmscan_bin.config` | test-only configs that make CMSCAN_MERGE (sample `ncrna_crash`) / one CMSCAN_BIN bin (sample `good`, `bin001`) exit non-zero via an unknown option | |

The Rfam test CM (`assets/test_data/rfam/Rfam.test.cm`, md5 `de5f158b8f37cf2d67320813d4f40b93`) and its
clanin (`Rfam.test.clanin`, md5 `a5c5ec322e087794c44ae57cb4e79db2`) are described in
`assets/test_data/README.md`.

## `rrna_pos` source

Rfam 15.1 SEED alignment of RF00002 (`5_8S_rRNA`), downloaded from
`https://rfam.org/family/RF00002/alignment/stockholm` (md5 `51938d17a8d4d9dab4ec3589e616c18b`).
**Deviation from the plan:** that SEED has no *Arabidopsis thaliana* sequence. The closest plant in it is
*Brassica napus* (Brassicaceae, the family of Arabidopsis), `D10840.1/200-355` (EMBL D10840.1, 156 nt,
ungapped, U to T). barrnap 0.9 `--kingdom euk` detects it, so the SSU fallback (RF01960) was not needed.
The sequence is not in the repository's scripts; `make_ncrna_fixtures.py` takes the Stockholm file as
`--seed-sto`:

```bash
curl -fL -o RF00002.sto https://rfam.org/family/RF00002/alignment/stockholm
python3 tests/fixtures/ncrna/make_ncrna_fixtures.py --seed-sto RF00002.sto
```

## Container images (reuse these in Task 4)

These are the images of the nf-core modules the pipeline uses.

| tool | image |
|---|---|
| Infernal 1.1.5 (`cmfetch`, `cmpress`, `cmscan`) | `community.wave.seqera.io/library/infernal:1.1.5--8877beae3740ff72` |
| barrnap 0.9 | `community.wave.seqera.io/library/barrnap:0.9--847dcfa21d3169b7` |
| tRNAscan-SE | `community.wave.seqera.io/library/trnascan-se_gzip_findutils:15c0475b13b49f03` (reports **2.0.13**, Jul 2026, not 2.0.12) |

## Verification (observed 2026-12-04, docker, `--network none`)

Infernal on `multi.fa` with the 6-model CM:

```bash
cmpress -F Rfam.test.cm
cmscan --cut_ga --rfam --nohmmonly -Z 1.5 --clanin Rfam.test.clanin --oclan --fmt 2 \
       --tblout multi.tbl -o multi.out Rfam.test.cm multi.fa
```

| model | seq | from | to | strand | score | E-value | genome coordinate (seg offset added) |
|---|---|---|---|---|---|---|---|
| MIR166 | seg2 | 69996 | 69851 | - | 81.1 | 1.6e-20 | 369851-369996 - |
| U2 | seg3 | 215273 | 215468 | + | 169.7 | 3.2e-38 | 815273-815468 + |
| snoR138 | seg3 | 87898 | 88053 | + | 165.6 | 1.6e-36 | 687898-688053 (+ here; the plan lists snoR138 as - and tblout from/to are in scan order; the interval is identical) |
| MIR5635 | seg4 | 123940 | 124121 | + | 214.7 | 2.7e-47 | 1023940-1024121 + |

Exactly these 4 hits, no other. MIR159 and MIR390 have none, as intended. Scores match the controller's
earlier run on the whole 1.5 Mb sequence; segment offsets are 300,000 x (segment - 1).

barrnap 0.9 (`barrnap --kingdom euk rrna.fa`): 1 feature, `rrna_pos 2427..2574 + 5_8S_rRNA`
(E 4.1e-33, L=148/156); none on `telo_start`. `barrnap --kingdom euk` on the 1.5 Mb genome: 0 features.

`telo_start` alone (a FASTA with no rRNA): barrnap exits 0 and writes a GFF3 with only the header line
(`Found 0 ribosomal RNA features`). It does **not** fail. So the dummy sequence is not needed to keep
barrnap itself from failing; in tests it only shows that adding `telo_start` does no harm (`rrna.fa` still
gives exactly 1 hit). Whether an empty GFF breaks a downstream step is not tested here.

tRNAscan-SE (`-E`, 4 threads) on the genome: 8 tRNAs (Lys-CTT, His-GTG, Pro-AGG, Thr-TGT, Phe-GAA,
Glu-TTC, Val-AAC, Gln-CTG).

`python bin/rfam_subset.py --cm assets/test_data/rfam/Rfam.test.cm --set all` gives the 6 names and
`--set mirna` gives 4 (`tests/bin/test_rfam_subset.py::test_real_test_cm`).

## Reproducibility

`make_ncrna_fixtures.py` and `make_test_rfam.py` were each run twice (second time into a scratch directory);
all four output md5s were identical.
