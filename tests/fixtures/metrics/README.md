# Metrics test fixtures (Task 8)

All files were produced on 2026-12-02 with the pinned pipeline containers (Docker), except the
FCS-GX reports, which are **transcribed** (see below). Container paths were neutral mounts
(`/data`, `/lin`), so no host path appears in any file.

## `busco_lineages/` and `metrics_good.{fa,faa}`

Written by `make_metrics_fixtures.py --lineage-src <dir>/liliopsida_odb12`, where `<dir>` holds the
extracted BUSCO `liliopsida_odb12.2026-05-22.tar.gz` (busco-data.ezlab.org/v5/data/lineages/,
md5 `b863055c725d2d1d3a40cf53ea9e26f1` per that server's `file_versions.tsv`). Re-running it gives
byte-identical files.

- `busco_lineages/` is one directory in the `--busco_lineages_path` layout that both tools read:
  - BUSCO: `lineages/testmini_odb12/`.
  - compleasm: `testmini_odb12` (symlink), the `.done` markers and `file_versions.tsv`.
- `testmini_odb12` is a 3-BUSCO subset of liliopsida_odb12: `141540at4447`, `177593at4447` and
  `197999at4447`. It holds only their hmms, prfl, scores_cutoff, links, ancestral(_variants),
  refseq_db and info rows.
  - It exists so the tests run BUSCO and compleasm for real without network access. It is not
    meant for assessing genomes.
  - BUSCO lineage datasets are derived from OrthoDB (https://www.orthodb.org). Credit BUSCO and
    OrthoDB (current citations at https://busco.ezlab.org), and check the licence terms published
    with the BUSCO datasets before redistributing a larger subset.
- `metrics_good.faa` holds the 3 ancestral proteins.
- `metrics_good.fa` contains:
  - `ctg1`: the 3 proteins reverse-translated as single-exon genes, with `CCCTAAA`x60 at the start
    and `TTTAGGG`x60 at the end;
  - `ctg2`: random sequence.
- Expected results (all verified):

  | Tool | Result |
  |---|---|
  | BUSCO protein | C 100% |
  | BUSCO genome | C 100% |
  | compleasm | S 100% |
  | tidk | telomere_ends 1 |

## `tool_outputs/` (inputs of `tests/bin/test_summarize_qc_metrics.py`)

| file | tool / container | command (in `/data`, lineage dir mounted read-only at `/lin`, `--network none`) | input |
|---|---|---|---|
| `busco_proteins.testmini.short_summary.json` | BUSCO 6.1.0, `community.wave.seqera.io/library/busco:6.1.0--c502c35c2ab05540` | `busco --cpu 2 -i metrics_good.faa -o bp -m proteins -l testmini_odb12 --download_path /lin --offline --opt-out-run-stats` | `metrics_good.faa` |
| `busco_genome.testmini.short_summary.json` | same | `busco --cpu 2 -i metrics_good.fa -o bg -m genome -l testmini_odb12 --download_path /lin --offline --opt-out-run-stats` | `metrics_good.fa` |
| `compleasm.testmini.summary.txt` | compleasm 0.2.9, `community.wave.seqera.io/library/compleasm:0.2.9--52aa1279fc8cbd91` | `compleasm run --threads 2 --assembly_path metrics_good.fa --output_dir cg --lineage testmini --odb odb12 -L /lin`, run through the URLError patch from `modules/nf-core/compleasm/run/compleasm-run.diff` | `metrics_good.fa` |
| `tidk.metrics_good.tsv` | tidk 0.2.7, `community.wave.seqera.io/library/tidk:0.2.7--e781b1e8244cc913` | `tidk search --string TTTAGGG --output metrics_good --dir tidk metrics_good.fa` (default window 10000) | `metrics_good.fa` |
| `busco_proteins.liliopsida_zero.short_summary.json` | BUSCO 6.1.0 (as above) | `busco --cpu 4 -i author.expected.clean.faa -o bp -m proteins -l liliopsida_odb12 --download_path /lin --offline` with the **full** liliopsida_odb12 (2821 BUSCOs) | `tests/fixtures/pipeline/author.expected.clean.faa` |
| `compleasm.liliopsida_zero.summary.txt` | compleasm 0.2.9 (as above, patched) | `compleasm run --threads 4 --assembly_path good.fa --output_dir cg --lineage liliopsida --odb odb12 -L /lin`, full liliopsida_odb12 | `tests/fixtures/pipeline/good.fa` |
| `tidk.good.tsv` | tidk 0.2.7 | `tidk search --string TTTAGGG --output good --dir tidk good.fa` | `tests/fixtures/pipeline/good.fa` |
| `fcs_adaptor.clean.report.txt` | FCS-adaptor 0.5.0, `docker.io/ncbi/fcs-adaptor:0.5.0` | `av_screen_x -o out_good/ --euk good.fa` | `tests/fixtures/pipeline/good.fa` |
| `fcs_adaptor.hit.report.txt` | same | `av_screen_x -o out_ad/ --euk adapt.fa` | `adapt.fa`: one 4,000 bp random contig (seed 3) with a 65 bp Illumina TruSeq adapter sequence inserted twice after base 2000 and once at the end |
| `fcsgx.clean.report.txt`, `fcsgx.exclude.report.txt` | **transcribed, not run** | none | none |

The FCS-GX reports are transcribed because a real run needs the GX database: about 470 GB for the
full database, or 4.6 GB for NCBI's test-only database. Their layout follows FCS-GX 0.5.x
`*.fcs_gx_report.txt`:

- a `##[["FCS genome report", 2, 1], {...}]` metadata line;
- the column header `#seq_id start_pos end_pos seq_len action div agg_cont_cov top_tax_name`,
  copied verbatim from the nf-core `fcsgx/rungx` module test snapshot of a real run;
- one tab-separated row per flagged sequence, whose `action` is EXCLUDE, TRIM, FIX, REVIEW,
  REVIEW_RARE or INFO.

The `EXCLUDE` row (`ctg9`, Streptomyces) is invented.

The test cases that need other percentages (C=60, 70, 92, 95, …) copy one of these real files and
rewrite only the numbers, so the parsed format is always the real one.

## `crash_busco_protein.config`

A test-only config used by `tests/pipeline_metrics.nf.test`. It makes BUSCO_PROTEIN fail with an
unknown option.
