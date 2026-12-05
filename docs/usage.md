# plantannotator/plantannotator: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

<!-- TODO nf-core: Add documentation about anything specific to running your pipeline. For general topics, please point to (and add to) the main nf-core website. -->

## Requirements

The pipeline requires **Nextflow >= 25.10.4** (enforced by the manifest). With an older install, select a version for a single run:

```bash
NXF_VER=25.10.4 nextflow run plantannotator/plantannotator -profile test,docker --outdir results
```

## Samplesheet input

Create a comma-separated samplesheet with one row per genome and a header row:

```bash
--input '[path to samplesheet file]'
```

```csv title="samplesheet.csv"
id,fasta,gff,protein
genome_A,genome_A.fa.gz,genome_A.gff3.gz,genome_A.faa
genome_B,genome_B.fasta,genome_B.gff3,
```

| Column    | Description                                                                                            |
| --------- | ------------------------------------------------------------------------------------------------------ |
| `id`      | Required. Unique genome identifier: letters, digits, `.`, `_`, `-`; must start with a letter or digit. |
| `fasta`   | Required. Genome assembly FASTA (`.fa`, `.fasta`, `.fna`; may be gzipped).                             |
| `gff`     | Required. Gene annotation (`.gff`, `.gff3`; may be gzipped).                                           |
| `protein` | Optional. Protein FASTA (`.fa`, `.faa`, `.fasta`, `.pep`; may be gzipped). Leave empty if not given.   |

Relative paths are resolved against the directory you launch Nextflow from (the launch
directory), not against the location of the samplesheet. Absolute paths are the safest choice.

Author protein ids (`protein` column) are matched to the GFF3 transcript or gene they belong to.
Besides the GFF3 `ID`, the match uses the `Name`, `transcript_id`, `gene_id` and `Alias` attributes
and the CDS `protein_id` (NCBI RefSeq `XP_…` proteins), ignores source prefixes such as
`transcript:`, `gene:` (Ensembl Plants) and `rna-`, `cds-` (NCBI), and accepts common suffixes
such as `.p` (Phytozome), `.p1`, `-PA` and `.1`. If fewer than `--qc_min_protein_map` (default
90%) of the author proteins match, the sample FAILs: the protein file probably belongs to another
annotation.

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

## ncRNA annotation

Every genome that passes the input gate is scanned with Infernal `cmscan` against Rfam covariance models, and with tRNAscan-SE and barrnap. Rfam is downloaded (or taken from local files) once per run.

| Parameter            | Default | Description                                                                                                                                 |
| -------------------- | ------- | ------------------------------------------------------------------------------------------------------------------------------------------- |
| `--rfam_set`         | `mirna` | Which Rfam families to scan: `mirna`, `plant`, `all` or `custom` (see below).                                                               |
| `--rfam_custom_list` |         | Text file, one Rfam family name per line; required by, and only allowed with, `--rfam_set custom`.                                          |
| `--rfam_version`     | `15.1`  | Rfam release downloaded from `https://ftp.ebi.ac.uk/pub/databases/Rfam/<version>/` (`Rfam.cm.gz` and `Rfam.clanin`). `CURRENT` is rejected. |
| `--rfam_cm`          |         | Local `Rfam.cm` or `Rfam.cm.gz`; use together with `--rfam_clanin` instead of downloading.                                                  |
| `--rfam_clanin`      |         | Local `Rfam.clanin` matching `--rfam_cm`.                                                                                                   |
| `--cmscan_bins`      | `16`    | Number of length-balanced bins each genome is split into for parallel cmscan jobs.                                                          |

### Rfam family sets

Selection is by family name, so it works for any Rfam release. Model counts below are for Rfam 15.1.

- `mirna` (default, 313 models): families whose name starts with `MIR`.
- `plant` (632 models): miRNA, snoRNA, spliceosomal RNAs, plant SRP and U-RNAs, plastid RNAs, RNase MRP and telomerase RNA. This set includes 4 telomerase RNAs from non-plant organisms; they are kept so that the set reproduces an existing one.
- `all`: every Rfam model. The pipeline prints a warning at start-up. On a genome of about 2 Gb this can take weeks. It cannot finish within the 168 h per-bin limit of `CMSCAN_BIN` when the longest sequence is longer than roughly 400 Mb, because sequences are never split.
- `custom`: the families named in `--rfam_custom_list`. A name that is absent from the covariance models is a run-level error: the run stops before any cmscan and lists the missing names.

### Rfam version and local files

`--rfam_version` is a release label. A numeric version in a params file or config must be **quoted**, because Nextflow would read `14.10` as the number `14.1`, a different release:

```yaml title="params.yaml"
rfam_version: "14.10"
```

An unquoted number in a params or config file stops the run. On the command line `--rfam_version 15.1` works, but a value whose number form loses digits (such as `14.10`) stops the run. Quoting it on the command line does not help, because the shell strips the quotes; use a params file with a quoted string.

To use local files, give both `--rfam_cm` and `--rfam_clanin`, or neither. With local files the recorded `rfam_version` is `unspecified`; the md5 of the covariance models in `pipeline_info/rfam/rfam_info.tsv` identifies the release.

### Run time and `--cmscan_bins`

Each genome is split into at most `--cmscan_bins` bins of similar total length (the number of bins is `min(cmscan_bins, number of sequences)`). Sequences are never split, so the total wall time cannot be shorter than the time cmscan needs for the longest sequence, however many bins or cores are available. cmscan does not scale with threads, so each bin runs as its own job with `--cpu 1`. The `CMSCAN_BIN` time limit is 168 h.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run plantannotator/plantannotator --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run plantannotator/plantannotator -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull plantannotator/plantannotator
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [plantannotator/plantannotator releases page](https://github.com/plantannotator/plantannotator/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
