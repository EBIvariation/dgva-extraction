# The pipeline (ticket 23)

`dgva-extraction run` starts a Nextflow pipeline (`dgva_extraction/nextflow/`) from the DGVa study list to validated eva-sub-cli submission directories, with
each study's remappings files and DGVa JSON, and a status record of the run. It calls the `dgva-extraction` commands
and eva-submission's tools, as convertGVFtoVCF's pipeline does. Nothing is submitted.

## Running it

```bash
dgva-extraction run --output-dir /path/to/run_2026-12-10 --studies sample_studies.txt --species-group non-human
dgva-extraction run --output-dir /path/to/run_2026-12-10 --studies sample_studies.txt --species-group non-human --resume
```

A run takes only what changes from one run to the next; the deployment's settings are in the configuration (below).

| Option | What |
|---|---|
| `--output-dir` | the run's directory: outputs, status record, `run_params.yml`, Nextflow's log and trace |
| `--studies FILE` or `--study ACC` (repeatable) | the studies to run; default every study |
| `--species-group` | `all` (default), `human` or `non-human` |
| `--study-list` | a `list-studies` output, to skip listing the studies again (a full scan: off-hours) |
| `--no-validate` | skip the eva-sub-cli validation |
| `--resume` | run again what failed or changed, with the same options: after a VPN drop, or to run the light steps (contig names, validation) in the day from outputs the night wrote |
| `--dry-run` | print the parameters and the Nextflow command; connect and run nothing |

`run` checks the configuration and that the database account cannot write. It writes `run_params.yml` (the
parameters Nextflow gets, without credentials), then runs `nextflow run <package>/nextflow/main.nf` from the output
directory.
Once Nextflow has exited, it writes the status record again, so that steps killed at the very end are in it.
The pipeline is part of the package (`dgva_extraction/nextflow/`, installed with it by pip), so a pip-installed
dgva-extraction runs it as a checkout does.

Until they are released, eva-submission needs branch `allow-refseq-assembly-download` (genome_downloader.py refused
`GCF_` assemblies), and its ebi-eva-common-pyutils needs branch `refseq-assembly-without-duplicate-contigs` (a `GCF_`
download got every sequence twice).

## Configuration

A deployment is set up once, in the dgva-extraction configuration (`--config`, else `$DGVA_EXTRACTION_CONFIG`, else
`~/.dgva_extraction_config.yml`), kept outside the repository:

```yaml
DGVA:                                          # the database (README, "Configuration and logging")
  host: <database host>
  port: 1521
  service_name: <service>
  user: <SELECT-only account>
  password: <password>                         # or leave it out and set DGVA_PASSWORD
pipeline:
  genomes_dir: /path/to/genomes                # genome_downloader.py -o: <genomes_dir>/<species>/<accession>/
  biosamples_cache: /path/to/dgva_extraction_biosamples.tsv
  eva_submission_venv: /path/to/eva-submission/venv   # eva-submission installed with pip
  eva_sub_cli_venv: /path/to/eva-sub-cli/venv         # eva-sub-cli installed with pip
  executables:                                 # a path, or a name on the PATH
    nextflow: /path/to/nextflow                # optional, default: nextflow on the PATH
    vcf_validator: /path/to/vcf_validator
    vcf_assembly_checker: /path/to/vcf_assembly_checker
    biovalidator: /path/to/biovalidator
  nextflow_config: /path/to/site.config        # optional: the site's Nextflow configuration (below)
  work_dir: /path/to/scratch/work              # optional, default: <output-dir>/work
  database_forks: 2                            # optional: at most this many steps read the database at once
  max_attempts: 3                              # optional: tries per step
  publish_mode: link                           # optional: link (default) or copy, across file systems
```

Every step reads the same file: `run` passes its path to them, and they read the database account from it.
Missing keys, paths that don't exist and unknown keys are reported by name, before anything runs. A virtual
environment must hold the files its steps run (`bin/python`, and `bin/genome_downloader.py` for eva-submission);
each executable is resolved to an absolute path, so the steps run the same program on every node.

**The site's Nextflow configuration** (`nextflow_config`) sets the executor, and memory and time per label. Each try
gets `ext.base_memory` and `ext.base_time` times the attempt number. The pipeline's processes use its labels:

| Process | Labels |
|---|---|
| PLAN_RUN, STATUS_RECORD | `short_time`, `small_mem` |
| LIST_STUDIES | `default_time`, `default_mem` |
| DOWNLOAD_GENOME | `default_time`, `default_mem`, `datamover` |
| EXTRACT | `default_time`, `med_mem` |
| EXTRACT_LARGE (over 1 M submitted placements) | `med_time`, `big_mem` |
| REMAPPINGS, DGVA_JSON, VALIDATE | `default_time`, `med_mem` |
| RENAME_CONTIGS, METADATA | `default_time`, `default_mem` |

Every process also has the pipeline's `dgva` label. That label's error strategy replaces the site's generic one
(`withLabel` settings take precedence): a failure is retried while tries are left, then left in the status record,
and the run goes on (the site's strategy would end the whole run). Without a site configuration, the steps run
locally with no memory or time limit.

**eva-submission's configuration** (`$SUBMISSIONCONFIG`) is not needed by the pipeline. When it is set,
`genome_downloader.py` still reads its `eutils_api_key`, which raises NCBI's rate limit from 3 to 10 requests a
second.

Software, on every node that runs a step:

| Setting | What | Used by |
|---|---|---|
| dgva-extraction | the installation that runs `run` (the `dgva-extraction` beside its Python) | all the steps but RENAME_CONTIGS and VALIDATE |
| `eva_submission_venv` | eva-submission's virtual environment: `bin/python -m eva_submission.steps.rename_contigs_from_insdc_in_assembly` and `bin/genome_downloader.py` (installed from `bin/` by its `setup.py`) | DOWNLOAD_GENOME, RENAME_CONTIGS |
| `eva_sub_cli_venv` | eva-sub-cli's virtual environment: `bin/python` runs `dgva_extraction/nextflow/bin/dgva_validate_submission.py`, and `bin/` is put on the `PATH` for eva-sub-cli's own scripts (`format_metadata.py`...) | VALIDATE |
| `executables` | `nextflow`, `vcf_validator`, `vcf_assembly_checker`, `biovalidator`, as eva-sub-cli names them. VALIDATE links them under those names into a folder first on its `PATH`, where eva-sub-cli looks for them | VALIDATE; `vcf_validator` also REMAPPINGS |
| `timeout` | GNU coreutils (on macOS, `brew install coreutils`) | `run_step.sh` |

Services the steps reach:

| Service | Step | Setting |
|---|---|---|
| DGVa Oracle database | LIST_STUDIES, EXTRACT, REMAPPINGS, DGVA_JSON | the `DGVA` section; the network must reach the host (VPN off-site) |
| NCBI FTP and eutils | DOWNLOAD_GENOME | `eutils_api_key` in eva-submission's configuration, optional |
| EVA contig alias (`www.ebi.ac.uk/eva/webservices/contig-alias`) | RENAME_CONTIGS | none; `$CONTING_ALIAS_URL` overrides the URL |
| BioSamples (`www.ebi.ac.uk/biosamples`) | METADATA | none; answers are kept in `biosamples_cache` |

Files a run writes outside its output directory: the genomes (`genomes_dir`, shared with eva-submission and kept
between runs), the BioSamples cache (`biosamples_cache`, kept between runs) and the work directory, when `work_dir`
is set.

**Development.** `nextflow run dgva_extraction/nextflow/main.nf -params-file params.yml` runs the pipeline without `run`. The params
are those `run` writes to `run_params.yml`; their defaults are in `dgva_extraction/nextflow/nextflow.config`.

## Steps

```
LIST_STUDIES ─► PLAN_RUN ─► genomes.tsv ─► DOWNLOAD_GENOME (per assembly)
                   │                              │
                   ├─► submitted.tsv ─► EXTRACT (per study-assembly) ─► RENAME_CONTIGS (per study-assembly)
                   │                         │                                  │
                   │                         ├─► DGVA_JSON (per study)          │
                   │                         └──────────────► METADATA (per study) ─► VALIDATE (per study)
                   ├─► remapped.tsv ─► REMAPPINGS (per study)
                   └─► status.tsv ──────────────────────────────────────► STATUS_RECORD
```

1. **LIST_STUDIES**: `dgva-extraction list-studies --study ALL`, unless `study_list` is given. A full scan: off-hours.
   It gives each assembly's species (`assembly_species`, from `ORGANISM_CV`).
2. **PLAN_RUN**: `dgva-extraction plan-run` (`dgva_extraction/pipeline_plan.py`) writes:
   - `submitted.tsv`: the study-assemblies to extract, largest first, each `small` or `large` (over 1 M submitted
     placements);
   - `remapped.tsv`: the study-assemblies holding remapped placements;
   - `genomes.tsv`: every assembly to download, submitted or remapped, with its species;
   - `status.tsv`: what can't run: no submitted placements (`estd235`, remapped-only studies), no assembly accession
     (`Sscrofa3`, `Sorbi1`).
3. **DOWNLOAD_GENOME**, once per assembly. `dgva-extraction download-accession` gives the accession to download:
   GenBank first (`dgva_extraction/genome_download.py`). Then
   `genome_downloader.py -a <accession> -s "<species>" --allow_refseq` stores it under
   `<genome_downloader.output_directory>/<species>/<accession>/`. An assembly already there is not downloaded again.
   The FASTA and report come from its `FASTA:` and `REPORT:` lines.
4. **EXTRACT**: `dgva-extraction extract`, against the downloaded FASTA and report. CHROM is the submitted name
   (`docs/vcf-representation.md`, "Record rules", point 9), whatever names the FASTA uses.
5. **REMAPPINGS**: `dgva-extraction remappings --genomes`, per study, with the genomes of its remapped assemblies.
   Never submitted. Each VCF is checked with vcf_validator and listed in `<study>.remappings_validation.tsv`.
6. **RENAME_CONTIGS**: eva-submission's `rename_contigs_from_insdc_in_assembly --get_contig_from_vcf data`, per
   study-assembly, on that study-assembly's VCFs (as convertGVFtoVCF's `RENAME_CONTIGS.nf`). The renamed FASTA is a
   whole genome; it stays in the work directory, and only `metadata`'s cut-down FASTA is published.
7. **DGVA_JSON**: `dgva-extraction dgva-json`, once every study-assembly of the study is extracted.
8. **METADATA**: `dgva-extraction metadata --genomes`, with the renamed FASTAs, once every study-assembly is extracted
   and renamed. A study whose assemblies are all RefSeq-only exits 3: not submittable. One study at a time: the
   BioSamples cache is a single file.
9. **VALIDATE**: eva-sub-cli, natively, with call-home off (`dgva_extraction/nextflow/bin/dgva_validate_submission.py`). Passes when
   eva-sub-cli records the submission as ready for EVA; otherwise the failed checks are the status detail.
10. **STATUS_RECORD**: `dgva-extraction status-record` (`dgva_extraction/pipeline_status.py`).

A study with a failed study-assembly goes no further than its extraction: the DGVa JSON, metadata and validation
wait for all of them.

## Parallelism

| Group | Steps | At once | Why |
|---|---|---|---|
| database | LIST_STUDIES, EXTRACT, REMAPPINGS, DGVA_JSON | `database_forks` (2) | SELECT-only shared database; the large studies run off-hours |
| network | DOWNLOAD_GENOME | 2 | NCBI FTP and eutils |
| others | RENAME_CONTIGS, VALIDATE | the executor's limit | no database |
| one | METADATA | 1 | the shared BioSamples cache |

Each study moves on as soon as its own study-assemblies are done. Large study-assemblies are listed first and run
as EXTRACT_LARGE, with the site's `med_time` and `big_mem`.

## Failures and the status record

Every step runs through `dgva_extraction/nextflow/bin/run_step.sh`, which writes the step's status row
(`dgva-extraction step-status`):

- **ok**, **failed** with a cause, or **not_submittable** (exit code 3);
- the cause is short and shared by studies failing the same way:
  - `refused: unknown_chromosome` for refused records, from the statistics;
  - `DatabaseError ORA-01652` for an exception, with its database code;
  - `time limit` when the step ran out of time, and `out of memory`;
  - `FastaIndexError` when a genome's `.fai` doesn't match its FASTA: older than it (sequences appended since), placing
    sequences past its end, or a read short of bases. Remove the `.fai`; the next run builds it again;
  - otherwise the logged error, without its study and numbers;
- the detail is this study's (counts, message).

Retries, up to `max_attempts`:
- a database or network error (`DPY-1001/4011/6005`, `gaierror`, lost connections, `URLError`) exits 75 and is tried
  again after 2, then 4 minutes;
- the database out of temporary space (`ORA-01652`, which depends on the other sessions' load) exits 76 and is tried
  again after 10, then 20 minutes;
- a step out of time or memory is tried again with the more time and memory the site's labels give a later try.
  `run_step.sh` gives the command the task's time less 10 minutes (`timeout`), so a silent database hang ends and is
  recorded before the executor kills the task; a task killed by the executor (exit 137, 140, 143) is retried too.

Other failures are recorded and the run goes on. A task that fails on its last try without writing its status row
(killed by the executor, or failing outside `run_step.sh`) is found in Nextflow's trace
(`<output_dir>/pipeline_info/trace.tsv`): `killed by the executor (exit N)` or `task failed (exit N)`.

`<output_dir>/status/`:

| File | One row per |
|---|---|
| `status_steps.tsv` | step of a study-assembly or study (study, assembly, step, state, cause, detail) |
| `status_studies.tsv` | study: its state, the cause, its assemblies, and the failures of its remappings or DGVa JSON (`other_failures`) |
| `status_failures.tsv` | state, step and cause: the number of studies and examples, for triage into tickets |

A study's state follows the submission path: **failed** (first failure and its step), **not_submittable**, or the
last step reached: **extracted**, **converted** (submission directory written), **validated**. A failed download is
charged to every study of its assembly; a study the run never reached is **not_started**.

## Outputs

```
<output_dir>/plan/                 study list and plan
<output_dir>/extraction/<study>/   VCFs, statistics, side lists, logs, samples and experiment descriptions
<output_dir>/remappings/<study>/   remappings files, their vcf_validator results
<output_dir>/dgva_json/            <study>.dgva.json and section counts
<output_dir>/submission/<study>/   eva-sub-cli submission directory (metadata.json, VCFs, cut-down FASTA, report)
<output_dir>/validation/<study>/   eva-sub-cli's validation_output
<output_dir>/status/               the status record
```

## Tested so far

- Unit tests of the plan, step status, status record, trace and genome tables (`tests/test_pipeline.py`), of the
  download accession (`tests/test_genome_download.py`), and of the configuration's pipeline section and `run`
  (`tests/test_pipeline_run.py`).
- `nextflow lint`: no error.
- A local run through `dgva-extraction run`, with stand-ins for the database and network commands and a copy of the
  site's Nextflow configuration (executor local). Every step ran and was recorded:
  - a refused extraction, a RefSeq-only study, a study without submitted placements, a failed download charged to
    its study;
  - a network error retried and then passing;
  - a large study-assembly through EXTRACT_LARGE;
  - a task killed on every try (SIGKILL), retried, then recorded from the trace.

- A run on the cluster (SLURM, the site's Nextflow configuration and labels, eva-submission deployed there) on
  `estd193`: completed, the study recorded `not_submittable` (every assembly RefSeq-only).

- The sample studies on the cluster (32 studies, 2026-12-11), EXTRACT_LARGE included: the VCFs match the extractions
  from hand-built references, apart from contig names; failures recorded by cause.

- VALIDATE on the sample studies (cluster, 2026-12-16): 16 of the 19 submittable studies validated. The other 3 fail
  only on duplicated records that are in DGVa's data (`estd192`, `nstd106`, `nstd133`; `docs/edge-cases.md`, section
  1d). Every VCF passed the assembly check against the renamed FASTA (100% of REF bases match).

Not yet run: a retry on the cluster.
