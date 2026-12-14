# dgva-extraction

Extracts the structural variants of the Database of Genomic Variants archive (DGVa) from its Oracle database into
VCF, for the migration of DGVa into the European Variation Archive (EVA). Part of EVA-2269.

DGVa's GVF files lack fields on millions of submitted variants, so the migration reads the database instead (option B
of the DGVa migration plan). This repository holds that reader and a VCF writer written from scratch. 

## What it does

- **Reads** one study on one submitted assembly, streaming its submitted placements in database order. It follows the
  rules measured in the gap analysis:
  - submitted and remapped placements are told apart, and only submitted ones are written to the submitted VCFs;
  - withdrawn variants are left out;
  - the W items and the confidence-interval sources are handled as in the reference document.
- **Writes** one VCF record per DGVa accession and placement, with the accession in the ID column. The output is
  deterministic: the same records give the same bytes.
- **Fails the study** rather than dropping data: a type with no SO term or not in the allele table, a value with no
  VCF key, or rows that disagree all stop the study. Types with no VCF 4.4 allele get one defined in the file's header.
- **Lists** what is in no VCF (withdrawn, unplaced, remapped-only and no-position variants; placements with no start or
  chromosome; duplicate placements) in a side list per study.
- **Keeps DGVa's remapped placements apart:** one labelled VCF per study and target assembly, never submitted
  ([`docs/remappings.md`](docs/remappings.md)).
- **Keeps all the metadata:** the eva-sub-cli metadata JSON, and a DGVa JSON per study with every DGVa metadata value
  as submitted and what the VCFs can't hold ([`docs/dgva-json.md`](docs/dgva-json.md)).

The VCF representation (keys, record rules, open decisions) is in
[`docs/vcf-representation.md`](docs/vcf-representation.md). The DGVa data the extraction does not yet handle is
listed in [`docs/edge-cases.md`](docs/edge-cases.md): keep it up to date as cases are found or fixed. The keys are in
[`dgva_extraction/etc/vcf_keys.yaml`](dgva_extraction/etc/vcf_keys.yaml).

## Database safety

dgva-extraction **runs only with a `SELECT`-only account** on the `DGVA` schema.

- At start it checks the session's privileges, and stops if it finds any write privilege.
- It never commits, runs no DDL or PL/SQL, and rolls back before closing.
- SQL is kept in [`dgva_extraction/sql/`](dgva_extraction/sql) and takes bind variables only.
- Extracting a large study (`estd214`, `estd219`) and running `list-studies` over all studies read tens of millions of
  rows. Run them outside busy hours.

## Install

```bash
python -m venv .venv && . .venv/bin/activate
pip install -e '.[test]'
pytest
```

The writer's tests run [vcf-validator](https://github.com/EBIvariation/vcf-validator) on the VCFs they write when
`vcf_validator` is on the `PATH`. CI installs it.

## Configuration and logging

Configuration and logging use [ebi-eva-common-pyutils](https://github.com/EBIvariation/eva-common-pyutils), as
eva-submission does:
- the YAML file is loaded into the shared `cfg`;
- each module logs through `logging_config` (`--debug` sets the level to debug).

Credentials are read from a YAML file **outside the repository** (never commit one). It is found at the `--config`
path, else at `$DGVA_EXTRACTION_CONFIG`, else at `~/.dgva_extraction_config.yml`. Its `pipeline` section holds the
deployment's settings for `run` (`docs/pipeline.md`, "Configuration"). The `DGVA` section uses the same keys as
convertGVFtoVCF's config, so one file can serve both:

```yaml
DGVA:
  host: <database host>
  port: 1521
  service_name: <service>
  user: <SELECT-only account>
  password: <password>   # or leave it out and set DGVA_PASSWORD
  schema: DGVA
  arraysize: 10000
```

## Usage

The `dgva-extraction` commands fall into three groups. **Production** is the Nextflow pipeline: use it for every
conversion, whether one study or the whole database. The commands it runs are listed so that a failed step can be
understood or run again by hand. **Exploration** commands query the database to study DGVa's content; their findings
are in `docs/`. **Development** entry points maintain the package's own files.

### Production: the pipeline

`dgva-extraction run` runs the whole conversion as a Nextflow pipeline (`dgva_extraction/nextflow/`): study list, genome download
(GenBank first, `genome_downloader.py --allow_refseq`), extraction, remappings, contig renaming
(`rename_contigs_from_insdc_in_assembly`), DGVa JSON, metadata, eva-sub-cli validation, and a status record. A run
names only its studies and output directory; the deployment's paths are in the configuration's `pipeline` section.
See [`docs/pipeline.md`](docs/pipeline.md), and its "Configuration" section.

```bash
dgva-extraction run --output-dir /path/to/run --studies sample_studies.txt --species-group non-human [--resume]
```

The steps call these commands. Run one by hand only to look into a step (its command is in the task's
`.command.sh`):

| Command | Pipeline step | Writes |
|---|---|---|
| `list-studies` | LIST_STUDIES | the study-assemblies, their counts per placement class and species (full scan: off-hours) |
| `plan-run` | PLAN_RUN | what to download, extract and remap, and what cannot run |
| `download-accession` | DOWNLOAD_GENOME | prints the accession to download: the GenBank counterpart of a GCF, else the GCF (no database) |
| `extract` | EXTRACT | one study on one submitted assembly: a regions VCF and a calls VCF (separate EVA analyses), statistics, refused-record side list |
| `remappings` | REMAPPINGS | DGVa's remapped placements of a study, per target assembly (`docs/remappings.md`); never submitted |
| `dgva-json` | DGVA_JSON | the DGVa JSON of a study (`docs/dgva-json.md`), with the variants that are in no VCF |
| `metadata` | METADATA | the eva-sub-cli submission directory of a study: metadata JSON, VCFs, cut-down FASTA |
| `step-status` | every step, through `run_step.sh` | the status row of a step |
| `status-record` | STATUS_RECORD | the status record of the run |

```bash
# For example, one study on one submitted assembly, then its DGVa JSON
dgva-extraction --config ~/dgva/config.yaml extract --study estd1 --assembly GCA_000001405.1 \
    --fasta GCA_000001405.1.fa --assembly-report GCA_000001405.1_assembly_report.txt --output-dir output/
dgva-extraction --config ~/dgva/config.yaml dgva-json --study estd1 --extraction-dir output/ --output-dir output/
```

### Exploration: DGVa's content

Read-only queries behind the rules in `docs/vcf-representation.md` and `docs/edge-cases.md`. Rerun them when the
database or a rule changes; they are not part of a conversion.

```bash
# Off-hours checks over the whole database (full scans): study list, types in use, experiments, calls analyses per
# discovery description, validations, samples, gaps, annotations. One TSV per step and summary.md, updated after each
# step. --step and --study restrict it, for a short trial.
caffeinate -i dgva-extraction --config ~/dgva/config.yaml checks --output-dir checks_$(date +%F)

# Variant types in use and their symbolic allele; exits 1 when a type in use is missing from etc/symbolic_alleles.yaml
dgva-extraction --config ~/dgva/config.yaml check-types

# Variants of a study with several submitted placements on one assembly (docs/vcf-representation.md, open point 4)
dgva-extraction --config ~/dgva/config.yaml duplicate-placements --study nstd133 --output nstd133.duplicates.tsv

# Variants of a study that are in no VCF (withdrawn, remapped only, no position); the DGVa JSON holds them too
dgva-extraction --config ~/dgva/config.yaml side-list --study estd1 --output estd1.side_list.tsv
```

### Development

```bash
pytest                                   # unit tests; the writer's run vcf_validator when it is on the PATH
python -m dgva_extraction.dgva_json      # regenerate etc/dgva_json_schema.json after changing the DGVa JSON sections
```

## Code layout

An extraction goes database rows → `VariantRecord`s → VCF lines:

- `study_reader.py`: streams one study's records on one assembly (its main path: check, coordinates, INFO, record);
  - `study_lookups.py`: what is read once per study (experiments, samples, links, frequencies…);
  - `info_fields.py`: the table of single-valued INFO fields (column → key and parser);
  - `placement_plans.py`: variants with several placements (breakend pairs, spans, linked records);
  - `study_edge_cases.py`: the ways particular studies store their data, one function each, citing
    `docs/edge-cases.md`;
  - `experiment_descriptions.py`: the merged experiment descriptions, which decide the calls analyses;
  - `extraction_errors.py`: `ExtractionError`, which fails a study;
- `variant_record.py`: the record, independent of where it was read from;
- `vcf_writer.py`: builds each line (breakend, deleted sequence, sequence or symbolic allele) and writes sorted VCFs;
  - `vcf_definitions.py`: the INFO/FORMAT key table and the symbolic alleles (`etc/`);
  - `reference_genome.py`: the indexed FASTA, and the assembly report's contig names (CHROM is the submitted name);
- `study_extraction.py`: routes records to their VCFs (regions, calls per description, per sample) and writes the
  statistics and side list; `sample_routing.py` and `genotype.py` decide the per-sample VCFs and genotypes;
- `submission_metadata.py` and `biosample_lookup.py`: the eva-sub-cli metadata JSON;
- `remappings.py`: the remappings files (the reader with the remapped placement class, the RefSeq copies, the
  `Remap failed` placements);
- `pipeline_run.py`: the production entry point (`run`); `genome_download.py`: which assembly the pipeline downloads
  (GenBank first); `pipeline_plan.py` and
  `pipeline_status.py`: the pipeline's run plan and status record;
- `dgva_json.py`: the DGVa JSON, its schema (`etc/dgva_json_schema.json`) and the target table
  (`etc/metadata_targets.tsv`);
- `check_queries.py` and `check_summaries.py`: the off-hours checks (their queries, and their database-free
  summaries);
- `database_connection.py` (the SELECT-only connection and the SQL in `sql/`), `config.py`, `report_helpers.py`;
- `cli.py`: the commands.

## Licence

Apache 2.0. See [LICENSE](LICENSE).
