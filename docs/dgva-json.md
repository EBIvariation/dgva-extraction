# The DGVa JSON

`dgva-extraction dgva-json` writes one file per study, `<study>.dgva.json`. It holds every DGVa metadata value of the
study as DGVa stored it, and what the study's VCFs can't hold. It can be read without the Oracle database or the
eva-sub-cli metadata JSON, and is archived with the study's VCFs (plan decision D2; how it is archived is plan step
4.3).

```
dgva-extraction dgva-json --study estd1 --extraction-dir <where extract wrote the study> --output-dir <dir>
```

It writes:
- `<study>.dgva.json`, validated against the schema before it is written;
- `<study>.dgva_json_sections.tsv`: the number of database rows behind each section, for the status record.

## Rules

- **A full copy, as submitted.** The eva-sub-cli JSON holds copies of some values, changed where its model needs it
  (placeholder emails, clipped texts, one organism, the first contact as the project centre). The DGVa JSON keeps
  every row of every metadata table of the study, unchanged. A value is not cleaned: an email that isn't an address
  stays as it was submitted.
- **No value, no key.** A null column is left out of its entry, and a section with no rows is left out of the file.
  `study` is always there.
- **Every row read is written.** A row whose parent isn't in the file (a method of an experiment of another study,
  say) fails the study rather than being dropped. So a section with rows in the database is never empty in the file,
  and `<study>.dgva_json_sections.tsv` says how many rows each section has.
- **Database IDs stay out.** Rows are linked by the submitter's IDs (`submitterExperimentId`,
  `submitterSamplesetId`, `submitterSampleId`, `submitterSubjectId`), which are the names the VCFs and an Exchange XML
  use. The internal DGVa IDs (`EXPERIMENT_ID`, `SAMPLE_ID`...) are not written, except `placementId` in
  `placementsNotInVcf`, which finds the placement in the cold-storage copy.
- **Kinds of value.** Dates and timestamps are `YYYY-MM-DDTHH:MM:SS` (DGVa dates have no time zone); the load days
  are `YYYY-MM-DD`. 0/1 columns are booleans; any other value in them fails the study. Numbers are integers where the
  column holds integers.
- **Code lists are resolved.** A phenotype is written as its database and term (`HP`, `HP:0001250`), an organism with
  its scientific name, a study type with its description.

## Sections

The schema (`dgva_extraction/etc/dgva_json_schema.json`) describes every key; each description ends with the
database column it comes from, in brackets.

| Section | One entry per | From |
|---|---|---|
| `study` | the study (an object): `DGVA_STUDY`, with `aliases` and every one of its `organisms` | database |
| `submissions` | `DGVA_SUBMISSION` row: load ID, schema versions, test and indirect flags | database |
| `contacts` | `STUDY_CONTACT` row | database |
| `publications` | PubMed ID of the study, with the title, author, journal, year and abstract DGVa stored | database |
| `comments`, `updates` | `STUDY_COMMENT`, `STUDY_UPDATE` row | database |
| `files` | `STUDY_FILE` row, without its content (the files are archived with the study, plan step 6) | database |
| `experiments` | experiment, with its `experimentDescriptionId` and its methods, analyses, detections, platforms (with their links), links, URLs, libraries, linked experiments and curation | database |
| `experimentDescriptions` | merged experiment description (`D1`, `V1`, `G1`...): what the calls analyses and `VALIDATION_RESULT` name, with its method types, analysis types, detection methods, platforms and merged experiments, as the calls VCF header describes it | `study_experiments.sql` |
| `samplesets` | sampleset, with its organisms, phenotypes, phenotype descriptions and links | database |
| `samples` | sample, with its samplesets and links (BioSample links are among them) | database |
| `subjects` | subject, with its samples, collections, family relationships, phenotypes and phenotype descriptions | database |
| `pseudoSamples` | VCF sample column that is not a DGVa sample: one per sampleset whose calls have no sample, and `<study>_unspecified_samples` | `extract`'s `<study>.samples.tsv` |
| `regionAssertionMethods` | Exchange assertion method ID used by the study's regions, with its method and number of regions, so that an Exchange XML can be rebuilt | database |
| `variantLoadDates` | day and record type (region or call) the study's variants were loaded, with their number | database |
| `variantsNotInVcf` | variant in no VCF: withdrawn (with the reason and the withdrawing study), no placement, remapped only, no position only | `study_side_list.sql`, as `side-list` |
| `placementsNotInVcf` | submitted placement of a variant that `extract` didn't write, with its assembly and reason | `extract`'s `<study>_<assembly>.side_list.tsv` |
| `submittedFilesNotRecovered` | submitted file holding data DGVa didn't load and that isn't recovered (R3) | `etc/submitted_files_not_recovered.yaml` |

Variant-level values that a VCF can express are in the VCFs, not here (`docs/vcf-representation.md`).

## One target per column

`dgva_extraction/etc/metadata_targets.tsv` lists every database column of the plan's step 1 table (the "Gap table"
of `reference/dgva-oracle-schema.md` in the planning repository) with its one target:

- `dgva_json:<path>`, a key of this file (`experiments[].methods[].methodType`);
- `vcf:<key>`, an INFO or FORMAT key of `etc/vcf_keys.yaml`, or `ALT` or the sample column;
- `remappings:<key>`, an INFO key of the remappings files, or `side_list` (D3, `docs/remappings.md`);
- `archive:`, kept with the study (the submitted files' content);
- `none: <why>`, for a column that is empty for submitted data or that follows from another value.

`eva_copy` names the eva-sub-cli field that also receives the value. The rows with `-` as their step 1 row are the
other columns the file holds (values that also reach the GVF or the eva-sub-cli JSON, code lists, link tables).
`tests/test_dgva_json.py` checks that:
- each step 1 column is listed once, with one target of a known kind;
- every `dgva_json` target is a key of the file, and every `vcf` target a key of `etc/vcf_keys.yaml`;
- every database column the file holds is in the table (nothing is written that the table doesn't list).

## Changing the file

The sections are described once, by `SECTIONS` in `dgva_extraction/dgva_json.py`: each names its query
(`sql/dgva_json_*.sql`), its values (column → key, kind and description) and its child sections. The same table
reads the rows, builds the JSON and builds the schema. To change the file:
1. change `SECTIONS` (and the query);
2. bump `SCHEMA_VERSION` (a new key is a minor version, a removed or renamed key a major one);
3. regenerate the schema: `python -m dgva_extraction.dgva_json`;
4. update `etc/metadata_targets.tsv`. The tests fail until the schema and the table match the sections.

## Not in the file

- Values a VCF holds: they are in the VCFs.
- Remapped placements: the remappings files (D3, `docs/remappings.md`).
- The submitted files themselves (`STUDY_FILE.FILE_CONTENT`): archived with the study.
- Values recovered from submitted files (plan step 1, item 7, R7–R12): not read yet (decision D5 open).
