# Refactoring analysis (ticket 26)

Analysis of `main` at `5f9d5d7` (2026-12-05): 4,301 lines of package code, 3,040 of tests, 39 SQL files, 569 tests.
Each candidate has an identifier (R1…), what it changes, what it gains and its risk.

**Chosen (2026-12-05):** every candidate (R1–R6, W1–W3, C1, C2, M1, X1–X3). `pytest-cov` was not chosen. See
"Status" at the end for what was done.

The refactor follows three design goals:
- the main extraction path (`reader.py`: rows → records; `vcf_writer.py`: records → lines) reads top to bottom as its
  steps, with the details in named helpers;
- a value that picks a behaviour does so through a table (a dict, or `vcf_keys.yaml`), not a chain of `if`;
- special cases, study-specific ones first, are in dedicated functions that say which study and which
  `edge-cases.md` section they handle, called from one place. The main path names no study.

No candidate changes the output: every one is checked against the golden output (see "Regression baseline").

## Where the complexity is

The longest functions (lines, `if` count):

| Function | Lines | `if`s |
|---|---:|---:|
| `vcf_writer.py` `VcfLineBuilder.build` | 136 | 33 |
| `cli.py` `extract` | 117 | 11 |
| `reader.py` `StudyReader._placement_record` | 76 | 17 |
| `reader.py` `_plan_variant` | 64 | 10 |
| `metadata.py` `MetadataBuilder.analysis` | 57 | 7 |
| `reader.py` `StudyReader._annotation_info` | 51 | 17 |

Nearly half the complexity is in four functions: `build`, `extract`, `_placement_record` and `_annotation_info`. They
are the main extraction path.

## Candidates

### Reader (`reader.py`, 870 lines)

**R1. `_placement_record` as a sequence of steps.** It now does 10 things inline: placement class, W2, coordinate
fallbacks with three side-list reasons, confidence intervals, parents, gap and annotation INFO, the repeat counts with
`nstd128`'s reference-allele calls, the region/call branch, the zygosity and copy number guards, and the record
itself. The new shape is:
```python
row = self._checked_row(placement_id, group)      # class, W2
start, end = self._coordinates(...)                # None -> side-listed
info = self._info(row, group, parents)            # the field table (R2) + per-study lookups
...
if self._is_reference_repeat_call(...):           # nstd128, edge-cases 4b: dedicated function
```
Gain: the main path fits on one screen and names no study. Risk: low (pure moves).

**R2. A field table for the single-valued INFO fields.** `_annotation_info`, `_gap_info` and `_region_text` repeat
the same pattern for 12 columns: read (sometimes as MIN/MAX), strip, parse (text, integer, float, flag), guard, then
set the key. One table replaces the 17 `if`s:
```python
FIELDS = (
    Field('submitter_variant_id', 'SUBMITTER_VARIANT_ID', parse=text),
    Field('variant_description', 'DESCRIPTION', parse=text, single=True),
    Field('submitted_length', 'SUBMITTED_VARIANT_LENGTH', parse=integer, single=True),
    Field('log2_ratio', 'LOG2_RATIO', parse=number, single=True),
    Field('low_quality', 'LOW_QUALITY', parse=flag_one),
    Field('clinical_significance', 'CLNSIG', parse=clinvar_style, calls_only=True),
    ...
)
```
The rules that aren't one column → one key stay as named functions: `SOMATIC` from the origin, `HGVS` without
`NOT_GIVEN`, `SUBMITTED_VARIANT_TYPE` when it differs, `MUTATION_ORDER`. `_region_text` reuses the table, so its copy of
the submitter ID and description logic goes. Gain: adding a field is one line. Risk: low; the error messages keep their
text.

**R3. One structure for the per-study lookups.** `records()` and `_read_annotations()` fill 7 dictionaries with 7
similar loops (`multi_links`, `allele_frequencies`, `phenotypes`, `links`, `allele_counts`, `breakpoint_orders`,
`study_samples`), and `StudyReader` carries 16 fields. They move to a `StudyLookups` class, built once by
`StudyLookups.read(database, study, assembly)` with one `_group_by_accession(query, value)` helper. `StudyReader`
keeps only the reading state (counts, side list, plans). Gain: `records()` reads as "read lookups, plan, stream,
merge". Risk: low.

**R4. One guard for  "several values that disagree".** The same guard is written 7 ways: `_single`, the
zygosity/copy number loop, allele frequencies, allele counts, mutation orders, reference repeat counts, and
`_single_placement_row`. One `_one_value(accession, plural, values)` covers them. Risk: low (messages kept).

**R5. Multi-placement planning by dispatch.** `_plan_variant` has four cases in one function (breakend pair,
complex single breakends, span, linked). They split into `_plan_translocation`, `_plan_complex`, `_plan_span` and
`_plan_linked`, chosen by an ordered list of (test, planner). Risk: low.

**R6. The breakpoint-order and translocation-region special cases.** `_informative_breakpoint_orders`
(`estd212`/`estd216`/`estd206`, `nstd115`) is already its own function: it moves next to the other special cases and
gets its `edge-cases.md` reference. `_translocation_records` (`nstd83`) repeats `_check_w2` and should call it
instead. `SIGNED_CI_STUDIES` (`estd219`) is the one study named in code. It stays as a table, documented as such.

### Writer (`vcf_writer.py`, 621 lines)

**W1. `VcfLineBuilder.build` as steps, with one function per representation.** Its 136 lines do the following:
- choose the ALT count (copy numbers, repeat counts);
- check the confidence intervals and the submitted sequence;
- pick one of four representations, inline: breakend, deleted sequence, sequence, symbolic (45 lines alone);
- add the common INFO and event types, merge the record's INFO, set the `AF` default, and format.

The new shape is:
```python
contig, allele, alt_count = self._allele(record)            # copy number / tandem repeat rules
alleles = REPRESENTATIONS[self._representation(record, ...)](self, record, contig, ...)  # dispatch table
info = {**alleles.info, **self._common_info(record), **record.info}  # duplicate keys still refused
```
Each representation returns `Alleles(pos, ref, alt, symbolic, info)`. `is_tandem_repeat` stops being set in four
branches: it follows from `symbolic`. Gain: the largest function in the code goes. Risk: medium. The INFO key order
comes from `vcf_keys.yaml`, not from insertion order, so merging in another order doesn't change the bytes. The golden
output checks that.

**W2. The `SVLEN` and `END` rules as a function.** The rules for coordinates, submitted length (insertions) and the
missing `SVLEN` for file-defined alleles become `_svlen(allele, record, alt_count)`, with each rule in one line and its
reason. Risk: low.

**W3. One statistics writer.** `cli.extract` writes the per-file statistics and refusal examples itself, while
`Statistics.write_tsv` already does the same thing with a different layout. The study statistics file moves to one
function. Risk: low; the layout of `stats.tsv` is kept.

### Orchestration (`cli.py`, 672 lines)

**C1. `extract` out of the CLI.** Its 117 lines contain three closures: `new_writer`; `writer_for`, which decides the
file layout (`regions`, `calls[_<description>][.<sample>]`); and `write_call`, which handles per-sample routing and
refusals. They move to a new module, `extraction.py`, as a `StudyExtraction` class with `writer_for`, `write`,
`finish` and `write_statistics`. `cli.extract` is left with opening the reference and the database and printing the
summary. Gain: the file layout is testable without the CLI. Risk: low to medium.

**C2. The check steps out of the CLI.** The 8 `_check_*` functions (200 lines: database streaming and TSV writing)
move to `checks.py`, next to their summaries, with `CHECK_STEPS` built from one registry dict. `duplicate_placements`
moves with them. Risk: low.

### Metadata (`metadata.py`, 624 lines)

**M1. `MetadataBuilder` split by section.** Optional: it reads clearly already. `analysis` (57 lines) would split into
`_regions_analysis` and `_calls_analysis`, and the samples section (5 methods) into its own class. Risk: low; lowest
priority.

### Across the code

**X1. History out of code comments.** 65 comments cite tickets, sprints or decision dates ("ticket 20, decided
2026-12-04"), and the module docstrings of `reader.py` and `vcf_writer.py` are lists by ticket. Comments should state
the rule and point to `docs/vcf-representation.md` or `docs/edge-cases.md`, where the decisions and their dates stay.
This is the same principle as removing the GVF framing. Risk: none (comments only).

**X2. Shared test factories.** `call()` is defined in both `test_samples.py` and `test_vcf_writer.py`, with different
signatures. `FakeDatabase` lives in `test_reader.py` and `test_cli.py` imports it from there. A `tests/factories.py`
would hold the row, record and fake-database builders. Risk: none for the output.

**X3. Docs that name private functions.** `docs/edge-cases.md` names `_annotation_info()`, `_read_annotations()`,
`_mutation_order()`, `_single()` and others, and every rename breaks them. Those references would name the rule and
the module instead (`reader.py`, "field table"). This is done alongside each candidate.

### Checked and found clean

- Every SQL file is used, and every key in `vcf_keys.yaml` is written.
- Only one study is named in package code (`SIGNED_CI_STUDIES`).

## Regression baseline

- **Golden output:** made with the frozen `main` (`5f9d5d7`, a git worktree in `~/dgva_ticket26/baseline_src`) by
  `~/dgva_ticket26/run_golden.sh SRC OUT`, with output in `~/dgva_ticket26/golden`. It covers:
  - the 35 study-assemblies of tickets 18–20, which include every species with a local reference: human (NCBI35,
    NCBI36, GRCh37), soybean (`estd237`), green monkey (`nstd114`) and cattle (`nstd60`);
  - their side lists, and their metadata JSON (with a cached BioSamples lookup and no live queries);
  - the `annotations` check for 4 studies.
- **Comparison:** `python ~/dgva_ticket26/compare.py golden new` compares every file. It leaves out logs and
  normalises only the run directory, the timings of the checks and the run figures of `stats.tsv` (seconds, memory,
  open-file limit). The VCFs carry no run date, so they must be byte-identical.
- **Unit tests:** `pytest` after each candidate.

## Status (2026-12-05)

Every chosen candidate is done, on the branch `ticket26-refactor`; the first part is in commit `6b7c4c0`, and the
rest is uncommitted. 574 tests pass (569 plus 5 new, in `tests/test_study_extraction.py`: the file layout and the
field table), and pyflakes is clean.

| Function | Before (lines, `if`s) | After |
|---|---|---|
| `VcfLineBuilder.build` | 136, 33 | 34, 5, plus one method per representation and `_svlen` |
| `cli.extract` | 117, 11 | 19, 0; the routing is in `study_extraction.StudyExtraction` |
| `StudyReader._placement_record` | 76, 17 | 30, 5 |
| `_annotation_info` + `_gap_info` + `_region_text` | 51 + 26 + 10, 25 | `info_fields.FIELDS` (13 entries) and `_info` (24, 7) |
| `_plan_variant` | 64, 10 | four planners in `placement_plans.PLANNERS` |
| `MetadataBuilder.analysis` | 57, 7 | 20, 3, plus `_regions_analysis` and `_calls_analysis` |

`cli.py` went from 672 to 288 lines and the reader from 870 to 506. The package as a whole grew from 4,301 to about
4,600 lines (docstrings, imports and the small types: `Field`, `Alleles`, `Repeats`). The tests are the same size;
their shared builders are in `tests/factories.py`.

**Module names (decided 2026-12-05):** the modules have two-word names where one word was vague. The test files of
renamed modules follow (`test_reader.py` → `test_study_reader.py`, and so on).

| Before | After |
|---|---|
| `reader.py`, `record.py`, `extraction.py`, `lookups.py` | `study_reader.py`, `variant_record.py`, `study_extraction.py`, `study_lookups.py` |
| `biosamples.py`, `database.py`, `experiments.py`, `reference.py` | `biosample_lookup.py`, `database_connection.py`, `experiment_descriptions.py`, `reference_genome.py` |
| `fields.py`, `samples.py`, `keys.py`, `metadata.py` | `info_fields.py`, `sample_routing.py`, `vcf_definitions.py`, `submission_metadata.py` |
| `checks.py`, `check_steps.py`, `edge_cases.py`, `reports.py` | `check_summaries.py`, `check_queries.py`, `study_edge_cases.py`, `report_helpers.py` |
| `ExtractionError` in `fields.py` | `extraction_errors.py` |

Unchanged: `vcf_writer.py`, `placement_plans.py`, `cli.py`, `config.py` and `genotype.py`.

The changes visible outside the code are:
- Two error messages now use the shared wording: reference repeat counts and allele counts ("several … that
  disagree"). Neither is written to an output file.
- `tests/test_edge_cases_list.py` now also scans `study_edge_cases.py` and `study_extraction.py`. It finds the same set
  of reasons as before the refactor.
- Output strings that mention a sprint or a date are unchanged, because they are part of the output: the losses file
  and the checks summary.
- **The SQL files are byte-identical to `main`.** X1 first reworded their comments too. Oracle treats comments as
  part of the query text, so every query was parsed again and could get a new execution plan. In the first comparison
  run, `nstd106` and `estd1` hung waiting for their first placement rows (38 minutes and 3 h 50 min, against 11 and
  5 minutes in the baseline). With the original text they took 38 s and 292 s. The comment changes were reverted;
  the history in SQL comments stays until it can be removed with each query timed again, as the ticket requires.

### Regression result

The refactored code (before the renames) and the golden output from `main` were compared on the 35 study-assemblies:
**15,323 files compared, no difference in content.** That covers every VCF, statistics file and side list, the
metadata JSON and submission directories of the 20 studies that have one, and the 4 `annotations` checks.
- The only two differences are the directory form in the `vcf_mapping_file.csv` of `nstd84` and `nstd94` (relative
  instead of absolute). Their metadata was re-run by hand after the disk filled up during the run (each human study's
  submission directory holds a 2.7 GB FASTA); apart from the directory the files are identical.
- `nstd2` fails in both runs (`NT_` contigs missing from the local reference), and the metadata of the 11 studies on
  RefSeq-only assemblies is refused in both, as decided in ticket 19.
- **After the renames:** five varied study-assemblies (`nstd83`, `nstd133`, `estd237`, `nstd114`, `estd192`) were
  extracted again: 820 files, no difference. The `nstd84` and `nstd94` metadata above was also written by the renamed
  code.
