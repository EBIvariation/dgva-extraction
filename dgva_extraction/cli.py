"""dgva-extraction command line.

Every command that reads the database runs only with the SELECT-only account: the connection is refused if the
session holds any write privilege (see dgva_extraction.database).
"""
import argparse
import glob
import logging
import os
import resource
import shutil
import sys
import time

from ebi_eva_common_pyutils.logger import logging_config as log_cfg

from dgva_extraction import __version__, checks
from dgva_extraction.config import database_config, load_config
from dgva_extraction.database import DgvaDatabase
from dgva_extraction.keys import SymbolicAlleles
from dgva_extraction.record import is_so_id
from dgva_extraction.reader import ExtractionError, StudyReader, placement_class, study_side_list, \
    write_side_list
from dgva_extraction.biosamples import BioSampleLookup
from dgva_extraction.genotype import GenotypeError, PloidyMap
from dgva_extraction.metadata import Assembly, Loss, MetadataBuilder, MetadataError, RefSeqOnlyAssembly, \
    StudyMetadataRows, read_sample_links, study_vcfs, write_json, write_losses, write_reference_subset
from dgva_extraction.reference import FastaReference, Genome, ReferenceLookupError
from dgva_extraction.samples import CopyNumberError, SampleError, SampleRouter, StudySamples, VcfSample, \
    file_name_part, parse_copy_number
from dgva_extraction.vcf_writer import HandlePool, StudyVcfWriter, VcfLineBuilder

logger = log_cfg.get_logger(__name__)


def peak_memory_mb():
    """Peak resident memory of this process (ru_maxrss is in bytes on macOS, kilobytes on Linux)."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / (1024 * 1024) if sys.platform == 'darwin' else peak / 1024


def write_rows(path, columns, rows):
    with open(path, 'w') as handle:
        handle.write('\t'.join(columns) + '\n')
        for row in rows:
            handle.write('\t'.join('' if row.get(column) is None else str(row[column]) for column in columns) + '\n')


def connect(args):
    return DgvaDatabase.connect(database_config())


def check_privileges(args):
    with connect(args):
        print('The session holds no write privilege.')
    return 0


def list_studies(args):
    with connect(args) as database:
        rows = list(database.stream('study_assembly_list', {'study': args.study}))
    if not rows:
        logger.error('No study found')
        return 1
    write_rows(args.output, list(rows[0]), rows)
    submitted = sum(row['submitted_variants'] or 0 for row in rows)
    to_convert = sum(1 for row in rows if (row['submitted_placements'] or 0) > 0)
    print(f'{len({row["study_accession"] for row in rows})} studies, {to_convert} submitted study-assemblies, '
          f'{submitted} submitted variants. Written to {args.output}')
    return 0


def check_types(args):
    alleles = SymbolicAlleles.load()
    with connect(args) as database:
        rows = list(database.stream('so_terms', {}))
    missing = 0
    for row in rows:
        entry = alleles.for_term(row['so_term'] or '')
        allele = 'NOT IN TABLE' if entry is None else (entry.allele or 'none (refused)')
        missing += entry is None and row['variants'] > 0
        print(f'{row["region_or_call"]}\t{row["exchange_type"]}\t{row["so_term"]}\t{row["so_id"]}\t'
              f'{row["variants"]}\t{allele}')
    return 1 if missing else 0


def side_list(args):
    with connect(args) as database:
        entries = study_side_list(database, args.study)
    write_side_list(args.output, entries)
    print(f'{len(entries)} variants of {args.study} are in no VCF. Written to {args.output}')
    return 0


DUPLICATE_COLUMNS = ('study_accession', 'accession', 'variant_type', 'assembly_accession', 'placement_id', 'placement_class',
                     'placement_method', 'placement_rank', 'placements_per_assembly', 'assembly_unit', 'alt_status',
                     'breakpoint_order', 'strand',
                     'chromosome', 'start_pos', 'stop_pos', 'outer_start_pos', 'inner_start_pos', 'inner_stop_pos',
                     'outer_stop_pos')


def _start_stop(row):
    # The reader's order: start, then outer, then inner coordinates.
    start = next((row.get(key) for key in ('start_pos', 'outer_start_pos', 'inner_start_pos')
                  if row.get(key) is not None), None)
    stop = next((row.get(key) for key in ('stop_pos', 'outer_stop_pos', 'inner_stop_pos')
                 if row.get(key) is not None), None)
    return start, stop


def describe_duplicates(placements):
    """How the submitted placements of one variant on one assembly differ, in a few words."""
    places = [(row['chromosome'], *_start_stop(row)) for row in placements]
    if len(set(places)) == 1:
        return 'identical positions'
    if len({chromosome for chromosome, _, _ in places}) > 1:
        return 'different chromosomes'
    spans = sorted((start, stop) for _, start, stop in places if start is not None and stop is not None)
    overlapping = all(later[0] <= earlier[1] for earlier, later in zip(spans, spans[1:]))
    return 'same chromosome, overlapping' if overlapping else 'same chromosome, apart'


def duplicate_placements(args):
    """Real examples of variants with several submitted placements on one assembly (ticket 10, open point 4)."""
    seeds = {}
    per_study = {}
    variants = set()
    with connect(args) as database:
        # Read every seed to count the variants; keep only a few as examples.
        for row in database.stream('duplicate_placement_seeds', {'study': args.study}):
            key = row['variant_study_id']
            variants.add(key)
            if key in seeds or per_study.get(row['study_accession'], 0) >= args.per_study \
                    or len(seeds) >= args.limit:
                continue
            seeds[key] = row
            per_study[row['study_accession']] = per_study.get(row['study_accession'], 0) + 1
        summary = list(database.stream('duplicate_placement_summary', {'study': args.study}))
        breakpoint_orders = {row['breakpoint_order']: row['description']
                             for row in database.stream('breakpoint_order_cv', {})}
        rows = []
        for key, seed in seeds.items():
            for placement in database.stream('variant_placements', {'variant_study_id': key}):
                rows.append(dict(placement, study_accession=seed['study_accession'], accession=seed['accession'],
                                 placement_class=placement_class(placement['placement_method'],
                                                                 placement['has_remap_score'])))
    write_rows(args.output, DUPLICATE_COLUMNS, rows)
    by_variant = {}
    for row in rows:
        if row['placement_class'] == 'submitted':
            by_variant.setdefault((row['study_accession'], row['accession'], row['assembly_accession']), []).append(row)
    for (study, accession, assembly), placements in by_variant.items():
        ranks = ', '.join(f'{row["placement_rank"]}/{row["breakpoint_order"]}/{row["strand"]}' for row in placements)
        print(f'{study}\t{accession}\t{placements[0]["variant_type"]}\t{assembly}\t'
              f'{len(placements)} submitted placements (rank/breakpoint order/strand: {ranks})\t'
              f'{describe_duplicates(placements)}')
    print('Breakpoint orders: ' + '; '.join(f'{value} = {description}'
                                            for value, description in breakpoint_orders.items()))
    print('Variants with two or more submitted placements on one assembly, whatever their rank:')
    print('type\tplacements\twith breakpoint order\tlowest\thighest\twith strand\tminus strand\tstrand not reported\tvariants')
    for row in summary:
        print('\t'.join(str(row[column]) for column in ('variant_type', 'placements', 'with_breakpoint_order',
                                                        'lowest_breakpoint_order', 'highest_breakpoint_order',
                                                        'with_strand', 'minus_strand', 'strand_not_reported',
                                                        'variants')))
    print(f'{len(variants)} variants of {args.study} have a NotBest submitted placement; {len(seeds)} shown. '
          f'Every placement of those is written to {args.output}')
    return 0


CHECK_STEPS = ('list_studies', 'check_types', 'experiments', 'calls_per_experiment', 'validations', 'samples', 'gaps',
               'annotations')


def _check_descriptions(database, context, output_dir):
    """The merged experiment descriptions, read once (a fast query on small tables)."""
    if 'descriptions' not in context:
        descriptions = checks.Descriptions.from_rows(database.stream('check_experiment_descriptions', {}))
        rows = list(descriptions.rows())
        write_rows(os.path.join(output_dir, 'experiment_descriptions.tsv'), list(rows[0]) if rows else [], rows)
        context['descriptions'] = descriptions
    return context['descriptions']


def _check_list_studies(database, args, context):
    rows = list(database.stream('study_assembly_list', {'study': args.study or 'ALL'}))
    write_rows(os.path.join(args.output_dir, 'study_assembly_list.tsv'), list(rows[0]) if rows else [], rows)
    submitted = sum(row['submitted_variants'] or 0 for row in rows)
    lines = [f'- {len({row["study_accession"] for row in rows})} studies; '
             f'{sum(1 for row in rows if (row["submitted_placements"] or 0) > 0)} study-assemblies with submitted '
             f'placements; {submitted} submitted variants.']
    if not args.study:
        verdict = 'matches' if submitted == checks.SPRINT2_SUBMITTED_VARIANTS else '**differs from**'
        lines.append(f'- The total {verdict} sprint 2\'s {checks.SPRINT2_SUBMITTED_VARIANTS}.')
    return lines


def _check_types(database, args, context):
    alleles = SymbolicAlleles.load()
    rows = []
    for row in database.stream('so_terms', {}):
        entry = alleles.for_term(row['so_term'] or '')
        rows.append(dict(row, allele='NOT IN TABLE' if entry is None else (entry.allele or 'none (refused)')))
    write_rows(os.path.join(args.output_dir, 'check_types.tsv'), list(rows[0]) if rows else [], rows)
    used = [row for row in rows if row['variants']]
    missing = [f'{row["region_or_call"]} {row["exchange_type"]!r} ({row["so_term"]}, {row["variants"]} variants)'
               for row in used if row['allele'] == 'NOT IN TABLE']
    no_so = [f'{row["region_or_call"]} {row["exchange_type"]!r}' for row in used
             if not is_so_id(row['so_id']) and not getattr(alleles.for_term(row['so_term'] or ''), 'so_id', None)]
    fallback = [f'{row["region_or_call"]} {row["exchange_type"]!r} ({row["so_id"] or "none"} → '
                f'{alleles.for_term(row["so_term"]).so_id})' for row in used
                if not is_so_id(row['so_id']) and getattr(alleles.for_term(row['so_term'] or ''), 'so_id', None)]
    return [f'- {len(used)} region and call types in use, of {len(rows)} in the vocabularies.',
            f'- **In use but not in `etc/symbolic_alleles.yaml` (the study fails):** {"; ".join(missing) or "none"}.',
            f'- In use with no SO ID, or `-`, and none in the allele table (W2, the study fails): '
            f'{"; ".join(no_so) or "none"}.',
            f'- SO ID taken from the allele table: {"; ".join(fallback) or "none"}.']


def _check_experiments(database, args, context):
    return _check_descriptions(database, context, args.output_dir).summary()


def _check_calls_per_experiment(database, args, context):
    descriptions = _check_descriptions(database, context, args.output_dir)
    studies = [args.study] if args.study else descriptions.studies()
    rows = []
    for number, study in enumerate(studies, start=1):
        started = time.time()
        study_rows = list(database.stream('check_calls_per_experiment', {'study': study}))
        rows.extend(study_rows)
        logger.info(f'calls_per_experiment: {study} ({number}/{len(studies)}), {len(study_rows)} rows, '
                    f'{time.time() - started:.1f} s')
    for row in rows:
        row['description_id'] = descriptions.description_of.get(row['experiment_id'], '')
    write_rows(os.path.join(args.output_dir, 'calls_per_experiment.tsv'),
               ['study_accession', 'assembly_accession', 'experiment_id', 'description_id', 'calls', 'placements'],
               rows)
    analyses = checks.calls_analyses(rows, descriptions)
    write_rows(os.path.join(args.output_dir, 'calls_analyses.tsv'),
               ['study_accession', 'assembly_accession', 'description_id', 'calls'],
               [{'study_accession': study, 'assembly_accession': assembly, 'description_id': description,
                 'calls': calls} for (study, assembly, description), calls in sorted(analyses.items())])
    return checks.calls_analyses_summary(analyses, len(studies))


def _check_validations(database, args, context):
    descriptions = _check_descriptions(database, context, args.output_dir)
    summary = checks.validation_summary(database.stream('check_multiple_validations', {}), descriptions)
    write_rows(os.path.join(args.output_dir, 'validation_examples.tsv'),
               ['accession', 'study_accession', 'validations', 'several_descriptions', 'mixed_results'],
               summary.examples)
    lines = summary.lines()
    if args.study:
        lines.append('- `--study` doesn\'t apply to this step: it reads the whole validation table.')
    return lines


def _check_samples(database, args, context):
    """Ticket 17: per study, how calls link to samples, and how many per-sample VCFs each calls analysis gets."""
    descriptions = _check_descriptions(database, context, args.output_dir)
    studies = [args.study] if args.study else descriptions.studies()
    rows = []
    copy_number_rows = []
    for number, study in enumerate(studies, start=1):
        started = time.time()
        counts = list(database.stream('check_samples_per_study', {'study': study}))
        if not counts:
            continue
        row = dict(counts[0])
        try:
            study_samples = StudySamples.from_rows(study, database.stream('study_call_samples', {'study': study}))
            row['vcfs_per_calls_analysis'] = len(study_samples.samples) or 1
            row['sample_problem'] = ''
        except SampleError as error:
            row['vcfs_per_calls_analysis'] = ''
            row['sample_problem'] = str(error)
        values = list(database.stream('check_copy_number_values', {'study': study}))
        calls_per_kind = {'allele_specific': 0, 'not_a_number': 0}
        for value_row in values:
            try:
                _, per_allele = parse_copy_number(study, value_row['copy_number'])
                kind = 'allele_specific' if per_allele else None
            except CopyNumberError:
                kind = 'not_a_number'
            if kind:
                calls_per_kind[kind] += int(value_row['calls'])
                copy_number_rows.append(dict(value_row, copy_number_kind=kind))
        row['calls_with_allele_specific_copy_number'] = calls_per_kind['allele_specific']
        row['calls_with_copy_number_not_a_number'] = calls_per_kind['not_a_number']
        rows.append(row)
        logger.info(f'samples: {study} ({number}/{len(studies)}), {time.time() - started:.1f} s')
    columns = list(rows[0]) if rows else ['study_accession']
    write_rows(os.path.join(args.output_dir, 'samples_per_study.tsv'), columns, rows)
    # Every copy number that isn't one number: allele-specific ('2,3', written as <CNV> alleles, VCF 4.4 section 5.6)
    # or not a number (the study fails).
    write_rows(os.path.join(args.output_dir, 'copy_numbers_not_one_number.tsv'),
               ['study_accession', 'copy_number', 'copy_number_kind', 'calls'], copy_number_rows)
    return checks.samples_summary(rows, copy_number_rows)


def _check_gaps(database, args, context):
    """Ticket 18: per study, how many submitted placements, calls and regions carry each gap field."""
    descriptions = _check_descriptions(database, context, args.output_dir)
    studies = [args.study] if args.study else descriptions.studies()
    rows = []
    for number, study in enumerate(studies, start=1):
        started = time.time()
        row = {'study_accession': study}
        for sql_name in ('check_gap_placements_per_study', 'check_gap_variants_per_study'):
            for result in database.stream(sql_name, {'study': study}):
                row.update(result)
        frequencies = list(database.stream('study_allele_frequencies', {'study': study}))
        row['calls_with_allele_frequency'] = len({item['accession'] for item in frequencies})
        row['calls_with_disagreeing_allele_frequencies'] = len(frequencies) - row['calls_with_allele_frequency']
        rows.append(row)
        logger.info(f'gaps: {study} ({number}/{len(studies)}), {time.time() - started:.1f} s')
    columns = list(checks.GAP_COLUMNS)
    write_rows(os.path.join(args.output_dir, 'gap_fields_per_study.tsv'), columns,
               [{column: row.get(column, 0) for column in columns} for row in rows])
    return checks.gaps_summary(rows)


def _check_annotations(database, args, context):
    """Ticket 20: per study, how many calls and regions carry each variant annotation."""
    descriptions = _check_descriptions(database, context, args.output_dir)
    studies = [args.study] if args.study else descriptions.studies()
    rows = []
    for number, study in enumerate(studies, start=1):
        started = time.time()
        row = {'study_accession': study}
        for result in database.stream('check_annotations_per_study', {'study': study}):
            row.update(result)
        for result in database.stream('check_breakpoint_orders_per_study', {'study': study}):
            row.update(result)
        phenotypes = list(database.stream('study_phenotypes', {'study': study}))
        row['calls_with_phenotype'] = len({item['accession'] for item in phenotypes})
        row['phenotype_links'] = len(phenotypes)
        for name, prefix in (('study_external_links', 'external_links'), ('study_sequence_links', 'sequence_links')):
            links = list(database.stream(name, {'study': study}))
            row[f'calls_with_{prefix}'] = len({item['accession'] for item in links})
            row[prefix] = len(links)
            row[f'invalid_{prefix}'] = sum(1 for item in links if item['invalid'])
        counts = list(database.stream('study_allele_counts', {'study': study}))
        for key, column in (('AC', 'calls_with_allele_count'), ('AN', 'calls_with_allele_number')):
            row[column] = len({item['accession'] for item in counts if item['key_name'] == key})
        row['calls_with_disagreeing_allele_counts'] = (
            len(counts) - len({(item['accession'], item['key_name']) for item in counts}))
        rows.append(row)
        logger.info(f'annotations: {study} ({number}/{len(studies)}), {time.time() - started:.1f} s')
    columns = list(checks.ANNOTATION_COLUMNS)
    write_rows(os.path.join(args.output_dir, 'annotations_per_study.tsv'), columns,
               [{column: row.get(column, 0) for column in columns} for row in rows])
    return checks.annotations_summary(rows)


CHECK_FUNCTIONS = {'list_studies': _check_list_studies, 'check_types': _check_types,
                   'experiments': _check_experiments, 'calls_per_experiment': _check_calls_per_experiment,
                   'validations': _check_validations, 'samples': _check_samples, 'gaps': _check_gaps,
                   'annotations': _check_annotations}


def run_checks(args):
    """The off-hours checks (dgva_extraction.checks): one TSV per step and summary.md, written after each step."""
    os.makedirs(args.output_dir, exist_ok=True)
    steps = args.step or list(CHECK_STEPS)
    summary_path = os.path.join(args.output_dir, 'summary.md')
    lines = ['# dgva-extraction checks', '',
             f'Started {time.strftime("%Y-%m-%d %H:%M:%S")}; steps: {", ".join(steps)}'
             + (f'; study: {args.study}' if args.study else '; all studies') + '.', '']
    failed = []
    context = {}
    with connect(args) as database:
        for step in steps:
            logger.info(f'Check {step}: started')
            started = time.time()
            try:
                step_lines = CHECK_FUNCTIONS[step](database, args, context)
            except Exception as error:  # A failed step is reported; the others still run.
                logger.exception(f'Check {step} failed')
                failed.append(step)
                step_lines = [f'- **Failed:** {type(error).__name__}: {error}']
            elapsed = time.time() - started
            logger.info(f'Check {step}: {elapsed:.0f} s')
            lines += [f'## {step} ({elapsed:.0f} s)', ''] + step_lines + ['']
            with open(summary_path, 'w') as handle:
                handle.write('\n'.join(lines))
    print('\n'.join(lines))
    return 1 if failed else 0


# Regions and calls go to separate VCFs, for separate EVA analyses: the regions are DGVa's clusters of the submitted
# calls, not the raw submitted data (docs/vcf-representation.md). The calls are split further, one VCF per merged
# discovery or genotyping description (ticket 16): <study>_<assembly>_<description>.calls.vcf when the study has
# several, <study>_<assembly>.calls.vcf otherwise.
RECORD_FILES = ('calls', 'regions')


def write_experiment_descriptions(path, descriptions):
    rows = list(descriptions.rows())
    write_rows(path, list(rows[0]) if rows else ['study_accession', 'experiment_type', 'description_id'], rows)


def extract(args):
    started = time.monotonic()
    os.makedirs(args.output_dir, exist_ok=True)
    prefix = os.path.join(args.output_dir, f'{args.study}_{args.assembly}')
    fasta = FastaReference(args.fasta)
    genome = Genome(fasta, args.assembly_report, args.assembly)
    builder = VcfLineBuilder(genome)
    # One open-file pool for every writer: a study can have thousands of per-sample VCFs (ticket 17).
    pool = HandlePool.for_system()
    # Label -> writer: 'regions', then 'calls[_<description>][.<sample>]', created when their first record comes.
    writers = {}
    samples_of = {}

    def new_writer(label, path, kind, extra_meta=(), line_builder=None):
        writers[label] = StudyVcfWriter(
            path, line_builder or builder, reference_name=args.assembly,
            meta_lines=[('DGVa_study', args.study), ('DGVa_assembly', args.assembly), ('DGVa_records', kind),
                        *extra_meta],
            source=f'dgva-extraction {__version__}', handle_pool=pool)
        return writers[label]

    def writer_for(record, calling_descriptions, sample=None):
        if record.kind.value == 'region':
            return writers.get('regions') or new_writer('regions', f'{prefix}.regions.vcf', 'regions')
        description = record.experiment_description
        if description not in calling_descriptions:
            raise ExtractionError(f'{record.accession}: description {description} is not one of the study\'s '
                                  f'calling descriptions ({", ".join(calling_descriptions)})')
        several = len(calling_descriptions) > 1
        label = f'calls_{description}' if several else 'calls'
        path = f'{prefix}_{description}' if several else prefix
        extra_meta = [('DGVa_experiment_description', description)]
        line_builder = None
        if sample is not None:
            label += f'.{file_name_part(sample)}'
            path += f'.{file_name_part(sample)}'
            extra_meta += [('DGVa_sample', sample), ('DGVa_sample_type', samples_of[sample].sample_type)]
            line_builder = VcfLineBuilder(genome, builder.key_table, builder.alleles, samples=[sample])
        if label not in writers:
            new_writer(label, f'{path}.calls.vcf', 'calls', extra_meta, line_builder)
        return writers[label]

    def write_call(record, router, calling_descriptions):
        try:
            per_sample = router.per_sample_records(record)
        except (GenotypeError, ReferenceLookupError, CopyNumberError) as error:
            reason = {GenotypeError: 'invalid_genotype', ReferenceLookupError: 'unknown_chromosome',
                      CopyNumberError: 'invalid_copy_number'}[type(error)]
            targets = router.targets(record) or [None]
            writer_for(record, calling_descriptions, targets[0]).refuse(record, reason, str(error))
            return
        for sample, sample_record in per_sample:
            writer_for(sample_record, calling_descriptions, sample).write(sample_record)

    status = 0
    reader = None
    try:
        with connect(args) as database:
            reader = StudyReader(database, args.study, args.assembly)
            try:
                records = reader.records()
                calling_descriptions = reader.descriptions.calling_descriptions(args.study)
                write_experiment_descriptions(os.path.join(args.output_dir,
                                                           f'{args.study}.experiment_descriptions.tsv'),
                                              reader.descriptions)
                samples_of.update((sample.name, sample) for sample in reader.study_samples.samples)
                write_rows(os.path.join(args.output_dir, f'{args.study}.samples.tsv'), VcfSample.COLUMNS,
                           [sample.row() for sample in reader.study_samples.samples])
                router = SampleRouter(reader.study_samples, PloidyMap.load(), reader.taxonomy_id, genome)
                for record in records:
                    if record.kind.value == 'region':
                        writer_for(record, calling_descriptions).write(record)
                    else:
                        write_call(record, router, calling_descriptions)
                refused = sum(sum(writer.statistics.refused.values()) for writer in writers.values())
                if refused:
                    # One refused record fails the whole study: no VCF is written.
                    status = 1
                    logger.error('%s %s failed: %s record(s) refused; no VCF was written. See the statistics.',
                                 args.study, args.assembly, refused)
                    for writer in writers.values():
                        writer.abort()
                else:
                    for writer in writers.values():
                        if writer.statistics.written == 0:
                            writer.abort()
                            continue
                        if reader.counts['null_method_placements']:
                            writer.meta_lines.append(('DGVa_placement_method', 'unknown'))
                        writer.finish()
            finally:
                write_side_list(prefix + '.side_list.tsv', reader.side_list)
                with open(prefix + '.stats.tsv', 'w') as handle:
                    handle.write('file\tcategory\tvalue\tcount\n')
                    for label, writer in sorted(writers.items()):
                        for category, value, count in writer.statistics.rows():
                            handle.write(f'{label}\t{category}\t{value}\t{count}\n')
                        for reason, examples in sorted(writer.statistics.refused_examples.items()):
                            for example in examples:
                                handle.write(f'{label}\trefused_example\t{reason}\t{example}\n')
                    for name, count in sorted(reader.counts.items()):
                        handle.write(f'all\treader\t{name}\t{count}\n')
                    handle.write(f'all\trun\tseconds\t{time.monotonic() - started:.1f}\n')
                    handle.write(f'all\trun\tpeak_memory_mb\t{peak_memory_mb():.1f}\n')
                    handle.write(f'all\trun\tvcf_files\t{len(writers)}\n')
                    handle.write(f'all\trun\topen_file_limit\t{pool.max_open}\n')
                    handle.write(f'all\trun\tfiles_reopened\t{pool.reopened}\n')
    finally:
        for writer in writers.values():
            writer.abort()  # no-op for a finished writer; removes temporary files otherwise
        fasta.close()
    calls_files = [writer for label, writer in writers.items() if label != 'regions']
    regions = writers.get('regions')
    print(f'{args.study} {args.assembly}: {sum(writer.statistics.written for writer in calls_files)} call records '
          f'in {len(calls_files)} VCF(s), {regions.statistics.written if regions else 0} regions; '
          f'{len(reader.side_list)} on the side list. Statistics in {prefix}.stats.tsv')
    return status


def reference_files(reference_dir, assembly):
    """The FASTA and assembly report of an assembly in <reference_dir>/<assembly>/ (the layout of the sample runs)."""
    directory = os.path.join(reference_dir, assembly)
    fastas = sorted(glob.glob(os.path.join(directory, '*.fna')) + glob.glob(os.path.join(directory, '*.fa')) +
                    glob.glob(os.path.join(directory, '*.fasta')))
    reports = sorted(glob.glob(os.path.join(directory, '*_assembly_report.txt')))
    if not fastas or not reports:
        raise MetadataError(f'{directory} needs an uncompressed FASTA and an *_assembly_report.txt')
    return fastas[0], reports[0]


def _link(source, directory, hard=False):
    """Link a file into the submission directory. VCFs get a hard link (a copy across file systems): eva-sub-cli
    records file sizes under the resolved path (readlink -f) and then can't match a symlinked VCF to its metadata
    entry, so fileSize and md5 come out empty and fail the schema (found 2026-12-04)."""
    target = os.path.join(directory, os.path.basename(source))
    if os.path.lexists(target):
        os.remove(target)
    if not hard:
        os.symlink(os.path.abspath(source), target)
        return target
    try:
        os.link(source, target)
    except OSError:
        shutil.copyfile(source, target)
    return target


def metadata(args):
    """Write the eva-sub-cli submission directory of a study (ticket 19): the metadata JSON, links to its VCFs and
    assembly reports, and a FASTA cut down to the sequences the VCFs use."""
    os.makedirs(args.output_dir, exist_ok=True)
    files = study_vcfs(args.study, args.extraction_dir)
    sample_links = read_sample_links(os.path.join(args.extraction_dir, f'{args.study}.samples.tsv'))
    assemblies, reference_fasta, mapping, left_out = {}, {}, ['vcf,fasta,report'], []
    for accession in sorted({vcf.assembly for vcf in files}):
        fasta, report = reference_files(args.reference_dir, accession)
        try:
            assemblies[accession] = Assembly.from_report(accession, report, fasta)
        except RefSeqOnlyAssembly:
            count = sum(1 for vcf in files if vcf.assembly == accession)
            left_out.append(Loss('analysis', accession, f'RefSeq-only assembly (no GCA): its {count} VCF(s) are left '
                                                        f'out; how to submit them is an open decision'))
            logger.warning('%s: %s has no GenBank accession; its %s VCF(s) are left out', args.study, accession,
                           count)
            continue
        subset = os.path.join(args.output_dir, f'{args.study}_{accession}.reference.fna')
        chromosomes = set().union(*(vcf.chromosomes for vcf in files if vcf.assembly == accession))
        missing = write_reference_subset(fasta, chromosomes, subset)
        if missing:
            raise MetadataError(f'{args.study} {accession}: VCF sequences not in {fasta}: {", ".join(missing)}')
        reference_fasta[accession] = os.path.basename(subset)
        report_link = _link(report, args.output_dir)
        for vcf in files:
            if vcf.assembly == accession:
                mapping.append(f'{_link(vcf.path, args.output_dir, hard=True)},{subset},{report_link}')
    files = [vcf for vcf in files if vcf.assembly in assemblies]
    if not files:
        raise MetadataError(f'{args.study}: every assembly is RefSeq-only; nothing eva-sub-cli can validate')
    lookup = BioSampleLookup(args.biosamples_cache, enabled=not args.no_biosamples_lookup)
    with connect(args) as database:
        rows = StudyMetadataRows.read(database, args.study)
    builder = MetadataBuilder(args.study, rows, files, assemblies, sample_links, lookup, reference_fasta)
    document = builder.build()
    builder.losses[:0] = left_out
    write_json(os.path.join(args.output_dir, 'metadata.json'), document)
    write_losses(os.path.join(args.output_dir, f'{args.study}.metadata_losses.tsv'), args.study, builder.losses)
    with open(os.path.join(args.output_dir, 'vcf_mapping_file.csv'), 'w') as handle:
        handle.write('\n'.join(mapping) + '\n')
    samples = document['sample']
    accessioned = sum(1 for sample in samples if 'bioSampleAccession' in sample)
    print(f'{args.study}: {len(document["analysis"])} analyses, {len(document["files"])} files, {len(samples)} samples '
          f'({accessioned} with a BioSample accession); {len(builder.losses)} losses listed. '
          f'Submission directory: {args.output_dir}')
    return 0


def build_parser():
    parser = argparse.ArgumentParser(prog='dgva-extraction', description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--version', action='version', version=__version__)
    parser.add_argument('--config', help='YAML configuration with a DGVA section, kept outside the repository. '
                                         'Default: $DGVA_EXTRACTION_CONFIG, then ~/.dgva_extraction_config.yml')
    parser.add_argument('--debug', action='store_true', default=False,
                        help='Set the logging to debug level')
    commands = parser.add_subparsers(dest='command', required=True)

    commands.add_parser('check-privileges', help='Connect and check that the session cannot write')

    command = commands.add_parser('list-studies', help='Studies and assemblies with their counts per class')
    command.add_argument('--study', default='ALL', help='One study accession, or ALL (default; slow)')
    command.add_argument('--output', required=True)

    commands.add_parser('check-types', help='Variant types in use, and their symbolic allele')

    command = commands.add_parser('side-list', help='Variants of a study that are in no VCF')
    command.add_argument('--study', required=True)
    command.add_argument('--output', required=True)

    command = commands.add_parser('duplicate-placements',
                                  help='Examples of variants with several submitted placements on one assembly')
    command.add_argument('--study', required=True, help='Study accession')
    command.add_argument('--limit', type=int, default=20, help='Number of variants to show (default 20)')
    command.add_argument('--per-study', type=int, default=3, help='At most this many variants per study (default 3)')
    command.add_argument('--output', required=True)

    command = commands.add_parser('checks', help='Off-hours checks over the whole database (full scans): study list, '
                                                 'types in use, calls analyses per experiment, validations, samples')
    command.add_argument('--output-dir', required=True)
    command.add_argument('--step', action='append', choices=CHECK_STEPS,
                         help='Run only this step (repeatable). Default: all, in order')
    command.add_argument('--study', help='Restrict the per-study steps to one study (a short trial)')

    command = commands.add_parser('extract', help='Write the VCF of one study on one submitted assembly')
    command.add_argument('--study', required=True)
    command.add_argument('--assembly', required=True, help='Assembly accession, as in VARIANT_PLACEMENT')
    command.add_argument('--fasta', required=True, help='Uncompressed FASTA of the assembly (indexed if needed)')
    command.add_argument('--assembly-report', help='NCBI assembly report: contig order and name aliases')
    command.add_argument('--output-dir', required=True)

    command = commands.add_parser('metadata', help='Write the eva-sub-cli metadata JSON and submission directory of '
                                                   'one study, from the files extract wrote')
    command.add_argument('--study', required=True)
    command.add_argument('--extraction-dir', required=True, help='Where extract wrote the study\'s VCFs')
    command.add_argument('--reference-dir', required=True,
                         help='Holds <assembly>/ with the FASTA and *_assembly_report.txt of each assembly')
    command.add_argument('--output-dir', required=True, help='The submission directory to write')
    command.add_argument('--biosamples-cache', default=os.path.expanduser('~/.dgva_extraction_biosamples.tsv'),
                         help='Answers of the BioSamples lookups of Coriell IDs, reused between runs')
    command.add_argument('--no-biosamples-lookup', action='store_true',
                         help='Don\'t query BioSamples: Coriell samples get a new bioSampleObject')
    return parser


COMMANDS = {'check-privileges': check_privileges, 'list-studies': list_studies, 'check-types': check_types,
            'side-list': side_list, 'duplicate-placements': duplicate_placements, 'checks': run_checks,
            'extract': extract, 'metadata': metadata}


def main(argv=None):
    log_cfg.add_stdout_handler()
    args = build_parser().parse_args(argv)
    if args.debug:
        log_cfg.set_log_level(logging.DEBUG)
    load_config(args.config)
    return COMMANDS[args.command](args)


if __name__ == '__main__':
    sys.exit(main())
