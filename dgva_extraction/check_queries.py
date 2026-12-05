"""The database side of the off-hours checks and investigations: each step runs its queries, writes its TSV, and
returns its summary lines (computed by dgva_extraction.check_summaries, which stays independent of the database)."""
import os
import time

from ebi_eva_common_pyutils.logger import logging_config as log_cfg

from dgva_extraction import check_summaries
from dgva_extraction.vcf_definitions import SymbolicAlleles
from dgva_extraction.study_reader import placement_class
from dgva_extraction.variant_record import is_so_id
from dgva_extraction.report_helpers import write_rows
from dgva_extraction.sample_routing import CopyNumberError, SampleError, StudySamples, parse_copy_number

logger = log_cfg.get_logger(__name__)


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


def duplicate_placements(database, args):
    """Real examples of variants with several submitted placements on one assembly."""
    seeds = {}
    per_study = {}
    variants = set()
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


def _check_descriptions(database, context, output_dir):
    """The merged experiment descriptions, read once (a fast query on small tables)."""
    if 'descriptions' not in context:
        descriptions = check_summaries.Descriptions.from_rows(database.stream('check_experiment_descriptions', {}))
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
        verdict = 'matches' if submitted == check_summaries.SPRINT2_SUBMITTED_VARIANTS else '**differs from**'
        lines.append(f'- The total {verdict} sprint 2\'s {check_summaries.SPRINT2_SUBMITTED_VARIANTS}.')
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
    analyses = check_summaries.calls_analyses(rows, descriptions)
    write_rows(os.path.join(args.output_dir, 'calls_analyses.tsv'),
               ['study_accession', 'assembly_accession', 'description_id', 'calls'],
               [{'study_accession': study, 'assembly_accession': assembly, 'description_id': description,
                 'calls': calls} for (study, assembly, description), calls in sorted(analyses.items())])
    return check_summaries.calls_analyses_summary(analyses, len(studies))


def _check_validations(database, args, context):
    descriptions = _check_descriptions(database, context, args.output_dir)
    summary = check_summaries.validation_summary(database.stream('check_multiple_validations', {}), descriptions)
    write_rows(os.path.join(args.output_dir, 'validation_examples.tsv'),
               ['accession', 'study_accession', 'validations', 'several_descriptions', 'mixed_results'],
               summary.examples)
    lines = summary.lines()
    if args.study:
        lines.append('- `--study` doesn\'t apply to this step: it reads the whole validation table.')
    return lines


def _check_samples(database, args, context):
    """Per study, how calls link to samples, and how many per-sample VCFs each calls analysis gets."""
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
    return check_summaries.samples_summary(rows, copy_number_rows)


def _check_gaps(database, args, context):
    """Per study, how many submitted placements, calls and regions carry each gap field."""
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
    columns = list(check_summaries.GAP_COLUMNS)
    write_rows(os.path.join(args.output_dir, 'gap_fields_per_study.tsv'), columns,
               [{column: row.get(column, 0) for column in columns} for row in rows])
    return check_summaries.gaps_summary(rows)


def _check_annotations(database, args, context):
    """Per study, how many calls and regions carry each variant annotation."""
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
    columns = list(check_summaries.ANNOTATION_COLUMNS)
    write_rows(os.path.join(args.output_dir, 'annotations_per_study.tsv'), columns,
               [{column: row.get(column, 0) for column in columns} for row in rows])
    return check_summaries.annotations_summary(rows)


# The check steps, in the order they run: name -> function(database, args, context) -> summary lines.
STEPS = {'list_studies': _check_list_studies, 'check_types': _check_types, 'experiments': _check_experiments,
         'calls_per_experiment': _check_calls_per_experiment, 'validations': _check_validations,
         'samples': _check_samples, 'gaps': _check_gaps, 'annotations': _check_annotations}
