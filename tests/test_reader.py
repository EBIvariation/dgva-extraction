"""Ticket 13: mapping database rows to records, and the edge cases of sprints 1 and 2, with a fake database."""
from collections import Counter

import pytest

from dgva_extraction.keys import SymbolicAlleles
from dgva_extraction.reader import (ExtractionError, StudyReader, chromosome_sort_key, placement_class,
                                     plan_multi_placements, study_side_list)
from dgva_extraction.record import Breakend, BreakendSide, ConfidenceInterval, RecordKind


def placement_row(placement_id, accession, chromosome='1', start=100, stop=200, **overrides):
    kind = 'region' if accession.startswith(('esv', 'nsv')) else 'call'
    row = {
        'placement_id': placement_id, 'accession': accession, 'region_or_call': kind,
        'so_term': 'copy_number_loss', 'so_id': 'SO:0001743', 'exchange_type': 'copy number loss',
        'in_type_table': 1, 'assertion_method': 'Merging' if kind == 'region' else None, 'assembly_known': 1,
        'placement_method': 'Submitted genomic', 'has_remap_score': 0,
        'chromosome_name': chromosome, 'contig_id': None, 'chromosome': chromosome,
        'start_pos': start, 'stop_pos': stop, 'outer_start_pos': None, 'inner_start_pos': None,
        'inner_stop_pos': None, 'outer_stop_pos': None,
        'ci_start_minus': None, 'ci_start_plus': None, 'ci_stop_minus': None, 'ci_stop_plus': None,
        'ciposleft': None, 'ciposright': None, 'ciendleft': None, 'ciendright': None,
        'parent_accession': None, 'parent_in_study': 0, 'parent_withdrawn': 0,
        'call_experiment_id': 1 if kind == 'call' else None, 'validation_experiment_id': None,
        'validation_result': None,
        'sample_links': 0, 'sample_name': None, 'sampleset_links': 0, 'sampleset_name': None,
        'zygosity': None, 'zygosity_max': None, 'copy_number': None, 'copy_number_max': None,
        'submitted_type': None, 'hgvs_name': None, 'placement_rank': None, 'cytoband': None, 'alt_status': None,
        'placement_mutation_order': None, 'call_sequence': None, 'call_repeat_count': None,
        'region_repeat_counts': None, 'region_repeat_motif': None, 'parent_mutation_order': None,
        'region_reference_repeat_count': None,
        'submitter_variant_id': None, 'variant_description': None, 'clinical_significance': None,
        'variant_origin': None, 'phenotype_description': None, 'submitted_length': None, 'log2_ratio': None,
        'support_count': None, 'low_quality': None,
    }
    row.update(overrides)
    # Tests give one zygosity or copy number; the query's MAX equals its MIN unless a test says otherwise.
    for column in ('zygosity', 'copy_number', 'region_reference_repeat_count', 'variant_description',
                   'submitted_length', 'log2_ratio', 'support_count'):
        if f'{column}_max' not in overrides:
            row[f'{column}_max'] = row[column]
    for what in ('sample', 'sampleset'):
        if overrides.get(f'{what}_name') and f'{what}_links' not in overrides:
            row[f'{what}_links'] = 1
    return row


def experiment_row(experiment_id, submitter_id=None, experiment_type='Discovery', study='estd1', has_calls=1,
                   method='Oligo aCGH', platform='Agilent 244K'):
    return {'experiment_id': experiment_id, 'study_accession': study,
            'submitter_experiment_id': submitter_id if submitter_id is not None else experiment_id,
            'experiment_type': experiment_type, 'method_type': method, 'analysis_type': 'Probe signal intensity',
            'detection_method': 'Log2 ratio', 'platform_name': platform, 'has_calls': has_calls}


# One discovery experiment, ID 1: every call of placement_row() belongs to it unless a test says otherwise.
DEFAULT_EXPERIMENTS = (experiment_row(1),)


class FakeDatabase:
    def __init__(self, records=(), translocations=(), side_list=(), multi_placements=(),
                 experiments=DEFAULT_EXPERIMENTS, call_samples=(), taxonomy_id=9606, multi_links=(),
                 allele_frequencies=(), phenotypes=(), external_links=(), sequence_links=(), allele_counts=(),
                 breakpoint_orders=()):
        self.results = {'study_records': list(records), 'translocation_regions': list(translocations),
                        'study_side_list': list(side_list), 'multi_placement_variants': list(multi_placements),
                        'study_experiments': list(experiments), 'study_call_samples': list(call_samples),
                        'assembly_taxonomy': [{'assembly_taxonomy_id': taxonomy_id}],
                        'study_multi_link_calls': list(multi_links),
                        'study_allele_frequencies': list(allele_frequencies),
                        'study_phenotypes': list(phenotypes), 'study_external_links': list(external_links),
                        'study_sequence_links': list(sequence_links), 'study_allele_counts': list(allele_counts),
                        'study_breakpoint_orders': list(breakpoint_orders)}
        self.calls = []

    def stream(self, name, binds):
        self.calls.append((name, binds))
        return iter(self.results[name])


def read(rows, study='estd1', translocations=(), multi_placements=(), experiments=DEFAULT_EXPERIMENTS,
         multi_links=()):
    reader = StudyReader(FakeDatabase(rows, translocations, multi_placements=multi_placements,
                                      experiments=experiments, multi_links=multi_links), study, 'GCA_000001405.1')
    return reader, list(reader.records())


@pytest.mark.parametrize('method, remap, expected', [
    (None, 0, 'submitted'), ('Submitted genomic', 0, 'submitted'), ('Submitted cytogenetic', 0, 'submitted'),
    ('Submitted artifact', 0, 'submitted'), ('Remapped', 1, 'remapped'), ('Remapped ad-hoc', 0, 'remapped'),
    ('Remap failed', 0, 'no_position'), ('Submitted without placement on assembly', 0, 'no_position'),
    ('Submitted on non-INSDC assembly', 0, 'no_position'), (None, 1, 'conflict'),
    ('Submitted genomic', 1, 'conflict'), ('Something new', 0, 'other'),
])
def test_placement_class_follows_the_ticket_2_rule(method, remap, expected):
    assert placement_class(method, remap) == expected


def test_reader_queries_with_binds():
    database = FakeDatabase()
    reader = StudyReader(database, 'estd1', 'GCA_1')
    list(reader.records())
    assert ('study_records', {'study': 'estd1', 'assembly': 'GCA_1'}) in database.calls


def test_row_to_record():
    reader, records = read([placement_row(1, 'esv1', so_term='copy number variation', so_id='SO:0001019')])
    record = records[0]
    assert (record.accession, record.kind, record.so_term, record.so_id) == \
        ('esv1', RecordKind.REGION, 'copy_number_variation', 'SO:0001019')
    assert (record.chromosome, record.start, record.end, record.placement_id) == ('1', 100, 200, 1)
    assert record.info == {'REGION_ASSERTION_METHOD': 'Merging'}
    assert record.placement_method == 'Submitted genomic'


def test_calls_point_at_their_regions_and_region_to_region_links_are_kept():
    rows = [
        placement_row(1, 'esv1', parent_accession='esv0', parent_in_study=1),
        placement_row(2, 'essv2', parent_accession='esv1', parent_in_study=1),
        placement_row(2, 'essv2', parent_accession='esv9', parent_in_study=1),
    ]
    reader, records = read(rows)
    assert [record.parents for record in records] == [('esv0',), ('esv1', 'esv9')]
    assert reader.counts['rows'] == 3 and reader.counts['placements'] == 2


def test_w1_call_without_region_is_written_without_parent():
    reader, records = read([placement_row(1, 'essv1')], study='estd236')
    assert records[0].parents == ()
    assert reader.counts['calls_without_region'] == 1


def test_withdrawn_parent_is_left_out():
    reader, records = read([placement_row(1, 'essv1', parent_accession='esv9', parent_in_study=1,
                                          parent_withdrawn=1)])
    assert records[0].parents == ()
    assert reader.counts['withdrawn_parents_left_out'] == 1


def test_parent_from_another_study_fails_the_study():
    with pytest.raises(ExtractionError):
        read([placement_row(1, 'essv1', parent_accession='esv9', parent_in_study=0)])


def test_so_id_from_the_allele_table_when_the_database_has_dash():
    reader, records = read([placement_row(1, 'esv1', so_term='copy-neutral loss of heterozygosity', so_id='-')])
    assert [record.so_id for record in records] == ['SO:0001786']


@pytest.mark.parametrize('overrides, message', [
    ({'so_term': None, 'so_id': None}, 'no SO term'),
    ({'so_term': 'sequence alteration', 'so_id': '-'}, 'no SO term'),
    ({'assembly_known': 0}, 'GENOME_ASSEMBLY'),
    ({'in_type_table': 0}, 'not in VARIANT_REGION'),
    ({'assertion_method': None}, 'assertion method'),
])
def test_w2_fails_the_study(overrides, message):
    with pytest.raises(ExtractionError) as error:
        read([placement_row(1, 'esv1', **overrides)])
    assert message in str(error.value)


@pytest.mark.parametrize('method, remap', [('Submitted genomic', 1), (None, 1), ('Unknown method', 0)])
def test_conflict_and_unknown_methods_fail_the_study(method, remap):
    with pytest.raises(ExtractionError):
        read([placement_row(1, 'essv1', placement_method=method, has_remap_score=remap)])


def test_w3_placement_with_no_start_goes_to_the_side_list():
    rows = [placement_row(1, 'esv4011099', start=None, stop=None), placement_row(2, 'esv4011099', start=500,
                                                                                  stop=900)]
    reader, records = read(rows, study='estd236')
    assert [record.placement_id for record in records] == [2]
    assert [(entry.accession, entry.reason, entry.placement_id) for entry in reader.side_list] == \
        [('esv4011099', 'no_start', 1)]


def test_w3_placement_with_a_start_but_no_chromosome_goes_to_the_side_list():
    reader, records = read([placement_row(1, 'essv1', chromosome=None)], study='estd240')
    assert records == []
    assert reader.side_list[0].reason == 'no_chromosome'


def test_contig_name_is_used_when_there_is_no_chromosome():
    reader, records = read([placement_row(1, 'essv1', chromosome='AADC01000001.1', chromosome_name=None,
                                          contig_id='AADC01000001.1', placement_method='Submitted artifact')])
    assert records[0].chromosome == 'AADC01000001.1'


def test_start_and_end_fall_back_to_outer_then_inner():
    rows = [placement_row(1, 'essv1', start=None, stop=None, outer_start_pos=90, inner_start_pos=110,
                          inner_stop_pos=190, outer_stop_pos=210),
            placement_row(2, 'essv2', start=None, stop=None, inner_start_pos=110, inner_stop_pos=190)]
    _, records = read(rows)
    assert (records[0].start, records[0].end) == (90, 210)
    assert records[0].confidence_intervals() == (ConfidenceInterval(0, 20), ConfidenceInterval(-20, 0))
    assert (records[1].start, records[1].end) == (110, 190)


def test_insertion_with_no_end_ends_at_its_start():
    _, records = read([placement_row(1, 'essv1', so_term='insertion', stop=None)])
    assert records[0].end == 100


def test_deletion_with_no_end_goes_to_the_side_list():
    reader, records = read([placement_row(1, 'essv1', stop=None)])
    assert records == [] and reader.side_list[0].reason == 'no_end'


def test_cipos_ciend_are_unsigned_distances():
    _, records = read([placement_row(1, 'essv1', ciposleft=17, ciposright=5, ciendleft=3, ciendright=None)],
                      study='estd214')
    assert records[0].ci_pos == ConfidenceInterval(-17, 5)
    assert records[0].ci_end == ConfidenceInterval(-3, None)


def test_ci_start_stop_are_signed_in_estd219():
    _, records = read([placement_row(1, 'essv1', ci_start_minus=-7, ci_start_plus=8, ci_stop_minus=-2,
                                     ci_stop_plus=4, outer_start_pos=93, inner_start_pos=108)], study='estd219')
    assert records[0].confidence_intervals() == (ConfidenceInterval(-7, 8), ConfidenceInterval(-2, 4))


def test_ci_start_stop_are_unsigned_in_estd204():
    _, records = read([placement_row(1, 'essv1', ci_start_minus=7, ci_start_plus=8, ci_stop_minus=2,
                                     ci_stop_plus=4)], study='estd204')
    assert records[0].confidence_intervals() == (ConfidenceInterval(-7, 8), ConfidenceInterval(-2, 4))


@pytest.mark.parametrize('study, values', [('estd219', (7, 8)), ('estd204', (-7, 8))])
def test_ci_with_an_unexpected_sign_fails_the_study(study, values):
    with pytest.raises(ExtractionError):
        read([placement_row(1, 'essv1', ci_start_minus=values[0], ci_start_plus=values[1])], study=study)


def test_cis_from_inner_and_outer_when_no_ci_table():
    _, records = read([placement_row(1, 'essv1', outer_start_pos=95, inner_start_pos=103, inner_stop_pos=198,
                                     outer_stop_pos=210)])
    assert records[0].ci_pos is None
    assert records[0].confidence_intervals() == (ConfidenceInterval(-5, 3), ConfidenceInterval(-2, 10))


def test_both_ci_sets_on_one_placement_fail_the_study():
    with pytest.raises(ExtractionError):
        read([placement_row(1, 'essv1', ciposleft=1, ciposright=1, ci_start_minus=1, ci_start_plus=1)])


def test_duplicated_ci_rows_that_disagree_fail_the_study():
    with pytest.raises(ExtractionError) as error:
        read([placement_row(1, 'essv1', ciposleft=5, ciposright=5), placement_row(1, 'essv1', ciposleft=6,
                                                                                  ciposright=5)])
    assert 'ciposleft' in str(error.value)


def test_duplicated_rows_that_agree_give_one_record():
    _, records = read([placement_row(1, 'essv1', ciposleft=5, ciposright=5)] * 3)
    assert len(records) == 1


def test_estd208_identical_placements_are_written_once():
    rows = [placement_row(placement_id, 'esv2', inner_start_pos=100, inner_stop_pos=200, start=None, stop=None,
                          placement_method=None) for placement_id in (11, 12, 13, 14, 15)]
    rows.append(placement_row(16, 'esv3', start=100, stop=300))
    reader, records = read(rows, study='estd208')
    assert [(record.accession, record.placement_id) for record in records] == [('esv2', 11), ('esv3', 16)]
    assert [(entry.reason, entry.placement_id) for entry in reader.side_list] == \
        [('duplicate_placement', placement_id) for placement_id in (12, 13, 14, 15)]
    assert reader.counts['null_method_placements'] == 5


def test_same_accession_with_different_coordinates_gives_two_records():
    _, records = read([placement_row(1, 'essv1', stop=200), placement_row(2, 'essv1', stop=250)])
    assert [record.end for record in records] == [200, 250]


def translocation_row(accession, call, chromosome, start, stop, placement_id):
    return {'accession': accession, 'so_term': 'interchromosomal_translocation', 'so_id': 'SO:0002060',
            'exchange_type': 'interchromosomal translocation', 'assertion_method': 'Merging',
            'call_accession': call, 'call_placement_id': placement_id, 'placement_method': 'Submitted genomic',
            'chromosome': chromosome, 'start_pos': start, 'stop_pos': stop}


def test_translocation_region_takes_its_position_from_its_calls():
    rows = [placement_row(1, 'nssv1', chromosome='1', start=50, stop=50),
            placement_row(2, 'nssv2', chromosome='1', start=500, stop=500)]
    translocations = [translocation_row('nsv9', 'nssv3', '2', 300, 300, 3),
                      translocation_row('nsv9', 'nssv2', '1', 500, 500, 2)]
    reader, records = read(rows, study='nstd83', translocations=translocations)
    assert [(record.accession, record.chromosome, record.start) for record in records] == \
        [('nssv1', '1', 50), ('nssv2', '1', 500), ('nsv9', '1', 500)]
    assert records[2].kind == RecordKind.REGION
    assert reader.side_list[0].reason == 'positioned_from_calls'
    assert 'nssv2, nssv3' in reader.side_list[0].detail


def test_study_side_list():
    rows = [
        {'accession': 'esv1', 'region_or_call': 'region', 'reason': 'withdrawn', 'withdrawal_reason': 'Merged',
         'withdrawn_by_study': 'estd222', 'n_placements': 2, 'n_remapped': 0, 'n_no_position': 0},
        {'accession': 'nssv2', 'region_or_call': 'call', 'reason': 'remapped_only', 'withdrawal_reason': None,
         'withdrawn_by_study': None, 'n_placements': 2, 'n_remapped': 2, 'n_no_position': 0},
    ]
    entries = study_side_list(FakeDatabase(side_list=rows), 'nstd35')
    assert [(entry.accession, entry.reason) for entry in entries] == [('esv1', 'withdrawn'),
                                                                      ('nssv2', 'remapped_only')]
    assert 'estd222' in entries[0].detail


# --- Ticket 10, point 4: variants with several submitted placements on one assembly ---

def multi_row(placement_id, accession, chromosome, start, stop=None, so_term='interchromosomal translocation',
              rank='NotBest', order=None, strand=None):
    return {'accession': accession, 'placement_id': placement_id, 'so_term': so_term, 'chromosome': chromosome,
            'start_pos': start, 'stop_pos': start if stop is None else stop, 'placement_rank': rank,
            'breakpoint_order': order, 'strand': strand}


def plan(rows):
    return plan_multi_placements(rows, SymbolicAlleles.load())


@pytest.mark.parametrize('from_strand, to_strand, from_side, to_side', [
    # The four joins of dbVar's VCFs: From record t[p[, t]p], [p[t, ]p]t.
    ('+', '+', BreakendSide.LEFT, BreakendSide.RIGHT),
    ('+', '-', BreakendSide.LEFT, BreakendSide.LEFT),
    ('-', '+', BreakendSide.RIGHT, BreakendSide.RIGHT),
    ('-', '-', BreakendSide.RIGHT, BreakendSide.LEFT),
])
def test_translocation_breakpoints_become_a_breakend_pair(from_strand, to_strand, from_side, to_side):
    plans = plan([multi_row(1, 'nssv1', '5', 500, rank='NotBest', order='To', strand=to_strand),
                  multi_row(2, 'nssv1', '17', 300, rank='BestAvailable', order='From', strand=from_strand)])
    # The best placement keeps the accession; the other gets its own ID. Both carry the accession in EVENT.
    assert (plans[2].vcf_id, plans[1].vcf_id) == ('nssv1', 'nssv1_2')
    assert plans[2].breakend == Breakend(from_side, '5', 500, to_side)
    assert plans[1].breakend == Breakend(to_side, '17', 300, from_side)
    assert plans[2].info == {'EVENT': ['nssv1'], 'EVENTTYPE': ['TRA'], 'MATEID': ['nssv1_2'],
                             'PLACEMENT_RANK': 'BestAvailable'}
    assert plans[1].info['MATEID'] == ['nssv1']


def test_breakend_pair_with_no_breakpoint_order_takes_the_lower_position_as_from():
    counts = Counter()
    plans = plan_multi_placements([multi_row(1, 'nssv1', '17', 300, strand='+', rank='BestAvailable'),
                                   multi_row(2, 'nssv1', '5', 500, strand='-')], SymbolicAlleles.load(), counts)
    # From is chromosome 5 (lower than 17): '-' keeps its right side; To (17) '+' keeps its right side.
    assert plans[2].breakend == Breakend(BreakendSide.RIGHT, '17', 300, BreakendSide.RIGHT)
    assert counts['breakend_pairs_from_lower_position'] == 1


@pytest.mark.parametrize('strands', [('not reported', 'not reported'), (None, None), ('+', None)])
def test_translocation_with_unknown_strand_stays_symbolic_and_linked(strands):
    plans = plan([multi_row(1, 'nssv1', '1', 100, strand=strands[0], rank='BestAvailable'),
                  multi_row(2, 'nssv1', '1', 900, strand=strands[1])])
    assert all(item.breakend is None and item.mode == 'linked' for item in plans.values())
    assert plans[2].info == {'EVENT': ['nssv1'], 'EVENTTYPE': ['TRA'], 'PLACEMENT_RANK': 'NotBest'}


def test_complex_rearrangement_breakpoints_become_single_breakends():
    rows = [multi_row(1, 'nsv9', '1', 100, so_term='complex chromosomal rearrangement', order='From', strand='+'),
            multi_row(2, 'nsv9', '1', 200, so_term='complex chromosomal rearrangement', order='To', strand='+'),
            multi_row(3, 'nsv9', '3', 300, so_term='complex chromosomal rearrangement', order='From', strand='-',
                      rank='BestAvailable')]
    plans = plan(rows)
    assert [plans[i].vcf_id for i in (3, 1, 2)] == ['nsv9', 'nsv9_2', 'nsv9_3']
    assert [plans[i].breakend.side for i in (1, 2, 3)] == [BreakendSide.LEFT, BreakendSide.RIGHT, BreakendSide.RIGHT]
    assert all(plans[i].breakend.is_single and plans[i].info['EVENTTYPE'] == ['COMPLEX'] for i in (1, 2, 3))


def test_inversion_given_as_two_breakpoints_becomes_one_record():
    plans = plan([multi_row(1, 'nssv5', '14', 39513878, so_term='inversion', rank='NotBest'),
                  multi_row(2, 'nssv5', '14', 31269856, so_term='inversion', rank='BestAvailable')])
    assert plans[2].end == 39513878 and plans[2].vcf_id == 'nssv5' and not plans[2].info
    assert plans[1].merged_into == 2


@pytest.mark.parametrize('rows', [
    # b. Alternative locations (nstd116, segmental duplications).
    [multi_row(1, 'nssv8', '8', 7286416, 7366833, so_term='copy number variation', rank='BestAvailable'),
     multi_row(2, 'nssv8', '8', 7669242, 7740180, so_term='copy number variation')],
    # c. Pieces on consecutive contigs (nstd10).
    [multi_row(1, 'nsv4', 'AAEX02001078.1', 1121, 11033, so_term='copy number variation', rank='BestAvailable'),
     multi_row(2, 'nsv4', 'AAEX02001079.1', 1, 321, so_term='copy number variation')],
])
def test_alternative_locations_and_pieces_are_linked_by_event(rows):
    plans = plan(rows)
    assert [plans[1].vcf_id, plans[2].vcf_id] == [rows[0]['accession'], rows[0]['accession'] + '_2']
    assert plans[2].info == {'EVENT': [rows[0]['accession']], 'PLACEMENT_RANK': 'NotBest'}
    assert plans[1].breakend is None and plans[1].end is None


def test_identical_placements_share_a_plan_and_alone_need_none():
    # estd208: five identical placements are one variant on one position: no plan.
    assert plan([multi_row(i, 'esv1', '1', 100, 200, so_term='deletion') for i in range(1, 6)]) == {}
    plans = plan([multi_row(1, 'esv2', '1', 100, 200, so_term='deletion', rank='BestAvailable'),
                  multi_row(2, 'esv2', '1', 100, 200, so_term='deletion'),
                  multi_row(3, 'esv2', '2', 100, 200, so_term='deletion')])
    assert plans[2] is plans[1] and plans[3].vcf_id == 'esv2_2'


def test_no_best_placement_keeps_the_accession_on_the_lowest_placement_id():
    plans = plan([multi_row(7, 'nssv8', '8', 100, 200, so_term='copy number variation', rank=None),
                  multi_row(3, 'nssv8', '8', 500, 600, so_term='copy number variation', rank=None)])
    assert (plans[3].vcf_id, plans[7].vcf_id) == ('nssv8', 'nssv8_2')
    assert 'PLACEMENT_RANK' not in plans[3].info


def test_chromosome_sort_key_is_natural():
    assert sorted(['X', '10', 'chr2', '1', 'MT', 'Y', 'AAEX02001078.1'], key=chromosome_sort_key) == \
        ['1', 'chr2', '10', 'X', 'Y', 'MT', 'AAEX02001078.1']


def test_reader_applies_the_plan_to_the_records():
    rows = [placement_row(1, 'nssv5', '14', 100, 100, so_term='inversion', so_id='SO:1000036'),
            placement_row(2, 'nssv5', '14', 900, 900, so_term='inversion', so_id='SO:1000036'),
            placement_row(3, 'nssv6', '14', 950, 950, so_term='interchromosomal_translocation', so_id='SO:0002060'),
            placement_row(4, 'nssv6', '15', 50, 50, so_term='interchromosomal_translocation', so_id='SO:0002060')]
    multi = [multi_row(1, 'nssv5', '14', 100, so_term='inversion', rank='BestAvailable'),
             multi_row(2, 'nssv5', '14', 900, so_term='inversion'),
             multi_row(3, 'nssv6', '14', 950, order='From', strand='+', rank='BestAvailable'),
             multi_row(4, 'nssv6', '15', 50, order='To', strand='-')]
    reader, records = read(rows, multi_placements=multi)
    assert [(record.id, record.start, record.end) for record in records] == [
        ('nssv5', 100, 900), ('nssv6', 950, 950), ('nssv6_2', 50, 50)]
    assert records[1].breakend == Breakend(BreakendSide.LEFT, '15', 50, BreakendSide.LEFT)
    assert [(entry.accession, entry.reason) for entry in reader.side_list] == [('nssv5', 'merged_breakpoint')]


# --- Ticket 16: experiments and validations ---

EXPERIMENTS_16 = (
    experiment_row(1, 2), experiment_row(2, 1),  # identical: both D1 (submitter ID 1 comes first)
    experiment_row(3, 3, platform='Illumina 1M'),  # D2
    experiment_row(4, 4, 'Validation', method='PCR', has_calls=0),  # V1
    experiment_row(5, 5, 'Validation', method='FISH', has_calls=0),  # V2
    experiment_row(6, 6, 'Genotyping', has_calls=0),  # G1, no calls
)


def test_calls_carry_their_merged_experiment_description():
    rows = [placement_row(1, 'essv1', call_experiment_id=1), placement_row(2, 'essv2', start=110,
                                                                           call_experiment_id=2),
            placement_row(3, 'essv3', start=120, call_experiment_id=3), placement_row(4, 'esv4', start=130)]
    reader, records = read(rows, experiments=EXPERIMENTS_16)
    assert [record.experiment_description for record in records] == ['D1', 'D1', 'D2', None]
    assert reader.descriptions.calling_descriptions('estd1') == ['D1', 'D2']
    assert reader.counts['calls_with_description_D1'] == 2
    assert ('study_experiments', {'study': 'estd1'}) in reader.database.calls


def test_validation_results_one_per_validation_in_a_fixed_order():
    rows = [placement_row(1, 'essv1', validation_experiment_id=5, validation_result='Fail'),
            placement_row(1, 'essv1', validation_experiment_id=4, validation_result='Pass'),
            # Repeated by a second parent: counted once.
            placement_row(1, 'essv1', validation_experiment_id=4, validation_result='Pass'),
            placement_row(1, 'essv1', validation_experiment_id=4, validation_result='Inconclusive')]
    reader, records = read(rows, experiments=EXPERIMENTS_16)
    assert records[0].info['VALIDATION_RESULT'] == ['V1:Inconclusive', 'V1:Pass', 'V2:Fail']
    assert (reader.counts['calls_validated'], reader.counts['validation_results']) == (1, 3)


def test_unvalidated_call_has_no_validation_result():
    _, records = read([placement_row(1, 'essv1')])
    assert 'VALIDATION_RESULT' not in records[0].info


@pytest.mark.parametrize('overrides, message', [
    ({'call_experiment_id': None}, 'call with no experiment'),
    ({'call_experiment_id': 99}, 'experiment 99 is not an experiment of study estd1'),
    ({'call_experiment_id': 4}, 'Validation experiment 4, not a discovery or genotyping'),
    ({'validation_experiment_id': 99, 'validation_result': 'Pass'}, 'validated by experiment 99'),
    ({'validation_experiment_id': 4, 'validation_result': None}, 'with no result'),
])
def test_experiment_problems_fail_the_study(overrides, message):
    with pytest.raises(ExtractionError, match=message):
        read([placement_row(1, 'essv1', **overrides)], experiments=EXPERIMENTS_16)


def test_call_linked_to_several_experiments_fails_the_study():
    rows = [placement_row(1, 'essv1', call_experiment_id=1), placement_row(1, 'essv1', call_experiment_id=3)]
    with pytest.raises(ExtractionError, match='several experiments: 1, 3'):
        read(rows, experiments=EXPERIMENTS_16)


# --- Ticket 17: samples, zygosity and copy number on the records ---

def test_calls_carry_their_samples_samplesets_zygosity_and_copy_number():
    rows = [placement_row(1, 'essv1', sample_links=2, zygosity='Heterozygous', copy_number='1'),
            placement_row(2, 'essv2', start=110, sampleset_name='POOL'),
            placement_row(3, 'essv3', start=120, sample_name='S3'),
            placement_row(4, 'essv4', start=125),
            placement_row(5, 'esv5', start=130)]
    multi = [{'accession': 'essv1', 'link_type': 'sample', 'link_id': 1, 'name': 'S1'},
             {'accession': 'essv1', 'link_type': 'sample', 'link_id': 2, 'name': 'S2'}]
    reader, records = read(rows, multi_links=multi)
    assert [(r.call_samples, r.call_samplesets, r.zygosity, r.copy_number) for r in records] == [
        (('S1', 'S2'), (), 'Heterozygous', '1'), ((), ('POOL',), None, None), (('S3',), (), None, None),
        ((), (), None, None), ((), (), None, None)]
    assert (reader.counts['calls_with_several_samples'], reader.counts['calls_with_sampleset_only'],
            reader.counts['calls_with_neither_sample_nor_sampleset']) == (1, 1, 1)
    assert reader.taxonomy_id == 9606


@pytest.mark.parametrize('overrides, message', [
    ({'zygosity': 'Heterozygous', 'zygosity_max': 'Homozygous'}, 'several zygosities that disagree'),
    ({'copy_number': '1', 'copy_number_max': '3'}, 'several copy numbers that disagree'),
    ({'sample_links': 1, 'sample_name': None}, 'linked to a sample that is missing or has no submitter ID'),
    ({'sample_links': 2}, '2 sample links, but 0 listed'),
])
def test_call_link_problems_fail_the_study(overrides, message):
    with pytest.raises(ExtractionError, match=message):
        read([placement_row(1, 'essv1', **overrides)])


# --- Gap fields (ticket 18) ---

def test_gap_fields_become_info():
    _, [record] = read([placement_row(1, 'esv1', hgvs_name='NC_000001.10:g.(?_100)_(200_?)del',
                                      placement_rank='BestAvailable', cytoband='1p36.33', alt_status='Known',
                                      submitted_type='Copy-number loss')])
    assert record.info['HGVS'] == ['NC_000001.10:g.(?_100)_(200_?)del']
    assert record.info['PLACEMENT_RANK'] == 'BestAvailable'
    assert (record.info['CYTOBAND'], record.info['PLACEMENT_ALT_STATUS']) == ('1p36.33', 'Known')
    # Same type as DGVa's beyond case and separators: not written.
    assert 'SUBMITTED_VARIANT_TYPE' not in record.info


def test_hgvs_placeholder_is_not_written():
    _, [record] = read([placement_row(1, 'esv1', hgvs_name='NOT_GIVEN')])
    assert 'HGVS' not in record.info


def test_submitted_type_is_written_when_it_differs():
    reader, [record] = read([placement_row(1, 'esv1', exchange_type='copy number variation',
                                           submitted_type=' Deletion ')])
    assert record.info['SUBMITTED_VARIANT_TYPE'] == 'Deletion'
    assert reader.counts['submitted_type_differs'] == 1


def test_allele_frequency_is_read_once_per_call():
    database = FakeDatabase([placement_row(1, 'essv1'), placement_row(2, 'essv2', start=300, stop=400)],
                            allele_frequencies=[{'accession': 'essv1', 'allele_frequency': 0.0084}])
    records = list(StudyReader(database, 'nstd144', 'GCA_1').records())
    assert [record.info.get('AF') for record in records] == [[0.0084], None]


def test_allele_frequencies_that_disagree_fail_the_study():
    database = FakeDatabase([placement_row(1, 'essv1')],
                            allele_frequencies=[{'accession': 'essv1', 'allele_frequency': 0.1},
                                                {'accession': 'essv1', 'allele_frequency': 0.2}])
    with pytest.raises(ExtractionError, match='several allele frequencies'):
        list(StudyReader(database, 'nstd144', 'GCA_1').records())


def test_call_mutation_order_follows_its_parents():
    rows = [placement_row(1, 'essv1', parent_accession=parent, parent_in_study=1, parent_mutation_order=order)
            for parent, order in (('esv2', 2), ('esv1', None))]
    _, [record] = read(rows)
    assert record.parents == ('esv1', 'esv2')
    assert record.info['MUTATION_ORDER'] == [None, 2]


def test_region_placement_mutation_order():
    _, [record] = read([placement_row(1, 'esv1', placement_mutation_order=3)])
    assert record.info['MUTATION_ORDER'] == [3]


def test_mutation_order_in_both_places_fails_the_study():
    with pytest.raises(ExtractionError, match='both in its regions and on its placement'):
        read([placement_row(1, 'essv1', parent_accession='esv1', parent_in_study=1, parent_mutation_order=1,
                            placement_mutation_order=1)])


def test_call_sequence_is_kept_for_the_writer():
    _, [record] = read([placement_row(1, 'essv1', call_sequence='ACGT')])
    assert record.submitted_sequence == 'ACGT' and record.sequence is None


@pytest.mark.parametrize('count, unit, counts', [
    ('[AAAC]10', 'AAAC', (10,)), ('[aaaaac]0.5', 'AAAAAC', (0.5,)), ('7', None, (7,)),
])
def test_call_repeat_counts(count, unit, counts):
    _, [record] = read([placement_row(1, 'essv1', so_term='short_tandem_repeat', call_repeat_count=count)])
    assert (record.repeat_unit, record.allele_repeat_counts) == (unit, counts)


def test_region_repeat_counts_are_one_allele_each_sorted():
    _, [record] = read([placement_row(1, 'esv1', so_term='short_tandem_repeat', region_repeat_counts='10,11,8,9,10',
                                      region_repeat_motif='att')])
    assert (record.repeat_unit, record.allele_repeat_counts) == ('ATT', (8, 9, 10, 11))


def test_reference_repeat_call_goes_to_the_side_list():
    reader, records = read([placement_row(1, 'essv1', so_term='short_tandem_repeat', call_repeat_count='[ATT]8 (ref)',
                                          parent_accession='esv1', parent_in_study=1)])
    assert records == []
    [entry] = reader.side_list
    assert (entry.accession, entry.reason) == ('essv1', 'reference_allele_call')
    assert entry.detail == 'reference repeat count 8 of region(s) esv1'


def test_region_leaves_out_its_reference_count():
    _, [record] = read([placement_row(1, 'esv1', so_term='short_tandem_repeat', region_repeat_counts='10,11,8,9',
                                      region_repeat_motif='ATT', region_reference_repeat_count='[ATT]8 (ref)')])
    assert record.allele_repeat_counts == (9, 10, 11)
    assert record.info['REFERENCE_REPEAT_COUNT'] == 8


def test_region_with_only_its_reference_count_goes_to_the_side_list():
    reader, records = read([placement_row(1, 'esv1', so_term='short_tandem_repeat', region_repeat_counts='6',
                                          region_repeat_motif='ATG', region_reference_repeat_count='[ATG]6 (ref)')])
    assert records == []
    assert [entry.reason for entry in reader.side_list] == ['reference_allele_only']


@pytest.mark.parametrize('overrides, message', [
    ({'region_reference_repeat_count': '[A]5 (ref)', 'region_reference_repeat_count_max': '[A]6 (ref)'},
     'two reference repeat counts'),
    ({'region_reference_repeat_count': '[A]7 (ref)'}, 'is not one of the region'),
    ({'region_reference_repeat_count': '[A]5'}, 'is not \\[unit\\]count \\(ref\\)'),
])
def test_region_reference_counts_that_cannot_be_used_fail_the_study(overrides, message):
    with pytest.raises(ExtractionError, match=message):
        read([placement_row(1, 'esv1', so_term='short_tandem_repeat', region_repeat_counts='5,6',
                            region_repeat_motif='A', **overrides)])


@pytest.mark.parametrize('overrides, message', [
    ({'call_repeat_count': '(AT)n'}, 'neither \\[unit\\]count nor a number'),
    ({'region_repeat_counts': '5,x', 'region_repeat_motif': 'A'}, 'are not numbers'),
    ({'region_repeat_motif': 'A'}, 'a repeat motif with no repeat count'),
])
def test_repeat_values_that_cannot_be_read_fail_the_study(overrides, message):
    accession = 'essv1' if 'call_repeat_count' in overrides else 'esv1'
    with pytest.raises(ExtractionError, match=message):
        read([placement_row(1, accession, so_term='short_tandem_repeat', **overrides)])


# --- Variant annotations (ticket 20) ---

def test_submitter_id_description_and_attributes():
    _, [record] = read([placement_row(1, 'essv1', submitter_variant_id=' var_17 ', variant_description=' Gain ',
                                      submitted_length='-1337', log2_ratio='-0.41', support_count='12',
                                      low_quality='1')])
    assert record.info['SUBMITTER_VARIANT_ID'] == 'var_17'
    assert record.info['DESCRIPTION'] == 'Gain'
    assert record.info['SUBMITTED_VARIANT_LENGTH'] == -1337
    assert record.info['LOG2_RATIO'] == -0.41
    assert record.info['SUPPORT_COUNT'] == 12
    assert record.info['LOW_QUALITY'] is True


def test_region_gets_the_variant_fields_but_not_the_call_fields():
    _, [record] = read([placement_row(1, 'esv1', submitter_variant_id='r1', low_quality='1',
                                      clinical_significance='Pathogenic', variant_origin='Germline')])
    assert record.info['SUBMITTER_VARIANT_ID'] == 'r1' and record.info['LOW_QUALITY'] is True
    assert 'CLNSIG' not in record.info and 'VARIANT_ORIGIN' not in record.info


@pytest.mark.parametrize('overrides, message', [
    ({'variant_description': 'a', 'variant_description_max': 'b'}, 'several descriptions that disagree'),
    ({'submitted_length': '10', 'submitted_length_max': '12'}, 'several submitted lengths that disagree'),
    ({'submitted_length': '1.5'}, 'is not an integer'),
    ({'support_count': 'ten'}, 'is not an integer'),
    ({'log2_ratio': 'high'}, 'is not a number'),
    ({'low_quality': '0'}, 'is not 1'),
])
def test_attribute_values_that_cannot_be_written_fail_the_study(overrides, message):
    with pytest.raises(ExtractionError, match=message):
        read([placement_row(1, 'essv1', **overrides)])


@pytest.mark.parametrize('submitted, written', [
    ('Likely pathogenic', ['Likely_pathogenic']),
    ('Uncertain significance', ['Uncertain_significance']),
    ('not provided', ['not_provided']),
    ('Pathogenic', ['Pathogenic']),
])
def test_clinical_significance_is_written_in_clinvar_style(submitted, written):
    _, [record] = read([placement_row(1, 'essv1', clinical_significance=submitted)])
    assert record.info['CLNSIG'] == written


@pytest.mark.parametrize('origin, somatic', [('Somatic', True), ('de novo', False), ('Tested - inconclusive', False)])
def test_origin_is_written_and_somatic_also_as_the_flag(origin, somatic):
    _, [record] = read([placement_row(1, 'essv1', variant_origin=origin)])
    assert record.info['VARIANT_ORIGIN'] == origin
    assert record.info.get('SOMATIC', False) is somatic


def test_phenotypes_are_database_references_and_the_description_is_kept():
    database = FakeDatabase([placement_row(1, 'essv1', phenotype_description='Celiac disease')],
                            phenotypes=[{'accession': 'essv1', 'database_name': 'HP', 'database_id': '0001250'},
                                        {'accession': 'essv1', 'database_name': 'MeSH', 'database_id': 'D002524'},
                                        {'accession': 'essv1', 'database_name': 'HP', 'database_id': 'HP:0000003'}])
    [record] = list(StudyReader(database, 'nstd37', 'GCA_1').records())
    assert record.info['PHENOTYPE'] == ['HP:0001250', 'MeSH:D002524', 'HP:0000003']
    assert record.info['PHENOTYPE_DESCRIPTION'] == 'Celiac disease'


def test_links_go_to_one_key_per_kind_and_invalid_ones_are_kept_and_counted():
    database = FakeDatabase(
        [placement_row(1, 'essv1')],
        external_links=[{'accession': 'essv1', 'database_name': 'ClinVar', 'database_id': 'SCV000584789',
                         'invalid': 1},
                        {'accession': 'essv1', 'database_name': 'PubMed', 'database_id': '20016485', 'invalid': 0}],
        sequence_links=[{'accession': 'essv1', 'sequence_type': '5_inner_flank', 'database_name': 'dbSNP',
                         'database_id': 'rs13072188', 'invalid': 0},
                        {'accession': 'essv1', 'sequence_type': '3_inner_flank', 'database_name': 'dbSNP',
                         'database_id': 'rs6786950', 'invalid': 0},
                        {'accession': 'essv1', 'sequence_type': 'evidence_seq', 'database_name': 'TRACE',
                         'database_id': "TRACE_NAME='96919121' AND NCBI_PROJECT_ID=29893", 'invalid': 1}])
    reader = StudyReader(database, 'nstd30', 'GCA_1')
    [record] = list(reader.records())
    assert record.info['EXTERNAL_LINKS'] == ['ClinVar:SCV000584789', 'PubMed:20016485']
    assert record.info['INNER_FLANK_5_PRIME_LINKS'] == ['dbSNP:rs13072188']
    assert record.info['INNER_FLANK_3_PRIME_LINKS'] == ['dbSNP:rs6786950']
    assert record.info['EVIDENCE_SEQUENCE_LINKS'] == ["TRACE:TRACE_NAME='96919121' AND NCBI_PROJECT_ID=29893"]
    assert reader.counts['invalid_external_links'] == 1 and reader.counts['invalid_evidence_sequence_links'] == 1


def test_unknown_sequence_type_fails_the_study():
    database = FakeDatabase([placement_row(1, 'essv1')],
                            sequence_links=[{'accession': 'essv1', 'sequence_type': 'probe_seq', 'database_name': 'X',
                                             'database_id': '1', 'invalid': 0}])
    with pytest.raises(ExtractionError, match="'probe_seq' has no INFO key"):
        list(StudyReader(database, 'nstd1', 'GCA_1').records())


def test_allele_count_and_number_and_their_duplicates():
    rows = [{'accession': 'essv1', 'key_name': 'AC', 'value': 3}, {'accession': 'essv1', 'key_name': 'AN', 'value': 400}]
    [record] = list(StudyReader(FakeDatabase([placement_row(1, 'essv1')], allele_counts=rows), 'nstd134',
                                'GCA_1').records())
    assert (record.info['AC'], record.info['AN']) == ([3], 400)
    rows.append({'accession': 'essv1', 'key_name': 'AC', 'value': 4})
    with pytest.raises(ExtractionError, match='several AC values that disagree'):
        list(StudyReader(FakeDatabase([placement_row(1, 'essv1')], allele_counts=rows), 'nstd134',
                         'GCA_1').records())


def breakpoint_order(call, region, order, submitter_id='DGAP127_1', calls_in_region=3):
    return {'accession': call, 'parent_accession': region, 'breakpoint_order': order,
            'submitter_variant_id': submitter_id, 'calls_in_region': calls_in_region}


def parent_rows(accession, *parents):
    return [placement_row(1, accession, parent_accession=parent, parent_in_study=1) for parent in parents]


def test_breakpoint_order_within_a_complex_region_is_written_as_the_mutation_order():
    database = FakeDatabase(parent_rows('nssv1', 'nsv2', 'nsv1'), breakpoint_orders=[breakpoint_order('nssv1', 'nsv2', 7)])
    [record] = list(StudyReader(database, 'nstd133', 'GCA_1').records())
    assert record.parents == ('nsv1', 'nsv2')
    assert record.info['MUTATION_ORDER'] == [None, 7]


def test_breakpoint_orders_that_are_the_submitter_id_number_are_left_out():
    orders = [breakpoint_order('essv1', 'esv1', 97, submitter_id='variant_call_97'),
              breakpoint_order('essv2', 'esv1', 98, submitter_id='variant_call_98')]
    database = FakeDatabase(parent_rows('essv1', 'esv1'), breakpoint_orders=orders)
    reader = StudyReader(database, 'estd212', 'GCA_1')
    [record] = list(reader.records())
    assert 'MUTATION_ORDER' not in record.info
    assert reader.counts['breakpoint_order_left_out_submitter_id_number'] == 2


def test_breakpoint_order_of_a_single_call_region_is_left_out():
    database = FakeDatabase(parent_rows('nssv1', 'nsv1'),
                            breakpoint_orders=[breakpoint_order('nssv1', 'nsv1', 1, submitter_id='t1x', calls_in_region=1)])
    reader = StudyReader(database, 'nstd115', 'GCA_1')
    [record] = list(reader.records())
    assert 'MUTATION_ORDER' not in record.info
    assert reader.counts['breakpoint_order_left_out_single_call_region'] == 1


def test_mutation_and_breakpoint_orders_that_differ_fail_the_study():
    rows = [placement_row(1, 'essv1', parent_accession='esv1', parent_in_study=1, parent_mutation_order=2)]
    database = FakeDatabase(rows, breakpoint_orders=[breakpoint_order('essv1', 'esv1', 3)])
    with pytest.raises(ExtractionError, match='a mutation order and a breakpoint order that differ'):
        list(StudyReader(database, 'estd192', 'GCA_1').records())


def test_translocation_region_keeps_its_submitter_id_and_description():
    rows = [placement_row(2, 'nssv2', chromosome='1', start=500, stop=500)]
    translocation = dict(translocation_row('nsv9', 'nssv2', '1', 500, 500, 2), submitter_variant_id='t(5;18)',
                         variant_description='Balanced', variant_description_max='Balanced')
    _, records = read(rows, study='nstd83', translocations=[translocation])
    assert records[1].info == {'REGION_ASSERTION_METHOD': 'Merging', 'SUBMITTER_VARIANT_ID': 't(5;18)',
                               'DESCRIPTION': 'Balanced'}
