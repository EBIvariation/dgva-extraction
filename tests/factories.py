"""Builders shared by the tests: database rows, a fake database and variant records."""
from dgva_extraction.variant_record import VariantRecord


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
                 breakpoint_orders=(), samplesets=()):
        self.results = {'study_records': list(records), 'translocation_regions': list(translocations),
                        'study_side_list': list(side_list), 'multi_placement_variants': list(multi_placements),
                        'study_experiments': list(experiments), 'study_call_samples': list(call_samples),
                        'assembly_taxonomy': [{'assembly_taxonomy_id': taxonomy_id}],
                        'study_multi_link_calls': list(multi_links),
                        'study_allele_frequencies': list(allele_frequencies),
                        'study_phenotypes': list(phenotypes), 'study_external_links': list(external_links),
                        'study_sequence_links': list(sequence_links), 'study_allele_counts': list(allele_counts),
                        'study_breakpoint_orders': list(breakpoint_orders),
                        'metadata_samplesets': list(samplesets)}
        self.calls = []

    def stream(self, name, binds):
        self.calls.append((name, binds))
        return iter(self.results[name])


class FakeSession(FakeDatabase):
    """A FakeDatabase used as the CLI's connection (a context manager)."""

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


def call(accession='essv1', so_term='copy_number_loss', chromosome='1', start=100, end=200, **kwargs):
    return VariantRecord(accession, 'call', so_term, chromosome, start, end, **kwargs)


def region(accession='esv1', so_term='copy_number_loss', chromosome='1', start=100, end=200, **kwargs):
    return VariantRecord(accession, 'region', so_term, chromosome, start, end, **kwargs)
