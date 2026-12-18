"""What the reader reads once per study before streaming its placements: experiments, samples, taxonomy, and the
multi-valued or unindexed fields, merged by accession."""
from collections import Counter
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional

from dgva_extraction.study_edge_cases import informative_breakpoint_orders
from dgva_extraction.experiment_descriptions import Descriptions
from dgva_extraction.extraction_errors import ExtractionError
from dgva_extraction.sample_routing import SAMPLESET, StudySamples

# One INFO key per supporting sequence type (VAR_CALL_SUPPORT_EXT_LINK.SEQUENCE_TYPE); another type fails the study.
SEQUENCE_LINK_KEYS = {
    'evidence_seq': 'EVIDENCE_SEQUENCE_LINKS',
    'support_seq': 'SUPPORTING_SEQUENCE_LINKS',
    'variant_seq': 'VARIANT_SEQUENCE_LINKS',
    '5_inner_flank': 'INNER_FLANK_5_PRIME_LINKS',
    '3_inner_flank': 'INNER_FLANK_3_PRIME_LINKS',
}


def database_reference(database_name, database_id):
    """'<database>:<identifier>'; an identifier that already starts with its database's prefix is not prefixed
    twice ('HP:0001250')."""
    name, identifier = (database_name or '').strip(), str(database_id or '').strip()
    if identifier.lower().startswith(name.lower() + ':'):
        return identifier
    return f'{name}:{identifier}'


def group_by_accession(rows, value: Callable[[dict], object]) -> Dict[str, list]:
    """accession -> [value(row), ...] in row order."""
    grouped = {}
    for row in rows:
        grouped.setdefault(row['accession'], []).append(value(row))
    return grouped


def _link(row):
    return database_reference(row['database_name'], row['database_id'])


@dataclass
class StudyLookups:
    descriptions: Descriptions
    study_samples: StudySamples
    taxonomy_id: Optional[int]
    # accession -> {'sample': [names], 'sampleset': [names]}, for the calls with several of either (few).
    multi_links: Dict[str, Dict[str, List[Optional[str]]]] = field(default_factory=dict)
    # accession -> its allele frequencies (ALLELE_FREQUENCY); more than one distinct value fails it.
    allele_frequencies: Dict[str, List[float]] = field(default_factory=dict)
    # accession -> phenotype links ('HP:0001250').
    phenotypes: Dict[str, List[str]] = field(default_factory=dict)
    # accession -> INFO key -> links ('ClinVar:SCV000045941'): external and supporting sequence links.
    links: Dict[str, Dict[str, List[str]]] = field(default_factory=dict)
    # accession -> 'AC'/'AN' -> values; more than one fails the call.
    allele_counts: Dict[str, Dict[str, List[int]]] = field(default_factory=dict)
    # accession -> {parent region: order}, the orders that carry information (study_edge_cases).
    breakpoint_orders: Dict[str, Dict[str, int]] = field(default_factory=dict)
    # sampleset ID -> its metadata_samplesets.sql row: name, size, population and sex of the pools, for ##SAMPLE.
    samplesets: Dict[int, dict] = field(default_factory=dict)

    @classmethod
    def read(cls, database, study, assembly, counts: Counter) -> 'StudyLookups':
        by_study = {'study': study}

        def stream(name):
            return database.stream(name, by_study)

        descriptions = Descriptions.from_rows(stream('study_experiments'))
        study_samples = StudySamples.from_rows(study, stream('study_call_samples'))
        taxonomy = [row['assembly_taxonomy_id'] for row in database.stream('assembly_taxonomy', {'assembly': assembly})]
        lookups = cls(descriptions, study_samples,
                      taxonomy_id=int(taxonomy[0]) if taxonomy and taxonomy[0] is not None else None)
        # Only a study with a sampleset column needs its samplesets (a small table, by study).
        if any(sample.sample_type == SAMPLESET for sample in study_samples.samples):
            lookups.samplesets = {row['sampleset_id']: row for row in stream('metadata_samplesets')}
        for row in stream('study_multi_link_calls'):
            lookups.multi_links.setdefault(row['accession'], {'sample': [], 'sampleset': []})[row['link_type']].append(
                row['name'])
        lookups.allele_frequencies = group_by_accession(stream('study_allele_frequencies'),
                                                        lambda row: row['allele_frequency'])
        lookups.phenotypes = group_by_accession(stream('study_phenotypes'), _link)
        for row in stream('study_external_links'):
            lookups._add_link(row, 'EXTERNAL_LINKS', counts)
        for row in stream('study_sequence_links'):
            sequence_type = (row['sequence_type'] or '').strip()
            if sequence_type not in SEQUENCE_LINK_KEYS:
                raise ExtractionError(f'{row["accession"]}: supporting sequence type {sequence_type!r} has no INFO key')
            lookups._add_link(row, SEQUENCE_LINK_KEYS[sequence_type], counts)
        for row in stream('study_allele_counts'):
            lookups.allele_counts.setdefault(row['accession'], {}).setdefault(row['key_name'], []).append(
                int(row['value']))
        lookups.breakpoint_orders = informative_breakpoint_orders(list(stream('study_breakpoint_orders')), counts)
        return lookups

    def _add_link(self, row, key, counts):
        self.links.setdefault(row['accession'], {}).setdefault(key, []).append(_link(row))
        if row['invalid']:
            # Links flagged INVALID are written all the same; counted for docs/edge-cases.md.
            counts[f'invalid_{key.lower()}'] += 1
