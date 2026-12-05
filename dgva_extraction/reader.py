"""Database reader, core fields (sprint 3, ticket 13): streams the variant records of one study on one assembly.

It applies the rules written down in sprints 1 and 2 (reference/dgva-oracle-schema.md):

- submitted or remapped: plan step 1.4. Only submitted placements become records; a "conflict" (submitted method with
  a remap score) or an unknown method fails the study.
- W1: a call with no region is written, with no PARENT_REGION_ACCESSION. Region-to-region links are kept.
- W2: a type with no SO term, a region with no assertion method or an unknown assembly fails the study.
- W3: a placement with no start, or with a start but no chromosome, is not written and goes on the side list.
- confidence intervals: CIPOS*/CIEND* first, then CI_START/CI_STOP (signed in estd219, unsigned elsewhere), then the
  inner and outer coordinates.
- identical placements of one accession (estd208) are written once; the others go on the side list.
- translocation regions with no placement of their own are positioned from their supporting calls (nstd83).
- a variant with several distinct submitted placements on the assembly (ticket 10, point 4) is planned before the
  records are read (plan_multi_placements): the best placement keeps the accession as ID, each other record gets
  <accession>_2, _3..., and every record carries EVENT=<accession>. A translocation given as its two breakpoints
  becomes a breakend pair, a complex rearrangement one single breakend per breakpoint, and an inversion or CNV given
  as its two breakpoints one record from the first to the second.
- experiments (ticket 16): each call carries its merged experiment description, which decides its calls analysis
  and VCF, and its validations as VALIDATION_RESULT=<description ID>:<result>. A call with no experiment, several,
  one that isn't discovery or genotyping, or a validation by an experiment outside the study fails the study.
- samples (ticket 17): each call carries its samples' and samplesets' submitter IDs, its zygosity and its copy
  number; the study's sample list (study_samples) and the assembly's taxonomy are read first. dgva_extraction.samples
  decides the per-sample VCFs.
"""
import heapq
import itertools
import re
from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, Iterable, Iterator, List, Optional

from dgva_extraction.experiments import CALLING_TYPES, Descriptions, description_sort_key
from dgva_extraction.keys import SymbolicAlleles
from dgva_extraction.samples import StudySamples
from dgva_extraction.record import Breakend, BreakendSide, ConfidenceInterval, RecordKind, VariantRecord, \
    is_so_id, normalise_so_term


NO_POSITION_METHODS = frozenset({'Remap failed', 'Submitted without placement on assembly',
                                 'Submitted on non-INSDC assembly'})
# Studies whose VARIANT_PLACEMENT_CI_START/_CI_STOP hold VCF-style signed values (CI_MINUS <= 0): "Open checks:
# measured" in the reference document. Every other study holds unsigned distances (estd204).
SIGNED_CI_STUDIES = frozenset({'estd219'})
# Columns that must be the same on every row of one placement (rows repeat per parent and per duplicated CI row).
PLACEMENT_COLUMNS = (
    'accession', 'region_or_call', 'so_term', 'so_id', 'exchange_type', 'in_type_table', 'assertion_method',
    'assembly_known', 'placement_method', 'has_remap_score', 'chromosome', 'start_pos', 'stop_pos',
    'outer_start_pos', 'inner_start_pos', 'inner_stop_pos', 'outer_stop_pos', 'ci_start_minus', 'ci_start_plus',
    'ci_stop_minus', 'ci_stop_plus', 'ciposleft', 'ciposright', 'ciendleft', 'ciendright', 'sample_links',
    'sample_name', 'sampleset_links', 'sampleset_name', 'zygosity', 'zygosity_max', 'copy_number', 'copy_number_max',
    'submitted_type', 'hgvs_name', 'placement_rank', 'cytoband', 'alt_status', 'placement_mutation_order',
    'call_sequence', 'call_repeat_count', 'region_repeat_counts', 'region_repeat_motif',
    'region_reference_repeat_count', 'region_reference_repeat_count_max',
    'submitter_variant_id', 'variant_description', 'variant_description_max', 'clinical_significance',
    'variant_origin', 'phenotype_description', 'submitted_length', 'submitted_length_max', 'log2_ratio',
    'log2_ratio_max', 'support_count', 'support_count_max', 'low_quality',
)
# nstd128's call repeat counts carry their unit: '[AAAC]10', '[AAAAAC]0.5' (ticket 18). One call per region is the
# reference count, marked '[ATT]8 (ref)': as in the submitter's lobSTR VCFs, it is not an ALT allele (2026-12-04).
CALL_REPEAT_COUNT = re.compile(r'\[([A-Za-z]+)\](\d+(?:\.\d+)?)( \(ref\))?')
REPEAT_COUNT = re.compile(r'\d+(?:\.\d+)?')
HGVS_NOT_GIVEN = 'NOT_GIVEN'
# Ticket 20: one INFO key per supporting sequence type (VAR_CALL_SUPPORT_EXT_LINK.SEQUENCE_TYPE). Another type fails the
# study.
SEQUENCE_LINK_KEYS = {
    'evidence_seq': 'EVIDENCE_SEQUENCE_LINKS',
    'support_seq': 'SUPPORTING_SEQUENCE_LINKS',
    'variant_seq': 'VARIANT_SEQUENCE_LINKS',
    '5_inner_flank': 'INNER_FLANK_5_PRIME_LINKS',
    '3_inner_flank': 'INNER_FLANK_3_PRIME_LINKS',
}
SOMATIC_ORIGIN = 'somatic'
INTEGER = re.compile(r'[+-]?\d+(?:\.0+)?')


# Ticket 10, point 4: the types whose several placements are breakpoints rather than alternative locations.
TRANSLOCATION_TERMS = frozenset({'interchromosomal_translocation', 'intrachromosomal_translocation', 'translocation'})
COMPLEX_TERMS = frozenset({'complex_chromosomal_rearrangement'})
KNOWN_STRANDS = frozenset({'+', '-'})


class ExtractionError(RuntimeError):
    """The study can't be converted as it is in the database (W2, conflicting rows, unknown method...)."""


@dataclass(frozen=True)
class SideListEntry:
    study: str
    accession: str
    kind: str
    reason: str
    assembly: Optional[str] = None
    placement_id: Optional[int] = None
    detail: str = ''

    COLUMNS = ('study', 'assembly', 'accession', 'kind', 'reason', 'placement_id', 'detail')

    def row(self):
        return [self.study, self.assembly or '', self.accession, self.kind, self.reason,
                '' if self.placement_id is None else str(self.placement_id), self.detail]


def write_side_list(path, entries: Iterable[SideListEntry]):
    with open(path, 'w') as handle:
        handle.write('\t'.join(SideListEntry.COLUMNS) + '\n')
        for entry in sorted(entries, key=lambda item: (item.accession, item.reason, item.placement_id or 0)):
            handle.write('\t'.join(value.replace('\t', ' ') for value in entry.row()) + '\n')


def placement_class(method, has_remap_score):
    """The ticket 2 rule (plan step 1.4)."""
    if method in NO_POSITION_METHODS:
        return 'no_position'
    if method is not None and method.startswith('Remapped'):
        return 'remapped'
    if method is None or method.startswith('Submitted'):
        return 'conflict' if has_remap_score else 'submitted'
    return 'other'


def _as_int(value):
    return None if value is None else int(value)


def _interval_from_unsigned(left, right):
    """CIPOSLEFT/RIGHT and unsigned CI_MINUS/CI_PLUS are distances: left 17 means -17."""
    if left is None and right is None:
        return None
    if (left is not None and left < 0) or (right is not None and right < 0):
        raise ExtractionError(f'Unsigned confidence interval with a negative value: {left}, {right}')
    return ConfidenceInterval(None if left is None else -int(left), _as_int(right))


def _interval_from_signed(minus, plus):
    if minus is None and plus is None:
        return None
    if (minus is not None and minus > 0) or (plus is not None and plus < 0):
        raise ExtractionError(f'Signed confidence interval that does not contain 0: {minus}, {plus}')
    return ConfidenceInterval(_as_int(minus), _as_int(plus))


@dataclass(frozen=True)
class PlacementPlan:
    """How one placement of a variant with several placements is written (ticket 10, point 4)."""
    vcf_id: str
    mode: str
    info: Dict[str, object] = field(default_factory=dict)
    breakend: Optional[Breakend] = None
    end: Optional[int] = None
    merged_into: Optional[int] = None


def _repeat_number(text):
    """'10' gives 10 and '0.5' gives 0.5 (RUC is a Float: nstd128 has partial units)."""
    value = float(text)
    return int(value) if value.is_integer() else value


def chromosome_sort_key(name):
    """Natural chromosome order (1..22, X, Y, MT, then others by name): which end of a breakpoint pair counts as
    'From' when DGVa doesn't say, as dbVar does (the lower position)."""
    short = name[3:] if name.lower().startswith('chr') else name
    if short.isdigit():
        return 0, int(short), ''
    special = {'X': 1, 'Y': 2, 'M': 3, 'MT': 3}
    if short.upper() in special:
        return 1, special[short.upper()], ''
    return 2, 0, name


def _from_side(strand):
    """The path enters the junction from the From breakpoint: '+' keeps the sequence left of it."""
    return BreakendSide.LEFT if strand == '+' else BreakendSide.RIGHT


def _to_side(strand):
    """...and continues from the To breakpoint: '+' keeps the sequence right of it."""
    return BreakendSide.RIGHT if strand == '+' else BreakendSide.LEFT


def plan_multi_placements(rows, alleles: SymbolicAlleles, counts: Counter = None) -> Dict[int, PlacementPlan]:
    """Plan the variants listed by multi_placement_variants.sql, keyed by placement ID.

    The join orientation of a breakend pair comes from the two strands, the From placement first (it matches every
    breakend record of dbVar's VCFs for nstd106, nstd133 and nstd107). With no breakpoint order, the lower position
    is From, as dbVar assumes. Placements with identical coordinates (estd208) share one plan; the reader writes the
    first and side-lists the others.
    """
    counts = counts if counts is not None else Counter()
    plans: Dict[int, PlacementPlan] = {}
    for accession, group in itertools.groupby(rows, key=lambda row: row['accession']):
        group = sorted(group, key=lambda row: row['placement_id'])
        distinct, alias = [], {}
        by_coordinates = {}
        for row in group:
            stop = row['stop_pos'] if row['stop_pos'] is not None else row['start_pos']
            coordinates = (row['chromosome'], int(row['start_pos']), int(stop))
            if coordinates in by_coordinates:
                alias[row['placement_id']] = by_coordinates[coordinates]
                continue
            by_coordinates[coordinates] = row['placement_id']
            distinct.append(dict(row, start=coordinates[1], stop=coordinates[2]))
        if len(distinct) < 2:
            continue
        variant_plans = _plan_variant(accession, distinct, alleles, counts)
        plans.update(variant_plans)
        for placement_id, representative in alias.items():
            plans[placement_id] = variant_plans[representative]
    return plans


def _plan_variant(accession, placements, alleles, counts):
    so_term = normalise_so_term(placements[0]['so_term'])
    best = [row for row in placements if row['placement_rank'] == 'BestAvailable']
    primary = best[0] if len(best) == 1 else placements[0]
    ids = {primary['placement_id']: accession}
    for number, row in enumerate((row for row in placements if row is not primary), start=2):
        ids[row['placement_id']] = f'{accession}_{number}'
    single_base = all(row['start'] == row['stop'] for row in placements)
    allele = alleles.for_term(so_term)

    def info(row, event_type=None, **extra):
        values = {'EVENT': [accession]}
        if event_type:
            values['EVENTTYPE'] = [event_type]
        if row['placement_rank']:
            values['PLACEMENT_RANK'] = row['placement_rank']
        values.update(extra)
        return values

    if so_term in TRANSLOCATION_TERMS and len(placements) == 2 and single_base:
        if all(row['strand'] in KNOWN_STRANDS for row in placements):
            orders = {row['breakpoint_order']: row for row in placements}
            if set(orders) == {'From', 'To'}:
                from_row, to_row = orders['From'], orders['To']
            else:
                counts['breakend_pairs_from_lower_position'] += 1
                from_row, to_row = sorted(placements, key=lambda row: (chromosome_sort_key(row['chromosome']),
                                                                      row['start']))
            from_side, to_side = _from_side(from_row['strand']), _to_side(to_row['strand'])
            counts['breakend_pairs'] += 1
            plans = {}
            for row, side, mate, mate_side in ((from_row, from_side, to_row, to_side),
                                               (to_row, to_side, from_row, from_side)):
                plans[row['placement_id']] = PlacementPlan(
                    ids[row['placement_id']], 'breakend_pair',
                    info(row, 'TRA', MATEID=[ids[mate['placement_id']]]),
                    breakend=Breakend(side, mate['chromosome'], mate['start'], mate_side))
            return plans
        counts['translocations_with_unknown_orientation'] += 1
        return {row['placement_id']: PlacementPlan(ids[row['placement_id']], 'linked', info(row, 'TRA'))
                for row in placements}

    if so_term in COMPLEX_TERMS and single_base:
        if all(row['strand'] in KNOWN_STRANDS and row['breakpoint_order'] in ('From', 'To') for row in placements):
            counts['complex_rearrangements_as_single_breakends'] += 1
            return {row['placement_id']: PlacementPlan(
                ids[row['placement_id']], 'single_breakend', info(row, 'COMPLEX'),
                breakend=Breakend(_from_side(row['strand']) if row['breakpoint_order'] == 'From'
                                  else _to_side(row['strand'])))
                for row in placements}
        counts['complex_rearrangements_linked'] += 1
        return {row['placement_id']: PlacementPlan(ids[row['placement_id']], 'linked', info(row, 'COMPLEX'))
                for row in placements}

    if (len(placements) == 2 and single_base and placements[0]['chromosome'] == placements[1]['chromosome']
            and so_term not in COMPLEX_TERMS and not (allele is not None and allele.end_is_pos)):
        first, second = sorted(placements, key=lambda row: row['start'])
        counts['breakpoints_merged_into_one_record'] += 1
        return {first['placement_id']: PlacementPlan(accession, 'span', end=second['start']),
                second['placement_id']: PlacementPlan(accession, 'span', merged_into=first['placement_id'])}

    counts['variants_linked_by_event'] += 1
    return {row['placement_id']: PlacementPlan(ids[row['placement_id']], 'linked', info(row))
            for row in placements}


@dataclass
class StudyReader:
    """Reads one study on one submitted assembly. Iterate records(); then read side_list and counts."""
    database: object
    study: str
    assembly: str
    alleles: SymbolicAlleles = field(default_factory=SymbolicAlleles.load)
    signed_ci_studies: frozenset = SIGNED_CI_STUDIES
    side_list: List[SideListEntry] = field(default_factory=list)
    counts: Counter = field(default_factory=Counter)
    plans: Dict[int, PlacementPlan] = field(default_factory=dict)
    descriptions: Optional[Descriptions] = None
    study_samples: Optional[StudySamples] = None
    taxonomy_id: Optional[int] = None
    # accession -> {'sample': [names], 'sampleset': [names]}, for the calls with several of either (few).
    multi_links: Dict[str, Dict[str, List[Optional[str]]]] = field(default_factory=dict)
    # accession -> the distinct allele frequencies of the call (ALLELE_FREQUENCY, ticket 18); more than one fails it.
    allele_frequencies: Dict[str, List[float]] = field(default_factory=dict)
    # Ticket 20, accession -> values, from the per-study queries: phenotype links ('HP:0001250'), INFO key -> links
    # ('ClinVar:SCV000045941'), and 'AC'/'AN' -> distinct values (more than one fails the call).
    phenotypes: Dict[str, List[str]] = field(default_factory=dict)
    links: Dict[str, Dict[str, List[str]]] = field(default_factory=dict)
    allele_counts: Dict[str, Dict[str, List[int]]] = field(default_factory=dict)
    # accession -> {parent region: order} from LINKED_VAR_BREAKPOINT_ORDER, without the orders that carry no
    # information (study_breakpoint_orders.sql); merged into MUTATION_ORDER.
    breakpoint_orders: Dict[str, Dict[str, int]] = field(default_factory=dict)

    @property
    def binds(self):
        return {'study': self.study, 'assembly': self.assembly}

    def records(self) -> Iterator[VariantRecord]:
        """Records in database order (chromosome name, start, accession), translocation regions merged in.

        The study's experiment descriptions are read first: self.descriptions is set when this returns.
        """
        self.descriptions = Descriptions.from_rows(self.database.stream('study_experiments', {'study': self.study}))
        self.study_samples = StudySamples.from_rows(self.study,
                                                    self.database.stream('study_call_samples', {'study': self.study}))
        taxonomy = [row['assembly_taxonomy_id'] for row in
                    self.database.stream('assembly_taxonomy', {'assembly': self.assembly})]
        self.taxonomy_id = int(taxonomy[0]) if taxonomy and taxonomy[0] is not None else None
        self.multi_links = {}
        for row in self.database.stream('study_multi_link_calls', {'study': self.study}):
            links = self.multi_links.setdefault(row['accession'], {'sample': [], 'sampleset': []})
            links[row['link_type']].append(row['name'])
        self.allele_frequencies = {}
        for row in self.database.stream('study_allele_frequencies', {'study': self.study}):
            self.allele_frequencies.setdefault(row['accession'], []).append(row['allele_frequency'])
        self._read_annotations()
        self.plans = plan_multi_placements(self.database.stream('multi_placement_variants', self.binds),
                                           self.alleles, self.counts)
        placements = self._placement_records(self.database.stream('study_records', self.binds))
        translocations = self._translocation_records(self.database.stream('translocation_regions', self.binds))
        return heapq.merge(placements, translocations, key=lambda record: (record.chromosome, record.start,
                                                                          record.accession))

    # --- Placements ---

    def _placement_records(self, rows) -> Iterator[VariantRecord]:
        seen_at_position = {}
        position = None
        for placement_id, group in itertools.groupby(rows, key=lambda row: row['placement_id']):
            group = list(group)
            self.counts['rows'] += len(group)
            self.counts['placements'] += 1
            row = self._single_placement_row(placement_id, group)
            record = self._placement_record(placement_id, row, group)
            if record is None:
                continue
            # estd208: the same accession placed several times with identical coordinates is written once.
            if (record.chromosome, record.start) != position:
                position = (record.chromosome, record.start)
                seen_at_position = {}
            identity = (record.accession, record.end, record.outer_start, record.inner_start, record.inner_end,
                        record.outer_end, record.ci_pos, record.ci_end, record.placement_method, record.parents)
            if identity in seen_at_position:
                self.counts['duplicate_placements'] += 1
                self._side(record.accession, record.kind.value, 'duplicate_placement', placement_id,
                           f'identical to placement {seen_at_position[identity]}')
                continue
            seen_at_position[identity] = placement_id
            record = self._apply_plan(record, placement_id)
            if record is None:
                continue
            self.counts['records'] += 1
            yield record

    def _apply_plan(self, record, placement_id) -> Optional[VariantRecord]:
        plan = self.plans.get(placement_id)
        if plan is None:
            return record
        if plan.merged_into is not None:
            self._side(record.accession, record.kind.value, 'merged_breakpoint', placement_id,
                       f'second breakpoint, written as the end of the record of placement {plan.merged_into}')
            return None
        record.vcf_id = plan.vcf_id if plan.vcf_id != record.accession else None
        record.info.update(plan.info)
        record.breakend = plan.breakend
        if plan.end is not None:
            record.end = plan.end
        return record

    @staticmethod
    def _single_placement_row(placement_id, group):
        first = group[0]
        for other in group[1:]:
            different = [column for column in PLACEMENT_COLUMNS if other.get(column) != first.get(column)]
            if different:
                raise ExtractionError(f'Placement {placement_id} ({first["accession"]}) has rows that disagree on '
                                      f'{", ".join(different)} (duplicated rows in a table without a primary key)')
        return first

    def _placement_record(self, placement_id, row, group) -> Optional[VariantRecord]:
        accession = row['accession']
        kind = row['region_or_call']
        cls = placement_class(row['placement_method'], row['has_remap_score'])
        if cls != 'submitted':
            raise ExtractionError(f'{accession}: placement {placement_id} has method {row["placement_method"]!r} '
                                  f'and remap score flag {row["has_remap_score"]}: class {cls}, decided case by case')
        self._check_w2(accession, kind, row)
        if row['placement_method'] is None:
            self.counts['null_method_placements'] += 1

        start = row['start_pos']
        if start is None:
            start = row['outer_start_pos'] if row['outer_start_pos'] is not None else row['inner_start_pos']
        end = row['stop_pos']
        if end is None:
            end = row['outer_stop_pos'] if row['outer_stop_pos'] is not None else row['inner_stop_pos']
        if start is None:
            self._side(accession, kind, 'no_start', placement_id, 'W3: submitted placement with no start')
            return None
        if row['chromosome'] is None:
            self._side(accession, kind, 'no_chromosome', placement_id,
                       f'W3: submitted placement starting at {start} with no chromosome or contig name')
            return None
        if end is None:
            allele = self.alleles.for_term(row['so_term'])
            if allele is not None and allele.end_is_pos:
                end = start
            else:
                self._side(accession, kind, 'no_end', placement_id, f'submitted placement starting at {start} '
                                                                    f'with no end')
                return None

        ci_pos, ci_end = self._confidence_intervals(accession, row)
        parents = self._parents(accession, group)
        info = self._gap_info(accession, row, group, parents)
        info.update(self._annotation_info(accession, kind, row, group, parents))
        repeat_unit, repeat_counts, reference_count = self._repeats(accession, row)
        if reference_count is not None:
            if kind == RecordKind.CALL.value:
                self._side(accession, kind, 'reference_allele_call', placement_id,
                           f'reference repeat count {reference_count} of region(s) {", ".join(parents) or "none"}')
                return None
            if not repeat_counts:
                self._side(accession, kind, 'reference_allele_only', placement_id,
                           f'the only repeat count, {reference_count}, is the reference one')
                return None
            info['REFERENCE_REPEAT_COUNT'] = reference_count
        experiment_description = None
        if kind == RecordKind.REGION.value:
            info['REGION_ASSERTION_METHOD'] = row['assertion_method']
        else:
            experiment_description = self._call_experiment_description(accession, group)
            validations = self._validation_results(accession, group)
            if validations:
                info['VALIDATION_RESULT'] = validations
            call_samples = self._links(accession, row, 'sample')
            call_samplesets = self._links(accession, row, 'sampleset')
            self._count_links(call_samples, call_samplesets)
            for column, plural in (('zygosity', 'zygosities'), ('copy_number', 'copy numbers')):
                if row[column] != row[f'{column}_max']:
                    raise ExtractionError(f'{accession}: several {plural} that disagree: '
                                          f'{row[column]!r} and {row[column + "_max"]!r}')
        return VariantRecord(
            accession=accession, kind=kind, so_term=row['so_term'], so_id=self._so_id(row),
            chromosome=row['chromosome'], start=int(start), end=int(end),
            outer_start=_as_int(row['outer_start_pos']), inner_start=_as_int(row['inner_start_pos']),
            inner_end=_as_int(row['inner_stop_pos']), outer_end=_as_int(row['outer_stop_pos']),
            ci_pos=ci_pos, ci_end=ci_end, parents=parents, placement_method=row['placement_method'],
            placement_id=placement_id, info=info, experiment_description=experiment_description,
            submitted_sequence=row['call_sequence'] or None, repeat_unit=repeat_unit,
            allele_repeat_counts=repeat_counts,
            **({} if kind == RecordKind.REGION.value else {
                'call_samples': call_samples, 'call_samplesets': call_samplesets,
                'zygosity': row['zygosity'], 'copy_number': row['copy_number']}),
        )

    # --- Variant annotations (ticket 20) ---

    def _read_annotations(self):
        """The multi-valued and unindexed annotations (phenotype links, external and sequence links, AC/AN), read
        once per study and merged by accession."""
        self.phenotypes = {}
        for row in self.database.stream('study_phenotypes', {'study': self.study}):
            self.phenotypes.setdefault(row['accession'], []).append(
                _database_reference(row['database_name'], row['database_id']))
        self.links = {}
        for row in self.database.stream('study_external_links', {'study': self.study}):
            self._add_link(row, 'EXTERNAL_LINKS')
        for row in self.database.stream('study_sequence_links', {'study': self.study}):
            sequence_type = (row['sequence_type'] or '').strip()
            if sequence_type not in SEQUENCE_LINK_KEYS:
                raise ExtractionError(f'{row["accession"]}: supporting sequence type {sequence_type!r} has no INFO key')
            self._add_link(row, SEQUENCE_LINK_KEYS[sequence_type])
        self.allele_counts = {}
        for row in self.database.stream('study_allele_counts', {'study': self.study}):
            self.allele_counts.setdefault(row['accession'], {}).setdefault(row['key_name'], []).append(
                int(row['value']))
        self.breakpoint_orders = self._informative_breakpoint_orders(
            list(self.database.stream('study_breakpoint_orders', {'study': self.study})))

    def _informative_breakpoint_orders(self, rows):
        """The order of each call within its parent region, written in MUTATION_ORDER (decided 2026-12-05), except
        where it carries no information: in a region with a single call (nstd115), and in a study where every order is
        the trailing number of the call's submitter ID ('variant_call_97' -> 97: estd212, estd216, estd206)."""
        if rows and all(_trailing_number(row['submitter_variant_id']) == int(row['breakpoint_order']) for row in rows):
            self.counts['breakpoint_order_left_out_submitter_id_number'] += len(rows)
            return {}
        orders = {}
        for row in rows:
            if int(row['calls_in_region']) == 1:
                self.counts['breakpoint_order_left_out_single_call_region'] += 1
                continue
            orders.setdefault(row['accession'], {})[row['parent_accession']] = int(row['breakpoint_order'])
        return orders

    def _add_link(self, row, key):
        values = self.links.setdefault(row['accession'], {}).setdefault(key, [])
        values.append(_database_reference(row['database_name'], row['database_id']))
        if row['invalid']:
            # Written all the same (decided 2026-12-04); counted for docs/edge-cases.md.
            self.counts[f'invalid_{key.lower()}'] += 1

    def _annotation_info(self, accession, kind, row, group, parents):
        """INFO values of the variant annotations: submitter ID, description, attributes, and on calls clinical
        significance, origin, phenotypes, links, AC/AN and the breakpoint order within each parent region."""
        info = {}
        if row['submitter_variant_id'] and str(row['submitter_variant_id']).strip():
            info['SUBMITTER_VARIANT_ID'] = str(row['submitter_variant_id']).strip()
        description = _single(accession, 'descriptions', row['variant_description'], row['variant_description_max'])
        if description and description.strip():
            info['DESCRIPTION'] = description.strip()
        length = _single(accession, 'submitted lengths', row['submitted_length'], row['submitted_length_max'])
        if length is not None:
            text = str(length).strip()
            if not INTEGER.fullmatch(text):
                raise ExtractionError(f'{accession}: submitted length (insertion_length) {text!r} is not an integer')
            info['SUBMITTED_VARIANT_LENGTH'] = int(float(text))
        log2 = _single(accession, 'log2 values', row['log2_ratio'], row['log2_ratio_max'])
        if log2 is not None:
            try:
                info['LOG2_RATIO'] = float(str(log2).strip())
            except ValueError:
                raise ExtractionError(f'{accession}: log2_value {log2!r} is not a number') from None
        support = _single(accession, 'support counts', row['support_count'], row['support_count_max'])
        if support is not None:
            text = str(support).strip()
            if not INTEGER.fullmatch(text):
                raise ExtractionError(f'{accession}: support_count {text!r} is not an integer')
            info['SUPPORT_COUNT'] = int(float(text))
        if row['low_quality'] is not None:
            if str(row['low_quality']).strip() != '1':
                raise ExtractionError(f'{accession}: is_low_quality {row["low_quality"]!r} is not 1')
            info['LOW_QUALITY'] = True
        if kind == RecordKind.REGION.value:
            return info
        if row['clinical_significance']:
            # ClinVar style (decided 2026-12-04): 'Likely pathogenic' -> 'Likely_pathogenic'.
            info['CLNSIG'] = ['_'.join(row['clinical_significance'].split())]
        if row['variant_origin']:
            origin = row['variant_origin'].strip()
            info['VARIANT_ORIGIN'] = origin
            if origin.lower() == SOMATIC_ORIGIN:
                info['SOMATIC'] = True
        if accession in self.phenotypes:
            info['PHENOTYPE'] = self.phenotypes[accession]
        if row['phenotype_description'] and row['phenotype_description'].strip():
            info['PHENOTYPE_DESCRIPTION'] = row['phenotype_description'].strip()
        info.update(self.links.get(accession, {}))
        for key, values in self.allele_counts.get(accession, {}).items():
            if len(values) > 1:
                raise ExtractionError(f'{accession}: several {key} values that disagree: {sorted(values)}')
            info[key] = [values[0]] if key == 'AC' else values[0]
        return info

    # --- Gap fields (ticket 18) ---

    def _gap_info(self, accession, row, group, parents):
        """INFO values from the tables the GVF lacks: HGVS, placement rank, cytoband, alt status, mutation order,
        submitted type and allele frequency."""
        info = {}
        # 7.9 M rows of VARIANT_PLACEMENT_HGVS hold the placeholder 'NOT_GIVEN' (all of nstd128's regions).
        if row['hgvs_name'] and row['hgvs_name'].strip() != HGVS_NOT_GIVEN:
            info['HGVS'] = [row['hgvs_name']]
        if row['placement_rank']:
            info['PLACEMENT_RANK'] = row['placement_rank']
        if row['cytoband']:
            info['CYTOBAND'] = row['cytoband']
        if row['alt_status']:
            info['PLACEMENT_ALT_STATUS'] = row['alt_status']
        mutation_order = self._mutation_order(accession, row, group, parents)
        if mutation_order:
            info['MUTATION_ORDER'] = mutation_order
        submitted = row['submitted_type']
        if submitted and normalise_so_term(submitted) != normalise_so_term(row['exchange_type']):
            info['SUBMITTED_VARIANT_TYPE'] = submitted.strip()
            self.counts['submitted_type_differs'] += 1
        frequencies = self.allele_frequencies.get(accession)
        if frequencies:
            if len(frequencies) > 1:
                raise ExtractionError(f'{accession}: several allele frequencies that disagree: {sorted(frequencies)}')
            info['AF'] = [float(frequencies[0])]
        return info

    def _mutation_order(self, accession, row, group, parents):
        """A call's order within each parent region, one value per parent in the order of PARENT_REGION_ACCESSION
        ('.' where none): LINKED_VARIANT_MUTATION_ORDER (estd192) or LINKED_VAR_BREAKPOINT_ORDER (complex
        rearrangements: nstd133, estd236), the same notion in two tables (merged on 2026-12-05). Or the placement's own
        order (VAR_PLAC_MUTATION_ORDER, estd192's region placements). Two different orders for one region, or orders
        both in the regions and on the placement, fail the study."""
        per_parent = {}
        for parent_row in group:
            order = parent_row['parent_mutation_order']
            parent = parent_row['parent_accession']
            if order is None or parent not in parents:
                continue
            if per_parent.setdefault(parent, int(order)) != int(order):
                raise ExtractionError(f'{accession}: two mutation orders in region {parent}')
        for parent, order in self.breakpoint_orders.get(accession, {}).items():
            if parent not in parents:
                continue
            if per_parent.setdefault(parent, order) != order:
                raise ExtractionError(f'{accession}: a mutation order and a breakpoint order that differ in region '
                                      f'{parent}')
        placement_order = row['placement_mutation_order']
        if per_parent and placement_order is not None:
            raise ExtractionError(f'{accession}: a mutation order both in its regions and on its placement')
        if per_parent:
            return [per_parent.get(parent) for parent in parents]
        if placement_order is not None:
            return [int(placement_order)]
        return None

    def _repeats(self, accession, row):
        """(repeat unit, repeat counts, reference count).

        A call's '[AAAC]10' gives ('AAAC', (10,), None); '[ATT]8 (ref)' gives ('ATT', (), 8): the call is the
        reference allele. A region's counts '10,11,8,9' and motif 'ATT', with the reference call '[ATT]8 (ref)',
        give ('ATT', (9, 10, 11), 8): one <CNV:TR> allele per count other than the reference one.
        """
        if row['call_repeat_count']:
            text = row['call_repeat_count'].strip()
            match = CALL_REPEAT_COUNT.fullmatch(text)
            if match:
                count = _repeat_number(match.group(2))
                if match.group(3):
                    return match.group(1).upper(), (), count
                return match.group(1).upper(), (count,), None
            if REPEAT_COUNT.fullmatch(text):
                return None, (_repeat_number(text),), None
            raise ExtractionError(f'{accession}: repeat count {text!r} is neither [unit]count nor a number')
        if row['region_repeat_counts']:
            parts = [part.strip() for part in row['region_repeat_counts'].split(',')]
            if not all(REPEAT_COUNT.fullmatch(part) for part in parts):
                raise ExtractionError(f'{accession}: repeat counts {row["region_repeat_counts"]!r} are not numbers')
            counts = {_repeat_number(part) for part in parts}
            reference = self._region_reference_count(accession, row, counts)
            motif = row['region_repeat_motif']
            return (motif.strip().upper() if motif else None), tuple(sorted(counts - {reference})), reference
        if row['region_repeat_motif']:
            raise ExtractionError(f'{accession}: a repeat motif with no repeat count')
        return None, (), None

    @staticmethod
    def _region_reference_count(accession, row, counts):
        """The count of the region's call marked '(ref)', which must be one of the region's counts."""
        text = row.get('region_reference_repeat_count')
        if not text:
            return None
        if text != row.get('region_reference_repeat_count_max'):
            raise ExtractionError(f'{accession}: two reference repeat counts: {text!r} and '
                                  f'{row.get("region_reference_repeat_count_max")!r}')
        match = CALL_REPEAT_COUNT.fullmatch(text.strip())
        if not match or not match.group(3):
            raise ExtractionError(f'{accession}: reference repeat count {text!r} is not [unit]count (ref)')
        reference = _repeat_number(match.group(2))
        if reference not in counts:
            raise ExtractionError(f'{accession}: reference repeat count {reference} is not one of the region\'s '
                                  f'counts {sorted(counts)}')
        return reference

    def _links(self, accession, row, what):
        """The submitter IDs of the call's samples or samplesets; a link to a missing or unnamed one fails."""
        count = int(row[f'{what}_links'] or 0)
        if count == 0:
            return ()
        names = [row[f'{what}_name']] if count == 1 else self.multi_links.get(accession, {}).get(what, [])
        if len(names) != count:
            raise ExtractionError(f'{accession}: {count} {what} links, but {len(names)} listed')
        if any(not name for name in names):
            raise ExtractionError(f'{accession}: linked to a {what} that is missing or has no submitter ID')
        return tuple(sorted(set(names)))

    def _count_links(self, call_samples, call_samplesets):
        if len(call_samples) > 1:
            self.counts['calls_with_several_samples'] += 1
        if call_samples and call_samplesets:
            self.counts['calls_with_sample_and_sampleset'] += 1
        elif call_samplesets:
            self.counts['calls_with_sampleset_only'] += 1
        elif not call_samples:
            self.counts['calls_with_neither_sample_nor_sampleset'] += 1

    def _call_experiment_description(self, accession, group):
        """The merged description of the call's experiment: one discovery or genotyping experiment per call."""
        experiment_ids = {row['call_experiment_id'] for row in group}
        if experiment_ids == {None}:
            raise ExtractionError(f'{accession}: call with no experiment (VARIANT_CALL_EXPERIMENT)')
        if len(experiment_ids) > 1:
            raise ExtractionError(f'{accession}: call linked to several experiments: '
                                  f'{", ".join(str(item) for item in sorted(experiment_ids - {None}))}')
        experiment_id = experiment_ids.pop()
        experiment = self.descriptions.experiments.get(experiment_id)
        if experiment is None:
            raise ExtractionError(f'{accession}: experiment {experiment_id} is not an experiment of study {self.study}')
        if experiment.experiment_type not in CALLING_TYPES:
            raise ExtractionError(f'{accession}: linked to {experiment.experiment_type} experiment {experiment_id}, '
                                  f'not a discovery or genotyping experiment')
        description = self.descriptions.description_of[experiment_id]
        self.counts[f'calls_with_description_{description}'] += 1
        return description

    def _validation_results(self, accession, group):
        """VALIDATION_RESULT values, one per distinct validation (experiment and result), in a fixed order.

        Rows repeat per parent and per duplicated CI row, so identical (experiment, result) pairs count once.
        """
        pairs = {(row['validation_experiment_id'], row['validation_result']) for row in group
                 if row['validation_experiment_id'] is not None or row['validation_result'] is not None}
        values = []
        for experiment_id, result in pairs:
            description = self.descriptions.description_of.get(experiment_id)
            if description is None:
                raise ExtractionError(f'{accession}: validated by experiment {experiment_id}, which is not an '
                                      f'experiment of study {self.study}')
            if not result:
                raise ExtractionError(f'{accession}: validation by experiment {experiment_id} with no result')
            values.append((description_sort_key(description), result, description))
        if values:
            self.counts['calls_validated'] += 1
            self.counts['validation_results'] += len(values)
        return [f'{description}:{result}' for _, result, description in sorted(values)]

    def _check_w2(self, accession, kind, row):
        if not row['assembly_known']:
            raise ExtractionError(f'{accession}: assembly {self.assembly} is not in GENOME_ASSEMBLY (W2)')
        if not row['in_type_table']:
            raise ExtractionError(f'{accession}: not in VARIANT_{kind.upper()} (W2)')
        if not row['so_term'] or not self._so_id(row):
            raise ExtractionError(f'{accession}: type {row["exchange_type"]!r} has no SO term (W2)')
        if kind == RecordKind.REGION.value and not row['assertion_method']:
            raise ExtractionError(f'{accession}: region with no assertion method (W2)')

    def _so_id(self, row):
        """The type's SO ID: the database's, or the allele table's when the database has none or '-' (point 6)."""
        if is_so_id(row['so_id']):
            return row['so_id']
        allele = self.alleles.for_term(row['so_term']) if row['so_term'] else None
        return allele.so_id if allele is not None else None

    def _confidence_intervals(self, accession, row):
        """CIPOS*/CIEND* first; then CI_START/CI_STOP; else None (the writer derives them from inner/outer)."""
        try:
            ci_pos = _interval_from_unsigned(row['ciposleft'], row['ciposright'])
            ci_end = _interval_from_unsigned(row['ciendleft'], row['ciendright'])
            if self.study in self.signed_ci_studies:
                from_start = _interval_from_signed(row['ci_start_minus'], row['ci_start_plus'])
                from_stop = _interval_from_signed(row['ci_stop_minus'], row['ci_stop_plus'])
            else:
                from_start = _interval_from_unsigned(row['ci_start_minus'], row['ci_start_plus'])
                from_stop = _interval_from_unsigned(row['ci_stop_minus'], row['ci_stop_plus'])
        except ExtractionError as error:
            raise ExtractionError(f'{accession}: {error}') from error
        if (ci_pos or ci_end) and (from_start or from_stop):
            # Never seen (ticket 8): the two sets come from different studies.
            raise ExtractionError(f'{accession}: has both CIPOS/CIEND and CI_START/CI_STOP rows')
        if from_start or from_stop:
            self.counts['ci_from_ci_start_stop'] += 1
            return from_start, from_stop
        if ci_pos or ci_end:
            self.counts['ci_from_cipos_ciend'] += 1
        return ci_pos, ci_end

    def _parents(self, accession, group):
        parents = set()
        for row in group:
            parent = row['parent_accession']
            if parent is None:
                continue
            if row['parent_withdrawn']:
                self.counts['withdrawn_parents_left_out'] += 1
                continue
            if not row['parent_in_study']:
                raise ExtractionError(f'{accession}: linked to region {parent}, which is not in study {self.study}')
            parents.add(parent)
        if not parents and group[0]['region_or_call'] == RecordKind.CALL.value:
            self.counts['calls_without_region'] += 1
        return tuple(sorted(parents))

    # --- Translocation regions with no placement of their own ---

    def _translocation_records(self, rows) -> Iterator[VariantRecord]:
        records = []
        for accession, group in itertools.groupby(rows, key=lambda row: row['accession']):
            group = sorted(group, key=lambda row: (row['chromosome'] or '', row['start_pos'] or 0,
                                                   row['call_accession'], row['call_placement_id']))
            first = group[0]
            if not first['so_term'] or not self._so_id(first):
                raise ExtractionError(f'{accession}: type {first["exchange_type"]!r} has no SO term (W2)')
            if not first['assertion_method']:
                raise ExtractionError(f'{accession}: region with no assertion method (W2)')
            placed = [row for row in group if row['chromosome'] is not None and row['start_pos'] is not None]
            if not placed:
                continue
            anchor = placed[0]
            calls = sorted({row['call_accession'] for row in group})
            self.counts['translocation_regions'] += 1
            self._side(accession, RecordKind.REGION.value, 'positioned_from_calls', None,
                       f'no placement of its own; positioned from {", ".join(calls)}')
            records.append(VariantRecord(
                accession=accession, kind=RecordKind.REGION, so_term=first['so_term'], so_id=self._so_id(first),
                chromosome=anchor['chromosome'], start=int(anchor['start_pos']),
                end=int(anchor['stop_pos'] if anchor['stop_pos'] is not None else anchor['start_pos']),
                placement_method=anchor['placement_method'],
                info={'REGION_ASSERTION_METHOD': first['assertion_method'], **self._region_text(accession, first)},
            ))
        records.sort(key=lambda record: (record.chromosome, record.start, record.accession))
        return iter(records)

    def _region_text(self, accession, row):
        """Submitter ID and description of a translocation region with no placement of its own (ticket 20)."""
        info = {}
        if row.get('submitter_variant_id') and str(row['submitter_variant_id']).strip():
            info['SUBMITTER_VARIANT_ID'] = str(row['submitter_variant_id']).strip()
        description = _single(accession, 'descriptions', row.get('variant_description'),
                              row.get('variant_description_max'))
        if description and description.strip():
            info['DESCRIPTION'] = description.strip()
        return info

    def _side(self, accession, kind, reason, placement_id, detail):
        self.counts[f'side_list_{reason}'] += 1
        self.side_list.append(SideListEntry(self.study, accession, kind, reason, self.assembly, placement_id, detail))


def _trailing_number(text):
    """The number a submitter ID ends with ('variant_call_97' -> 97), or None."""
    match = re.search(r'(\d+)$', str(text or '').strip())
    return int(match.group(1)) if match else None


def _single(accession, plural, minimum, maximum):
    """The value of a field read as MIN and MAX: two different values fail the study."""
    if minimum != maximum:
        raise ExtractionError(f'{accession}: several {plural} that disagree: {minimum!r} and {maximum!r}')
    return minimum


def _database_reference(database_name, database_id):
    """'<database>:<identifier>'; an identifier that already starts with its database's prefix is not prefixed
    twice ('HP:0001250')."""
    name, identifier = (database_name or '').strip(), str(database_id or '').strip()
    if identifier.lower().startswith(name.lower() + ':'):
        return identifier
    return f'{name}:{identifier}'


def study_side_list(database, study) -> List[SideListEntry]:
    """The variants of a study that are in no VCF: withdrawn, remapped only, no position, no placement."""
    entries = []
    for row in database.stream('study_side_list', {'study': study}):
        detail = ''
        if row['reason'] == 'withdrawn':
            detail = f'{row["withdrawal_reason"]} (withdrawn by {row["withdrawn_by_study"]})'
        elif row['reason'] in ('remapped_only', 'no_position_only'):
            detail = (f'{row["n_placements"]} placement(s): {row["n_remapped"]} remapped, '
                      f'{row["n_no_position"]} with no position')
        entries.append(SideListEntry(study, row['accession'], row['region_or_call'], row['reason'], detail=detail))
    return entries
