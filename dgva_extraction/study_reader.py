"""Database reader: streams the variant records of one study on one assembly, from its submitted placements (the
submitted VCFs) or from DGVa's remapped ones (the remappings files, decision D3).

The rules are in docs/vcf-representation.md and reference/dgva-oracle-schema.md; what isn't converted is in
docs/edge-cases.md. In short:
- only the placements of the class read become records: a submitted method with a remap score, or an unknown method,
  fails the study (plan step 1.4);
- a type with no SO term, a region with no assertion method or an unknown assembly fails the study (W2);
- a placement with no start, no chromosome or no end is not written and goes on the side list (W3);
- a call with no region is written with no PARENT_REGION_ACCESSION (W1);
- each call carries its experiment description (its calls analysis and VCF), its validations, its samples and
  samplesets, zygosity and copy number;
- a variant with several placements is planned first (placement_plans);
- the ways particular studies store their data are handled in study_edge_cases.
"""
import heapq
import itertools
from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, Iterable, Iterator, List, Optional, Tuple

from dgva_extraction.study_edge_cases import (SIGNED_CI_STUDIES, has_signed_confidence_intervals, placement_identity,
                                        reference_repeat_exclusion, repeats)
from dgva_extraction.experiment_descriptions import CALLING_TYPES, description_sort_key
from dgva_extraction.extraction_errors import ExtractionError
from dgva_extraction.info_fields import info_from_row, only, single
from dgva_extraction.vcf_definitions import SymbolicAlleles
from dgva_extraction.study_lookups import StudyLookups
from dgva_extraction.placement_plans import PlacementPlan, plan_multi_placements
from dgva_extraction.variant_record import ConfidenceInterval, RecordKind, VariantRecord, is_so_id, normalise_so_term

NO_POSITION_METHODS = frozenset({'Remap failed', 'Submitted without placement on assembly',
                                 'Submitted on non-INSDC assembly'})
# Columns that must be the same on every row of one placement (rows repeat per parent and per duplicated CI row).
PLACEMENT_COLUMNS = (
    'accession', 'region_or_call', 'so_term', 'so_id', 'exchange_type', 'in_type_table', 'assertion_method',
    'assembly_known', 'placement_method', 'has_remap_score', 'chromosome', 'start_pos', 'stop_pos',
    'outer_start_pos', 'inner_start_pos', 'inner_stop_pos', 'outer_stop_pos', 'ci_start_minus', 'ci_start_plus',
    'ci_stop_minus', 'ci_stop_plus', 'ciposleft', 'ciposright', 'ciendleft', 'ciendright', 'sample_links',
    'sample_name', 'sampleset_links', 'sampleset_name', 'zygosity', 'zygosity_max', 'copy_number', 'copy_number_max',
    'submitted_type', 'hgvs_name', 'placement_rank', 'cytoband', 'alt_status', 'placement_mutation_order',
    'call_sequence', 'call_repeat_count', 'region_repeat_counts', 'region_repeat_motif',
    'region_reference_repeat_count', 'region_reference_repeat_count_max', 'remap_score', 'remap_alignment_pass',
    'remapped_to_different_chromosome', 'remap_best_within_cluster',
    'submitter_variant_id', 'variant_description', 'variant_description_max', 'clinical_significance',
    'variant_origin', 'phenotype_description', 'submitted_length', 'submitted_length_max', 'log2_ratio',
    'log2_ratio_max', 'support_count', 'support_count_max', 'low_quality',
)
SOMATIC_ORIGIN = 'somatic'
SUBMITTED = 'submitted'
REMAPPED = 'remapped'
PLACEMENT_CLASSES = (SUBMITTED, REMAPPED)
# In the name of every remappings file (<study>_<assembly>.remapped.*): what `metadata` and `dgva-json` leave out.
REMAPPED_FILE_PART = '.remapped.'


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
    """Submitted, remapped, no position, conflict (a submitted method with a remap score) or other (plan step 1.4)."""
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


def _first_given(*values):
    return next((value for value in values if value is not None), None)


@dataclass
class StudyReader:
    """Reads one study on one assembly. Iterate records(); then read side_list and counts.

    placement_class is submitted (the submitted VCFs) or remapped (the remappings files). placements_left_out maps
    placement IDs that are read but not written to their side-list reason and detail (a remapped placement stored a
    second time under the assembly's RefSeq accession). lookups, when given, are the study's lookups already read for
    another assembly.
    """
    database: object
    study: str
    assembly: str
    placement_class: str = SUBMITTED
    placements_left_out: Dict[int, Tuple[str, str]] = field(default_factory=dict)
    alleles: SymbolicAlleles = field(default_factory=SymbolicAlleles.load)
    signed_ci_studies: frozenset = SIGNED_CI_STUDIES
    side_list: List[SideListEntry] = field(default_factory=list)
    counts: Counter = field(default_factory=Counter)
    plans: Dict[int, PlacementPlan] = field(default_factory=dict)
    lookups: Optional[StudyLookups] = None

    def __post_init__(self):
        if self.placement_class not in PLACEMENT_CLASSES:
            raise ValueError(f'Unknown placement class {self.placement_class!r}')

    @property
    def binds(self):
        return {'study': self.study, 'assembly': self.assembly, 'placement_class': self.placement_class}

    @property
    def descriptions(self):
        return self.lookups.descriptions if self.lookups else None

    @property
    def study_samples(self):
        return self.lookups.study_samples if self.lookups else None

    @property
    def samplesets(self):
        return self.lookups.samplesets if self.lookups else {}

    @property
    def taxonomy_id(self):
        return self.lookups.taxonomy_id if self.lookups else None

    def records(self) -> Iterator[VariantRecord]:
        """Records in database order (chromosome name, start, accession), translocation regions merged in.

        The per-study lookups (experiment descriptions, samples...) are read first, unless given: they are set when
        this returns.
        """
        if self.lookups is None:
            self.lookups = StudyLookups.read(self.database, self.study, self.assembly, self.counts)
        multi_placements = (row for row in self.database.stream('multi_placement_variants', self.binds)
                            if row['placement_id'] not in self.placements_left_out)
        self.plans = plan_multi_placements(multi_placements, self.alleles, self.counts)
        placements = self._placement_records(self.database.stream('study_records', self.binds))
        translocations = self._translocation_records(self.database.stream('translocation_regions', self.binds))
        return heapq.merge(placements, translocations, key=lambda record: (record.chromosome, record.start,
                                                                          record.accession))

    # --- Placements ---

    def _placement_records(self, rows) -> Iterator[VariantRecord]:
        """One record per placement (rows repeat per parent and per duplicated CI row), less the identical copies of a
        placement and the second breakpoints that a plan merges into the first."""
        seen_at_position = {}
        position = None
        for placement_id, group in itertools.groupby(rows, key=lambda row: row['placement_id']):
            group = list(group)
            self.counts['rows'] += len(group)
            self.counts['placements'] += 1
            row = self._single_placement_row(placement_id, group)
            if placement_id in self.placements_left_out:
                reason, detail = self.placements_left_out[placement_id]
                self._side(row['accession'], row['region_or_call'], reason, placement_id, detail)
                continue
            record = self._placement_record(placement_id, row, group)
            if record is None:
                continue
            if (record.chromosome, record.start) != position:
                position = (record.chromosome, record.start)
                seen_at_position = {}
            identity = placement_identity(record)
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
        """The record of one placement, or None when it goes on the side list."""
        accession, kind = row['accession'], row['region_or_call']
        is_call = kind == RecordKind.CALL.value
        self._check_placement(placement_id, row)
        coordinates = self._coordinates(placement_id, row)
        if coordinates is None:
            return None
        start, end = coordinates
        ci_pos, ci_end = self._confidence_intervals(accession, row)
        parents = self._parents(accession, group)
        info = self._info(accession, row, group, parents, is_call)
        found = repeats(accession, row)
        exclusion = reference_repeat_exclusion(is_call, found, parents)
        if exclusion:
            self._side(accession, kind, exclusion[0], placement_id, exclusion[1])
            return None
        if found.reference is not None:
            info['REFERENCE_REPEAT_COUNT'] = found.reference
        call_fields = self._call_fields(accession, row, group, info) if is_call else {}
        if not is_call:
            info['REGION_ASSERTION_METHOD'] = row['assertion_method']
        return VariantRecord(
            accession=accession, kind=kind, so_term=row['so_term'], so_id=self._so_id(row),
            chromosome=row['chromosome'], start=int(start), end=int(end),
            outer_start=_as_int(row['outer_start_pos']), inner_start=_as_int(row['inner_start_pos']),
            inner_end=_as_int(row['inner_stop_pos']), outer_end=_as_int(row['outer_stop_pos']),
            ci_pos=ci_pos, ci_end=ci_end, parents=parents, placement_method=row['placement_method'],
            placement_id=placement_id, info=info, submitted_sequence=row['call_sequence'] or None,
            repeat_unit=found.unit, allele_repeat_counts=found.counts, **call_fields)

    def _check_placement(self, placement_id, row):
        """A placement of the class read (plan step 1.4) whose type, region and assembly are known (W2)."""
        accession = row['accession']
        cls = placement_class(row['placement_method'], row['has_remap_score'])
        if cls != self.placement_class:
            raise ExtractionError(f'{accession}: placement {placement_id} has method {row["placement_method"]!r} '
                                  f'and remap score flag {row["has_remap_score"]}: class {cls}, decided case by case')
        if not row['assembly_known']:
            raise ExtractionError(f'{accession}: assembly {self.assembly} is not in GENOME_ASSEMBLY (W2)')
        if not row['in_type_table']:
            raise ExtractionError(f'{accession}: not in VARIANT_{row["region_or_call"].upper()} (W2)')
        self._check_type_and_assertion(accession, row, row['region_or_call'] == RecordKind.REGION.value)
        if row['placement_method'] is None:
            self.counts['null_method_placements'] += 1

    def _check_type_and_assertion(self, accession, row, is_region):
        if not row['so_term'] or not self._so_id(row):
            raise ExtractionError(f'{accession}: type {row["exchange_type"]!r} has no SO term (W2)')
        if is_region and not row['assertion_method']:
            raise ExtractionError(f'{accession}: region with no assertion method (W2)')

    def _coordinates(self, placement_id, row):
        """(start, end): the placement's own, else the outer, else the inner ones. None, with a side-list entry, when
        the start, the chromosome or the end is missing (W3); a type whose END is POS (insertion) needs no end."""
        accession, kind = row['accession'], row['region_or_call']
        start = _first_given(row['start_pos'], row['outer_start_pos'], row['inner_start_pos'])
        end = _first_given(row['stop_pos'], row['outer_stop_pos'], row['inner_stop_pos'])
        if start is None:
            self._side(accession, kind, 'no_start', placement_id,
                       f'W3: {self.placement_class} placement with no start')
            return None
        if row['chromosome'] is None:
            self._side(accession, kind, 'no_chromosome', placement_id,
                       f'W3: {self.placement_class} placement starting at {start} with no chromosome or contig '
                       f'name')
            return None
        if end is None:
            allele = self.alleles.for_term(row['so_term'])
            if allele is None or not allele.end_is_pos:
                self._side(accession, kind, 'no_end', placement_id,
                           f'{self.placement_class} placement starting at {start} with no end')
                return None
            end = start
        return start, end

    def _confidence_intervals(self, accession, row):
        """CIPOS*/CIEND* first; then CI_START/CI_STOP; else None (the writer derives them from inner/outer)."""
        try:
            ci_pos = _interval_from_unsigned(row['ciposleft'], row['ciposright'])
            ci_end = _interval_from_unsigned(row['ciendleft'], row['ciendright'])
            from_ci = (_interval_from_signed if has_signed_confidence_intervals(self.study, self.signed_ci_studies)
                       else _interval_from_unsigned)
            from_start = from_ci(row['ci_start_minus'], row['ci_start_plus'])
            from_stop = from_ci(row['ci_stop_minus'], row['ci_stop_plus'])
        except ExtractionError as error:
            raise ExtractionError(f'{accession}: {error}') from error
        if (ci_pos or ci_end) and (from_start or from_stop):
            # Never seen: the two sets come from different studies.
            raise ExtractionError(f'{accession}: has both CIPOS/CIEND and CI_START/CI_STOP rows')
        if from_start or from_stop:
            self.counts['ci_from_ci_start_stop'] += 1
            return from_start, from_stop
        if ci_pos or ci_end:
            self.counts['ci_from_cipos_ciend'] += 1
        return ci_pos, ci_end

    def _parents(self, accession, group):
        """The regions the placement belongs to, in the study and not withdrawn."""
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

    # --- INFO values ---

    def _info(self, accession, row, group, parents, is_call):
        """The field table (info_fields.FIELDS), then the values with a rule of their own and the per-study lookups."""
        info = info_from_row(accession, row, is_call)
        mutation_order = self._mutation_order(accession, row, group, parents)
        if mutation_order:
            info['MUTATION_ORDER'] = mutation_order
        submitted = row['submitted_type']
        if submitted and normalise_so_term(submitted) != normalise_so_term(row['exchange_type']):
            info['SUBMITTED_VARIANT_TYPE'] = submitted.strip()
            self.counts['submitted_type_differs'] += 1
        frequencies = self.lookups.allele_frequencies.get(accession)
        if frequencies:
            info['AF'] = [float(only(accession, 'allele frequencies', frequencies))]
        if not is_call:
            return info
        if info.get('VARIANT_ORIGIN', '').lower() == SOMATIC_ORIGIN:
            info['SOMATIC'] = True
        if accession in self.lookups.phenotypes:
            info['PHENOTYPE'] = self.lookups.phenotypes[accession]
        info.update(self.lookups.links.get(accession, {}))
        for key, values in self.lookups.allele_counts.get(accession, {}).items():
            value = only(accession, f'{key} values', values)
            info[key] = [value] if key == 'AC' else value
        return info

    def _mutation_order(self, accession, row, group, parents):
        """A call's order within each parent region, one value per parent in the order of PARENT_REGION_ACCESSION
        ('.' where none): LINKED_VARIANT_MUTATION_ORDER or LINKED_VAR_BREAKPOINT_ORDER (the same notion in two
        tables). Or the placement's own order (VAR_PLAC_MUTATION_ORDER). Two different orders for one region, or
        orders both in the regions and on the placement, fail the study."""
        per_parent = {}
        for parent_row in group:
            order = parent_row['parent_mutation_order']
            parent = parent_row['parent_accession']
            if order is None or parent not in parents:
                continue
            if per_parent.setdefault(parent, int(order)) != int(order):
                raise ExtractionError(f'{accession}: two mutation orders in region {parent}')
        for parent, order in self.lookups.breakpoint_orders.get(accession, {}).items():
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

    # --- Calls: experiment, validations, samples ---

    def _call_fields(self, accession, row, group, info):
        """The VariantRecord fields of a call; its validations go to `info`."""
        experiment_description = self._call_experiment_description(accession, group)
        info['EXPERIMENT_DESCRIPTION'] = experiment_description
        validations = self._validation_results(accession, group)
        if validations:
            info['VALIDATION_RESULT'] = validations
        call_samples = self._links(accession, row, 'sample')
        call_samplesets = self._links(accession, row, 'sampleset')
        self._count_links(call_samples, call_samplesets)
        return {'experiment_description': experiment_description,
                'call_samples': call_samples, 'call_samplesets': call_samplesets,
                'zygosity': single(accession, 'zygosities', row['zygosity'], row['zygosity_max']),
                'copy_number': single(accession, 'copy numbers', row['copy_number'], row['copy_number_max'])}

    def _links(self, accession, row, what):
        """The submitter IDs of the call's samples or samplesets; a link to a missing or unnamed one fails."""
        count = int(row[f'{what}_links'] or 0)
        if count == 0:
            return ()
        names = [row[f'{what}_name']] if count == 1 else self.lookups.multi_links.get(accession, {}).get(what, [])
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

    # --- Plans, types and the side list ---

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

    def _so_id(self, row):
        """The type's SO ID: the database's, or the allele table's when the database has none or '-'."""
        if is_so_id(row['so_id']):
            return row['so_id']
        allele = self.alleles.for_term(row['so_term']) if row['so_term'] else None
        return allele.so_id if allele is not None else None

    def _side(self, accession, kind, reason, placement_id, detail):
        self.counts[f'side_list_{reason}'] += 1
        self.side_list.append(SideListEntry(self.study, accession, kind, reason, self.assembly, placement_id, detail))

    # --- Translocation regions with no placement of their own (nstd83; edge-cases.md, section 3) ---

    def _translocation_records(self, rows) -> Iterator[VariantRecord]:
        """A translocation region with no placement of its own is positioned at its first placed supporting call."""
        records = []
        for accession, group in itertools.groupby(rows, key=lambda row: row['accession']):
            group = sorted(group, key=lambda row: (row['chromosome'] or '', row['start_pos'] or 0,
                                                   row['call_accession'], row['call_placement_id']))
            first = group[0]
            self._check_type_and_assertion(accession, first, is_region=True)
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
                end=int(_first_given(anchor['stop_pos'], anchor['start_pos'])),
                placement_method=anchor['placement_method'],
                info={'REGION_ASSERTION_METHOD': first['assertion_method'],
                      **info_from_row(accession, first, is_call=False)},
            ))
        records.sort(key=lambda record: (record.chromosome, record.start, record.accession))
        return iter(records)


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
