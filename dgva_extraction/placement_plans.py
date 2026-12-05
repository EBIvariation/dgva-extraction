"""How a variant with several distinct submitted placements on one assembly is written (docs/vcf-representation.md,
"Variants with several placements").

The best placement keeps the accession as ID, each other record gets <accession>_2, _3..., and every record carries
EVENT=<accession>. One planner per case, tried in order (PLANNERS):
- a translocation given as its two breakpoints: a breakend pair (or linked records when the strands are unknown);
- a complex rearrangement: one single breakend per breakpoint (or linked records);
- an inversion or CNV given as its two breakpoints on one chromosome: one record from the first to the second;
- anything else: linked records.
"""
import itertools
from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, List, Optional

from dgva_extraction.vcf_definitions import SymbolicAlleles
from dgva_extraction.variant_record import Breakend, BreakendSide, normalise_so_term

TRANSLOCATION_TERMS = frozenset({'interchromosomal_translocation', 'intrachromosomal_translocation', 'translocation'})
COMPLEX_TERMS = frozenset({'complex_chromosomal_rearrangement'})
KNOWN_STRANDS = frozenset({'+', '-'})
BREAKPOINT_ORDERS = frozenset({'From', 'To'})


@dataclass(frozen=True)
class PlacementPlan:
    """How one placement of a variant with several placements is written."""
    vcf_id: str
    mode: str
    info: Dict[str, object] = field(default_factory=dict)
    breakend: Optional[Breakend] = None
    end: Optional[int] = None
    merged_into: Optional[int] = None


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

    Placements with identical coordinates (estd208) share one plan; the reader writes the first and side-lists the
    others.
    """
    counts = counts if counts is not None else Counter()
    plans: Dict[int, PlacementPlan] = {}
    for accession, group in itertools.groupby(rows, key=lambda row: row['accession']):
        distinct, alias = _distinct_placements(sorted(group, key=lambda row: row['placement_id']))
        if len(distinct) < 2:
            continue
        variant = _Variant(accession, distinct, alleles)
        variant_plans = next(planner(variant, counts) for applies, planner in PLANNERS if applies(variant))
        plans.update(variant_plans)
        for placement_id, representative in alias.items():
            plans[placement_id] = variant_plans[representative]
    return plans


def _distinct_placements(group):
    """The placements with distinct coordinates (with 'start' and 'stop' as integers), and placement ID -> the ID of
    the identical placement that stands for it."""
    distinct, alias, by_coordinates = [], {}, {}
    for row in group:
        stop = row['stop_pos'] if row['stop_pos'] is not None else row['start_pos']
        coordinates = (row['chromosome'], int(row['start_pos']), int(stop))
        if coordinates in by_coordinates:
            alias[row['placement_id']] = by_coordinates[coordinates]
            continue
        by_coordinates[coordinates] = row['placement_id']
        distinct.append(dict(row, start=coordinates[1], stop=coordinates[2]))
    return distinct, alias


class _Variant:
    """One variant's distinct placements, with the IDs of their records."""

    def __init__(self, accession, placements: List[dict], alleles: SymbolicAlleles):
        self.accession = accession
        self.placements = placements
        self.so_term = normalise_so_term(placements[0]['so_term'])
        best = [row for row in placements if row['placement_rank'] == 'BestAvailable']
        primary = best[0] if len(best) == 1 else placements[0]
        self.ids = {primary['placement_id']: accession}
        for number, row in enumerate((row for row in placements if row is not primary), start=2):
            self.ids[row['placement_id']] = f'{accession}_{number}'
        self.single_base = all(row['start'] == row['stop'] for row in placements)
        self.allele = alleles.for_term(self.so_term)

    def info(self, row, event_type=None, **extra):
        values = {'EVENT': [self.accession]}
        if event_type:
            values['EVENTTYPE'] = [event_type]
        if row['placement_rank']:
            values['PLACEMENT_RANK'] = row['placement_rank']
        values.update(extra)
        return values

    def linked(self, event_type=None):
        return {row['placement_id']: PlacementPlan(self.ids[row['placement_id']], 'linked', self.info(row, event_type))
                for row in self.placements}


def _is_translocation_pair(variant):
    return variant.so_term in TRANSLOCATION_TERMS and len(variant.placements) == 2 and variant.single_base


def _plan_translocation(variant, counts):
    """A breakend pair. The join orientation comes from the two strands, the From placement first (it matches every
    breakend record of dbVar's VCFs for nstd106, nstd133 and nstd107). With no breakpoint order, the lower position
    is From, as dbVar assumes."""
    placements = variant.placements
    if not all(row['strand'] in KNOWN_STRANDS for row in placements):
        counts['translocations_with_unknown_orientation'] += 1
        return variant.linked('TRA')
    orders = {row['breakpoint_order']: row for row in placements}
    if set(orders) == BREAKPOINT_ORDERS:
        from_row, to_row = orders['From'], orders['To']
    else:
        counts['breakend_pairs_from_lower_position'] += 1
        from_row, to_row = sorted(placements, key=lambda row: (chromosome_sort_key(row['chromosome']), row['start']))
    from_side, to_side = _from_side(from_row['strand']), _to_side(to_row['strand'])
    counts['breakend_pairs'] += 1
    plans = {}
    for row, side, mate, mate_side in ((from_row, from_side, to_row, to_side), (to_row, to_side, from_row, from_side)):
        plans[row['placement_id']] = PlacementPlan(
            variant.ids[row['placement_id']], 'breakend_pair',
            variant.info(row, 'TRA', MATEID=[variant.ids[mate['placement_id']]]),
            breakend=Breakend(side, mate['chromosome'], mate['start'], mate_side))
    return plans


def _is_complex(variant):
    return variant.so_term in COMPLEX_TERMS and variant.single_base


def _plan_complex(variant, counts):
    """One single breakend per breakpoint, because which breakpoints are joined is not given."""
    if not all(row['strand'] in KNOWN_STRANDS and row['breakpoint_order'] in BREAKPOINT_ORDERS
               for row in variant.placements):
        counts['complex_rearrangements_linked'] += 1
        return variant.linked('COMPLEX')
    counts['complex_rearrangements_as_single_breakends'] += 1
    return {row['placement_id']: PlacementPlan(
        variant.ids[row['placement_id']], 'single_breakend', variant.info(row, 'COMPLEX'),
        breakend=Breakend(_from_side(row['strand']) if row['breakpoint_order'] == 'From' else _to_side(row['strand'])))
        for row in variant.placements}


def _is_breakpoint_span(variant):
    placements = variant.placements
    return (len(placements) == 2 and variant.single_base and placements[0]['chromosome'] == placements[1]['chromosome']
            and variant.so_term not in COMPLEX_TERMS
            and not (variant.allele is not None and variant.allele.end_is_pos))


def _plan_span(variant, counts):
    """One record from the first breakpoint to the second; the second placement is side-listed."""
    first, second = sorted(variant.placements, key=lambda row: row['start'])
    counts['breakpoints_merged_into_one_record'] += 1
    return {first['placement_id']: PlacementPlan(variant.accession, 'span', end=second['start']),
            second['placement_id']: PlacementPlan(variant.accession, 'span', merged_into=first['placement_id'])}


def _plan_linked(variant, counts):
    counts['variants_linked_by_event'] += 1
    return variant.linked()


PLANNERS = (
    (_is_translocation_pair, _plan_translocation),
    (_is_complex, _plan_complex),
    (_is_breakpoint_span, _plan_span),
    (lambda variant: True, _plan_linked),
)
