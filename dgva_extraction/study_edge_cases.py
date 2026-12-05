"""Rules for the ways particular studies store their data, each in one function that names the studies it was found
in and the section of docs/edge-cases.md that describes it. The reader's main path calls them and names no study."""
import re
from collections import Counter
from typing import NamedTuple, Optional, Tuple

from dgva_extraction.extraction_errors import ExtractionError
from dgva_extraction.info_fields import single

# --- Confidence intervals (edge-cases.md, section 2) ---

# Studies whose VARIANT_PLACEMENT_CI_START/_CI_STOP hold VCF-style signed values (CI_MINUS <= 0). Every other study
# holds unsigned distances (estd204).
SIGNED_CI_STUDIES = frozenset({'estd219'})


def has_signed_confidence_intervals(study, signed_studies=SIGNED_CI_STUDIES):
    return study in signed_studies


# --- Identical placements (estd208; edge-cases.md, section 3) ---

def placement_identity(record):
    """What makes two placements of one accession identical: the same accession placed several times with identical
    coordinates is written once, and the copies go on the side list."""
    return (record.accession, record.end, record.outer_start, record.inner_start, record.inner_end,
            record.outer_end, record.ci_pos, record.ci_end, record.placement_method, record.parents)


# --- Tandem repeat counts (nstd128; edge-cases.md, sections 3 and 4a) ---

# nstd128's call repeat counts carry their unit: '[AAAC]10', '[AAAAAC]0.5'. One call per region is the reference
# count, marked '[ATT]8 (ref)': as in the submitter's lobSTR VCFs, it is not an ALT allele.
CALL_REPEAT_COUNT = re.compile(r'\[([A-Za-z]+)\](\d+(?:\.\d+)?)( \(ref\))?')
REPEAT_COUNT = re.compile(r'\d+(?:\.\d+)?')


class Repeats(NamedTuple):
    unit: Optional[str] = None
    counts: Tuple = ()
    reference: Optional[float] = None


def _repeat_number(text):
    """'10' gives 10 and '0.5' gives 0.5 (RUC is a Float: nstd128 has partial units)."""
    value = float(text)
    return int(value) if value.is_integer() else value


def repeats(accession, row) -> Repeats:
    """A call's '[AAAC]10' gives ('AAAC', (10,), None); '[ATT]8 (ref)' gives ('ATT', (), 8): the call is the
    reference allele. A region's counts '10,11,8,9' and motif 'ATT', with the reference call '[ATT]8 (ref)', give
    ('ATT', (9, 10, 11), 8): one <CNV:TR> allele per count other than the reference one."""
    if row['call_repeat_count']:
        text = row['call_repeat_count'].strip()
        match = CALL_REPEAT_COUNT.fullmatch(text)
        if match:
            count = _repeat_number(match.group(2))
            if match.group(3):
                return Repeats(match.group(1).upper(), (), count)
            return Repeats(match.group(1).upper(), (count,))
        if REPEAT_COUNT.fullmatch(text):
            return Repeats(None, (_repeat_number(text),))
        raise ExtractionError(f'{accession}: repeat count {text!r} is neither [unit]count nor a number')
    if row['region_repeat_counts']:
        parts = [part.strip() for part in row['region_repeat_counts'].split(',')]
        if not all(REPEAT_COUNT.fullmatch(part) for part in parts):
            raise ExtractionError(f'{accession}: repeat counts {row["region_repeat_counts"]!r} are not numbers')
        counts = {_repeat_number(part) for part in parts}
        reference = _region_reference_count(accession, row, counts)
        motif = row['region_repeat_motif']
        return Repeats(motif.strip().upper() if motif else None, tuple(sorted(counts - {reference})), reference)
    if row['region_repeat_motif']:
        raise ExtractionError(f'{accession}: a repeat motif with no repeat count')
    return Repeats()


def _region_reference_count(accession, row, counts):
    """The count of the region's call marked '(ref)', which must be one of the region's counts."""
    text = single(accession, 'reference repeat counts', row.get('region_reference_repeat_count'),
                  row.get('region_reference_repeat_count_max'))
    if not text:
        return None
    match = CALL_REPEAT_COUNT.fullmatch(text.strip())
    if not match or not match.group(3):
        raise ExtractionError(f'{accession}: reference repeat count {text!r} is not [unit]count (ref)')
    reference = _repeat_number(match.group(2))
    if reference not in counts:
        raise ExtractionError(f'{accession}: reference repeat count {reference} is not one of the region\'s '
                              f'counts {sorted(counts)}')
    return reference


def reference_repeat_exclusion(is_call, found: Repeats, parents) -> Optional[Tuple[str, str]]:
    """(side-list reason, detail) for a placement that is only the reference allele, else None: a call marked
    '(ref)', or a region whose only count is the reference one. A region with other counts keeps the reference count
    in REFERENCE_REPEAT_COUNT."""
    if found.reference is None:
        return None
    if is_call:
        return 'reference_allele_call', (f'reference repeat count {found.reference} of region(s) '
                                         f'{", ".join(parents) or "none"}')
    if not found.counts:
        return 'reference_allele_only', f'the only repeat count, {found.reference}, is the reference one'
    return None


# --- Breakpoint orders that carry no information (edge-cases.md, section 4c) ---

def _trailing_number(text):
    """The number a submitter ID ends with ('variant_call_97' -> 97), or None."""
    match = re.search(r'(\d+)$', str(text or '').strip())
    return int(match.group(1)) if match else None


def informative_breakpoint_orders(rows, counts: Counter):
    """accession -> {parent region: order} from LINKED_VAR_BREAKPOINT_ORDER, without the orders that carry no
    information: in a region with a single call (nstd115), and in a study where every order is the trailing number of
    the call's submitter ID ('variant_call_97' -> 97: estd212, estd216, estd206)."""
    if rows and all(_trailing_number(row['submitter_variant_id']) == int(row['breakpoint_order']) for row in rows):
        counts['breakpoint_order_left_out_submitter_id_number'] += len(rows)
        return {}
    orders = {}
    for row in rows:
        if int(row['calls_in_region']) == 1:
            counts['breakpoint_order_left_out_single_call_region'] += 1
            continue
        orders.setdefault(row['accession'], {})[row['parent_accession']] = int(row['breakpoint_order'])
    return orders
