"""The single-valued INFO fields of a placement row: one table entry per column, read by info_from_row().

A column that the query reads as MIN and MAX (<column> and <column>_max, because the variant can have several rows
for it) must hold one value: two different values fail the study. Fields whose rule is more than "one column gives
one key" (SOMATIC, SUBMITTED_VARIANT_TYPE, MUTATION_ORDER, the per-study lookups) are in the reader.
"""
import re
from dataclasses import dataclass
from typing import Callable, Dict, Iterable, Optional


class ExtractionError(RuntimeError):
    """The study can't be converted as it is in the database (W2, conflicting rows, unknown method...)."""


INTEGER = re.compile(r'[+-]?\d+(?:\.0+)?')
# VARIANT_PLACEMENT_HGVS holds this placeholder for 7.9 M placements (all of nstd128's regions; edge-cases.md, 4a).
HGVS_NOT_GIVEN = 'NOT_GIVEN'


def single(accession, plural, minimum, maximum):
    """The value of a column read as MIN and MAX: two different values fail the study."""
    if minimum != maximum:
        raise ExtractionError(f'{accession}: several {plural} that disagree: {minimum!r} and {maximum!r}')
    return minimum


def only(accession, plural, values):
    """The one distinct value of a list read from a per-study lookup: more than one fails the study."""
    if len(values) > 1:
        raise ExtractionError(f'{accession}: several {plural} that disagree: {sorted(values)}')
    return values[0]


# --- Parsers: (accession, value) -> the INFO value, or None to leave the key out ---

def as_is(accession, value):
    return value or None


def text(accession, value):
    """Stripped text; blank is left out."""
    return str(value).strip() or None if value else None


def hgvs(accession, value):
    if not value or value.strip() == HGVS_NOT_GIVEN:
        return None
    return [value]


def clinvar_style(accession, value):
    """ClinVar style: 'Likely pathogenic' -> 'Likely_pathogenic'."""
    return ['_'.join(value.split())] if value else None


def integer(name):
    def parse(accession, value):
        if value is None:
            return None
        stripped = str(value).strip()
        if not INTEGER.fullmatch(stripped):
            raise ExtractionError(f'{accession}: {name} {stripped!r} is not an integer')
        return int(float(stripped))
    return parse


def number(name):
    def parse(accession, value):
        if value is None:
            return None
        try:
            return float(str(value).strip())
        except ValueError:
            raise ExtractionError(f'{accession}: {name} {value!r} is not a number') from None
    return parse


def flag_one(name):
    """A flag stored as '1'; any other value fails the study."""
    def parse(accession, value):
        if value is None:
            return None
        if str(value).strip() != '1':
            raise ExtractionError(f'{accession}: {name} {value!r} is not 1')
        return True
    return parse


@dataclass(frozen=True)
class Field:
    column: str
    key: str
    parse: Callable[[str, object], object]
    # Set when the column is read as MIN and MAX: the words used in the error when they disagree.
    plural: Optional[str] = None
    calls_only: bool = False


FIELDS = (
    Field('hgvs_name', 'HGVS', hgvs),
    Field('placement_rank', 'PLACEMENT_RANK', as_is),
    Field('cytoband', 'CYTOBAND', as_is),
    Field('alt_status', 'PLACEMENT_ALT_STATUS', as_is),
    Field('submitter_variant_id', 'SUBMITTER_VARIANT_ID', text),
    Field('variant_description', 'DESCRIPTION', text, plural='descriptions'),
    Field('submitted_length', 'SUBMITTED_VARIANT_LENGTH', integer('submitted length (insertion_length)'),
          plural='submitted lengths'),
    Field('log2_ratio', 'LOG2_RATIO', number('log2_value'), plural='log2 values'),
    Field('support_count', 'SUPPORT_COUNT', integer('support_count'), plural='support counts'),
    Field('low_quality', 'LOW_QUALITY', flag_one('is_low_quality')),
    Field('clinical_significance', 'CLNSIG', clinvar_style, calls_only=True),
    Field('variant_origin', 'VARIANT_ORIGIN', text, calls_only=True),
    Field('phenotype_description', 'PHENOTYPE_DESCRIPTION', text, calls_only=True),
)


def info_from_row(accession, row, is_call, fields: Iterable[Field] = FIELDS) -> Dict[str, object]:
    """The INFO values the table gives for one row. A column the row doesn't have counts as empty, so rows with
    fewer columns (translocation regions) use the same table."""
    info = {}
    for item in fields:
        if item.calls_only and not is_call:
            continue
        value = row.get(item.column)
        if item.plural:
            value = single(accession, item.plural, value, row.get(f'{item.column}_max'))
        parsed = item.parse(accession, value)
        if parsed is not None:
            info[item.key] = parsed
    return info
