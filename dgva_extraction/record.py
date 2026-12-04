"""The variant record: one DGVa accession on one placement, independent of where it was read from."""
import re
from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, Optional, Tuple


class RecordKind(str, Enum):
    REGION = 'region'
    CALL = 'call'


@dataclass(frozen=True)
class ConfidenceInterval:
    """Offsets from a position, VCF style: lower <= 0 <= upper. None is an unknown bound (written '.')."""
    lower: Optional[int]
    upper: Optional[int]

    def is_zero(self):
        return self.lower == 0 and self.upper == 0

    def vcf_values(self):
        return [self.lower, self.upper]


class BreakendSide(str, Enum):
    """Which side of a breakpoint takes part in the join (VCF 4.4 breakend notation, section 5.4)."""
    LEFT = 'left'    # the sequence to the left of the breakpoint, up to it: 't[p[', 't]p]' or 't.'
    RIGHT = 'right'  # the sequence to the right of the breakpoint, from it: ']p]t', '[p[t' or '.t'


@dataclass(frozen=True)
class Breakend:
    """A breakpoint written in breakend notation: the side of this breakpoint that is joined, and the mate breakend
    (its position and joined side), or no mate for a single breakend."""
    side: BreakendSide
    mate_chromosome: Optional[str] = None
    mate_position: Optional[int] = None
    mate_side: Optional[BreakendSide] = None

    def __post_init__(self):
        object.__setattr__(self, 'side', BreakendSide(self.side))
        if self.mate_side is not None:
            object.__setattr__(self, 'mate_side', BreakendSide(self.mate_side))
        mate = (self.mate_chromosome, self.mate_position, self.mate_side)
        if any(value is not None for value in mate) and any(value is None for value in mate):
            raise ValueError('A mate breakend needs a chromosome, a position and a side')

    @property
    def is_single(self):
        return self.mate_chromosome is None


def is_so_id(value):
    """True for an SO accession such as 'SO:0001019'. DGVa stores '-' for some types that have no SO term."""
    return bool(value) and re.fullmatch(r'SO:\d{7}', value) is not None


def normalise_so_term(term):
    """'copy number gain', 'copy_number_gain' and 'Copy-Number Gain' all become 'copy_number_gain'."""
    return re.sub(r'[\s\-]+', '_', term.strip().lower()) if term else term


@dataclass
class VariantRecord:
    """One VCF record: a DGVa accession on one placement.

    Coordinates are 1-based and inclusive: start is the first affected base and end the last one (the best estimate
    when the variant is imprecise). For an insertion, the sequence is inserted before `start`.
    A variant written as several records (ticket 10, point 4) gives each record its own `vcf_id`, and carries the
    accession in INFO EVENT. A breakend record (`breakend`) is written at `start` in breakend notation.
    The confidence intervals are offsets from start and end; when they are not given, they are derived from the
    inner and outer coordinates (see confidence_intervals()).
    """
    accession: str
    kind: RecordKind
    so_term: str
    chromosome: str
    start: int
    end: int
    so_id: Optional[str] = None
    outer_start: Optional[int] = None
    inner_start: Optional[int] = None
    inner_end: Optional[int] = None
    outer_end: Optional[int] = None
    ci_pos: Optional[ConfidenceInterval] = None
    ci_end: Optional[ConfidenceInterval] = None
    sequence: Optional[str] = None
    info: Dict[str, Any] = field(default_factory=dict)
    samples: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    parents: Tuple[str, ...] = ()
    placement_method: Optional[str] = None
    placement_id: Optional[int] = None
    vcf_id: Optional[str] = None
    breakend: Optional[Breakend] = None
    # The merged experiment description of a call (D1, G1...): which calls analysis, and so which VCF, it goes to.
    experiment_description: Optional[str] = None
    # A call's samples and samplesets (submitter IDs), zygosity and copy number (ticket 17): they decide the
    # per-sample VCFs the call goes to, and its GT and CN there (dgva_extraction.samples).
    call_samples: Tuple[str, ...] = ()
    call_samplesets: Tuple[str, ...] = ()
    zygosity: Optional[str] = None
    copy_number: Optional[object] = None
    # Allele-specific copy numbers (VCF 4.4 section 5.6): one <CNV> ALT allele per distinct value, with INFO CN.
    allele_copy_numbers: Tuple[float, ...] = ()
    # The sequence the submitter gave (VARIANT_CALL_SEQUENCE, ticket 18). Its meaning depends on the type and the
    # study (deleted bases, inserted bases, junction sequence...), so the writer uses it as an allele only when it can
    # verify it, and otherwise writes it in INFO SUBMITTED_SEQUENCE (docs/vcf-representation.md). `sequence`, by
    # contrast, is a sequence known to be the ALT allele.
    submitted_sequence: Optional[str] = None
    # Tandem repeats (ticket 18): the repeat unit (RUS) and one repeat count per <CNV:TR> ALT allele (RUC).
    repeat_unit: Optional[str] = None
    allele_repeat_counts: Tuple[float, ...] = ()

    def __post_init__(self):
        self.kind = RecordKind(self.kind)
        self.so_term = normalise_so_term(self.so_term)
        self.parents = tuple(self.parents)
        self.call_samples = tuple(self.call_samples)
        self.call_samplesets = tuple(self.call_samplesets)
        self.allele_copy_numbers = tuple(self.allele_copy_numbers)
        self.allele_repeat_counts = tuple(self.allele_repeat_counts)

    @property
    def id(self):
        """The VCF ID: the accession, unless the variant is written as several records."""
        return self.vcf_id or self.accession

    def confidence_intervals(self):
        """Return (CIPOS, CIEND), each a ConfidenceInterval or None.

        Explicit intervals win. Otherwise: CIPOS = (outer start - start, inner start - start) and
        CIEND = (inner end - end, outer end - end), with '.' for a coordinate that is missing.
        """
        ci_pos = self.ci_pos
        if ci_pos is None and (self.outer_start is not None or self.inner_start is not None):
            ci_pos = ConfidenceInterval(
                None if self.outer_start is None else self.outer_start - self.start,
                None if self.inner_start is None else self.inner_start - self.start)
        ci_end = self.ci_end
        if ci_end is None and (self.inner_end is not None or self.outer_end is not None):
            ci_end = ConfidenceInterval(
                None if self.inner_end is None else self.inner_end - self.end,
                None if self.outer_end is None else self.outer_end - self.end)
        return ci_pos, ci_end
