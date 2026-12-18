"""VCF writer: turns variant records into a valid, deterministic VCF.

Rules (docs/vcf-representation.md):

- one VCF record per DGVa accession and placement, with the accession in the ID column; records at the same position
  are never merged;
- a record with no sequence is written with its type's symbolic allele: a VCF 4.4 one where it fits, otherwise one
  that the file defines in its header;
- a record whose type has no allele, or that carries a value with no key in the key table, is refused, and a study
  with a refused record fails: no VCF is produced, and the statistics list every refusal with its reason;
- lines are sorted by contig in assembly-report order, then by position and accession; header lines and INFO keys
  are in a fixed order. The same records give the same bytes.

The writer streams: records must arrive grouped by chromosome and ordered by start within it, as the database query
returns them. Each contig is written to its own temporary file as records arrive (only records sharing one position
are held in memory), and the files are joined in assembly-report order at the end.
"""
import os
import resource
import shutil
import tempfile
from collections import Counter, OrderedDict, defaultdict
from dataclasses import dataclass, field, replace
from typing import Dict, List, Optional, Sequence, Tuple

from dgva_extraction.vcf_definitions import KeyTable, SymbolicAlleles, UnmappedValueError
from dgva_extraction.variant_record import BreakendSide, VariantRecord
from dgva_extraction.reference_genome import Contig, Genome, ReferenceLookupError


VCF_VERSION = 'VCFv4.4'
# VCF 4.4 requires SVCLAIM on <DEL> and <DUP>. DGVa doesn't record it, and the technologies behind most of its calls
# (arrays, read depth) measure abundance rather than resolve adjacencies, so abundance (D) is the default.
# Deriving it from the study metadata (detection method) is left for later.
DEFAULT_SVCLAIM = 'D'
DEFAULT_PLACEMENT_METHOD = 'Submitted genomic'
VALID_BASES = set('ACGTN')
# IUPAC ambiguity codes in the reference are replaced by the first base, in alphabetical order, that they stand for
# (as convertGVFtoVCF does), because VCF allows only A, C, G, T and N in REF.
IUPAC_CODES = {
    'R': 'AG', 'Y': 'CT', 'S': 'CG', 'W': 'AT', 'K': 'GT', 'M': 'AC',
    'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG',
}
HEADER_COLUMNS = ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO']
# VCF 4.4: the tandem repeat keys belong to <CNV:TR> records, which need RUS or RUL.
TANDEM_REPEAT_ALLELE = 'CNV:TR'
TANDEM_REPEAT_KEYS = {'RUC', 'RUS', 'RUL', 'RUB', 'RB', 'CIRUC', 'CIRB', 'RUEFF'}
# EVENTTYPE values (VCF 4.4, section 5.6): the reserved ones, and the ones dgva-extraction defines, which each VCF
# that uses them declares in a ##EVENTTYPE header line (as DRAGEN declares its own).
RESERVED_EVENT_TYPES = frozenset({'DEL', 'DEL:ME', 'INS', 'INS:ME', 'DUP', 'DUP:TANDEM', 'DUP:DISPERSED', 'INV', 'TRA',
                                  'TRA:BALANCED', 'TRA:UNBALANCED', 'CHROMOTHRIPSIS', 'CHROMOPLEXY', 'BFB',
                                  'DOUBLEMINUTE'})
DECLARED_EVENT_TYPES = {
    'COMPLEX': 'Complex chromosomal rearrangement with several breakpoints, each written as a single breakend because '
               'which breakpoints are joined is not given',
}


class RecordError(ValueError):
    """The record can't be written. `reason` is a short code used in the statistics."""

    def __init__(self, reason, message):
        super().__init__(message)
        self.reason = reason


class OrderError(RuntimeError):
    """Records did not arrive grouped by contig and ordered by position."""


class StudyFailedError(RuntimeError):
    def __init__(self, statistics):
        self.statistics = statistics
        reasons = ', '.join(f'{reason}: {count}' for reason, count in sorted(statistics.refused.items()))
        super().__init__(f'{sum(statistics.refused.values())} record(s) refused ({reasons}); no VCF was written')


def normalise_reference(bases):
    """Upper case, IUPAC codes replaced; any other character is refused."""
    converted = []
    for base in bases.upper():
        if base in VALID_BASES:
            converted.append(base)
        elif base in IUPAC_CODES:
            converted.append(IUPAC_CODES[base][0])
        else:
            raise RecordError('invalid_reference_base', f'Reference base {base!r} is not a nucleotide or IUPAC code')
    return ''.join(converted)


@dataclass
class VcfLine:
    contig: Contig
    pos: int
    id: str
    ref: str
    alt: str
    info: List[Tuple[str, Optional[str]]]
    format_keys: List[str] = field(default_factory=list)
    sample_values: List[List[str]] = field(default_factory=list)
    symbolic_allele: Optional[str] = None
    # How a submitted sequence was written: 'deleted_sequence_allele' or 'submitted_sequence_info'.
    submitted_sequence_written_as: Optional[str] = None
    # A coordinate the writer moved, with the reason (OUTER_END_PAST_CONTIG): counted in the statistics.
    adjustment: Optional[str] = None

    def text(self):
        info = ';'.join(key if value is None else f'{key}={value}' for key, value in self.info) or '.'
        columns = [self.contig.vcf_name, str(self.pos), self.id, self.ref, self.alt, '.', '.', info]
        if self.sample_values:
            columns.append(':'.join(self.format_keys) if self.format_keys else '.')
            columns.extend(':'.join(values) if values else '.' for values in self.sample_values)
        return '\t'.join(columns)

    def sort_key(self):
        return self.pos, self.id, self.text()


@dataclass
class Alleles:
    """POS, REF and ALT of a line, its symbolic allele if any, and the INFO values that go with the representation."""
    pos: int
    ref: str
    alt: str
    symbolic: Optional[str] = None
    info: Dict[str, object] = field(default_factory=dict)


# VCF 4.4 section 5.6: alleles that carry a copy number, and the type whose allele, <CNV>, holds allele-specific ones.
COPY_NUMBER_ALLELES = frozenset({'CNV', 'DEL', 'DUP'})
COPY_NUMBER_TERM = 'copy_number_variation'


class VcfLineBuilder:
    """Builds one VCF line from one VariantRecord."""

    def __init__(self, genome: Genome, key_table: KeyTable = None, alleles: SymbolicAlleles = None,
                 samples: Sequence[str] = ()):
        self.genome = genome
        self.key_table = key_table or KeyTable.load()
        self.alleles = alleles or SymbolicAlleles.load()
        self.samples = list(samples)
        if len(set(self.samples)) != len(self.samples):
            raise ValueError('Sample names must be unique')

    def build(self, record: VariantRecord) -> VcfLine:
        """The VCF line of one record: contig and allele type, coordinates, one of four representations (breakend,
        deleted sequence, sequence, symbolic allele), then the INFO values every line has and the record's own."""
        contig = self._contig(record)
        allele_entry, alt_count = self._allele_entry(record)
        record, adjustment = self._outer_end_onto_contig(record, contig)
        self._check_coordinates(record, contig, allele_entry.end_is_pos)
        ci_pos, ci_end = self._confidence_intervals(record)
        deleted_sequence = self._verified_deleted_sequence(record, contig, allele_entry, alt_count, ci_pos, ci_end)
        info: Dict[str, object] = {}
        sequence_written_as = None
        if record.submitted_sequence:
            sequence_written_as = 'deleted_sequence_allele' if deleted_sequence else 'submitted_sequence_info'
            if not deleted_sequence:
                info['SUBMITTED_SEQUENCE'] = record.submitted_sequence
        representation = next(build for applies, build in REPRESENTATIONS if applies(record, deleted_sequence))
        alleles = representation(self, record, contig, allele_entry, alt_count, ci_pos, ci_end)
        info.update(alleles.info)
        self._check_repeat_keys(record, alleles)
        info.update(self._common_info(record))
        for key, value in record.info.items():
            if key in info:
                raise RecordError('duplicate_key', f'{record.accession}: INFO {key} is set by the writer itself')
            info[key] = value
        if not self.samples and 'AF' not in info:
            # A VCF with no sample columns needs AF on every line for eva-sub-cli ('allele_frequency' evidence).
            # DGVa has no frequency for most variants: the value is written as missing ('.'), never invented.
            info['AF'] = [None] * alt_count
        try:
            info_fields = self._format_info(info, alt_count)
            format_keys, sample_values = self._format_samples(record)
        except UnmappedValueError as error:
            raise RecordError('unmapped_value', f'{record.accession}: {error}') from error
        return VcfLine(contig, alleles.pos, record.id, alleles.ref, alleles.alt, info_fields, format_keys,
                       sample_values, alleles.symbolic, sequence_written_as, adjustment)

    @staticmethod
    def _outer_end_onto_contig(record, contig):
        """(record, adjustment). An end given only as an outer bound one base past the contig (a breakpoint in the gap
        after an unlocalized scaffold, nstd2 on NCBI35) is written at the contig's last base, and the outer bound stays
        in CIEND: END = length, CIEND upper = 1. Any other position past the contig is refused (outside_contig)."""
        if (record.end == contig.length + 1 and record.outer_end == record.end and record.ci_end is None
                and (record.inner_end is None or record.inner_end <= contig.length) and record.start <= contig.length
                and record.breakend is None and not record.sequence):
            return replace(record, end=contig.length), OUTER_END_PAST_CONTIG
        return record, None

    def _contig(self, record):
        try:
            return self.genome.contig(record.chromosome)
        except ReferenceLookupError as error:
            raise RecordError('unknown_chromosome', str(error)) from error

    def _allele_entry(self, record):
        """The record's allele table entry and its number of ALT alleles. Allele-specific copy numbers are <CNV>
        alleles, one per distinct copy number (VCF 4.4 section 5.6), only on copy-number types; repeat counts are one
        <CNV:TR> allele each, because RUC has one value per ALT allele. Neither mixes with other alleles."""
        allele_entry = self.alleles.for_term(record.so_term)
        if allele_entry is None:
            raise RecordError('unknown_type', f'{record.accession}: type {record.so_term!r} is not in the allele table')
        alt_count = 1
        if record.allele_copy_numbers:
            if allele_entry.allele not in COPY_NUMBER_ALLELES or record.breakend is not None or record.sequence:
                raise RecordError('allele_copy_numbers_on_other_type',
                                  f'{record.accession}: allele-specific copy numbers on a {record.so_term} record')
            allele_entry = self.alleles.for_term(COPY_NUMBER_TERM)
            alt_count = len(record.allele_copy_numbers)
        if record.allele_repeat_counts:
            if allele_entry.allele != TANDEM_REPEAT_ALLELE or record.breakend is not None or record.sequence:
                raise RecordError('repeat_key_without_tandem_repeat',
                                  f'{record.accession}: repeat counts on a {record.so_term} record, which is not '
                                  f'<{TANDEM_REPEAT_ALLELE}>')
            if record.allele_copy_numbers:
                raise RecordError('allele_copy_numbers_on_other_type',
                                  f'{record.accession}: allele-specific copy numbers on a tandem repeat')
            alt_count = len(record.allele_repeat_counts)
        return allele_entry, alt_count

    @staticmethod
    def _confidence_intervals(record):
        """(CIPOS, CIEND), each None when absent. A 0,0 interval (inner = outer = the position) says nothing the
        position doesn't, so it is left out and the record stays precise (decided 2026-12-18, ticket 29)."""
        ci_pos, ci_end = record.confidence_intervals()
        for name, interval in (('CIPOS', ci_pos), ('CIEND', ci_end)):
            if interval is not None and ((interval.lower is not None and interval.lower > 0)
                                         or (interval.upper is not None and interval.upper < 0)):
                raise RecordError('invalid_confidence_interval',
                                  f'{record.accession}: {name} {interval.vcf_values()} does not contain 0')
        return tuple(None if interval is not None and interval.is_zero() else interval for interval in (ci_pos, ci_end))

    # --- The four representations; each returns Alleles ---

    def _breakend_representation(self, record, contig, allele_entry, alt_count, ci_pos, ci_end):
        return Alleles(*self._breakend_alleles(record, contig))

    def _deleted_sequence_representation(self, record, contig, allele_entry, alt_count, ci_pos, ci_end):
        return Alleles(*self._deleted_sequence_alleles(record, contig))

    def _sequence_representation(self, record, contig, allele_entry, alt_count, ci_pos, ci_end):
        if (ci_pos and not ci_pos.is_zero()) or (ci_end and not ci_end.is_zero()):
            raise RecordError('imprecise_with_sequence',
                              f'{record.accession}: a sequence-resolved allele cannot be imprecise')
        return Alleles(*self._sequence_alleles(record, contig, allele_entry.end_is_pos))

    def _symbolic_representation(self, record, contig, allele_entry, alt_count, ci_pos, ci_end):
        """The type's symbolic allele, at the base before the start, with END, SVLEN and the keys that go with it."""
        if allele_entry.allele is None:
            raise RecordError('no_symbolic_allele',
                              f'{record.accession}: type {record.so_term!r} has no symbolic allele')
        symbolic = allele_entry.allele
        pos = max(record.start - 1, 1)
        ref = normalise_reference(self.genome.fetch(contig, pos, pos))
        info = {'END': pos if allele_entry.end_is_pos else record.end,
                'SVLEN': self._svlen(record, allele_entry, alt_count)}
        imprecise = False
        # VCF 4.4: CIPOS and CIEND hold one pair per ALT allele (Number=.).
        for key, interval in (('CIPOS', ci_pos), ('CIEND', ci_end)):
            if interval is not None:
                info[key] = interval.vcf_values() * alt_count
                imprecise |= not interval.is_zero()
        if imprecise:
            info['IMPRECISE'] = True
        if allele_entry.needs_svclaim and 'SVCLAIM' not in record.info:
            info['SVCLAIM'] = [allele_entry.svclaim or DEFAULT_SVCLAIM]
        if record.allele_copy_numbers:
            info['CN'] = list(record.allele_copy_numbers)
        if record.allele_repeat_counts:
            info['RUC'] = list(record.allele_repeat_counts)
            if record.repeat_unit:
                # One repeat sequence per allele (no RN), so one unit per allele.
                info['RUS'] = [record.repeat_unit] * alt_count
        if symbolic == TANDEM_REPEAT_ALLELE and not any(key in record.info or key in info for key in ('RUS', 'RUL')):
            raise RecordError('missing_repeat_unit', f'{record.accession}: <{symbolic}> needs RUS or RUL (VCF 4.4)')
        return Alleles(pos, ref, ','.join([f'<{symbolic}>'] * alt_count), symbolic, info)

    @staticmethod
    def _svlen(record, allele_entry, alt_count):
        """VCF 4.4 requires SVLEN on symbolic alleles. A VCF 4.4 allele whose END isn't POS takes it from the
        coordinates; an insertion's length can't come from its coordinates, so the submitted length gives it (as dbVar
        does, from VARIANT_ATTRIBUTE insertion_length); otherwise it is missing, as for an allele the file defines,
        which has no length in VCF terms."""
        submitted_length = record.info.get('SUBMITTED_VARIANT_LENGTH')
        if allele_entry.is_reserved and not allele_entry.end_is_pos:
            return [record.end - record.start + 1] * alt_count
        if allele_entry.is_reserved and submitted_length:
            return [abs(submitted_length)] * alt_count
        return [None]

    # --- INFO values ---

    @staticmethod
    def _check_repeat_keys(record, alleles):
        repeat_keys = sorted(set(record.info) & TANDEM_REPEAT_KEYS)
        if repeat_keys and alleles.symbolic != TANDEM_REPEAT_ALLELE:
            raise RecordError('repeat_key_without_tandem_repeat',
                              f'{record.accession}: {", ".join(repeat_keys)} can only be written on '
                              f'<{TANDEM_REPEAT_ALLELE}> records (VCF 4.4), not on {alleles.alt}')

    @staticmethod
    def _common_info(record):
        """VC, PARENT_REGION_ACCESSION and PLACEMENT_METHOD; an EVENTTYPE that is neither reserved nor declared is
        refused."""
        info = {}
        if record.so_id:
            info['VC'] = record.so_id
        if record.parents:
            info['PARENT_REGION_ACCESSION'] = sorted(set(record.parents))
        if record.placement_method and record.placement_method != DEFAULT_PLACEMENT_METHOD:
            info['PLACEMENT_METHOD'] = record.placement_method
        unknown_event_types = sorted(set(record.info.get('EVENTTYPE') or []) - RESERVED_EVENT_TYPES
                                     - set(DECLARED_EVENT_TYPES))
        if unknown_event_types:
            raise RecordError('unknown_event_type', f'{record.accession}: EVENTTYPE {unknown_event_types} is neither '
                                                    f'reserved by VCF 4.4 nor declared by dgva-extraction')
        return info

    def _verified_deleted_sequence(self, record, contig, allele_entry, alt_count, ci_pos, ci_end):
        """True when the submitted sequence is the deleted bases, checked against the reference:
        a deletion type (<DEL> and its subtypes), one ALT allele, a precise placement, and a sequence of A, C, G, T, N
        equal to the reference from start to end. Every other submitted sequence goes to INFO SUBMITTED_SEQUENCE."""
        sequence = record.submitted_sequence
        if (not sequence or record.sequence or record.breakend is not None or alt_count != 1
                or not allele_entry.allele or allele_entry.allele.split(':')[0] != 'DEL'):
            return False
        if (ci_pos and not ci_pos.is_zero()) or (ci_end and not ci_end.is_zero()):
            return False
        sequence = sequence.upper()
        if not set(sequence) <= VALID_BASES or len(sequence) != record.end - record.start + 1:
            return False
        if record.start < 1 or record.end > contig.length:
            return False
        return normalise_reference(self.genome.fetch(contig, record.start, record.end)) == sequence

    def _deleted_sequence_alleles(self, record, contig):
        """REF is the padding base and the deleted bases, ALT the padding base (the following base at position 1)."""
        deleted = normalise_reference(self.genome.fetch(contig, record.start, record.end))
        if record.start > 1:
            pos = record.start - 1
            padding = normalise_reference(self.genome.fetch(contig, pos, pos))
            return pos, padding + deleted, padding
        if record.end + 1 > contig.length:
            raise RecordError('outside_contig', f'{record.accession}: no base to pad the allele with')
        padding = normalise_reference(self.genome.fetch(contig, record.end + 1, record.end + 1))
        return 1, deleted + padding, padding

    def _breakend_alleles(self, record, contig):
        """REF is the base at the breakpoint; ALT is in breakend notation (VCF 4.4, section 5.4)."""
        breakend = record.breakend
        if record.sequence or record.start != record.end:
            raise RecordError('invalid_breakend', f'{record.accession}: a breakend is one base, with no sequence')
        pos = record.start
        base = normalise_reference(self.genome.fetch(contig, pos, pos))
        if breakend.is_single:
            alt = base + '.' if breakend.side == BreakendSide.LEFT else '.' + base
        else:
            try:
                mate_contig = self.genome.contig(breakend.mate_chromosome)
            except ReferenceLookupError as error:
                raise RecordError('unknown_chromosome', f'{record.accession}: mate breakend: {error}') from error
            if not 1 <= breakend.mate_position <= mate_contig.length:
                raise RecordError('outside_contig', f'{record.accession}: mate breakend {breakend.mate_position} is '
                                                    f'beyond the end of {mate_contig.vcf_name}')
            bracket = '[' if breakend.mate_side == BreakendSide.RIGHT else ']'
            mate = f'{bracket}{mate_contig.vcf_name}:{breakend.mate_position}{bracket}'
            alt = base + mate if breakend.side == BreakendSide.LEFT else mate + base
        return pos, base, alt

    def _check_coordinates(self, record, contig, end_is_pos):
        if record.start < 1:
            raise RecordError('invalid_coordinates', f'{record.accession}: start {record.start} is below 1')
        if not end_is_pos and record.end < record.start:
            raise RecordError('invalid_coordinates',
                              f'{record.accession}: end {record.end} is before start {record.start}')
        if max(record.start, record.end) > contig.length:
            raise RecordError('outside_contig', f'{record.accession}: {record.start}-{record.end} is beyond the end '
                                                f'of {contig.vcf_name} ({contig.length})')

    def _sequence_alleles(self, record, contig, is_insertion):
        sequence = record.sequence.upper()
        if not set(sequence) <= VALID_BASES:
            raise RecordError('sequence_not_allele', f'{record.accession}: the sequence is not made of A, C, G, T, N')
        ref_segment = '' if is_insertion else self.genome.fetch(contig, record.start, record.end)
        if record.start > 1:
            pos = record.start - 1
            padding = self.genome.fetch(contig, pos, pos)
            ref, alt = padding + ref_segment, padding + sequence
        else:
            # Nothing precedes position 1: pad with the base that follows the variant instead.
            following = record.start if is_insertion else record.end + 1
            if following > contig.length:
                raise RecordError('outside_contig', f'{record.accession}: no base to pad the allele with')
            pos = 1
            padding = self.genome.fetch(contig, following, following)
            ref, alt = ref_segment + padding, sequence + padding
        ref = normalise_reference(ref)
        if ref == alt:
            raise RecordError('alt_equals_ref', f'{record.accession}: the sequence equals the reference')
        return pos, ref, alt

    def _format_info(self, info, alt_count=1):
        keys = sorted((self.key_table.get('INFO', key) for key in info), key=lambda vcf_key: vcf_key.order)
        return [(vcf_key.key, vcf_key.format_value(info[vcf_key.key], alt_count)) for vcf_key in keys]

    def _format_samples(self, record):
        unknown = set(record.samples) - set(self.samples)
        if unknown:
            raise UnmappedValueError(f'sample(s) {sorted(unknown)} are not in the VCF header')
        if not self.samples:
            return [], []
        used = {key for values in record.samples.values() for key in values}
        if not used:
            # A record with no sample value still needs a FORMAT key: a missing genotype ('.') is written, which
            # states nothing about the samples (no genotype is inferred).
            used = {'GT'}
        format_keys = sorted((self.key_table.get('FORMAT', key) for key in used),
                             key=lambda vcf_key: (vcf_key.key != 'GT', vcf_key.order))
        sample_values = []
        for sample in self.samples:
            values = record.samples.get(sample, {})
            sample_values.append([vcf_key.format_value(values[vcf_key.key]) if vcf_key.key in values else '.'
                                  for vcf_key in format_keys])
        return [vcf_key.key for vcf_key in format_keys], sample_values


OUTER_END_PAST_CONTIG = 'outer_end_past_contig'

# The representation of a record, the first that applies: (applies(record, deleted_sequence), method).
REPRESENTATIONS = (
    (lambda record, deleted_sequence: record.breakend is not None, VcfLineBuilder._breakend_representation),
    (lambda record, deleted_sequence: deleted_sequence, VcfLineBuilder._deleted_sequence_representation),
    (lambda record, deleted_sequence: bool(record.sequence), VcfLineBuilder._sequence_representation),
    (lambda record, deleted_sequence: True, VcfLineBuilder._symbolic_representation),
)


@dataclass
class Statistics:
    written_by_kind: Counter = field(default_factory=Counter)
    written_by_type: Counter = field(default_factory=Counter)
    written_by_chromosome: Counter = field(default_factory=Counter)
    refused: Counter = field(default_factory=Counter)
    submitted_sequences: Counter = field(default_factory=Counter)
    adjusted: Counter = field(default_factory=Counter)
    refused_examples: Dict[str, List[str]] = field(default_factory=lambda: defaultdict(list))
    max_examples: int = 10

    @property
    def written(self):
        return sum(self.written_by_kind.values())

    def add_written(self, record, line):
        if line.submitted_sequence_written_as:
            self.submitted_sequences[line.submitted_sequence_written_as] += 1
        if line.adjustment:
            self.adjusted[line.adjustment] += 1
        self.written_by_kind[record.kind.value] += 1
        self.written_by_type[record.so_term] += 1
        self.written_by_chromosome[line.contig.vcf_name] += 1

    def add_refused(self, record, error):
        self.refused[error.reason] += 1
        if len(self.refused_examples[error.reason]) < self.max_examples:
            self.refused_examples[error.reason].append(str(error))

    def rows(self):
        """(category, value, count) rows, sorted, for a TSV report."""
        rows = []
        for category, counter in (('kind', self.written_by_kind), ('type', self.written_by_type),
                                  ('chromosome', self.written_by_chromosome), ('refused', self.refused),
                                  ('submitted_sequence', self.submitted_sequences), ('adjusted', self.adjusted)):
            rows.extend((category, value, count) for value, count in sorted(counter.items()))
        return rows

    def report_rows(self):
        """The rows of the statistics report: (category, value, count), then ('refused_example', reason, message)."""
        yield from self.rows()
        for reason in sorted(self.refused_examples):
            for example in self.refused_examples[reason]:
                yield 'refused_example', reason, example

    def write_tsv(self, path):
        with open(path, 'w') as handle:
            handle.write('category\tvalue\tcount\n')
            for row in self.report_rows():
                handle.write('\t'.join(str(value) for value in row) + '\n')


class HandlePool:
    """Open append handles shared by many writers, at most max_open at once (least recently used closed first).

    A study with thousands of per-sample VCFs has one writer per file, each writing a temporary part per
    contig; the pool keeps the number of open files under the system's limit. A closed part is reopened in append
    mode when its writer needs it again.
    """

    def __init__(self, max_open=1):
        if max_open < 1:
            raise ValueError('max_open must be at least 1')
        self.max_open = max_open
        self._handles: 'OrderedDict[str, object]' = OrderedDict()
        self.reopened = 0
        self._opened_once = set()

    def get(self, path):
        handle = self._handles.get(path)
        if handle is not None:
            self._handles.move_to_end(path)
            return handle
        while len(self._handles) >= self.max_open:
            _, oldest = self._handles.popitem(last=False)
            oldest.close()
        if path in self._opened_once:
            self.reopened += 1
        self._opened_once.add(path)
        handle = self._handles[path] = open(path, 'a')
        return handle

    def close(self, path):
        handle = self._handles.pop(path, None)
        if handle is not None:
            handle.close()

    @classmethod
    def for_system(cls, reserve=64, cap=4096):
        """A pool sized from the soft limit on open files, keeping `reserve` for everything else."""
        soft, _ = resource.getrlimit(resource.RLIMIT_NOFILE)
        if soft == resource.RLIM_INFINITY:
            soft = cap + reserve
        return cls(max(1, min(cap, soft - reserve)))


@dataclass
class _ContigPart:
    path: str
    order: int
    last_key: Optional[tuple] = None


class StudyVcfWriter:
    """Writes one VCF (one study and assembly) from a stream of records. Use as a context manager."""

    def __init__(self, output_path, builder: VcfLineBuilder, reference_name=None,
                 meta_lines: Sequence[Tuple[str, str]] = (), source='dgva-extraction', handle_pool=None):
        self.output_path = output_path
        self.builder = builder
        self.reference_name = reference_name
        self.meta_lines = list(meta_lines)
        self.source = source
        self.statistics = Statistics()
        self._directory = tempfile.mkdtemp(prefix='.dgva_extraction_', dir=os.path.dirname(output_path) or '.')
        self._parts: Dict[str, _ContigPart] = {}
        self._contigs: Dict[str, Contig] = {}
        self._current: Optional[str] = None
        self._pool = handle_pool or HandlePool(1)
        self._buffer: List[Tuple[tuple, str]] = []
        self._last_input: Optional[Tuple[str, int]] = None  # (database chromosome name, start) of the last record
        self._used_alleles = set()
        self._used_info = set()
        self._used_format = set()
        self._used_event_types = set()
        self._finished = False

    def write(self, record: VariantRecord):
        try:
            line = self.builder.build(record)
        except RecordError as error:
            self.statistics.add_refused(record, error)
            return None
        self._add(line, record)
        self.statistics.add_written(record, line)
        if line.symbolic_allele:
            self._used_alleles.add(line.symbolic_allele)
        self._used_info.update(key for key, _ in line.info)
        self._used_format.update(line.format_keys)
        self._used_event_types.update(record.info.get('EVENTTYPE') or [])
        return line

    def refuse(self, record: VariantRecord, reason, message):
        """Record a refusal decided outside the writer (for example by the reader)."""
        self.statistics.add_refused(record, RecordError(reason, message))

    def _add(self, line: VcfLine, record: VariantRecord):
        """Records come in database order: by chromosome name, then start. A line's POS is the start, or the base
        before it for a padded allele, so lines stay buffered until no later record can be written before them."""
        name = line.contig.vcf_name
        if name != self._current:
            self._switch_contig(line.contig)
        if (self._last_input is not None and self._last_input[0] == record.chromosome
                and record.start < self._last_input[1]):
            raise OrderError(f'{line.id} at {record.chromosome}:{record.start} arrived after a record starting at '
                             f'{self._last_input[1]}')
        self._last_input = (record.chromosome, record.start)
        part = self._parts[name]
        key = line.sort_key()
        if part.last_key is not None and key <= part.last_key:
            raise OrderError(f'{line.id} at {name}:{line.pos} arrived after a record that sorts after it')
        # Any later record starts at or after this one, so its line is at record.start - 1 or after.
        self._flush(before=record.start - 1)
        self._buffer.append((key, line.text()))

    def _switch_contig(self, contig: Contig):
        self._flush()
        if self._current is not None:
            self._pool.close(self._parts[self._current].path)
        name = contig.vcf_name
        if name not in self._parts:
            self._parts[name] = _ContigPart(os.path.join(self._directory, f'{len(self._parts):08d}.part'),
                                            contig.order)
            self._contigs[name] = contig
        self._current = name

    def _flush(self, before=None):
        """Write the buffered lines, or only those at a POS below `before`."""
        if not self._buffer:
            return
        self._buffer.sort()
        part = self._parts[self._current]
        kept = []
        handle = None
        for key, text in self._buffer:
            if before is not None and key[0] >= before:
                kept.append((key, text))
                continue
            if part.last_key is not None and key <= part.last_key:
                raise OrderError(f'Duplicate or out-of-order record {key[1]} at {self._current}:{key[0]}')
            if handle is None:
                handle = self._pool.get(part.path)
            handle.write(text + '\n')
            part.last_key = key
        self._buffer = kept

    def header_lines(self):
        lines = [f'##fileformat={VCF_VERSION}', f'##source={self.source}']
        if self.reference_name:
            lines.append(f'##reference={self.reference_name}')
        for name in sorted(self._contigs, key=lambda contig_name: (self._contigs[contig_name].order, contig_name)):
            lines.append(f'##contig=<ID={name},length={self._contigs[name].length}>')
        lines.extend(self.builder.alleles.header_lines(self._used_alleles))
        for event_type in sorted(self._used_event_types & set(DECLARED_EVENT_TYPES)):
            lines.append(f'##EVENTTYPE=<ID={event_type},Description="{DECLARED_EVENT_TYPES[event_type]}">')
        for field_name, used in (('INFO', self._used_info), ('FORMAT', self._used_format)):
            lines.extend(vcf_key.header_line() for vcf_key in self.builder.key_table.keys(field_name)
                         if vcf_key.key in used)
        lines.extend(f'##{key}={value}' for key, value in self.meta_lines)
        columns = HEADER_COLUMNS + (['FORMAT'] + self.builder.samples if self.builder.samples else [])
        lines.append('\t'.join(columns))
        return lines

    def finish(self, allow_refused=False):
        """Write the VCF. Raises StudyFailedError, and writes nothing, if a record was refused."""
        if self._finished:
            return self.statistics
        self._flush()
        self._close_parts()
        try:
            if self.statistics.refused and not allow_refused:
                raise StudyFailedError(self.statistics)
            temporary_output = os.path.join(self._directory, 'output.vcf')
            with open(temporary_output, 'w') as output:
                output.write('\n'.join(self.header_lines()) + '\n')
                for name in sorted(self._parts, key=lambda part_name: (self._parts[part_name].order, part_name)):
                    with open(self._parts[name].path) as part:
                        shutil.copyfileobj(part, output)
            os.replace(temporary_output, self.output_path)
        finally:
            self._finished = True
            shutil.rmtree(self._directory, ignore_errors=True)
        return self.statistics

    def _close_parts(self):
        for part in self._parts.values():
            self._pool.close(part.path)

    def abort(self):
        self._close_parts()
        self._finished = True
        shutil.rmtree(self._directory, ignore_errors=True)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        if exc_type is not None or not self._finished:
            self.abort()
        return False
