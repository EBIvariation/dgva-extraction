"""Reference sequence and contig names: an indexed FASTA (samtools .fai) and the NCBI assembly report."""
import os
from dataclasses import dataclass
from typing import Dict, List, Optional


class ReferenceLookupError(ValueError):
    """A contig or a base cannot be found in the reference."""


class FastaIndexError(RuntimeError):
    """The .fai index doesn't describe its FASTA. Not a record refusal: the step fails, as nothing read through that
    index can be trusted."""


@dataclass(frozen=True)
class FaiEntry:
    name: str
    length: int
    offset: int
    line_bases: int
    line_width: int


def build_fai(fasta_path):
    """Write <fasta>.fai (samtools format) for an uncompressed FASTA, and return its path."""
    entries = []
    with open(fasta_path, 'rb') as handle:
        name = None
        length = offset = line_bases = line_width = 0
        position = 0
        for line in handle:
            if line.startswith(b'>'):
                if name is not None:
                    entries.append((name, length, offset, line_bases, line_width))
                name = line[1:].split()[0].decode()
                length = line_bases = line_width = 0
                offset = position + len(line)
            elif line.strip():
                bases = len(line.rstrip(b'\r\n'))
                if line_bases == 0:
                    line_bases, line_width = bases, len(line)
                length += bases
            position += len(line)
        if name is not None:
            entries.append((name, length, offset, line_bases, line_width))
    fai_path = fasta_path + '.fai'
    with open(fai_path, 'w') as fai:
        for entry in entries:
            fai.write('\t'.join(str(value) for value in entry) + '\n')
    return fai_path


def fai_entry_end(entry):
    """The byte just after the last base of a .fai entry."""
    if entry.length == 0 or entry.line_bases == 0:
        return entry.offset
    full_lines, last_line_bases = divmod(entry.length, entry.line_bases)
    return entry.offset + full_lines * entry.line_width + last_line_bases


class FastaReference:
    """Random access to an uncompressed FASTA through its .fai index (built if missing).

    An existing index is refused (FastaIndexError) when it is older than the FASTA, as after sequences were appended,
    or when it points past the end of the file. A read that returns fewer bases than asked is refused too."""

    def __init__(self, fasta_path):
        self.fasta_path = fasta_path
        fai_path = fasta_path + '.fai'
        if not os.path.exists(fai_path):
            build_fai(fasta_path)
        elif os.path.getmtime(fai_path) < os.path.getmtime(fasta_path):
            raise FastaIndexError(f'{fai_path} is older than its FASTA: remove it to have it built again')
        self.entries: Dict[str, FaiEntry] = {}
        self.names: List[str] = []
        with open(fai_path) as fai:
            for line in fai:
                name, length, offset, line_bases, line_width = line.rstrip('\n').split('\t')[:5]
                self.entries[name] = FaiEntry(name, int(length), int(offset), int(line_bases), int(line_width))
                self.names.append(name)
        fasta_size = os.path.getsize(fasta_path)
        beyond = [entry.name for entry in self.entries.values() if fai_entry_end(entry) > fasta_size]
        if beyond:
            raise FastaIndexError(f'{fai_path} places {len(beyond)} sequence(s) past the end of its FASTA '
                                  f'({", ".join(beyond[:3])}): remove it to have it built again')
        self._handle = open(fasta_path, 'rb')

    def __contains__(self, name):
        return name in self.entries

    def length(self, name):
        return self.entries[name].length

    def fetch(self, name, start, end):
        """Bases from start to end, 1-based and inclusive, upper case."""
        entry = self.entries.get(name)
        if entry is None:
            raise ReferenceLookupError(f'Sequence {name!r} is not in {self.fasta_path}')
        if start < 1 or end > entry.length or end < start:
            raise ReferenceLookupError(f'{name}:{start}-{end} is outside the sequence (length {entry.length})')
        first, last = start - 1, end - 1
        byte_start = entry.offset + (first // entry.line_bases) * entry.line_width + first % entry.line_bases
        byte_end = entry.offset + (last // entry.line_bases) * entry.line_width + last % entry.line_bases + 1
        self._handle.seek(byte_start)
        raw = self._handle.read(byte_end - byte_start)
        bases = raw.replace(b'\n', b'').replace(b'\r', b'').decode().upper()
        if len(bases) != end - start + 1:
            raise FastaIndexError(f'{name}:{start}-{end}: read {len(bases)} base(s) of {end - start + 1} from '
                                  f'{self.fasta_path}: its .fai index doesn\'t match it')
        return bases

    def close(self):
        self._handle.close()


@dataclass(frozen=True)
class Contig:
    vcf_name: str
    length: int
    order: int
    fasta_name: str


class Genome:
    """Resolves the chromosome names found in the database to the FASTA, in assembly-report order.

    A database name is matched to a FASTA sequence first as it is, then through the aliases on its assembly-report row
    (sequence name, GenBank and RefSeq accessions, UCSC name, assigned molecule), with or without a `chr` prefix. The
    bases come from that FASTA sequence.

    The VCF CHROM is the submitted name, so that the FASTA can then be renamed to the VCFs' names by eva-submission's
    rename_contigs_from_insdc_in_assembly, which matches a VCF name to the report columns in RENAMABLE_COLUMNS:
    - the database name, when it is one of those columns of the sequence's report row;
    - otherwise the row's sequence name (a database name matched through the assigned molecule or the `chr` prefix);
    - the FASTA name for a sequence the report doesn't list.
    A sequence gets one CHROM per Genome: a second database name for it takes the first one's CHROM.
    """

    REPORT_ALIAS_COLUMNS = ('Sequence-Name', 'GenBank-Accn', 'RefSeq-Accn', 'UCSC-style-name', 'Assigned-Molecule')
    RENAMABLE_COLUMNS = ('Sequence-Name', 'GenBank-Accn', 'RefSeq-Accn', 'UCSC-style-name')

    def __init__(self, fasta, assembly_report_path=None, assembly_accession=None):
        self.fasta = fasta
        self.assembly_accession = assembly_accession
        self._report_rows: List[Dict[str, str]] = []
        if assembly_report_path:
            self._report_rows = parse_assembly_report(assembly_report_path)
        self._order: Dict[str, int] = {}
        self._aliases: Dict[str, List[str]] = {}
        self._report_row_of_sequence: Dict[str, Dict[str, str]] = {}
        if self._report_rows:
            for index, row in enumerate(self._report_rows):
                aliases = [row.get(column) for column in self.REPORT_ALIAS_COLUMNS
                           if column != 'Assigned-Molecule' or row.get('Sequence-Role') == 'assembled-molecule']
                aliases = [alias for alias in aliases if alias and alias != 'na']
                fasta_name = next((alias for alias in aliases if alias in fasta), None)
                for alias in aliases:
                    self._aliases.setdefault(alias, aliases)
                if fasta_name is not None:
                    self._order.setdefault(fasta_name, index)
                    self._report_row_of_sequence.setdefault(fasta_name, row)
            next_index = len(self._report_rows)
        else:
            next_index = 0
        # Sequences of the FASTA missing from the report come after the report's, in FASTA order.
        for name in fasta.names:
            if name not in self._order:
                self._order[name] = next_index
                next_index += 1
        self._cache: Dict[str, Optional[Contig]] = {}
        self._vcf_name_of_sequence: Dict[str, str] = {}

    def contig(self, name):
        """The Contig for a database chromosome name; raises ReferenceLookupError if it can't be found."""
        if name not in self._cache:
            self._cache[name] = self._resolve(name)
        contig = self._cache[name]
        if contig is None:
            raise ReferenceLookupError(f'Chromosome {name!r} is not in the FASTA or the assembly report')
        return contig

    def _resolve(self, name):
        candidates = [name] + self._aliases.get(name, [])
        if not name.lower().startswith('chr'):
            candidates += [f'chr{name}'] + self._aliases.get(f'chr{name}', [])
        else:
            candidates += [name[3:]] + self._aliases.get(name[3:], [])
        fasta_name = next((candidate for candidate in candidates if candidate in self.fasta), None)
        if fasta_name is None:
            return None
        if fasta_name not in self._vcf_name_of_sequence:
            self._vcf_name_of_sequence[fasta_name] = self._vcf_name(name, fasta_name)
        return Contig(self._vcf_name_of_sequence[fasta_name], self.fasta.length(fasta_name), self._order[fasta_name],
                      fasta_name)

    def _vcf_name(self, database_name, fasta_name):
        row = self._report_row_of_sequence.get(fasta_name)
        if row is None:
            return fasta_name
        if database_name in (row.get(column) for column in self.RENAMABLE_COLUMNS):
            return database_name
        return row['Sequence-Name']

    ORGANELLE_LOCATIONS = frozenset({'Mitochondrion', 'Chloroplast', 'Plastid', 'Apicoplast', 'Kinetoplast'})

    def is_organelle(self, contig):
        """Whether the contig is an organelle genome (haploid), from the assembly report's
        Assigned-Molecule-Location/Type. A submitted name doesn't always say."""
        if not hasattr(self, '_organelles'):
            self._organelles = set()
            for row in self._report_rows:
                if row.get('Assigned-Molecule-Location/Type') in self.ORGANELLE_LOCATIONS:
                    self._organelles.update(alias for column in self.REPORT_ALIAS_COLUMNS
                                            for alias in [row.get(column)] if alias and alias != 'na')
        return contig.fasta_name in self._organelles

    def fetch(self, contig, start, end):
        return self.fasta.fetch(contig.fasta_name, start, end)


def parse_report_header(path):
    """The `# key: value` lines at the top of an NCBI assembly report, as a dict."""
    header = {}
    with open(path) as handle:
        for line in handle:
            if not line.startswith('#'):
                break
            key, separator, value = line.lstrip('#').partition(':')
            if separator:
                header[key.strip()] = value.strip()
    return header


def parse_assembly_report(path):
    """Rows of an NCBI assembly report, as dicts keyed by the column names of its last comment line."""
    header = None
    rows = []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip('\n')
            if line.startswith('#'):
                header = [column.strip() for column in line.lstrip('#').strip().split('\t')]
                continue
            if not line.strip() or header is None:
                continue
            rows.append(dict(zip(header, line.split('\t'))))
    return rows
