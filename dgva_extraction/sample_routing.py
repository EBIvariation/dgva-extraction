"""Samples and genotypes: which per-sample VCFs a call goes to, and its GT and CN there.

The rules (docs/vcf-representation.md, "File layout and evidence type"):

- a call with samples is written in each of its samples' VCFs;
- a call with no sample but a sampleset goes to the sampleset's pseudo-sample VCF, named after the sampleset's
  submitter ID; a call with both is written for its samples only;
- a call with neither, in a study whose other calls have one, goes to the `<study>_unspecified_samples` VCF;
- a study where no call has a sample or a sampleset keeps one calls VCF with no sample column (`AF=.`).

GT comes from the call's zygosity and the ploidy (dgva_extraction.genotype); FORMAT CN, the sample's total copy
number, from VARIANT_CALL_COPY_NUMBER. A copy number given per allele ('2,3' in nstd37: one value per copy) follows
VCF 4.4 section 5.6: one <CNV> ALT allele per distinct value with INFO CN, GT from the alleles (1/2), and FORMAT CN
their sum. INFO CN holds allele-specific copy numbers only, so a total copy number in a VCF with no sample column has
no place: the record is refused (none in the sample studies). A name that two samples share, or a pseudo-sample name
equal to a sample's, fails the study rather than being renamed.

Each per-sample VCF describes its column in a VCF 4.4 ##SAMPLE line (sample_header_value): Type Sample, Pool (a
sampleset pseudo-sample, with the sampleset's name, size, population and sex) or Placeholder
(<study>_unspecified_samples), and a Description worded as in the eva-sub-cli metadata JSON. vcf_validator allows
only letters, digits, '.', '_', '-' and '+' in an ID, so a name with other characters gets the file-name form as its
ID and keeps its exact form in SampleName.
"""
import dataclasses
import re
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional

from dgva_extraction.genotype import GenotypeError, PloidyMap, genotype
from dgva_extraction.variant_record import VariantRecord
from dgva_extraction.vcf_definitions import quote_header_text

SAMPLE = 'sample'
SAMPLESET = 'sampleset'
UNSPECIFIED = 'unspecified'
# The ##SAMPLE line's Type for each kind of sample column, and back.
SAMPLE_HEADER_KEY = 'SAMPLE'
HEADER_TYPES = {SAMPLE: 'Sample', SAMPLESET: 'Pool', UNSPECIFIED: 'Placeholder'}
SAMPLE_TYPES_OF_HEADER = {header_type: sample_type for sample_type, header_type in HEADER_TYPES.items()}
# The pool fields of a ##SAMPLE line, from metadata_samplesets.sql.
POOL_FIELDS = (('SamplesetName', 'sampleset_name'), ('SamplesetSize', 'sampleset_size'),
               ('Population', 'sampleset_population'), ('Sex', 'sampleset_sex'))


class CopyNumberError(ValueError):
    """A copy number that can't be written: not a number, or per-allele values that don't match the ploidy."""


class SampleError(RuntimeError):
    """The study's samples can't be written as agreed (a name clash, a link with no name...)."""


@dataclass(frozen=True)
class VcfSample:
    """One sample column, and so one per-sample VCF in each calls analysis."""
    name: str
    sample_type: str  # sample, sampleset or unspecified
    link_id: Optional[int]
    biosample_accession: Optional[str]
    calls: int

    COLUMNS = ('name', 'sample_type', 'link_id', 'biosample_accession', 'calls')

    def row(self):
        return {column: getattr(self, column) for column in self.COLUMNS}


def unspecified_name(study):
    return f'{study}_unspecified_samples'


def sample_description(study, name):
    return f'DGVa sample {name} of study {study}'


def pool_description(study, name, size):
    """A sampleset pseudo-sample, in the VCF and in the eva-sub-cli metadata JSON."""
    if size in (None, ''):
        pool = 'a pool of samples'
    else:
        pool = f'a pool of {int(size) if float(size).is_integer() else size} samples'
    return (f'DGVa sampleset {name} of study {study}: {pool}, not an individual. Its calls were submitted for the '
            f'sampleset without an individual sample.')


def placeholder_description(study):
    """<study>_unspecified_samples, in the VCF and in the eva-sub-cli metadata JSON."""
    return (f'DGVa study {study}: calls submitted without a sample or a sampleset. The samples they come from are not '
            f'recorded.')


def sample_header_value(study, sample: 'VcfSample', sampleset: Optional[dict] = None):
    """The value of a per-sample VCF's ##SAMPLE line: ID (the sample column), Type, the pool's fields when DGVa has
    them, and Description. `sampleset` is the sample's metadata_samplesets.sql row, for a pool."""
    header_id = file_name_part(sample.name)
    fields = [f'ID={header_id}', f'Type={HEADER_TYPES[sample.sample_type]}']
    if header_id != sample.name:
        fields.append(f'SampleName={quote_header_text(sample.name)}')
    if sample.sample_type == SAMPLESET:
        row = sampleset or {}
        fields += [f'{label}={pool_field_text(column, row[column])}' for label, column in POOL_FIELDS
                   if row.get(column) not in (None, '')]
        description = pool_description(study, sample.name, row.get('sampleset_size'))
    elif sample.sample_type == UNSPECIFIED:
        description = placeholder_description(study)
    else:
        description = sample_description(study, sample.name)
    fields.append(f'Description={quote_header_text(description)}')
    return '<' + ','.join(fields) + '>'


def pool_field_text(column, value):
    """The size as a number; the other pool fields quoted."""
    return str(int(value)) if column == 'sampleset_size' else quote_header_text(value)


def sample_type_of_header(value):
    """The sample type (sample, sampleset, unspecified) of a ##SAMPLE line written by sample_header_value."""
    match = re.search(r'[<,]Type=([^,>]*)', value)
    return SAMPLE_TYPES_OF_HEADER.get(match.group(1)) if match else None


def file_name_part(name):
    """A sample name as it appears in a file name: characters other than letters, digits, '.', '-' and '_' become
    '_'. Two names that become the same fail the study (StudySamples.from_rows)."""
    return re.sub(r'[^A-Za-z0-9._-]', '_', name)


@dataclass
class StudySamples:
    study: str
    samples: List[VcfSample]

    @classmethod
    def from_rows(cls, study, rows: Iterable[dict]):
        """Rows of study_call_samples.sql."""
        samples = []
        for row in rows:
            if row['link_type'] == UNSPECIFIED:
                if row['calls']:
                    samples.append(VcfSample(unspecified_name(study), UNSPECIFIED, None, None, int(row['calls'])))
                continue
            if not row['submitter_id']:
                raise SampleError(f'{study}: {row["link_type"]} {row["link_id"]} has no submitter ID '
                                  f'({row["calls"]} calls)')
            samples.append(VcfSample(row['submitter_id'], row['link_type'], row['link_id'],
                                     row['biosample_accession'], int(row['calls'])))
        study_samples = cls(study, samples)
        if not study_samples.has_links:
            study_samples.samples = []  # every call is unspecified: one calls VCF with AF, no sample column
        study_samples._check_names()
        return study_samples

    @property
    def has_links(self):
        return any(sample.sample_type != UNSPECIFIED for sample in self.samples)

    def _check_names(self):
        for key, what in ((lambda sample: sample.name, 'name'),
                          (lambda sample: file_name_part(sample.name).lower(), 'file name')):
            seen: Dict[str, VcfSample] = {}
            for sample in self.samples:
                other = seen.setdefault(key(sample), sample)
                if other is not sample:
                    raise SampleError(f'{self.study}: {other.sample_type} {other.link_id} and {sample.sample_type} '
                                      f'{sample.link_id} have the same {what}, {key(sample)!r}')

    def names(self):
        return [sample.name for sample in self.samples]


@dataclass
class SampleRouter:
    """Turns a call into its per-sample records: (sample name, record with that sample's GT and CN only)."""
    study_samples: StudySamples
    ploidy_map: PloidyMap
    taxonomy_id: Optional[int]
    genome: object

    def __post_init__(self):
        self._known = set(self.study_samples.names())

    def targets(self, record: VariantRecord) -> List[str]:
        if not self.study_samples.has_links:
            return []
        if record.call_samples:
            names = list(record.call_samples)
        elif record.call_samplesets:
            names = list(record.call_samplesets)
        else:
            names = [unspecified_name(self.study_samples.study)]
        unknown = [name for name in names if name not in self._known]
        if unknown:
            raise SampleError(f'{record.accession}: linked to {", ".join(unknown)}, not in the study\'s sample list')
        return sorted(set(names))

    def per_sample_records(self, record: VariantRecord):
        """[(sample name, record)] for a study with samples; [(None, record)] for one without, with INFO CN."""
        names = self.targets(record)
        total, per_allele = parse_copy_number(record.accession, record.copy_number)
        if per_allele:
            alleles = tuple(sorted(set(per_allele)))
            record = dataclasses.replace(record, allele_copy_numbers=alleles, info=dict(record.info))
        if not names:
            if total is not None and not per_allele:
                raise CopyNumberError(f'{record.accession}: total copy number {total} in a VCF with no sample '
                                      f'column: INFO CN is for allele-specific copy numbers (VCF 4.4 section 5.6)')
            return [(None, record)]
        if per_allele:
            values = {'GT': self.allele_genotype(record, per_allele, record.allele_copy_numbers), 'CN': total}
        else:
            values = {'GT': self.genotype(record)}
            if total is not None:
                values['CN'] = total
        return [(name, dataclasses.replace(record, samples={name: dict(values)}, info=dict(record.info)))
                for name in names]

    def allele_genotype(self, record, per_allele, alleles):
        """GT for allele-specific copy numbers: one allele index per copy, '/'-separated (unphased)."""
        ploidy = self._ploidy(record)
        if len(per_allele) != ploidy:
            raise CopyNumberError(f'{record.accession}: {len(per_allele)} allele copy numbers '
                                  f'({record.copy_number!r}) on a sequence of ploidy {ploidy}')
        return '/'.join(str(alleles.index(value) + 1) for value in sorted(per_allele))

    def _ploidy(self, record):
        if self.taxonomy_id is None:
            raise GenotypeError(f'{record.accession}: the assembly has no taxonomy ID, so no ploidy')
        contig = self.genome.contig(record.chromosome)
        return self.ploidy_map.ploidy(self.taxonomy_id, contig.vcf_name, self.genome.is_organelle(contig))

    def genotype(self, record):
        ploidy = self._ploidy(record)
        try:
            return genotype(record.zygosity, ploidy)
        except GenotypeError as error:
            raise GenotypeError(f'{record.accession}: {error}') from error


def parse_copy_number(accession, value):
    """(total, per-allele values) from VARIANT_CALL_COPY_NUMBER.COPY_NUMBER: '3' gives (3, ()); '2,3', one value
    per copy (VCF 4.4 section 5.6), gives (5, (2, 3)). CopyNumberError for anything else."""
    if value is None:
        return None, ()
    text = str(value)
    if ',' in text:
        per_allele = tuple(copy_number_value(accession, part.strip()) for part in text.split(','))
        if any(part is None for part in per_allele):
            raise CopyNumberError(f'{accession}: copy number {value!r} has an empty value')
        total = sum(per_allele)
        return (int(total) if float(total).is_integer() else total), per_allele
    return copy_number_value(accession, value), ()


def copy_number_value(accession, value):
    """One copy number as an int or float; CopyNumberError if the text isn't one number."""
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise CopyNumberError(f'{accession}: copy number {value!r} is not a number') from None
    if number != number or number in (float('inf'), float('-inf')):
        raise CopyNumberError(f'{accession}: copy number {value!r} is not a number')
    return int(number) if number.is_integer() else number
