"""eva-sub-cli metadata JSON for one study.

Built from the files `extract` wrote for the study (its VCFs and their ##DGVa_* header lines, `<study>.samples.tsv`)
and from the DGVa database, a few queries per table (sql/metadata_*.sql). The rules are in
docs/vcf-representation.md ("Metadata JSON"):

- project: a new EVA project per study; an existing BioProject is a peer project;
- submitterDetails: the study's DGVa contacts, submitter first, kept as they are (missing values left empty);
- analyses: per submitted assembly, one regions analysis and one calls analysis per calling experiment
  description;
- samples: every VCF sample; a BioSample accession where a link gives one (dgva_extraction.biosample_lookup),
  otherwise a bioSampleObject; pseudo-samples say they are not individuals. Every sample is also listed in the regions analyses,
  which need one (eva-sub-cli doesn't compare the sample names of an allele_frequency analysis).

What eva-sub-cli can't hold is listed in `<study>.metadata_losses.tsv`, for the DGVa JSON.
"""
import csv
import json
import os
import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Set

from dgva_extraction.biosample_lookup import BioSampleLookup
from dgva_extraction.experiment_descriptions import (CALLING_TYPES, CALLS_DESCRIPTION_KEY, VALUE_SEPARATOR,
                                                    Descriptions, description_sort_key)
from dgva_extraction.reference_genome import parse_report_header
from dgva_extraction.sample_routing import (SAMPLE, SAMPLE_HEADER_KEY, SAMPLESET, placeholder_description,
                                            pool_description, sample_type_of_header, unspecified_name)
from dgva_extraction.study_reader import REMAPPED, REMAPPED_FILE_PART

SCHEMA_URL = 'https://raw.githubusercontent.com/EBIvariation/eva-sub-cli/refs/tags/v0.7.1/eva_sub_cli/etc/eva_schema.json'
# eva-sub-cli compares the text with whitespace collapsed and case ignored (semantic_metadata.DATA_ACCESS_STATEMENT).
DATA_ACCESS_STATEMENT = (
    'To the best of my knowledge, the data being submitted are not subject to any restrictions that prohibit their '
    'open sharing and are submitted in compliance with applicable national and international access and '
    'benefit-sharing obligations, in accordance with the EMBL-EBI Terms of Use '
    '(https://www.ebi.ac.uk/about/terms-of-use/).')
NOT_PROVIDED = 'not provided'
PROJECT_ACCESSION = re.compile(r'^PRJ(E|D|N)[A-Z][0-9]+$')
EMAIL = re.compile(r'^[^@\s]+@[^@\s]+\.[^@\s]+$')
# eva-sub-cli's schema requires an address in 'email' (format "email"): a contact with none, or with one that isn't an
# address, gets this placeholder.
PLACEHOLDER_EMAIL = 'noreply@example.com'
TITLE_LENGTH = (20, 250)
DESCRIPTION_LENGTH = (20, 4000)

# eva-sub-cli's fixed experimentType list, from DGVa's method type (and analysis type for sequencing). Lossy: the
# mapping is in docs/vcf-representation.md and each analysis keeps its DGVa method in its description.
ARRAY_METHODS = {'Oligo aCGH', 'SNP array', 'BAC aCGH', 'ROMA'}
CURATION_METHODS = {'Merging', 'Curated', 'Multiple', 'Not provided'}
WHOLE_GENOME_SEQUENCING = 'Whole genome sequencing'
GENOTYPING_BY_SEQUENCING = 'Genotyping by sequencing'
GENOTYPING_BY_ARRAY = 'Genotyping by array'
CURATION = 'Curation'

# DGVa values that stand for no value.
PLACEHOLDERS = {'not reported', 'not provided', 'unknown', 'none'}
SEX_VALUES = {'male': 'male', 'female': 'female', 'unknown': NOT_PROVIDED}


class MetadataError(RuntimeError):
    """The metadata can't be built as agreed (no VCF, a study missing from the database...)."""


class RefSeqOnlyAssembly(MetadataError):
    """An assembly with no GenBank (GCA) counterpart: eva-sub-cli can't validate its VCFs (docs/edge-cases.md,
    section 1e). How to submit them is an open decision; their VCFs are left out of the metadata."""


# --- The study's files ---

@dataclass
class VcfFile:
    path: str
    assembly: str
    records: str  # 'regions' or 'calls'
    description: Optional[str] = None
    sample: Optional[str] = None
    sample_type: Optional[str] = None
    columns: List[str] = field(default_factory=list)
    chromosomes: Set[str] = field(default_factory=set)

    @property
    def file_name(self):
        return os.path.basename(self.path)


def read_vcf(path) -> VcfFile:
    """The ##DGVa_* and ##SAMPLE header lines, the sample columns and the chromosomes of a VCF written by `extract`."""
    meta = {}
    sample_type = None
    columns = []
    chromosomes = set()
    with open(path) as handle:
        for line in handle:
            if line.startswith('##'):
                key, _, value = line[2:].rstrip('\n').partition('=')
                if key == SAMPLE_HEADER_KEY:
                    sample_type = sample_type_of_header(value)
                # A structured line (the experiment descriptions) describes, it isn't one value per file.
                elif key.startswith('DGVa_') and not value.startswith('<'):
                    meta[key] = value
            elif line.startswith('#CHROM'):
                columns = line.rstrip('\n').split('\t')[9:]
            else:
                chromosomes.add(line.split('\t', 1)[0])
    if 'DGVa_assembly' not in meta or 'DGVa_records' not in meta:
        raise MetadataError(f'{path} has no ##DGVa_assembly or ##DGVa_records line: not written by extract')
    if meta.get('DGVa_placements') == REMAPPED:
        raise MetadataError(f'{path} holds DGVa\'s remapped placements: never submitted (decision D3)')
    return VcfFile(path, meta['DGVa_assembly'], meta['DGVa_records'], meta.get(CALLS_DESCRIPTION_KEY),
                   # the sample's exact name is its column: the ##SAMPLE ID may be in its file-name form
                   columns[0] if sample_type and columns else None, sample_type, columns, chromosomes)


def study_vcfs(study, directory) -> List[VcfFile]:
    # The remappings files (docs/remappings.md) are never submitted: left out by name, and refused by read_vcf.
    paths = sorted(os.path.join(directory, name) for name in os.listdir(directory)
                   if name.startswith(f'{study}_') and name.endswith('.vcf') and REMAPPED_FILE_PART not in name)
    if not paths:
        raise MetadataError(f'No VCF of {study} in {directory}: run extract first')
    return [read_vcf(path) for path in paths]


def read_sample_links(path) -> Dict[str, dict]:
    """`<study>.samples.tsv` (written by extract): the DGVa ID of each VCF sample, by name."""
    if not os.path.exists(path):
        return {}
    with open(path) as handle:
        return {row['name']: row for row in csv.DictReader(handle, delimiter='\t')}


# --- The assembly ---

@dataclass
class Assembly:
    accession: str
    insdc_accession: str
    name: str
    taxonomy_id: Optional[int]
    report_path: str
    fasta_path: str

    @classmethod
    def from_report(cls, accession, report_path, fasta_path):
        header = parse_report_header(report_path)
        insdc = header.get('GenBank assembly accession', '').split(' ')[0]
        if accession.startswith('GCA_'):
            insdc = accession
        if not insdc.startswith('GCA_'):
            raise RefSeqOnlyAssembly(f'{report_path}: no GenBank (GCA) accession for {accession}')
        taxonomy = header.get('Taxid')
        return cls(accession, insdc, header.get('Assembly name', accession),
                   int(taxonomy) if taxonomy and taxonomy.isdigit() else None, report_path, fasta_path)


def write_reference_subset(fasta_path, names: Iterable[str], output_path):
    """Copy the named sequences of an indexed FASTA, as they are, to a new FASTA (eva-sub-cli's INSDC check of a
    whole genome takes an hour or more: docs/edge-cases.md, section 1f). Returns the names not found."""
    from dgva_extraction.reference_genome import FastaReference, build_fai
    reference = FastaReference(fasta_path)
    missing = []
    try:
        with open(fasta_path, 'rb') as source, open(output_path, 'wb') as output:
            for name in reference.names:
                if name not in names:
                    continue
                entry = reference.entries[name]
                output.write(f'>{name}\n'.encode())
                if entry.length:
                    last = entry.length - 1
                    end = entry.offset + (last // entry.line_bases) * entry.line_width + last % entry.line_bases + 1
                    source.seek(entry.offset)
                    output.write(source.read(end - entry.offset) + b'\n')
            missing = sorted(set(names) - set(reference.names))
    finally:
        reference.close()
    build_fai(output_path)
    return missing


# --- The database rows ---

@dataclass
class StudyMetadataRows:
    study: dict
    contacts: List[dict]
    organisms: List[dict]
    publications: List[dict]
    experiment_links: List[dict]
    samples: List[dict]
    sample_links: List[dict]
    samplesets: List[dict]
    sampleset_phenotypes: List[dict]
    descriptions: Descriptions

    QUERIES = ('metadata_study', 'metadata_contacts', 'metadata_organisms', 'metadata_publications',
               'metadata_experiment_links', 'metadata_samples', 'metadata_sample_links', 'metadata_samplesets',
               'metadata_sampleset_phenotypes')

    @classmethod
    def read(cls, database, study):
        rows = {name: list(database.stream(name, {'study': study})) for name in cls.QUERIES}
        if not rows['metadata_study']:
            raise MetadataError(f'{study} is not in DGVA_STUDY')
        return cls(rows['metadata_study'][0], rows['metadata_contacts'], rows['metadata_organisms'],
                   rows['metadata_publications'], rows['metadata_experiment_links'], rows['metadata_samples'],
                   rows['metadata_sample_links'], rows['metadata_samplesets'], rows['metadata_sampleset_phenotypes'],
                   Descriptions.from_rows(database.stream('study_experiments', {'study': study})))


# --- The JSON ---

@dataclass
class Loss:
    """Something DGVa has that the eva-sub-cli metadata can't hold, or holds in a lossy way (input for the DGVa JSON)."""
    section: str
    item: str
    detail: str

    COLUMNS = ('study', 'section', 'item', 'detail')


def _text(value):
    """A BioSamples characteristic value."""
    return [{'text': str(value).strip()}]


def _clip(text, minimum, maximum, filler):
    text = (text or '').strip()
    if len(text) < minimum:
        text = f'{text} {filler}'.strip()
    return text[:maximum]


def experiment_type(method_types: Iterable[str], analysis_types: Iterable[str]):
    """eva-sub-cli experimentType of a calling description, and whether the mapping loses information."""
    types = set()
    for method in method_types:
        if method == 'Sequencing':
            types.add(GENOTYPING_BY_SEQUENCING if set(analysis_types) == {'Genotyping'} else WHOLE_GENOME_SEQUENCING)
        elif method in ARRAY_METHODS:
            types.add(GENOTYPING_BY_ARRAY)
        else:
            types.add(CURATION)
    if len(types) == 1:
        chosen = types.pop()
        exact = chosen != CURATION or set(method_types) <= CURATION_METHODS
        return chosen, exact
    return CURATION, False


class MetadataBuilder:
    def __init__(self, study: str, rows: StudyMetadataRows, files: List[VcfFile], assemblies: Dict[str, Assembly],
                 sample_links: Dict[str, dict], lookup: BioSampleLookup, reference_fasta: Dict[str, str]):
        self.study = study
        self.rows = rows
        self.files = files
        self.assemblies = assemblies
        self.sample_links = sample_links
        self.lookup = lookup
        self.reference_fasta = reference_fasta  # assembly -> FASTA file name in the submission
        self.losses: List[Loss] = []
        self.display_name = (rows.study.get('display_name') or study).strip()

    def lose(self, section, item, detail):
        self.losses.append(Loss(section, item, detail))

    def build(self) -> dict:
        analyses = self.analyses()
        metadata = {
            '$schema': SCHEMA_URL,
            'submitterDetails': self.submitter_details(),
            'project': self.project(),
            'analysis': [analysis for analysis, _ in analyses.values()],
            'sample': self.samples(analyses),
            'files': [{'analysisAlias': self.alias_of(vcf), 'fileName': vcf.file_name} for vcf in self.files],
            'statements': [{'statement': DATA_ACCESS_STATEMENT, 'acknowledgement': True}],
        }
        self.record_unread_losses()
        return metadata

    # Submitters

    def submitter_details(self):
        if not self.rows.contacts:
            raise MetadataError(f'{self.study} has no contact in STUDY_CONTACT: submitterDetails can\'t be written')
        affiliations = [row['affiliation_name'] for row in self.rows.contacts if row['affiliation_name']]
        submitters = []
        seen = set()
        for row in self.rows.contacts:
            email = (row['contact_email'] or '').strip()
            if email and not EMAIL.match(email):
                self.lose('submitterDetails', f'{row["contact_role"]} contact {row["study_contact_id"]}',
                          f'email {email!r} is not an address: replaced by {PLACEHOLDER_EMAIL}')
                email = ''
            key = ((row['first_name'] or '').strip().lower(), (row['last_name'] or '').strip().lower(), email.lower())
            if key in seen:
                continue
            seen.add(key)
            missing = [name for name, value in (('first name', row['first_name']), ('last name', row['last_name']),
                                                ('affiliation', row['affiliation_name'])) if not value]
            if missing:
                self.lose('submitterDetails', f'{row["contact_role"]} contact {row["study_contact_id"]}',
                          f'no {", ".join(missing)}: left empty (partial contacts kept, decided 2026-12-04)')
            if not (row['contact_email'] or '').strip():
                self.lose('submitterDetails', f'{row["contact_role"]} contact {row["study_contact_id"]}',
                          f'no email: replaced by {PLACEHOLDER_EMAIL}')
            submitter = {
                'lastName': (row['last_name'] or '').strip(),
                'firstName': (row['first_name'] or '').strip(),
                'email': email or PLACEHOLDER_EMAIL,
                # DGVa has no laboratory: the affiliation stands for both.
                'laboratory': (row['affiliation_name'] or '').strip(),
                'centre': (row['affiliation_name'] or '').strip(),
            }
            if row['contact_phone']:
                submitter['telephone'] = row['contact_phone'].strip()
            if row['affiliation_address']:
                submitter['address'] = row['affiliation_address'].strip()
            submitters.append(submitter)
        if not affiliations:
            self.lose('project', 'centre', 'no contact has an affiliation: centre left empty')
        return submitters

    # Project

    def project(self):
        study = self.rows.study
        type_description = (study.get('study_type_description') or '').strip().rstrip('.')
        type_text = study['study_type'] + (f' ({type_description})' if type_description else '')
        provenance = f'Migrated from DGVa study {self.study}, study type {type_text}.'
        description = (study.get('study_description') or '').strip()
        room = DESCRIPTION_LENGTH[1] - len(provenance) - 2
        if len(description) > room:
            self.lose('project', 'description', f'study description cut to {room} characters')
            description = description[:room]
        project = {
            'title': _clip(f'{self.display_name} (DGVa study {self.study})', *TITLE_LENGTH, filler=''),
            'description': f'{description}\n\n{provenance}' if description else provenance,
            'taxId': self.project_taxonomy(),
            'centre': next((row['affiliation_name'].strip() for row in self.rows.contacts if row['affiliation_name']),
                           ''),
        }
        publications = [f'PubMed:{row["pubmed_id"]}' for row in self.rows.publications]
        if publications:
            project['publications'] = publications
        bioproject = (study.get('bioproject_accession') or '').strip()
        if bioproject:
            if PROJECT_ACCESSION.match(bioproject):
                # A new EVA project; the existing BioProject is a peer.
                project['peerProjects'] = [bioproject]
            else:
                self.lose('project', 'BIOPROJECT_ACCESSION', f'{bioproject!r} is not a project accession')
        links = [f'DGVA:{self.study}']
        if study.get('study_url'):
            links.append(f'{study["study_url"].strip()}|DGVa study URL')
        for column, database in (('dbgap_id', 'dbGaP'), ('ega_id', 'EGA')):
            if study.get(column):
                links.append(f'{database}:{study[column].strip()}')
        project['links'] = links
        return project

    def project_taxonomy(self):
        """One STUDY_ORGANISM: it. Otherwise the taxonomy of the study's assemblies if they share one; otherwise the
        one with the most VCF files."""
        organisms = [row['taxonomy_id'] for row in self.rows.organisms]
        if len(organisms) == 1:
            return int(organisms[0])
        per_file = Counter(self.assemblies[vcf.assembly].taxonomy_id for vcf in self.files
                           if self.assemblies[vcf.assembly].taxonomy_id)
        if not per_file:
            raise MetadataError(f'{self.study}: no organism in STUDY_ORGANISM and none in the assembly reports')
        chosen = sorted(per_file.items(), key=lambda item: (-item[1], item[0]))[0][0]
        if organisms:
            self.lose('project', 'taxId', f'{len(organisms)} organisms in STUDY_ORGANISM '
                                          f'({", ".join(str(value) for value in organisms)}); the project has {chosen}')
        return int(chosen)

    # Analyses

    def alias_of(self, vcf: VcfFile):
        if vcf.records == 'regions':
            return f'{self.study}_{vcf.assembly}_regions'
        return f'{self.study}_{vcf.assembly}_{vcf.description}_calls'

    def analyses(self) -> Dict[str, tuple]:
        """alias -> (analysis JSON, files) in a stable order: assembly, regions first, then descriptions."""
        groups = defaultdict(list)
        for vcf in self.files:
            if vcf.records == 'calls' and not vcf.description:
                raise MetadataError(f'{vcf.path} has no ##{CALLS_DESCRIPTION_KEY} line')
            groups[self.alias_of(vcf)].append(vcf)
        order = sorted(groups, key=lambda alias: (groups[alias][0].assembly, groups[alias][0].records != 'regions',
                                                  description_sort_key(groups[alias][0].description or 'D0')))
        return {alias: (self.analysis(alias, groups[alias]), groups[alias]) for alias in order}

    def analysis(self, alias, vcfs: List[VcfFile]):
        first = vcfs[0]
        assembly = self.assemblies[first.assembly]
        describe = self._regions_analysis if first.records == 'regions' else self._calls_analysis
        title, description, experiment, platforms, software, links = describe(alias, first, assembly)
        evidence = 'genotype' if any(vcf.columns for vcf in vcfs) else 'allele_frequency'
        analysis = {
            'analysisTitle': title,
            'analysisAlias': alias,
            'description': description,
            'experimentType': experiment,
            'referenceGenome': assembly.insdc_accession,
            'evidenceType': evidence,
            'referenceFasta': self.reference_fasta[first.assembly],
            'assemblyReport': os.path.basename(assembly.report_path),
        }
        for key, value in (('platform', ', '.join(platforms)), ('software', software), ('links', links)):
            if value:
                analysis[key] = value
        return analysis

    def _regions_analysis(self, alias, first, assembly):
        """(title, description, experiment type, platforms, software, links) of a regions analysis."""
        on = f'{assembly.name} ({assembly.accession})'
        title = f'{self.display_name}: variant regions on {assembly.name}'
        description = (f'Variant regions of DGVa study {self.study} ({self.display_name}) on {on}, migrated '
                       f'from DGVa. Regions group the calls of the study, or were submitted as such.')
        self.lose('analysis', alias, 'regions analysis: experimentType Curation (regions aggregate the study\'s '
                                     'calls; their experiments are in the calls analyses)')
        return title, description, CURATION, [], [], []

    def _calls_analysis(self, alias, first, assembly):
        """(title, description, experiment type, platforms, software, links) of a calls analysis: its experiments'
        merged description."""
        on = f'{assembly.name} ({assembly.accession})'
        experiments = [item for item in self.rows.descriptions.experiments.values()
                       if self.rows.descriptions.description_of[item.experiment_id] == first.description
                       and item.experiment_type in CALLING_TYPES]
        if not experiments:
            raise MetadataError(f'{self.study}: description {first.description} has no calling experiment')
        parts = defaultdict(set)
        for item in experiments:
            for part, values in item.parts.items():
                parts[part] |= values
        experiment, exact = experiment_type(parts['method_type'], parts['analysis_type'])
        if not exact:
            self.lose('analysis', alias, f'experimentType {experiment} for method '
                                         f'{", ".join(sorted(parts["method_type"]))} and analysis '
                                         f'{", ".join(sorted(parts["analysis_type"]))}')
        platforms = sorted(value for value in parts['platform_name'] if value.lower() not in PLACEHOLDERS)
        software = sorted(parts['detection_method'])
        submitter_ids = ', '.join(str(item.submitter_id) for item in sorted(experiments, key=lambda e: e.submitter_id))
        details = '; '.join(f'{label} {VALUE_SEPARATOR.join(sorted(parts[part]))}'
                            for label, part in (('method', 'method_type'), ('analysis', 'analysis_type'),
                                                ('detection', 'detection_method'), ('platform', 'platform_name'))
                            if parts[part])
        title = f'{self.display_name}: {first.description} calls on {assembly.name}'
        description = (f'Variant calls of DGVa study {self.study} ({self.display_name}) on {on}, migrated from '
                       f'DGVa. {experiments[0].experiment_type} experiment description {first.description} '
                       f'(submitter experiment IDs {submitter_ids}): {details}.')
        return title, description, experiment, platforms, software, self.experiment_links(
            {item.experiment_id for item in experiments})

    def experiment_links(self, experiment_ids):
        links = []
        for row in self.rows.experiment_links:
            if row['experiment_id'] not in experiment_ids:
                continue
            if row['url']:
                link = f'{row["url"].strip()}|DGVa experiment link'
            else:
                link = f'{row["external_db_name"]}:{row["external_db_id"]}'
            if link not in links:
                links.append(link)
        return links

    # Samples

    def samples(self, analyses) -> List[dict]:
        aliases_of = defaultdict(set)
        type_of = {}
        for alias, (analysis, vcfs) in analyses.items():
            for vcf in vcfs:
                for name in vcf.columns:
                    aliases_of[name].add(alias)
                    type_of[name] = vcf.sample_type or SAMPLE
        # Analyses with no sample column (regions, a study's single calls VCF) list every sample, or the study-level
        # pseudo-sample when the study has none.
        without_columns = [alias for alias, (analysis, vcfs) in analyses.items()
                           if not any(vcf.columns for vcf in vcfs)]
        entries = []
        samples_by_id = {row['sample_id']: row for row in self.rows.samples}
        links_by_id = defaultdict(list)
        for row in self.rows.sample_links:
            links_by_id[row['sample_id']].append((row['external_db_name'], row['external_db_id']))
        samplesets_by_id = {row['sampleset_id']: row for row in self.rows.samplesets}
        for name in sorted(aliases_of):
            aliases = sorted(aliases_of[name] | set(without_columns), key=list(analyses).index)
            link = self.sample_links.get(name, {})
            link_id = int(link['link_id']) if link.get('link_id') else None
            entry_for = {
                SAMPLE: lambda: self.real_sample(name, aliases, samples_by_id.get(link_id), links_by_id[link_id]),
                SAMPLESET: lambda: self.pseudo_sample(name, aliases, self.sampleset_characteristics(
                    name, samplesets_by_id.get(link_id))),
            }
            entries.append(entry_for.get(type_of[name], lambda: self.pseudo_sample(
                name, aliases, self.unspecified_characteristics()))())
        if not entries:
            name = unspecified_name(self.study)
            entries.append({'analysisAlias': list(analyses),
                            'bioSampleObject': self.biosample_object(name, self.unspecified_characteristics(
                                study_level=True))})
        unused = len(self.rows.samples) - sum(1 for name in aliases_of if type_of[name] == SAMPLE)
        if unused > 0:
            self.lose('sample', 'DGVA_SAMPLE', f'{unused} of the study\'s {len(self.rows.samples)} samples are in no '
                                               f'VCF (no call of theirs on these assemblies): not listed')
        return entries

    def real_sample(self, name, aliases, row, links):
        match = self.lookup.for_links(links)
        if match.accession:
            return {'analysisAlias': aliases, 'sampleInVCF': name, 'bioSampleAccession': match.accession}
        if row is None:
            raise MetadataError(f'{self.study}: VCF sample {name!r} is not in DGVA_SAMPLE (see {self.study}.samples.tsv)')
        taxonomy, species = self.taxonomy(row.get('subject_taxonomy_id'), row.get('subject_species'))
        characteristics = {
            'title': _text(f'Sample {name} of DGVa study {self.study}'),
            'description': _text(f'Sample {name} of DGVa study {self.study} ({self.display_name}), submitted to '
                                 f'DGVa without a BioSample.'),
            **self.organism(taxonomy, species),
        }
        optional = [
            ('subject id', row.get('submitter_subject_id')),
            ('sex', SEX_VALUES.get((row.get('subject_sex') or '').lower(), row.get('subject_sex'))),
            ('population', row.get('subject_population')),
            ('age', f'{row["subject_age"]} {row.get("subject_age_units") or ""}'.strip()
             if row.get('subject_age') is not None else None),
            ('cell type', row.get('sample_cell_type')),
            ('karyotype', row.get('sample_karyotype')),
        ]
        for database, value in links:
            optional.append((f'{database} ID', value))
        for key, value in optional:
            if value not in (None, ''):
                characteristics.setdefault(key, _text(value))
        if links and match.rule not in ('no_link',):
            self.lose('sample', name, f'no BioSample found ({match.rule}): new bioSampleObject')
        return {'analysisAlias': aliases, 'sampleInVCF': name,
                'bioSampleObject': self.biosample_object(f'{self.study}_{name}', characteristics)}

    def pseudo_sample(self, name, aliases, characteristics):
        return {'analysisAlias': aliases, 'sampleInVCF': name,
                'bioSampleObject': self.biosample_object(f'{self.study}_{name}', characteristics)}

    def sampleset_characteristics(self, name, row):
        if row is None:
            raise MetadataError(f'{self.study}: VCF sampleset {name!r} is not in DGVA_SAMPLESET')
        size = row.get('sampleset_size')
        taxonomy_id = row.get('taxonomy_id') if row.get('taxonomy_count') == 1 else None
        taxonomy, species = self.taxonomy(taxonomy_id, None)
        characteristics = {
            'title': _text(f'Pseudo-sample for DGVa sampleset {name} of study {self.study}'),
            'description': _text(pool_description(self.study, name, size)),
            **self.organism(taxonomy, species),
        }
        for key, column in (('sampleset name', 'sampleset_name'), ('sampleset size', 'sampleset_size'),
                            ('sampleset type', 'sampleset_type'), ('sex', 'sampleset_sex'),
                            ('population', 'sampleset_population'), ('sampleset description', 'sampleset_description')):
            if row.get(column) not in (None, ''):
                characteristics[key] = _text(row[column])
        phenotypes = [item['sampleset_pheno_description'].strip() for item in self.rows.sampleset_phenotypes
                      if item['sampleset_id'] == row['sampleset_id'] and item['sampleset_pheno_description']]
        if phenotypes:
            characteristics['phenotype'] = [{'text': value} for value in phenotypes]
        return characteristics

    def unspecified_characteristics(self, study_level=False):
        taxonomy, species = self.taxonomy(None, None)
        description = placeholder_description(self.study)
        if study_level:
            description = (f'DGVa study {self.study}: no call has a sample or a sampleset. Stands for the study\'s '
                           f'unrecorded samples; not an individual.')
        return {'title': _text(f'Pseudo-sample for the unspecified samples of DGVa study {self.study}'),
                'description': _text(description), **self.organism(taxonomy, species)}

    def taxonomy(self, taxonomy_id, species):
        """A sample's taxonomy, the study's when it has none of its own."""
        if taxonomy_id:
            if not species:
                species = next((row['species_latin_name'] for row in self.rows.organisms
                                if row['taxonomy_id'] == taxonomy_id), None)
            return int(taxonomy_id), species
        project_taxonomy = self.project_taxonomy()
        species = next((row['species_latin_name'] for row in self.rows.organisms
                        if row['taxonomy_id'] == project_taxonomy), None)
        return project_taxonomy, species

    @staticmethod
    def organism(taxonomy, species):
        values = {'taxId': _text(taxonomy)}
        if species:
            values['scientificName'] = _text(species)
            values['species'] = _text(species)
        return values

    @staticmethod
    def biosample_object(name, characteristics):
        characteristics = dict(characteristics)
        # ERC000011 requires both; DGVa has neither, and 'not provided' is accepted.
        characteristics.setdefault('collection date', _text(NOT_PROVIDED))
        characteristics.setdefault('geographic location (country and/or sea)', _text(NOT_PROVIDED))
        return {'name': name, 'characteristics': characteristics}

    def record_unread_losses(self):
        study = self.rows.study
        if study.get('hold_date'):
            self.lose('project', 'HOLD_DATE', f'{study["hold_date"]:%Y-%m-%d} (past): not written')
        self.lose('sample', 'phenotypes', 'SUBJECT_PHENOTYPE and SUBJECT_PHENOTYPE_DESCRIPTION are not written')


def write_losses(path, study, losses: List[Loss]):
    with open(path, 'w') as handle:
        handle.write('\t'.join(Loss.COLUMNS) + '\n')
        for loss in losses:
            handle.write('\t'.join([study, loss.section, loss.item, loss.detail.replace('\t', ' ')]) + '\n')


def write_json(path, metadata):
    with open(path, 'w') as handle:
        json.dump(metadata, handle, indent=2)
        handle.write('\n')
