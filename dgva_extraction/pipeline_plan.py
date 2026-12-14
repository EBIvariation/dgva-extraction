"""The plan of a pipeline run (ticket 23), from the study list (`list-studies`): what to download, extract and remap.

Writes four TSVs into the plan directory, read by the Nextflow pipeline (nextflow/main.nf):
- submitted.tsv: one row per study-assembly to extract (submitted placements on an assembly with an accession);
- remapped.tsv: one row per study and assembly holding remapped placements (the remappings files, never submitted);
- genomes.tsv: one row per assembly to download, submitted or remapped, with its species;
- status.tsv: what can't run at all, as the first rows of the status record (pipeline_status).
"""
import csv
import os
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Set

HUMAN_TAXONOMY_ID = '9606'
SPECIES_GROUPS = ('all', 'human', 'non-human')
# Above this many submitted placements a study-assembly gets the pipeline's `large` resources.
LARGE_STUDY_PLACEMENTS = 1_000_000

SUBMITTED_COLUMNS = ['study', 'assembly', 'species', 'taxonomy_id', 'submitted_placements', 'size']
REMAPPED_COLUMNS = ['study', 'assembly', 'species', 'remapped_placements']
GENOME_COLUMNS = ['assembly', 'species']
STATUS_COLUMNS = ['study', 'assembly', 'step', 'state', 'cause', 'detail']


def _count(row, column):
    return int(row.get(column) or 0)


def has_assembly_accession(assembly):
    return bool(assembly) and assembly.startswith(('GCA_', 'GCF_'))


@dataclass
class RunPlan:
    submitted: List[Dict[str, str]]
    remapped: List[Dict[str, str]]
    genomes: List[Dict[str, str]]
    status: List[Dict[str, str]]

    @classmethod
    def from_study_list(cls, rows: Iterable[Dict[str, str]], species_group='all',
                        studies: Optional[Set[str]] = None):
        if species_group not in SPECIES_GROUPS:
            raise ValueError(f'species group {species_group!r} is not one of {", ".join(SPECIES_GROUPS)}')
        submitted, remapped, status = [], [], []
        genomes: Dict[str, str] = {}
        rows_by_study: Dict[str, List[Dict[str, str]]] = {}
        for row in rows:
            rows_by_study.setdefault(row['study_accession'], []).append(row)
        for study in sorted(rows_by_study):
            if studies is not None and study not in studies:
                continue
            study_rows = rows_by_study[study]
            if not cls._in_species_group(study_rows, species_group):
                continue
            if not any(_count(row, 'submitted_placements') for row in study_rows):
                status.append(cls._status(study, '', 'not_submittable', 'no submitted placements'))
            for row in study_rows:
                assembly = row.get('assembly_accession') or ''
                species = row.get('assembly_species') or ''
                if _count(row, 'submitted_placements'):
                    if not has_assembly_accession(assembly):
                        status.append(cls._status(study, assembly, 'not_submittable', 'no assembly accession'))
                    elif not species:
                        status.append(cls._status(study, assembly, 'failed', 'no species for the assembly'))
                    else:
                        placements = _count(row, 'submitted_placements')
                        submitted.append({
                            'study': study, 'assembly': assembly, 'species': species,
                            'taxonomy_id': row.get('assembly_taxonomy_id') or '',
                            'submitted_placements': str(placements),
                            'size': 'large' if placements > LARGE_STUDY_PLACEMENTS else 'small'})
                        genomes[assembly] = species
                if _count(row, 'remapped_placements') and has_assembly_accession(assembly) and species:
                    remapped.append({'study': study, 'assembly': assembly, 'species': species,
                                     'remapped_placements': str(_count(row, 'remapped_placements'))})
                    genomes[assembly] = species
        # Largest first, so that they don't finish last.
        submitted.sort(key=lambda item: (-int(item['submitted_placements']), item['study'], item['assembly']))
        genome_rows = [{'assembly': assembly, 'species': species} for assembly, species in sorted(genomes.items())]
        return cls(submitted, remapped, genome_rows, status)

    @staticmethod
    def _in_species_group(study_rows, species_group):
        if species_group == 'all':
            return True
        taxonomies = {row.get('assembly_taxonomy_id') for row in study_rows if _count(row, 'submitted_placements')}
        is_human = HUMAN_TAXONOMY_ID in taxonomies
        return is_human if species_group == 'human' else not is_human

    @staticmethod
    def _status(study, assembly, state, cause):
        return {'study': study, 'assembly': assembly, 'step': 'plan', 'state': state, 'cause': cause, 'detail': ''}

    def write(self, directory):
        os.makedirs(directory, exist_ok=True)
        for name, columns, rows in (('submitted.tsv', SUBMITTED_COLUMNS, self.submitted),
                                    ('remapped.tsv', REMAPPED_COLUMNS, self.remapped),
                                    ('genomes.tsv', GENOME_COLUMNS, self.genomes),
                                    ('status.tsv', STATUS_COLUMNS, self.status)):
            with open(os.path.join(directory, name), 'w', newline='') as handle:
                writer = csv.DictWriter(handle, columns, delimiter='\t', lineterminator='\n')
                writer.writeheader()
                writer.writerows(rows)

    def summary(self):
        studies = {row['study'] for row in self.submitted}
        return (f'{len(studies)} studies, {len(self.submitted)} study-assemblies to extract, '
                f'{len({row["study"] for row in self.remapped})} studies with remapped placements, '
                f'{len(self.genomes)} assemblies to download, {len(self.status)} rows that cannot run')


def read_study_list(path):
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def read_study_accessions(path):
    """Study accessions, one per line (or the first column of a TSV); # starts a comment."""
    accessions = set()
    with open(path) as handle:
        for line in handle:
            line = line.split('#', 1)[0].strip()
            if line:
                accessions.add(line.split()[0])
    return accessions
