"""Experiment descriptions (docs/vcf-representation.md, "File layout and evidence type").

DGVa experiments are merged per study when their whole description is identical: type, method type, analysis type,
detection method and platforms. Each merged description gets an ID (D1, D2... for discovery, V1... for validation,
G1... for genotyping). The calls are split into one EVA calls analysis per discovery or genotyping description and
submitted assembly, and each validation result is written as VALIDATION_RESULT=<description ID>:<result>.

Each call carries its description ID (INFO EXPERIMENT_DESCRIPTION). A calls VCF describes its own description and
the validation descriptions its records name, one ##DGVa_experiment_description=<ID=...> line each
(docs/vcf-representation.md, "Experiment descriptions in the calls VCF"). The metadata JSON and the DGVa JSON
describe them with the same fields, and the three join several values with VALUE_SEPARATOR.
"""
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, Iterable, List


# Prefix of a merged experiment description's ID, per experiment type.
DESCRIPTION_PREFIXES = {'Discovery': 'D', 'Validation': 'V', 'Genotyping': 'G'}
DESCRIPTION_PARTS = ('method_type', 'analysis_type', 'detection_method', 'platform_name')
# Experiment types whose calls make calls analyses (validation experiments validate calls found by others).
CALLING_TYPES = ('Discovery', 'Genotyping')
# Joins several values of one part (several platforms). Platform names and detection methods hold commas and
# semicolons; no value in DGVa holds a '|'.
VALUE_SEPARATOR = ' | '
# The VCF header line's field for each part.
HEADER_FIELDS = (('MethodType', 'method_type'), ('AnalysisType', 'analysis_type'),
                 ('DetectionMethod', 'detection_method'), ('Platform', 'platform_name'))
# The calls VCF header keys: the file's own description, and the structured line of each description of the study.
CALLS_DESCRIPTION_KEY = 'DGVa_calls_experiment_description'
DESCRIPTION_KEY = 'DGVa_experiment_description'


@dataclass
class Experiment:
    experiment_id: int
    study: str
    submitter_id: int
    experiment_type: str
    has_calls: bool
    parts: Dict[str, set] = field(default_factory=lambda: {part: set() for part in DESCRIPTION_PARTS})

    @property
    def signature(self):
        return (self.experiment_type,) + tuple(tuple(sorted(self.parts[part])) for part in DESCRIPTION_PARTS)


@dataclass
class MergedDescription:
    """One merged experiment description: the parts of all its experiments, and their submitter IDs."""
    description_id: str
    experiment_type: str
    parts: Dict[str, List[str]]
    submitter_ids: List[int]
    has_calls: bool

    def text(self, part):
        """The part's values joined with VALUE_SEPARATOR; empty when DGVa has none."""
        return VALUE_SEPARATOR.join(self.parts[part])

    def header_value(self):
        """The value of its ##DGVa_experiment_description line, in the VCF 4.4 structured form: free text quoted,
        a part DGVa has no value for left out."""
        fields = [f'ID={self.description_id}', f'Type={self.experiment_type}']
        fields += [f'{label}={quote_header_text(self.text(part))}' for label, part in HEADER_FIELDS if self.parts[part]]
        fields.append(f'SubmitterExperimentIds={quote_header_text(",".join(map(str, self.submitter_ids)))}')
        return '<' + ','.join(fields) + '>'


def quote_header_text(value):
    """A meta-information value in double quotes, with '\\' and '"' escaped (VCF 4.4, section 1.4)."""
    return '"' + value.replace('\\', '\\\\').replace('"', '\\"') + '"'


@dataclass
class Descriptions:
    """Experiments merged per study when their whole description is identical.

    Each description gets an ID per study and experiment type, in the order of the lowest submitter experiment ID it
    covers: D1, D2... for discovery, V1... for validation, G1... for genotyping.
    """
    experiments: Dict[int, Experiment]
    description_of: Dict[int, str]

    @classmethod
    def from_rows(cls, rows: Iterable[dict]):
        experiments: Dict[int, Experiment] = {}
        for row in rows:
            experiment = experiments.get(row['experiment_id'])
            if experiment is None:
                experiment = experiments[row['experiment_id']] = Experiment(
                    row['experiment_id'], row['study_accession'], row['submitter_experiment_id'],
                    row['experiment_type'], bool(row['has_calls']))
            for part in DESCRIPTION_PARTS:
                if row[part] is not None:
                    experiment.parts[part].add(row[part])
        description_of = {}
        by_study_type = defaultdict(list)
        for experiment in experiments.values():
            by_study_type[(experiment.study, experiment.experiment_type)].append(experiment)
        for (study, experiment_type), group in by_study_type.items():
            signatures = {}
            for experiment in sorted(group, key=lambda item: (item.submitter_id, item.experiment_id)):
                if experiment.signature not in signatures:
                    prefix = DESCRIPTION_PREFIXES.get(experiment_type, 'X')
                    signatures[experiment.signature] = f'{prefix}{len(signatures) + 1}'
                description_of[experiment.experiment_id] = signatures[experiment.signature]
        return cls(experiments, description_of)

    def rows(self):
        for experiment in sorted(self.experiments.values(), key=lambda item: (item.study, item.experiment_type,
                                                                             item.submitter_id)):
            yield {
                'study_accession': experiment.study, 'experiment_type': experiment.experiment_type,
                'description_id': self.description_of[experiment.experiment_id],
                'submitter_experiment_id': experiment.submitter_id, 'experiment_id': experiment.experiment_id,
                'has_calls': int(experiment.has_calls),
                **{part: VALUE_SEPARATOR.join(sorted(experiment.parts[part])) for part in DESCRIPTION_PARTS},
            }

    def studies(self):
        return sorted({experiment.study for experiment in self.experiments.values()})

    def summary(self):
        lines = []
        for experiment_type in sorted({item.experiment_type for item in self.experiments.values()}):
            group = [item for item in self.experiments.values() if item.experiment_type == experiment_type]
            per_study = defaultdict(set)
            for item in group:
                per_study[item.study].add(self.description_of[item.experiment_id])
            several = sum(1 for descriptions in per_study.values() if len(descriptions) > 1)
            lines.append(f'- {experiment_type}: {len(group)} experiments ({sum(item.has_calls for item in group)} '
                         f'with calls) in {len(per_study)} studies; {sum(len(v) for v in per_study.values())} '
                         f'merged descriptions; {several} studies with more than one.')
        return lines

    def merged(self, study) -> List[MergedDescription]:
        """The study's merged descriptions, D1, D2... then G1... then V1..."""
        groups: Dict[str, MergedDescription] = {}
        for experiment in sorted(self.experiments.values(), key=lambda item: (item.submitter_id, item.experiment_id)):
            if experiment.study != study:
                continue
            description_id = self.description_of[experiment.experiment_id]
            group = groups.get(description_id)
            if group is None:
                group = groups[description_id] = MergedDescription(
                    description_id, experiment.experiment_type, {part: [] for part in DESCRIPTION_PARTS}, [], False)
            group.submitter_ids.append(experiment.submitter_id)
            group.has_calls = group.has_calls or experiment.has_calls
            for part in DESCRIPTION_PARTS:
                group.parts[part] = sorted(set(group.parts[part]) | experiment.parts[part])
        return sorted(groups.values(), key=lambda group: description_sort_key(group.description_id))

    def header_lines(self, study, description_ids):
        """The (key, value) meta lines of the given descriptions of the study, in ID order."""
        return [(DESCRIPTION_KEY, group.header_value()) for group in self.merged(study)
                if group.description_id in description_ids]

    def calling_descriptions(self, study) -> List[str]:
        """The discovery and genotyping descriptions of a study that have calls: one calls analysis each per
        submitted assembly on which they have calls."""
        return sorted({self.description_of[item.experiment_id] for item in self.experiments.values()
                       if item.study == study and item.experiment_type in CALLING_TYPES and item.has_calls},
                      key=description_sort_key)


def description_sort_key(description_id):
    """D2 before D10: the prefix, then the number."""
    prefix = description_id.rstrip('0123456789')
    number = description_id[len(prefix):]
    return prefix, int(number) if number else 0
