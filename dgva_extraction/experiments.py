"""Experiment descriptions (ticket 10, point 5; sprint 4, ticket 16).

DGVa experiments are merged per study when their whole description is identical: type, method type, analysis type,
detection method and platforms. Each merged description gets an ID (D1, D2... for discovery, V1... for validation,
G1... for genotyping). The calls are split into one EVA calls analysis per discovery or genotyping description and
submitted assembly, and each validation result is written as VALIDATION_RESULT=<description ID>:<result>.
"""
from collections import defaultdict
from dataclasses import dataclass, field
from typing import Dict, Iterable, List


# Prefix of a merged experiment description's ID, per experiment type (ticket 10, point 5).
DESCRIPTION_PREFIXES = {'Discovery': 'D', 'Validation': 'V', 'Genotyping': 'G'}
DESCRIPTION_PARTS = ('method_type', 'analysis_type', 'detection_method', 'platform_name')
# Experiment types whose calls make calls analyses (validation experiments validate calls found by others).
CALLING_TYPES = ('Discovery', 'Genotyping')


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
class Descriptions:
    """Experiments merged per study when their whole description is identical (ticket 10, point 5).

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
                **{part: '; '.join(sorted(experiment.parts[part])) for part in DESCRIPTION_PARTS},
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
