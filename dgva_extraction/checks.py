"""Off-hours checks (sprint 3, tickets 10 and 13): what the full scans tell about the database, as files and a summary.

Run with `dgva-extraction checks --output-dir DIR` outside busy hours: several steps read whole tables. Each step
writes a TSV and adds a section to summary.md; a step that fails is reported and the next one runs. `--study`
restricts the per-study steps to one study, for a short trial during the day.

This module holds the analysis, independent of the database; dgva_extraction.cli runs the queries.
"""
import itertools
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Tuple

from dgva_extraction.experiments import CALLING_TYPES, DESCRIPTION_PARTS, DESCRIPTION_PREFIXES, Descriptions, \
    Experiment  # noqa: F401 (re-exported: the checks and their tests use them from here)

# Submitted variants counted in sprint 2 (ticket 6), to check list-studies against.
SPRINT2_SUBMITTED_VARIANTS = 44156767


def calls_analyses(rows: Iterable[dict], descriptions: Descriptions) -> Dict[Tuple[str, str, str], int]:
    """Calls per (study, submitted assembly, discovery or genotyping description): one EVA calls analysis each.

    A call is counted once per assembly; the experiments of one description add up.
    """
    analyses: Dict[Tuple[str, str, str], int] = Counter()
    for row in rows:
        experiment = descriptions.experiments.get(row['experiment_id'])
        if experiment is None:
            description = f'unknown experiment {row["experiment_id"]}'
        elif experiment.experiment_type not in CALLING_TYPES:
            description = f'{experiment.experiment_type} experiment {descriptions.description_of[row["experiment_id"]]}'
        else:
            description = descriptions.description_of[row['experiment_id']]
        analyses[(row['study_accession'], row['assembly_accession'], description)] += int(row['calls'])
    return analyses


def calls_analyses_summary(analyses: Dict[Tuple[str, str, str], int], studies_read: int):
    per_study_assembly = Counter((study, assembly) for study, assembly, _ in analyses)
    per_study = Counter(study for study, _, _ in analyses)
    largest = per_study.most_common(5)
    odd = sorted({description for _, _, description in analyses if not description[:1] in ('D', 'G')
                  or ' ' in description})
    lines = [
        f'- {studies_read} studies read; {len(per_study)} with calls on a submitted assembly.',
        f'- {len(per_study_assembly)} study-assemblies with calls: today, one calls analysis each.',
        f'- **{len(analyses)} calls analyses** with one per discovery description and submitted assembly; '
        f'{sum(1 for count in per_study.values() if count > 1)} studies have more than one.',
        f'- Largest: {", ".join(f"{study} ({count})" for study, count in largest)}.',
        f'- Studies on several submitted assemblies: '
        f'{sum(1 for study in per_study if len({a for s, a, _ in analyses if s == study}) > 1)}.',
    ]
    if odd:
        lines.append(f'- **Calls linked to an experiment that is not discovery or genotyping, or unknown:** '
                     f'{", ".join(odd[:10])}.')
    return lines


@dataclass
class ValidationSummary:
    calls: int = 0
    several_descriptions: int = 0
    mixed_results: int = 0
    mixed_within_one_description: int = 0
    unknown_experiments: int = 0
    results: Counter = field(default_factory=Counter)
    examples: List[dict] = field(default_factory=list)

    def lines(self):
        return [
            f'- {self.calls} calls validated more than once ({sum(self.results.values())} results: '
            f'{", ".join(f"{key} {value}" for key, value in sorted(self.results.items()))}).',
            f'- **{self.several_descriptions} calls validated by more than one validation description** (method).',
            f'- **{self.mixed_results} calls with mixed results** (for example Pass and Fail), '
            f'{self.mixed_within_one_description} of them within one description.',
            f'- Results whose experiment is unknown: {self.unknown_experiments}.',
        ]


def validation_summary(rows: Iterable[dict], descriptions: Descriptions, max_examples=1000) -> ValidationSummary:
    """Rows of check_multiple_validations.sql, ordered by call accession."""
    summary = ValidationSummary()
    for accession, group in itertools.groupby(rows, key=lambda row: row['accession']):
        group = list(group)
        summary.calls += 1
        per_description = defaultdict(set)
        for row in group:
            summary.results[row['validation_result']] += 1
            description = descriptions.description_of.get(row['experiment_id'])
            if description is None:
                summary.unknown_experiments += 1
                description = f'unknown experiment {row["experiment_id"]}'
            per_description[description].add(row['validation_result'])
        results = set().union(*per_description.values())
        several = len(per_description) > 1
        mixed = len(results) > 1
        summary.several_descriptions += several
        summary.mixed_results += mixed
        summary.mixed_within_one_description += any(len(values) > 1 for values in per_description.values())
        if (several or mixed) and len(summary.examples) < max_examples:
            study = descriptions.experiments.get(group[0]['experiment_id'])
            summary.examples.append({
                'accession': accession, 'study_accession': study.study if study else '',
                'validations': ', '.join(f'{description}:{"/".join(sorted(values))}'
                                         for description, values in sorted(per_description.items())),
                'several_descriptions': int(several), 'mixed_results': int(mixed)})
    return summary



def samples_summary(rows: List[dict], copy_number_rows: List[dict] = ()):
    """Ticket 17: rows of the "samples" step (check_samples_per_study.sql, plus the per-sample VCFs per analysis)."""
    def number(row, column):
        return int(row.get(column) or 0)

    def total(column):
        return sum(number(row, column) for row in rows)

    with_files = [row for row in rows if row.get('vcfs_per_calls_analysis')]
    per_sample = [row for row in with_files if number(row, 'calls_with_sample') or
                  number(row, 'calls_with_sampleset_only')]
    largest = sorted(per_sample, key=lambda row: -number(row, 'vcfs_per_calls_analysis'))[:5]
    largest_text = ', '.join(f'{row["study_accession"]} ({row["vcfs_per_calls_analysis"]})' for row in largest)
    several = [row for row in rows if number(row, 'calls_with_several_samples')]
    max_samples = max((number(row, 'max_samples_per_call') for row in rows), default=0)
    problems = '; '.join(row['sample_problem'] for row in rows if row.get('sample_problem')) or 'none'
    def copy_number_line(kind, title):
        kind_rows = [row for row in copy_number_rows if row.get('copy_number_kind', 'not_a_number') == kind]
        studies = sorted({row['study_accession'] for row in kind_rows})
        examples = ', '.join(f'{row["copy_number"]!r} ({row["calls"]})' for row in
                             sorted(kind_rows, key=lambda row: -int(row['calls']))[:8])
        return (f'{title}: {sum(int(row["calls"]) for row in kind_rows)} calls in {len(studies)} studies '
                f'({", ".join(studies[:10]) or "none"}); most common: {examples or "none"}.')
    return [
        f'- {len(rows)} studies with calls; {total("calls")} calls: {total("calls_with_sample")} with a sample, '
        f'{total("calls_with_sampleset_only")} with a sampleset only, {total("calls_with_both")} with both, '
        f'{total("calls_with_neither")} with neither.',
        f'- {len(per_sample)} studies get per-sample VCFs: '
        f'{sum(number(row, "vcfs_per_calls_analysis") for row in per_sample)} per-sample VCFs per calls analysis '
        f'in all; the others keep one calls VCF with AF.',
        f'- Most per-sample VCFs per calls analysis: {largest_text or "none"}.',
        f'- **Calls with several samples:** {total("calls_with_several_samples")} in {len(several)} studies '
        f'(at most {max_samples} samples on one call).',
        f'- Calls with several samplesets: {total("calls_with_several_samplesets")}; with several zygosities: '
        f'{total("calls_with_several_zygosities")}; with several copy numbers: '
        f'{total("calls_with_several_copy_numbers")} (the reader fails a call whose values disagree).',
        f'- Calls with a zygosity: {total("calls_with_zygosity")}; with a copy number: '
        f'{total("calls_with_copy_number")}.',
        f'- **Studies whose samples fail (name clash, unnamed link):** {problems}.',
        copy_number_line('allele_specific', '- Allele-specific copy numbers (one value per copy, written as <CNV> '
                                            'alleles, VCF 4.4 section 5.6)'),
        copy_number_line('not_a_number', '- **Copy numbers that are not a number** (the study fails until decided)'),
    ]
