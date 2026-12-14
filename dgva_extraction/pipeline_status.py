"""The status record of a pipeline run (ticket 23): every step's status rows merged, one state per study, and the
failures grouped by cause.

Each pipeline step writes rows with the columns of pipeline_plan.STATUS_COLUMNS:
study, assembly, step, state (ok, failed, not_submittable), cause (empty when ok), detail.

A study's state follows the submission path (download, extract, rename_contigs, metadata, validate, submit):
- failed, with the cause of its first failed step on that path;
- not_submittable, when nothing of it can be submitted (no submitted placements, no assembly accession, or every
  assembly RefSeq-only);
- otherwise the last step reached: extracted, converted (metadata written), validated, submitted.
The remappings files and the DGVa JSON are not submitted: their failures are listed apart (other_failures).
"""
import csv
import glob
import os
import re
from collections import Counter, OrderedDict
from typing import Dict, Iterable, List

from dgva_extraction.pipeline_plan import STATUS_COLUMNS

SUBMISSION_STEPS = ('plan', 'download', 'extract', 'rename_contigs', 'metadata', 'validate', 'submit')
STATE_AFTER_STEP = OrderedDict([('extract', 'extracted'), ('metadata', 'converted'), ('validate', 'validated'),
                                ('submit', 'submitted')])
STUDY_COLUMNS = ['study', 'state', 'cause', 'assemblies', 'other_failures']


# Exit codes: NOT_SUBMITTABLE_EXIT_CODE from a command that finds nothing it can submit; the others from the step's
# time limit (timeout in run_step.sh, or SIGTERM from the scheduler) and from a kill when out of memory.
NOT_SUBMITTABLE_EXIT_CODE = 3
TIME_LIMIT_EXIT_CODES = {124, 140, 143}
OUT_OF_MEMORY_EXIT_CODE = 137
EXCEPTION_LINE = re.compile(r'^([\w.]+(?:Error|Exception|Exit)): (.*)$')
DATABASE_CODE = re.compile(r'\b(ORA-\d{5}|DPY-\d{4})\b')
ERROR_LOG_LINE = re.compile(r'\]\[(?:ERROR|CRITICAL)\] (.*)$')
# Nextflow process names (nextflow/modules) and the step their status rows carry.
TRACE_PROCESS_STEPS = {'LIST_STUDIES': 'list_studies', 'PLAN_RUN': 'plan', 'DOWNLOAD_GENOME': 'download',
                       'EXTRACT': 'extract', 'EXTRACT_LARGE': 'extract', 'REMAPPINGS': 'remappings',
                       'RENAME_CONTIGS': 'rename_contigs', 'DGVA_JSON': 'dgva_json', 'METADATA': 'metadata',
                       'VALIDATE': 'validate', 'STATUS_RECORD': 'status_record'}
# Exit codes of a task killed by the executor: out of memory (137) or out of time (140, 143 under SLURM).
KILLED_EXIT_CODES = TIME_LIMIT_EXIT_CODES | {OUT_OF_MEMORY_EXIT_CODE}
DETAIL_LENGTH = 300
CAUSE_LENGTH = 100


def refused_reasons(stats_paths):
    """{reason: count} of the records refused, from extract's statistics files."""
    reasons = Counter()
    for path in stats_paths:
        with open(path) as handle:
            for line in handle:
                columns = line.rstrip('\n').split('\t')
                if len(columns) == 4 and columns[1] == 'refused':
                    reasons[columns[2]] += int(columns[3])
    return reasons


def failure_cause(log_text, stats_paths=()):
    """(cause, detail) of a failed step: the refusal reasons, else the exception (with its database error code), else
    the last error logged. The cause is short and shared by studies failing the same way; the detail is this one's."""
    reasons = refused_reasons(stats_paths)
    if reasons:
        return ('refused: ' + ', '.join(sorted(reasons)),
                ', '.join(f'{reason} {count}' for reason, count in sorted(reasons.items())))
    lines = [line.strip() for line in log_text.splitlines() if line.strip()]
    for line in reversed(lines):
        match = EXCEPTION_LINE.match(line)
        if match:
            name, message = match.group(1).rsplit('.', 1)[-1], match.group(2)
            code = DATABASE_CODE.search(message)
            return (f'{name} {code.group(1)}' if code else name), message[:DETAIL_LENGTH]
    for line in reversed(lines):
        match = ERROR_LOG_LINE.search(line)
        if match:
            message = match.group(1)
            # The cause is the message without its study and numbers, so that studies failing the same way share it.
            generic = re.sub(r'\d+', 'N', re.sub(r'^[ne]std\d+( GC[AF]_\d+\.\d+)?:? ', '', message))
            return generic[:CAUSE_LENGTH], message[:DETAIL_LENGTH]
    return 'unknown', (lines[-1][:DETAIL_LENGTH] if lines else 'no log')


def step_status(study, assembly, step, exit_code, log_path=None, stats_glob=None):
    """The status row of one pipeline step, from its exit code, log and (for extract) statistics."""
    row = {'study': study, 'assembly': assembly or '', 'step': step, 'state': 'ok', 'cause': '', 'detail': ''}
    if exit_code == 0:
        return row
    log_text = ''
    if log_path and os.path.exists(log_path):
        with open(log_path, errors='replace') as handle:
            log_text = handle.read()
    if exit_code == NOT_SUBMITTABLE_EXIT_CODE:
        row['state'] = 'not_submittable'
        row['cause'], row['detail'] = failure_cause(log_text)
        return row
    row['state'] = 'failed'
    if exit_code in TIME_LIMIT_EXIT_CODES:
        row['cause'], row['detail'] = 'time limit', f'exit code {exit_code}'
        return row
    if exit_code == OUT_OF_MEMORY_EXIT_CODE:
        row['cause'], row['detail'] = 'out of memory', f'exit code {exit_code}'
        return row
    stats_paths = sorted(glob.glob(stats_glob)) if stats_glob else []
    row['cause'], row['detail'] = failure_cause(log_text, stats_paths)
    return row


def write_step_status(path, row):
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, STATUS_COLUMNS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerow(row)


def read_status_rows(paths: Iterable[str]) -> List[Dict[str, str]]:
    rows = []
    for path in paths:
        with open(path, newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                rows.append({column: row.get(column) or '' for column in STATUS_COLUMNS})
    return rows


def charge_assembly_failures(rows: List[Dict[str, str]], submitted: List[Dict[str, str]],
                             remapped: List[Dict[str, str]]) -> List[Dict[str, str]]:
    """A failed download has no study: it becomes a failed download for every study extracting that assembly, and a
    failed remappings step for the studies holding only remapped placements on it. Studies of the plan with no row
    at all (the run stopped before them) get a `plan` row, so that they are listed as not started."""
    failed_downloads = {row['assembly']: row for row in rows
                        if not row['study'] and row['step'] == 'download' and row['state'] == 'failed'}
    charged = []
    recorded = {(row['study'], row['assembly'], row['step']) for row in rows}
    submitting = {(row['study'], row['assembly']) for row in submitted}
    for row in submitted:
        failure = failed_downloads.get(row['assembly'])
        if failure and (row['study'], row['assembly'], 'download') not in recorded:
            charged.append({**failure, 'study': row['study']})
    for row in remapped:
        failure = failed_downloads.get(row['assembly'])
        if (failure and (row['study'], row['assembly']) not in submitting
                and (row['study'], row['assembly'], 'remappings') not in recorded):
            charged.append({**failure, 'study': row['study'], 'step': 'remappings',
                            'cause': f'download: {failure["cause"]}'})
    known = {row['study'] for row in rows + charged if row['study']}
    for study in sorted({row['study'] for row in submitted} - known):
        charged.append({'study': study, 'assembly': '', 'step': 'plan', 'state': 'ok', 'cause': '', 'detail': ''})
    return charged


def killed_task_rows(trace_path, rows: List[Dict[str, str]]) -> List[Dict[str, str]]:
    """Failed rows for the tasks that failed on their last try without writing their status row: killed by the
    executor (memory or time limit) or failing outside run_step.sh. Read from Nextflow's trace (fields name, tag,
    status, exit); the last line of a task is its last try."""
    last_try: Dict[str, Dict[str, str]] = {}
    with open(trace_path, newline='') as handle:
        for task in csv.DictReader(handle, delimiter='\t'):
            last_try[task['name']] = task
    recorded = {(row['study'], row['assembly'], row['step']) for row in rows}
    failed = []
    for task in last_try.values():
        if task.get('status') != 'FAILED':
            continue
        process = task['name'].split(' (')[0].split(':')[-1]
        step = TRACE_PROCESS_STEPS.get(process, process.lower())
        tag = [] if task.get('tag') in (None, '', '-') else task['tag'].split()
        if step == 'download':
            study, assembly = '', tag[0] if tag else ''
        else:
            study, assembly = (tag[0] if tag else ''), (tag[1] if len(tag) > 1 else '')
        if (study, assembly, step) in recorded:
            continue
        exit_code = task.get('exit') or '-'
        killed = exit_code.isdigit() and int(exit_code) in KILLED_EXIT_CODES
        failed.append({'study': study, 'assembly': assembly, 'step': step, 'state': 'failed',
                       'cause': f'{"killed by the executor" if killed else "task failed"} (exit {exit_code})',
                       'detail': f'{task["name"]}: no status row written; see the task\'s .command.log'})
    return failed


def read_plan_table(plan_dir, name):
    path = os.path.join(plan_dir, name)
    if not os.path.exists(path):
        return []
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def study_states(rows: List[Dict[str, str]]) -> List[Dict[str, str]]:
    by_study: Dict[str, List[Dict[str, str]]] = {}
    for row in rows:
        if row['study']:
            by_study.setdefault(row['study'], []).append(row)
    states = []
    for study in sorted(by_study):
        study_rows = by_study[study]
        path_rows = sorted((row for row in study_rows if row['step'] in SUBMISSION_STEPS),
                           key=lambda row: SUBMISSION_STEPS.index(row['step']))
        others = sorted({f'{row["step"]}: {row["cause"]}' for row in study_rows
                         if row['step'] not in SUBMISSION_STEPS and row['state'] == 'failed'})
        assemblies = sorted({row['assembly'] for row in study_rows if row['assembly']})
        failed = next((row for row in path_rows if row['state'] == 'failed'), None)
        succeeded = {row['step'] for row in path_rows if row['state'] == 'ok'}
        if failed is not None:
            state, cause = 'failed', f'{failed["step"]}: {failed["cause"]}'
        elif not succeeded & {'metadata', 'validate', 'submit'} and any(row['state'] == 'not_submittable'
                                                                     for row in path_rows):
            state = 'not_submittable'
            cause = '; '.join(sorted({row['cause'] for row in path_rows if row['state'] == 'not_submittable'}))
        else:
            reached = [name for step, name in STATE_AFTER_STEP.items() if step in succeeded]
            state, cause = (reached[-1] if reached else 'not_started'), ''
        states.append({'study': study, 'state': state, 'cause': cause, 'assemblies': ','.join(assemblies),
                       'other_failures': '; '.join(others)})
    return states


def failure_causes(rows: List[Dict[str, str]]) -> List[Dict[str, str]]:
    """Failed and not-submittable rows grouped by step and cause, with their count and studies."""
    groups: Dict[tuple, set] = {}
    for row in rows:
        if row['study'] and row['state'] in ('failed', 'not_submittable'):
            groups.setdefault((row['state'], row['step'], row['cause']), set()).add(row['study'])
    return [{'state': state, 'step': step, 'cause': cause, 'studies': str(len(studies)),
             'examples': ','.join(sorted(studies)[:10])}
            for (state, step, cause), studies in sorted(groups.items(), key=lambda item: (-len(item[1]), item[0]))]


def write_status_record(status_paths: Iterable[str], output_dir, plan_dir=None, trace_path=None):
    rows = read_status_rows(status_paths)
    if trace_path:
        rows += killed_task_rows(trace_path, rows)
    if plan_dir:
        rows += charge_assembly_failures(rows, read_plan_table(plan_dir, 'submitted.tsv'),
                                         read_plan_table(plan_dir, 'remapped.tsv'))
    rows.sort(key=lambda row: (row['study'], row['assembly'],
                               SUBMISSION_STEPS.index(row['step']) if row['step'] in SUBMISSION_STEPS else 99,
                               row['step']))
    states = study_states(rows)
    causes = failure_causes(rows)
    os.makedirs(output_dir, exist_ok=True)
    for name, columns, table in (('status_steps.tsv', STATUS_COLUMNS, rows),
                                 ('status_studies.tsv', STUDY_COLUMNS, states),
                                 ('status_failures.tsv', ['state', 'step', 'cause', 'studies', 'examples'], causes)):
        with open(os.path.join(output_dir, name), 'w', newline='') as handle:
            writer = csv.DictWriter(handle, columns, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(table)
    return Counter(state['state'] for state in states)
