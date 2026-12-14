"""The pipeline's run plan, step status and status record (ticket 23)."""
import csv

import pytest

from dgva_extraction import cli
from dgva_extraction.pipeline_plan import RunPlan, read_study_accessions
from dgva_extraction.pipeline_status import failure_cause, killed_task_rows, step_status, study_states, \
    write_status_record


def study_row(study, assembly, submitted=0, remapped=0, taxonomy='9606', species='Homo sapiens'):
    return {'study_accession': study, 'assembly_accession': assembly, 'assembly_taxonomy_id': taxonomy,
            'assembly_species': species, 'submitted_placements': str(submitted), 'remapped_placements': str(remapped)}


STUDY_LIST = [
    study_row('estd1', 'GCF_000001405.11', submitted=100),
    study_row('estd1', 'GCA_000001405.14', remapped=90),
    study_row('estd22', 'GCF_000001405.12', submitted=1_500_000),
    study_row('estd118', 'GCF_000001635.16', submitted=50, taxonomy='10090', species='Mus musculus'),
    study_row('estd118', 'GCF_000001635.20', remapped=40, taxonomy='10090', species='Mus musculus'),
    study_row('estd200', 'Sscrofa3', submitted=10, taxonomy='9823', species='Sus scrofa'),
    study_row('estd235', '', taxonomy='', species=''),
    study_row('nstd9', 'GCF_000001405.13', remapped=5),
]


def read_tsv(path):
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


# --- plan ---

def test_the_plan_lists_extractions_largest_first_remappings_and_genomes():
    plan = RunPlan.from_study_list(STUDY_LIST)
    assert [(row['study'], row['assembly'], row['size']) for row in plan.submitted] == [
        ('estd22', 'GCF_000001405.12', 'large'), ('estd1', 'GCF_000001405.11', 'small'),
        ('estd118', 'GCF_000001635.16', 'small')]
    assert [(row['study'], row['assembly']) for row in plan.remapped] == [
        ('estd1', 'GCA_000001405.14'), ('estd118', 'GCF_000001635.20'), ('nstd9', 'GCF_000001405.13')]
    assert [row['assembly'] for row in plan.genomes] == [
        'GCA_000001405.14', 'GCF_000001405.11', 'GCF_000001405.12', 'GCF_000001405.13', 'GCF_000001635.16',
        'GCF_000001635.20']
    assert {(row['study'], row['assembly'], row['state'], row['cause']) for row in plan.status} == {
        ('estd200', 'Sscrofa3', 'not_submittable', 'no assembly accession'),
        ('estd235', '', 'not_submittable', 'no submitted placements'),
        ('nstd9', '', 'not_submittable', 'no submitted placements')}


@pytest.mark.parametrize('group, studies', [
    ('human', {'estd1', 'estd22'}),
    ('non-human', {'estd118', 'estd200', 'estd235', 'nstd9'}),
])
def test_the_plan_selects_a_species_group(group, studies):
    plan = RunPlan.from_study_list(STUDY_LIST, group)
    assert {row['study'] for row in plan.submitted + plan.status} == studies


def test_the_plan_selects_listed_studies(tmp_path):
    listed = tmp_path / 'studies.txt'
    listed.write_text('# sample studies\nestd118\nnstd9  extra column\n')
    plan = RunPlan.from_study_list(STUDY_LIST, studies=read_study_accessions(str(listed)))
    assert {row['study'] for row in plan.submitted + plan.remapped + plan.status} == {'estd118', 'nstd9'}


def test_an_assembly_without_species_fails_in_the_plan():
    plan = RunPlan.from_study_list([study_row('estd9', 'GCF_000000001.1', submitted=5, species='')])
    assert plan.submitted == []
    assert [(row['state'], row['cause']) for row in plan.status] == [('failed', 'no species for the assembly')]


def test_the_plan_command_writes_its_tables(tmp_path):
    study_list = tmp_path / 'study_list.tsv'
    with open(study_list, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, list(STUDY_LIST[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(STUDY_LIST)
    assert cli.main(['plan-run', '--study-list', str(study_list), '--output-dir', str(tmp_path / 'plan')]) == 0
    assert len(read_tsv(tmp_path / 'plan' / 'submitted.tsv')) == 3
    assert read_tsv(tmp_path / 'plan' / 'genomes.tsv')[0] == {'assembly': 'GCA_000001405.14',
                                                              'species': 'Homo sapiens'}


# --- step status ---

def test_a_step_that_succeeds_is_ok():
    assert step_status('estd1', 'GCF_1', 'extract', 0)['state'] == 'ok'


def test_refused_records_give_the_refusal_reasons(tmp_path):
    stats = tmp_path / 'nstd2_GCF_000001405.11.stats.tsv'
    stats.write_text('file\tcategory\tvalue\tcount\ncalls.NA12156\trefused\tunknown_chromosome\t19\n'
                     'calls.NA12156\trefused_example\tunknown_chromosome\tChromosome NT_077949.1\n'
                     'regions\trefused\tunknown_chromosome\t56\n')
    row = step_status('nstd2', 'GCF_000001405.11', 'extract', 1, None, str(tmp_path / '*.stats.tsv'))
    assert (row['state'], row['cause'], row['detail']) == ('failed', 'refused: unknown_chromosome',
                                                           'unknown_chromosome 75')


def test_a_database_error_gives_its_code():
    log = ('Traceback (most recent call last):\n  File "x", line 1\n'
           'oracledb.exceptions.DatabaseError: ORA-01652: unable to extend temp segment by 64 in tablespace TEMP\n'
           'Help: https://docs.oracle.com/error-help/db/ora-01652/\n')
    assert failure_cause(log) == ('DatabaseError ORA-01652',
                                  'ORA-01652: unable to extend temp segment by 64 in tablespace TEMP')


def test_a_logged_error_is_the_cause_when_there_is_no_exception():
    log = '[2026-Dec-08 09:15:44][dgva_extraction.cli][ERROR] estd9: every assembly is RefSeq-only\n'
    assert failure_cause(log) == ('every assembly is RefSeq-only', 'estd9: every assembly is RefSeq-only')


@pytest.mark.parametrize('exit_code, state, cause', [(3, 'not_submittable', 'every assembly is RefSeq-only'),
                                                     (124, 'failed', 'time limit'),
                                                     (137, 'failed', 'out of memory')])
def test_exit_codes_give_the_state(tmp_path, exit_code, state, cause):
    log = tmp_path / 'step.log'
    log.write_text('[2026-Dec-08 09:15:44][dgva_extraction.cli][ERROR] estd9: every assembly is RefSeq-only\n')
    row = step_status('estd9', '', 'metadata', exit_code, str(log))
    assert (row['state'], row['cause']) == (state, cause)


# --- status record ---

def status(study, step, state='ok', cause='', assembly='GCF_1'):
    return {'study': study, 'assembly': assembly, 'step': step, 'state': state, 'cause': cause, 'detail': ''}


def test_a_study_state_is_its_first_failure_or_the_last_step_reached():
    rows = [status('estd1', 'download'), status('estd1', 'extract'), status('estd1', 'metadata'),
            status('estd1', 'validate'), status('estd1', 'remappings', 'failed', 'time limit'),
            status('estd3', 'extract'), status('estd3', 'metadata', 'failed', 'MetadataError'),
            status('estd3', 'validate', 'failed', 'eva-sub-cli'),
            status('estd9', 'extract'), status('estd9', 'metadata', 'not_submittable', 'RefSeq-only'),
            status('estd235', 'plan', 'not_submittable', 'no submitted placements', assembly=''),
            status('nstd2', 'extract', 'failed', 'refused: unknown_chromosome'), status('nstd4', 'extract')]
    states = {row['study']: (row['state'], row['cause'], row['other_failures']) for row in study_states(rows)}
    assert states == {
        'estd1': ('validated', '', 'remappings: time limit'),
        'estd3': ('failed', 'metadata: MetadataError', ''),
        'estd9': ('not_submittable', 'RefSeq-only', ''),
        'estd235': ('not_submittable', 'no submitted placements', ''),
        'nstd2': ('failed', 'extract: refused: unknown_chromosome', ''),
        'nstd4': ('extracted', '', ''),
    }


def test_the_status_record_groups_failures_by_cause(tmp_path):
    paths = []
    for index, row in enumerate([status('nstd2', 'extract', 'failed', 'refused: unknown_chromosome'),
                                 status('nstd35', 'extract', 'failed', 'refused: unknown_chromosome'),
                                 status('nstd37', 'extract', 'failed', 'DatabaseError ORA-01652'),
                                 status('estd1', 'extract')]):
        path = tmp_path / f'{index}.status.tsv'
        cli.main(['step-status', '--study', row['study'], '--step', 'extract', '--assembly', 'GCF_1',
                  '--exit-code', '0', '--output', str(path)])
        if row['state'] != 'ok':
            path.write_text('study\tassembly\tstep\tstate\tcause\tdetail\n'
                            f'{row["study"]}\tGCF_1\textract\tfailed\t{row["cause"]}\t\n')
        paths.append(str(path))
    counts = write_status_record(paths, str(tmp_path / 'record'))
    assert counts == {'failed': 3, 'extracted': 1}
    failures = read_tsv(tmp_path / 'record' / 'status_failures.tsv')
    assert [(row['cause'], row['studies'], row['examples']) for row in failures] == [
        ('refused: unknown_chromosome', '2', 'nstd2,nstd35'), ('DatabaseError ORA-01652', '1', 'nstd37')]
    assert len(read_tsv(tmp_path / 'record' / 'status_steps.tsv')) == 4


# --- genome tables ---

def test_a_genome_table_gives_the_fasta_and_report_of_each_assembly(tmp_path):
    table = tmp_path / 'genomes.tsv'
    table.write_text('assembly\tfasta\treport\nGCF_1\t/g/GCF_1.fa\t/g/GCF_1_assembly_report.txt\n')
    args = cli.build_parser().parse_args(['remappings', '--study', 'estd1', '--genomes', str(table),
                                          '--output-dir', str(tmp_path)])
    find_genome = cli.genome_files(args)
    assert find_genome('GCF_1') == ('/g/GCF_1.fa', '/g/GCF_1_assembly_report.txt')
    with pytest.raises(cli.MetadataError):
        find_genome('GCF_2')


def test_genomes_and_reference_dir_are_exclusive(tmp_path):
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(['remappings', '--study', 'estd1', '--genomes', 'g.tsv', '--reference-dir',
                                       'r', '--output-dir', str(tmp_path)])


def test_a_failed_download_is_charged_to_the_studies_of_its_assembly(tmp_path):
    plan = RunPlan.from_study_list(STUDY_LIST)
    plan.write(str(tmp_path / 'plan'))
    download = tmp_path / 'download.status.tsv'
    download.write_text('study\tassembly\tstep\tstate\tcause\tdetail\n'
                        '\tGCF_000001405.13\tdownload\tfailed\tURLError\tno route\n'
                        'estd1\tGCF_000001405.11\textract\tok\t\t\n')
    write_status_record([str(tmp_path / 'plan' / 'status.tsv'), str(download)], str(tmp_path / 'record'),
                        str(tmp_path / 'plan'))
    states = {row['study']: row for row in read_tsv(tmp_path / 'record' / 'status_studies.tsv')}
    assert (states['estd1']['state'], states['nstd9']['state'], states['nstd9']['other_failures']) == (
        'extracted', 'not_submittable', 'remappings: download: URLError')
    assert (states['estd22']['state'], states['estd118']['state']) == ('not_started', 'not_started')


def test_a_logged_cause_drops_the_study_and_the_numbers():
    log = '[2026-Dec-08 09:15:44][x][ERROR] nstd2 GCF_000001405.11 failed: 213 record(s) refused; no VCF was written\n'
    assert failure_cause(log)[0] == 'failed: N record(s) refused; no VCF was written'


# --- tasks killed by the executor (Nextflow's trace) ---

TRACE_HEADER = 'task_id\tname\ttag\tstatus\texit\n'


def test_a_task_killed_on_its_last_try_is_recorded_from_the_trace(tmp_path):
    trace = tmp_path / 'trace.tsv'
    trace.write_text(TRACE_HEADER +
                     '1\tEXTRACT_LARGE (estd219 GCA_1)\testd219 GCA_1\tFAILED\t137\n'
                     '2\tEXTRACT (estd1 GCA_1)\testd1 GCA_1\tFAILED\t140\n'
                     '3\tDOWNLOAD_GENOME (GCA_2)\tGCA_2\tFAILED\t143\n'
                     '4\tEXTRACT_LARGE (estd219 GCA_1)\testd219 GCA_1\tFAILED\t137\n'
                     '5\tEXTRACT (estd1 GCA_1)\testd1 GCA_1\tCOMPLETED\t0\n'
                     '6\tMETADATA (estd3)\testd3\tFAILED\t1\n'
                     '7\tMETADATA (estd9)\testd9\tCOMPLETED\t0\n')
    rows = [status('estd1', 'extract', assembly='GCA_1'), status('estd9', 'metadata', 'failed', 'MetadataError', '')]
    killed = killed_task_rows(str(trace), rows)
    assert [(row['study'], row['assembly'], row['step'], row['cause']) for row in killed] == [
        ('estd219', 'GCA_1', 'extract', 'killed by the executor (exit 137)'),
        ('', 'GCA_2', 'download', 'killed by the executor (exit 143)'),
        ('estd3', '', 'metadata', 'task failed (exit 1)'),
    ]


def test_the_status_record_reads_the_trace_and_can_be_written_again(tmp_path):
    plan = RunPlan.from_study_list(STUDY_LIST)
    plan.write(str(tmp_path / 'plan'))
    trace = tmp_path / 'trace.tsv'
    trace.write_text(TRACE_HEADER + '1\tDOWNLOAD_GENOME (GCF_000001405.13)\tGCF_000001405.13\tFAILED\t143\n')
    record = tmp_path / 'record'
    write_status_record([str(tmp_path / 'plan' / 'status.tsv')], str(record), str(tmp_path / 'plan'), str(trace))
    first = read_tsv(record / 'status_steps.tsv')
    assert any(row['step'] == 'remappings' and row['study'] == 'nstd9' and row['cause'].startswith('download: killed')
               for row in first)
    # Written again from its own steps table (dgva-extraction run, after Nextflow): nothing is charged twice.
    write_status_record([str(record / 'status_steps.tsv')], str(record), str(tmp_path / 'plan'), str(trace))
    assert read_tsv(record / 'status_steps.tsv') == first
