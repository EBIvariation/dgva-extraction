"""The production entry point: the configuration's pipeline section and `dgva-extraction run`."""
import os
import shutil

import pytest
import yaml

from dgva_extraction import cli, pipeline_run
from dgva_extraction.config import ConfigurationError, load_config, pipeline_config
from dgva_extraction.pipeline_run import RunError, RunOptions

DATABASE = {'host': 'h', 'port': 1521, 'service_name': 's', 'user': 'u', 'password': 'secret'}


def executable(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('#!/bin/sh\n')
    path.chmod(0o755)
    return str(path)


@pytest.fixture
def deployment(tmp_path):
    """A pipeline section whose paths exist."""
    for directory in ('genomes', 'cache'):
        (tmp_path / directory).mkdir()
    executable(tmp_path / 'eva-submission/venv/bin/python')
    executable(tmp_path / 'eva-submission/venv/bin/genome_downloader.py')
    executable(tmp_path / 'eva-sub-cli/venv/bin/python')
    (tmp_path / 'site.config').write_text('')
    return {
        'genomes_dir': str(tmp_path / 'genomes'),
        'biosamples_cache': str(tmp_path / 'cache' / 'biosamples.tsv'),
        'eva_submission_venv': str(tmp_path / 'eva-submission/venv'),
        'eva_sub_cli_venv': str(tmp_path / 'eva-sub-cli/venv'),
        'executables': {name: executable(tmp_path / 'tools' / name)
                        for name in ('vcf_validator', 'vcf_assembly_checker', 'biovalidator')} | {'nextflow': 'sh'},
    }


def write_config(tmp_path, pipeline):
    path = tmp_path / 'config.yml'
    path.write_text(yaml.safe_dump({'DGVA': DATABASE, 'pipeline': pipeline}))
    return str(path)


# --- the pipeline section ---

def test_the_pipeline_section_with_its_defaults(tmp_path, deployment):
    load_config(write_config(tmp_path, {**deployment, 'max_attempts': 4}))
    pipeline = pipeline_config()
    assert pipeline.genomes_dir == deployment['genomes_dir']
    assert (pipeline.nextflow_config, pipeline.work_dir) == (None, None)
    assert pipeline.nextflow_overrides == {'max_attempts': 4}


def test_executables_are_resolved_to_absolute_paths(tmp_path, deployment, monkeypatch):
    del deployment['executables']['nextflow']
    monkeypatch.setenv('PATH', str(tmp_path / 'on_path'))
    nextflow = executable(tmp_path / 'on_path' / 'nextflow')
    load_config(write_config(tmp_path, deployment))
    executables = pipeline_config().executables
    assert (executables['vcf_validator'], executables['nextflow']) == (
        str(tmp_path / 'tools' / 'vcf_validator'), nextflow)


def test_missing_keys_are_listed_together_without_values(tmp_path, deployment):
    del deployment['genomes_dir'], deployment['executables']['biovalidator']
    load_config(write_config(tmp_path, deployment))
    with pytest.raises(ConfigurationError) as error:
        pipeline_config()
    assert 'missing genomes_dir, executables.biovalidator' in str(error.value)


def test_paths_must_exist(tmp_path, deployment):
    (tmp_path / 'eva-submission/venv/bin/genome_downloader.py').unlink()
    deployment['executables']['vcf_assembly_checker'] = str(tmp_path / 'nowhere')
    load_config(write_config(tmp_path, {**deployment, 'nextflow_config': str(tmp_path / 'none.config')}))
    with pytest.raises(ConfigurationError) as error:
        pipeline_config()
    assert ('not found: eva_submission_venv (bin/genome_downloader.py), nextflow_config, '
            'executables.vcf_assembly_checker') in str(error.value)
    assert str(tmp_path / 'nowhere') not in str(error.value)


def test_unknown_keys_are_refused(tmp_path, deployment):
    deployment['executables']['vcf-validator'] = '/typo'
    load_config(write_config(tmp_path, {**deployment, 'genome_dir': '/typo'}))
    with pytest.raises(ConfigurationError, match='unknown key.s. genome_dir, executables.vcf-validator'):
        pipeline_config()


def test_no_pipeline_section(tmp_path):
    path = tmp_path / 'config.yml'
    path.write_text(yaml.safe_dump({'DGVA': DATABASE}))
    load_config(str(path))
    with pytest.raises(ConfigurationError, match='no pipeline section'):
        pipeline_config()


# --- run ---

def start(tmp_path, deployment, options, **kwargs):
    config = write_config(tmp_path, deployment)
    load_config(config)
    calls = []
    privileges = kwargs.pop('check_privileges', lambda: calls.append('privileges'))

    def run_command(command, cwd, env):
        calls.append((command, cwd, env['DGVA_EXTRACTION_CONFIG']))
        return 0

    exit_code = pipeline_run.run(options, pipeline_config(), config, privileges, dgva_extraction='/venv/dgva-extraction',
                                 run_command=run_command, **kwargs)
    return exit_code, calls, config


def test_a_run_writes_its_parameters_without_credentials(tmp_path, deployment):
    output = tmp_path / 'run'
    exit_code, calls, config = start(tmp_path, {**deployment, 'nextflow_config': str(tmp_path / 'site.config')},
                                     RunOptions(str(output), studies=['estd1', 'nstd2'], species_group='non-human'))
    assert exit_code == 0 and calls[0] == 'privileges'
    params = yaml.safe_load((output / 'run_params.yml').read_text())
    assert params['studies'] == str(output / 'studies.txt')
    assert (output / 'studies.txt').read_text() == 'estd1\nnstd2\n'
    assert (params['species_group'], params['dgva_config'], params['genomes_dir']) == (
        'non-human', config, deployment['genomes_dir'])
    assert params['eva_submission_venv'] == deployment['eva_submission_venv']
    assert params['executables']['vcf_validator'] == deployment['executables']['vcf_validator']
    assert params['executables']['nextflow'] == shutil.which('sh')
    assert 'secret' not in (output / 'run_params.yml').read_text() and 'password' not in params
    command, cwd, config_variable = calls[1]
    assert command[:3] == [shutil.which('sh'), 'run', str(pipeline_run.NEXTFLOW_DIR / 'main.nf')]
    assert command[3:5] == ['-c', str(tmp_path / 'site.config')]
    assert command[command.index('-work-dir') + 1] == str(output / 'work')
    assert command[command.index('-with-trace') + 1] == str(output / 'pipeline_info' / 'trace.tsv')
    assert '-resume' not in command
    assert (cwd, config_variable) == (str(output), config)


def test_a_dry_run_writes_and_runs_nothing(tmp_path, deployment, capsys):
    output = tmp_path / 'run'
    exit_code, calls, _ = start(tmp_path, deployment, RunOptions(str(output), studies=['estd1']), dry_run=True)
    assert exit_code == 0 and calls == [] and not output.exists()
    printed = capsys.readouterr().out
    assert 'species_group: all' in printed and '-params-file' in printed and 'secret' not in printed


def test_a_write_capable_account_stops_the_run(tmp_path, deployment):
    def refuse():
        raise PermissionError('write privilege')

    with pytest.raises(PermissionError):
        start(tmp_path, deployment, RunOptions(str(tmp_path / 'run')), check_privileges=refuse)
    assert not (tmp_path / 'run').exists()


def test_a_resumed_run_keeps_its_options(tmp_path, deployment):
    output = tmp_path / 'run'
    start(tmp_path, deployment, RunOptions(str(output), studies=['estd1']))
    exit_code, calls, _ = start(tmp_path, deployment, RunOptions(str(output), studies=['estd1'], resume=True))
    assert exit_code == 0 and '-resume' in calls[1][0]
    with pytest.raises(RunError, match='species_group'):
        start(tmp_path, deployment, RunOptions(str(output), studies=['estd1'], species_group='human', resume=True))


def test_studies_file_and_study_are_exclusive(tmp_path):
    with pytest.raises(RunError):
        RunOptions(str(tmp_path), studies_file='studies.txt', studies=['estd1'])
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(['run', '--output-dir', 'x', '--studies', 's.txt', '--study', 'estd1'])


def test_the_run_command_reports_configuration_errors(tmp_path, deployment, capsys):
    del deployment['genomes_dir']
    config = write_config(tmp_path, deployment)
    assert cli.main(['--config', config, 'run', '--output-dir', str(tmp_path / 'run'), '--dry-run']) == 2


def test_the_run_command_dry_run(tmp_path, deployment, capsys):
    config = write_config(tmp_path, deployment)
    assert cli.main(['--config', config, 'run', '--output-dir', str(tmp_path / 'run'), '--study', 'estd1',
                     '--no-validate', '--dry-run']) == 0
    printed = capsys.readouterr().out
    assert 'validate: false' in printed and f'DGVA_EXTRACTION_CONFIG={os.path.abspath(config)}' in printed
