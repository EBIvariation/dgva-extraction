"""The production entry point: a pipeline run (nextflow/main.nf) from the run's options and the deployment's
configuration (the DGVA and pipeline sections, dgva_extraction.config).

The run's directory holds everything about it: run_params.yml (the parameters Nextflow gets, without credentials),
studies.txt when studies are named on the command line, Nextflow's .nextflow/ and log, the trace, and the outputs.
"""
import os
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Optional

import yaml
from ebi_eva_common_pyutils.logger import logging_config as log_cfg

from dgva_extraction import pipeline_status
from dgva_extraction.config import CONFIG_ENVIRONMENT_VARIABLE, PipelineConfig

logger = log_cfg.get_logger(__name__)

NEXTFLOW_DIR = Path(__file__).resolve().parent / 'nextflow'
RUN_PARAMS_FILE = 'run_params.yml'
STUDIES_FILE = 'studies.txt'
TRACE_FILE = os.path.join('pipeline_info', 'trace.tsv')
STATUS_DIR = 'status'
PLAN_DIR = 'plan'
WORK_DIR = 'work'
# Parameters that describe what a run does: a resumed run must keep them.
RUN_OPTION_PARAMS = ('study_list', 'studies', 'species_group', 'validate')


class RunError(ValueError):
    pass


@dataclass
class RunOptions:
    output_dir: str
    study_list: Optional[str] = None
    studies_file: Optional[str] = None
    studies: List[str] = field(default_factory=list)
    species_group: str = 'all'
    validate: bool = True
    resume: bool = False

    def __post_init__(self):
        if self.studies_file and self.studies:
            raise RunError('Give either --studies (a file) or --study, not both')
        self.output_dir = os.path.abspath(self.output_dir)
        if self.study_list:
            self.study_list = os.path.abspath(self.study_list)
        if self.studies_file:
            self.studies_file = os.path.abspath(self.studies_file)


def dgva_extraction_executable():
    """The dgva-extraction executable of the running Python, so that every step runs the same installation."""
    beside_python = os.path.join(os.path.dirname(sys.executable), 'dgva-extraction')
    return beside_python if os.path.exists(beside_python) else os.path.abspath(sys.argv[0])


def run_params(options: RunOptions, pipeline: PipelineConfig, config_path, dgva_extraction) -> Dict[str, object]:
    """The parameters of the run, as Nextflow gets them: the run's options, the deployment's paths and the path of the
    configuration (the steps read the credentials from it; they are never copied here)."""
    studies = (os.path.join(options.output_dir, STUDIES_FILE) if options.studies else options.studies_file)
    params = {
        'output_dir': options.output_dir,
        'study_list': options.study_list,
        'studies': studies,
        'species_group': options.species_group,
        'validate': options.validate,
        'dgva_extraction': dgva_extraction,
        'dgva_config': config_path,
        'trace_file': os.path.join(options.output_dir, TRACE_FILE),
        'genomes_dir': pipeline.genomes_dir,
        'biosamples_cache': pipeline.biosamples_cache,
        'eva_submission_venv': pipeline.eva_submission_venv,
        'eva_sub_cli_venv': pipeline.eva_sub_cli_venv,
        'executables': dict(pipeline.executables),
        **pipeline.nextflow_overrides,
    }
    return {key: value for key, value in params.items() if value is not None}


def nextflow_command(options: RunOptions, pipeline: PipelineConfig) -> List[str]:
    command = [pipeline.nextflow, 'run', str(NEXTFLOW_DIR / 'main.nf')]
    if pipeline.nextflow_config:
        command += ['-c', pipeline.nextflow_config]
    command += ['-params-file', os.path.join(options.output_dir, RUN_PARAMS_FILE),
                '-work-dir', pipeline.work_dir or os.path.join(options.output_dir, WORK_DIR),
                '-with-trace', os.path.join(options.output_dir, TRACE_FILE)]
    if options.resume:
        command.append('-resume')
    return command


def check_resumable(params_path, params):
    """A resumed run keeps its options: resuming with other studies would mix two runs in one directory."""
    if not os.path.exists(params_path):
        return
    with open(params_path) as handle:
        previous = yaml.safe_load(handle) or {}
    changed = [key for key in RUN_OPTION_PARAMS if previous.get(key) != params.get(key)]
    if changed:
        raise RunError(f'{params_path}: the run was started with other {", ".join(changed)}; resume it with the same '
                       f'options, or use another output directory')


def final_status_record(output_dir):
    """The status record again, after Nextflow has exited: the trace is then complete, so a step killed by the
    executor on its last try is recorded even when it ended after the in-run STATUS_RECORD."""
    steps = os.path.join(output_dir, STATUS_DIR, 'status_steps.tsv')
    trace = os.path.join(output_dir, TRACE_FILE)
    if not os.path.exists(steps):
        return None
    return pipeline_status.write_status_record(
        [steps], os.path.join(output_dir, STATUS_DIR), os.path.join(output_dir, PLAN_DIR),
        trace_path=trace if os.path.exists(trace) else None)


def run(options: RunOptions, pipeline: PipelineConfig, config_path, check_privileges: Callable[[], None],
        dry_run=False, dgva_extraction=None, run_command=subprocess.call):
    """Start (or resume) a run; returns Nextflow's exit code."""
    if not (NEXTFLOW_DIR / 'main.nf').exists():
        raise RunError(f'{NEXTFLOW_DIR / "main.nf"} not found: the dgva_extraction installation is incomplete')
    params = run_params(options, pipeline, config_path, dgva_extraction or dgva_extraction_executable())
    command = nextflow_command(options, pipeline)
    params_path = os.path.join(options.output_dir, RUN_PARAMS_FILE)
    if options.resume:
        check_resumable(params_path, params)
    if dry_run:
        print(f'# {params_path}')
        print(yaml.safe_dump(params, sort_keys=False), end='')
        if options.studies:
            print(f'# {params["studies"]}: {" ".join(options.studies)}')
        print(f'# from {options.output_dir}, with {CONFIG_ENVIRONMENT_VARIABLE}={config_path}')
        print(' '.join(command))
        return 0

    check_privileges()
    os.makedirs(options.output_dir, exist_ok=True)
    if options.studies:
        with open(params['studies'], 'w') as handle:
            handle.write(''.join(f'{study}\n' for study in options.studies))
    with open(params_path, 'w') as handle:
        yaml.safe_dump(params, handle, sort_keys=False)
    logger.info('Running ' + ' '.join(command))
    exit_code = run_command(command, cwd=options.output_dir,
                            env={**os.environ, CONFIG_ENVIRONMENT_VARIABLE: config_path})
    counts = final_status_record(options.output_dir)
    if counts is not None:
        print(', '.join(f'{state} {count}' for state, count in sorted(counts.items())) +
              f'. Status record in {os.path.join(options.output_dir, STATUS_DIR)}')
    return exit_code
