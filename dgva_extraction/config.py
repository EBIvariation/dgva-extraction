"""Configuration, through the shared `cfg` singleton of ebi-eva-common-pyutils, as in eva-submission.

The YAML file is kept outside the repository. It is found, in order, at the path given on the command line, at the
path in the DGVA_EXTRACTION_CONFIG environment variable, or at ~/.dgva_extraction_config.yml. Its DGVA section uses
the same keys as convertGVFtoVCF's config, so one file can serve both (never commit one holding real values)::

    DGVA:
      host: <database host>
      port: 1521
      service_name: <service>
      user: <SELECT-only account>
      password: <password>        # or leave it out and set DGVA_PASSWORD in the environment
      schema: DGVA                 # the schema that holds the DGVa tables
      arraysize: 10000             # rows fetched per round trip

The pipeline section holds what a deployment of the pipeline needs (docs/pipeline.md, "Configuration"), so that a
run (`dgva-extraction run`) only names its studies and output directory::

    pipeline:
      genomes_dir: /path/to/genomes                  # genome_downloader.py's output directory, kept between runs
      biosamples_cache: /path/to/dgva_extraction_biosamples.tsv
      eva_submission_venv: /path/to/eva-submission/venv   # eva-submission installed with pip
      eva_sub_cli_venv: /path/to/eva-sub-cli/venv         # eva-sub-cli installed with pip
      executables:                                   # a path, or a name on the PATH
        nextflow: /path/to/nextflow                  # optional, default: nextflow on the PATH
        vcf_validator: /path/to/vcf_validator
        vcf_assembly_checker: /path/to/vcf_assembly_checker
        biovalidator: /path/to/biovalidator
      nextflow_config: /path/to/site.config          # optional: the site's executor and resource labels
      work_dir: /path/to/work                        # optional, default: <output_dir>/work
      database_forks: 2                              # optional: overrides of nextflow/nextflow.config
      max_attempts: 3
      publish_mode: link
"""
import os
import shutil
from dataclasses import dataclass, field
from typing import Dict, Optional

from ebi_eva_common_pyutils.config import cfg

CONFIG_ENVIRONMENT_VARIABLE = 'DGVA_EXTRACTION_CONFIG'
DEFAULT_CONFIG_PATH = '~/.dgva_extraction_config.yml'
CONFIG_SECTION = 'DGVA'
DEFAULT_ARRAYSIZE = 10000
DEFAULT_SCHEMA = 'DGVA'
PASSWORD_ENVIRONMENT_VARIABLE = 'DGVA_PASSWORD'


class ConfigurationError(ValueError):
    pass


@dataclass(frozen=True)
class DatabaseConfig:
    host: str
    port: int
    service_name: str
    user: str
    password: str
    schema: str = DEFAULT_SCHEMA
    arraysize: int = DEFAULT_ARRAYSIZE

    def __repr__(self):
        # Keep the password out of logs and tracebacks.
        return (f'DatabaseConfig(host={self.host!r}, port={self.port!r}, service_name={self.service_name!r}, '
                f'user={self.user!r}, password=***, schema={self.schema!r}, arraysize={self.arraysize!r})')


def load_config(*args):
    """Load the configuration into `cfg` from the first path that exists: the ones given, then
    $DGVA_EXTRACTION_CONFIG, then ~/.dgva_extraction_config.yml. Returns the absolute path of the file loaded."""
    cfg.load_config_file(
        *args,
        os.getenv(CONFIG_ENVIRONMENT_VARIABLE),
        os.path.expanduser(DEFAULT_CONFIG_PATH),
    )
    return os.path.abspath(cfg.config_file)


def database_config():
    """The database connection details from the DGVA section of the loaded configuration."""
    section = cfg.get(CONFIG_SECTION)
    if not isinstance(section, dict):
        raise ConfigurationError(f'{cfg.config_file} has no {CONFIG_SECTION} section')
    missing = [key for key in ('host', 'port', 'service_name', 'user') if not section.get(key)]
    password = section.get('password') or os.environ.get(PASSWORD_ENVIRONMENT_VARIABLE)
    if not password:
        missing.append(f'password (or the {PASSWORD_ENVIRONMENT_VARIABLE} environment variable)')
    if missing:
        raise ConfigurationError(f'{cfg.config_file}: missing {", ".join(missing)} in the {CONFIG_SECTION} section')
    return DatabaseConfig(
        host=section['host'],
        port=int(section['port']),
        service_name=section['service_name'],
        user=section['user'],
        password=password,
        schema=section.get('schema', DEFAULT_SCHEMA),
        arraysize=int(section.get('arraysize', DEFAULT_ARRAYSIZE)),
    )


PIPELINE_SECTION = 'pipeline'
# Directories that must exist.
PIPELINE_DIRECTORIES = ('genomes_dir',)
# Virtual environments of the Python tools, and the files each must hold (relative to the environment).
PIPELINE_VIRTUAL_ENVIRONMENTS = {
    'eva_submission_venv': ('bin/python', 'bin/genome_downloader.py'),
    'eva_sub_cli_venv': ('bin/python',),
}
EXECUTABLES_KEY = 'executables'
# Programs: a path, or a name found on the PATH. nextflow defaults to the one on the PATH.
REQUIRED_EXECUTABLES = ('vcf_validator', 'vcf_assembly_checker', 'biovalidator')
DEFAULT_EXECUTABLES = {'nextflow': 'nextflow'}
PIPELINE_OPTIONAL_PATHS = ('nextflow_config', 'work_dir')
# Overrides of the defaults in nextflow/nextflow.config, passed on as they are.
PIPELINE_NEXTFLOW_OVERRIDES = ('database_forks', 'max_attempts', 'publish_mode')


@dataclass(frozen=True)
class PipelineConfig:
    genomes_dir: str
    biosamples_cache: str
    eva_submission_venv: str
    eva_sub_cli_venv: str
    executables: Dict[str, str]
    nextflow_config: Optional[str] = None
    work_dir: Optional[str] = None
    nextflow_overrides: Dict[str, object] = field(default_factory=dict)

    @property
    def nextflow(self):
        return self.executables['nextflow']


def _resolve_executable(value):
    """The absolute path of a program given as a path or as a name on the PATH; None if not found."""
    path = os.path.expanduser(str(value))
    if os.sep in path:
        return os.path.abspath(path) if os.access(path, os.X_OK) else None
    return shutil.which(path)


def _pipeline_error(message):
    return ConfigurationError(f'{cfg.config_file}: {message} in the {PIPELINE_SECTION} section')


def pipeline_config():
    """The deployment's pipeline settings from the pipeline section of the loaded configuration. Errors name the
    keys only, never their values."""
    section = cfg.get(PIPELINE_SECTION)
    if not isinstance(section, dict):
        raise ConfigurationError(f'{cfg.config_file} has no {PIPELINE_SECTION} section (docs/pipeline.md, '
                                 f'"Configuration")')
    known = (set(PIPELINE_DIRECTORIES) | set(PIPELINE_VIRTUAL_ENVIRONMENTS) | set(PIPELINE_OPTIONAL_PATHS)
             | set(PIPELINE_NEXTFLOW_OVERRIDES) | {'biosamples_cache', EXECUTABLES_KEY})
    executables_section = section.get(EXECUTABLES_KEY) or {}
    if not isinstance(executables_section, dict):
        raise _pipeline_error(f'{EXECUTABLES_KEY} must map program names to paths')
    unknown = sorted(set(section) - known) + sorted(
        f'{EXECUTABLES_KEY}.{name}' for name in set(executables_section) - set(REQUIRED_EXECUTABLES)
        - set(DEFAULT_EXECUTABLES))
    if unknown:
        raise _pipeline_error(f'unknown key(s) {", ".join(unknown)}')
    missing = [key for key in PIPELINE_DIRECTORIES + tuple(PIPELINE_VIRTUAL_ENVIRONMENTS) + ('biosamples_cache',)
               if not section.get(key)]
    missing += [f'{EXECUTABLES_KEY}.{name}' for name in REQUIRED_EXECUTABLES if not executables_section.get(name)]
    if missing:
        raise _pipeline_error(f'missing {", ".join(missing)}')

    paths = {key: os.path.abspath(os.path.expanduser(str(section[key])))
             for key in PIPELINE_DIRECTORIES + tuple(PIPELINE_VIRTUAL_ENVIRONMENTS) + PIPELINE_OPTIONAL_PATHS
             + ('biosamples_cache',) if section.get(key)}
    not_found = [key for key in PIPELINE_DIRECTORIES if not os.path.isdir(paths[key])]
    for key, files in PIPELINE_VIRTUAL_ENVIRONMENTS.items():
        not_found += [f'{key} ({name})' for name in files if not os.path.exists(os.path.join(paths[key], name))]
    if 'nextflow_config' in paths and not os.path.isfile(paths['nextflow_config']):
        not_found.append('nextflow_config')
    if not os.path.isdir(os.path.dirname(paths['biosamples_cache'])):
        not_found.append('biosamples_cache (its directory)')
    executables = {}
    for name in REQUIRED_EXECUTABLES + tuple(DEFAULT_EXECUTABLES):
        resolved = _resolve_executable(executables_section.get(name) or DEFAULT_EXECUTABLES[name])
        if resolved is None:
            not_found.append(f'{EXECUTABLES_KEY}.{name}')
        executables[name] = resolved
    if not_found:
        raise _pipeline_error(f'not found: {", ".join(not_found)}')
    return PipelineConfig(
        executables=executables,
        nextflow_overrides={key: section[key] for key in PIPELINE_NEXTFLOW_OVERRIDES if key in section},
        **paths,
    )
