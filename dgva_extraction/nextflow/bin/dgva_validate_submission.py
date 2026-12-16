#!/usr/bin/env python
"""Validate an eva-sub-cli submission directory natively, as `eva-sub-cli.py --tasks validate` does, but with the
call-home telemetry off (call_home=None).

Exits 0 when eva-sub-cli records the submission as ready for EVA. Otherwise prints a ValidationError line with the
failed checks of validation_output/report.txt (the pipeline's status cause and detail), and exits 1."""
import os
import sys

import yaml
from ebi_eva_common_pyutils.logger import logging_config
from eva_sub_cli import SUB_CLI_CONFIG_FILE
from eva_sub_cli.orchestrator import NATIVE, VALIDATE, orchestrate_process
from eva_sub_cli.validators.validator import READY_FOR_SUBMISSION_TO_EVA


def failed_checks(submission_dir):
    report = os.path.join(submission_dir, 'validation_output', 'report.txt')
    if not os.path.exists(report):
        return []
    with open(report) as handle:
        return sorted({line.replace('❌', '').strip() for line in handle if '❌' in line})


def main(submission_dir):
    logging_config.add_stdout_handler()
    submission_dir = os.path.abspath(submission_dir)
    # eva-sub-cli resolves the metadata's file names (VCFs, reference FASTA, assembly report) from the working
    # directory, and they are named relative to the submission directory.
    os.chdir(submission_dir)
    orchestrate_process(submission_dir=submission_dir, metadata_json=os.path.join(submission_dir, 'metadata.json'),
                        metadata_xlsx=None, tasks=[VALIDATE], executor=NATIVE, call_home=None)
    with open(os.path.join(submission_dir, SUB_CLI_CONFIG_FILE)) as handle:
        ready = (yaml.safe_load(handle) or {}).get(READY_FOR_SUBMISSION_TO_EVA, False)
    if ready:
        return 0
    failed = failed_checks(submission_dir)
    print(f'ValidationError: {len(failed)} failed check(s): {"; ".join(failed)}')
    return 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
