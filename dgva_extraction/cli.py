"""dgva-extraction command line.

Every command that reads the database runs only with the SELECT-only account: the connection is refused if the
session holds any write privilege (see dgva_extraction.database_connection).
"""
import argparse
import glob
import logging
import os
import shutil
import sys
import time

from ebi_eva_common_pyutils.logger import logging_config as log_cfg

from dgva_extraction import __version__, check_queries
from dgva_extraction.config import database_config, load_config
from dgva_extraction.database_connection import DgvaDatabase
from dgva_extraction.vcf_definitions import SymbolicAlleles
from dgva_extraction.study_reader import StudyReader, study_side_list, write_side_list
from dgva_extraction.biosample_lookup import BioSampleLookup
from dgva_extraction.study_extraction import StudyExtraction
from dgva_extraction.report_helpers import write_rows
from dgva_extraction.submission_metadata import Assembly, Loss, MetadataBuilder, MetadataError, RefSeqOnlyAssembly, \
    StudyMetadataRows, read_sample_links, study_vcfs, write_json, write_losses, write_reference_subset
from dgva_extraction.reference_genome import FastaReference, Genome

logger = log_cfg.get_logger(__name__)


def connect(args):
    return DgvaDatabase.connect(database_config())


def check_privileges(args):
    with connect(args):
        print('The session holds no write privilege.')
    return 0


def list_studies(args):
    with connect(args) as database:
        rows = list(database.stream('study_assembly_list', {'study': args.study}))
    if not rows:
        logger.error('No study found')
        return 1
    write_rows(args.output, list(rows[0]), rows)
    submitted = sum(row['submitted_variants'] or 0 for row in rows)
    to_convert = sum(1 for row in rows if (row['submitted_placements'] or 0) > 0)
    print(f'{len({row["study_accession"] for row in rows})} studies, {to_convert} submitted study-assemblies, '
          f'{submitted} submitted variants. Written to {args.output}')
    return 0


def check_types(args):
    alleles = SymbolicAlleles.load()
    with connect(args) as database:
        rows = list(database.stream('so_terms', {}))
    missing = 0
    for row in rows:
        entry = alleles.for_term(row['so_term'] or '')
        allele = 'NOT IN TABLE' if entry is None else (entry.allele or 'none (refused)')
        missing += entry is None and row['variants'] > 0
        print(f'{row["region_or_call"]}\t{row["exchange_type"]}\t{row["so_term"]}\t{row["so_id"]}\t'
              f'{row["variants"]}\t{allele}')
    return 1 if missing else 0


def side_list(args):
    with connect(args) as database:
        entries = study_side_list(database, args.study)
    write_side_list(args.output, entries)
    print(f'{len(entries)} variants of {args.study} are in no VCF. Written to {args.output}')
    return 0


def duplicate_placements(args):
    with connect(args) as database:
        return check_queries.duplicate_placements(database, args)


CHECK_STEPS = tuple(check_queries.STEPS)


def run_checks(args):
    """The off-hours checks (check_queries, check_summaries): one TSV per step and summary.md, written after each
    step."""
    os.makedirs(args.output_dir, exist_ok=True)
    steps = args.step or list(CHECK_STEPS)
    summary_path = os.path.join(args.output_dir, 'summary.md')
    lines = ['# dgva-extraction checks', '',
             f'Started {time.strftime("%Y-%m-%d %H:%M:%S")}; steps: {", ".join(steps)}'
             + (f'; study: {args.study}' if args.study else '; all studies') + '.', '']
    failed = []
    context = {}
    with connect(args) as database:
        for step in steps:
            logger.info(f'Check {step}: started')
            started = time.time()
            try:
                step_lines = check_queries.STEPS[step](database, args, context)
            except Exception as error:  # A failed step is reported; the others still run.
                logger.exception(f'Check {step} failed')
                failed.append(step)
                step_lines = [f'- **Failed:** {type(error).__name__}: {error}']
            elapsed = time.time() - started
            logger.info(f'Check {step}: {elapsed:.0f} s')
            lines += [f'## {step} ({elapsed:.0f} s)', ''] + step_lines + ['']
            with open(summary_path, 'w') as handle:
                handle.write('\n'.join(lines))
    print('\n'.join(lines))
    return 1 if failed else 0


# Regions and calls go to separate VCFs, for separate EVA analyses: the regions are DGVa's clusters of the submitted
# calls, not the raw submitted data (docs/vcf-representation.md). The calls are split further, one VCF per merged
# discovery or genotyping description: <study>_<assembly>_<description>.calls.vcf when the study has
# several, <study>_<assembly>.calls.vcf otherwise.
def extract(args):
    started = time.monotonic()
    os.makedirs(args.output_dir, exist_ok=True)
    fasta = FastaReference(args.fasta)
    extraction = StudyExtraction(args.study, args.assembly, args.output_dir,
                                 Genome(fasta, args.assembly_report, args.assembly),
                                 source=f'dgva-extraction {__version__}')
    try:
        with connect(args) as database:
            reader = StudyReader(database, args.study, args.assembly)
            try:
                status = extraction.run(reader)
            finally:
                extraction.write_reports(reader, started)
    finally:
        extraction.abort()  # no-op for a finished writer; removes temporary files otherwise
        fasta.close()
    print(extraction.summary(reader))
    return status


def reference_files(reference_dir, assembly):
    """The FASTA and assembly report of an assembly in <reference_dir>/<assembly>/ (the layout of the sample runs)."""
    directory = os.path.join(reference_dir, assembly)
    fastas = sorted(glob.glob(os.path.join(directory, '*.fna')) + glob.glob(os.path.join(directory, '*.fa')) +
                    glob.glob(os.path.join(directory, '*.fasta')))
    reports = sorted(glob.glob(os.path.join(directory, '*_assembly_report.txt')))
    if not fastas or not reports:
        raise MetadataError(f'{directory} needs an uncompressed FASTA and an *_assembly_report.txt')
    return fastas[0], reports[0]


def _link(source, directory, hard=False):
    """Link a file into the submission directory. VCFs get a hard link (a copy across file systems): eva-sub-cli
    records file sizes under the resolved path (readlink -f) and then can't match a symlinked VCF to its metadata
    entry, so fileSize and md5 come out empty and fail the schema."""
    target = os.path.join(directory, os.path.basename(source))
    if os.path.lexists(target):
        os.remove(target)
    if not hard:
        os.symlink(os.path.abspath(source), target)
        return target
    try:
        os.link(source, target)
    except OSError:
        shutil.copyfile(source, target)
    return target


def metadata(args):
    """Write the eva-sub-cli submission directory of a study: the metadata JSON, links to its VCFs and
    assembly reports, and a FASTA cut down to the sequences the VCFs use."""
    os.makedirs(args.output_dir, exist_ok=True)
    files = study_vcfs(args.study, args.extraction_dir)
    sample_links = read_sample_links(os.path.join(args.extraction_dir, f'{args.study}.samples.tsv'))
    assemblies, reference_fasta, mapping, left_out = {}, {}, ['vcf,fasta,report'], []
    for accession in sorted({vcf.assembly for vcf in files}):
        fasta, report = reference_files(args.reference_dir, accession)
        try:
            assemblies[accession] = Assembly.from_report(accession, report, fasta)
        except RefSeqOnlyAssembly:
            count = sum(1 for vcf in files if vcf.assembly == accession)
            left_out.append(Loss('analysis', accession, f'RefSeq-only assembly (no GCA): its {count} VCF(s) are left '
                                                        f'out; how to submit them is an open decision'))
            logger.warning('%s: %s has no GenBank accession; its %s VCF(s) are left out', args.study, accession,
                           count)
            continue
        subset = os.path.join(args.output_dir, f'{args.study}_{accession}.reference.fna')
        chromosomes = set().union(*(vcf.chromosomes for vcf in files if vcf.assembly == accession))
        missing = write_reference_subset(fasta, chromosomes, subset)
        if missing:
            raise MetadataError(f'{args.study} {accession}: VCF sequences not in {fasta}: {", ".join(missing)}')
        reference_fasta[accession] = os.path.basename(subset)
        report_link = _link(report, args.output_dir)
        for vcf in files:
            if vcf.assembly == accession:
                mapping.append(f'{_link(vcf.path, args.output_dir, hard=True)},{subset},{report_link}')
    files = [vcf for vcf in files if vcf.assembly in assemblies]
    if not files:
        raise MetadataError(f'{args.study}: every assembly is RefSeq-only; nothing eva-sub-cli can validate')
    lookup = BioSampleLookup(args.biosamples_cache, enabled=not args.no_biosamples_lookup)
    with connect(args) as database:
        rows = StudyMetadataRows.read(database, args.study)
    builder = MetadataBuilder(args.study, rows, files, assemblies, sample_links, lookup, reference_fasta)
    document = builder.build()
    builder.losses[:0] = left_out
    write_json(os.path.join(args.output_dir, 'metadata.json'), document)
    write_losses(os.path.join(args.output_dir, f'{args.study}.metadata_losses.tsv'), args.study, builder.losses)
    with open(os.path.join(args.output_dir, 'vcf_mapping_file.csv'), 'w') as handle:
        handle.write('\n'.join(mapping) + '\n')
    samples = document['sample']
    accessioned = sum(1 for sample in samples if 'bioSampleAccession' in sample)
    print(f'{args.study}: {len(document["analysis"])} analyses, {len(document["files"])} files, {len(samples)} samples '
          f'({accessioned} with a BioSample accession); {len(builder.losses)} losses listed. '
          f'Submission directory: {args.output_dir}')
    return 0


def build_parser():
    parser = argparse.ArgumentParser(prog='dgva-extraction', description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--version', action='version', version=__version__)
    parser.add_argument('--config', help='YAML configuration with a DGVA section, kept outside the repository. '
                                         'Default: $DGVA_EXTRACTION_CONFIG, then ~/.dgva_extraction_config.yml')
    parser.add_argument('--debug', action='store_true', default=False,
                        help='Set the logging to debug level')
    commands = parser.add_subparsers(dest='command', required=True)

    commands.add_parser('check-privileges', help='Connect and check that the session cannot write')

    command = commands.add_parser('list-studies', help='Studies and assemblies with their counts per class')
    command.add_argument('--study', default='ALL', help='One study accession, or ALL (default; slow)')
    command.add_argument('--output', required=True)

    commands.add_parser('check-types', help='Variant types in use, and their symbolic allele')

    command = commands.add_parser('side-list', help='Variants of a study that are in no VCF')
    command.add_argument('--study', required=True)
    command.add_argument('--output', required=True)

    command = commands.add_parser('duplicate-placements',
                                  help='Examples of variants with several submitted placements on one assembly')
    command.add_argument('--study', required=True, help='Study accession')
    command.add_argument('--limit', type=int, default=20, help='Number of variants to show (default 20)')
    command.add_argument('--per-study', type=int, default=3, help='At most this many variants per study (default 3)')
    command.add_argument('--output', required=True)

    command = commands.add_parser('checks', help='Off-hours checks over the whole database (full scans): study list, '
                                                 'types in use, calls analyses per experiment, validations, samples')
    command.add_argument('--output-dir', required=True)
    command.add_argument('--step', action='append', choices=CHECK_STEPS,
                         help='Run only this step (repeatable). Default: all, in order')
    command.add_argument('--study', help='Restrict the per-study steps to one study (a short trial)')

    command = commands.add_parser('extract', help='Write the VCF of one study on one submitted assembly')
    command.add_argument('--study', required=True)
    command.add_argument('--assembly', required=True, help='Assembly accession, as in VARIANT_PLACEMENT')
    command.add_argument('--fasta', required=True, help='Uncompressed FASTA of the assembly (indexed if needed)')
    command.add_argument('--assembly-report', help='NCBI assembly report: contig order and name aliases')
    command.add_argument('--output-dir', required=True)

    command = commands.add_parser('metadata', help='Write the eva-sub-cli metadata JSON and submission directory of '
                                                   'one study, from the files extract wrote')
    command.add_argument('--study', required=True)
    command.add_argument('--extraction-dir', required=True, help='Where extract wrote the study\'s VCFs')
    command.add_argument('--reference-dir', required=True,
                         help='Holds <assembly>/ with the FASTA and *_assembly_report.txt of each assembly')
    command.add_argument('--output-dir', required=True, help='The submission directory to write')
    command.add_argument('--biosamples-cache', default=os.path.expanduser('~/.dgva_extraction_biosamples.tsv'),
                         help='Answers of the BioSamples lookups of Coriell IDs, reused between runs')
    command.add_argument('--no-biosamples-lookup', action='store_true',
                         help='Don\'t query BioSamples: Coriell samples get a new bioSampleObject')
    return parser


COMMANDS = {'check-privileges': check_privileges, 'list-studies': list_studies, 'check-types': check_types,
            'side-list': side_list, 'duplicate-placements': duplicate_placements, 'checks': run_checks,
            'extract': extract, 'metadata': metadata}


def main(argv=None):
    log_cfg.add_stdout_handler()
    args = build_parser().parse_args(argv)
    if args.debug:
        log_cfg.set_log_level(logging.DEBUG)
    load_config(args.config)
    return COMMANDS[args.command](args)


if __name__ == '__main__':
    sys.exit(main())
