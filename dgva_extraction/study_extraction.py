"""One study on one assembly, from the reader's records to its VCFs, side list and statistics.

The files are:
- <study>_<assembly>.regions.vcf for the regions;
- <study>_<assembly>[_<description>].calls.vcf for the calls, one per experiment description when the study has
  several;
- <...>.<sample>.calls.vcf instead, one per sample, when the calls have samples (dgva_extraction.sample_routing
  decides).
A file part (".remapped" for the remappings files) goes before the kind: <...>.remapped.calls.vcf.

Every calls VCF names its own experiment description (##DGVa_calls_experiment_description) and describes it and the
validation descriptions its records name (##DGVa_experiment_description=<ID=...>).

A writer is created when its first record comes. One refused record fails the study: no VCF is written.
"""
import os
import time

from ebi_eva_common_pyutils.logger import logging_config as log_cfg

from dgva_extraction.experiment_descriptions import CALLS_DESCRIPTION_KEY
from dgva_extraction.genotype import GenotypeError, PloidyMap
from dgva_extraction.extraction_errors import ExtractionError
from dgva_extraction.study_reader import write_side_list
from dgva_extraction.reference_genome import ReferenceLookupError
from dgva_extraction.report_helpers import peak_memory_mb, write_rows
from dgva_extraction.sample_routing import (SAMPLE_HEADER_KEY, CopyNumberError, SampleRouter, VcfSample,
                                            file_name_part, sample_header_value)
from dgva_extraction.vcf_writer import HandlePool, StudyVcfWriter, VcfLineBuilder

logger = log_cfg.get_logger(__name__)

REGIONS = 'regions'
# A call that can't be split by sample is refused with this reason.
SAMPLE_ROUTING_ERRORS = {GenotypeError: 'invalid_genotype', ReferenceLookupError: 'unknown_chromosome',
                         CopyNumberError: 'invalid_copy_number'}


def write_experiment_descriptions(path, descriptions):
    rows = list(descriptions.rows())
    write_rows(path, list(rows[0]) if rows else ['study_accession', 'experiment_type', 'description_id'], rows)


class StudyExtraction:
    def __init__(self, study, assembly, output_dir, genome, source, file_part='', meta_lines=(), study_files=True):
        """`file_part` goes before the kind in every VCF name, `meta_lines` in every VCF header; `study_files`
        writes the study's samples and experiment descriptions."""
        self.study = study
        self.assembly = assembly
        self.output_dir = output_dir
        self.prefix = os.path.join(output_dir, f'{study}_{assembly}')
        self.genome = genome
        self.source = source
        self.file_part = file_part
        self.meta_lines = list(meta_lines)
        self.study_files = study_files
        self.builder = VcfLineBuilder(genome)
        # One open-file pool for every writer: a study can have thousands of per-sample VCFs.
        self.pool = HandlePool.for_system()
        # Label -> writer: 'regions', then 'calls[_<description>][.<sample>]'.
        self.writers = {}
        self.samples_of = {}
        self.samplesets = {}
        self.calling_descriptions = ()
        self.descriptions = None
        # Calls writer label -> the description IDs its header describes: its own and its records' validations.
        self.described = {}
        self.router = None

    def run(self, reader):
        """Read and write every record; returns the exit status (1 when a record was refused)."""
        self.write_records(reader)
        return self.finish(placement_method_unknown=bool(reader.counts['null_method_placements']))

    def write_records(self, reader):
        """Read every record and write it to its temporary VCF; `finish` then writes the VCFs."""
        records = reader.records()
        self.calling_descriptions = reader.descriptions.calling_descriptions(self.study)
        self.descriptions = reader.descriptions
        self.samples_of = {sample.name: sample for sample in reader.study_samples.samples}
        self.samplesets = reader.samplesets
        if self.study_files:
            write_experiment_descriptions(os.path.join(self.output_dir, f'{self.study}.experiment_descriptions.tsv'),
                                          reader.descriptions)
            write_rows(os.path.join(self.output_dir, f'{self.study}.samples.tsv'), VcfSample.COLUMNS,
                       [sample.row() for sample in reader.study_samples.samples])
        self.router = SampleRouter(reader.study_samples, PloidyMap.load(), reader.taxonomy_id, self.genome)
        for record in records:
            if record.kind.value == 'region':
                self.writer_for(record).write(record)
            else:
                self.write_call(record)

    def write_call(self, record):
        """A call goes to its description's VCF, or to one per sample; one that can't be split is refused."""
        try:
            per_sample = self.router.per_sample_records(record)
        except tuple(SAMPLE_ROUTING_ERRORS) as error:
            targets = self.router.targets(record) or [None]
            self.writer_for(record, targets[0]).refuse(record, SAMPLE_ROUTING_ERRORS[type(error)], str(error))
            return
        for sample, sample_record in per_sample:
            self.writer_for(sample_record, sample).write(sample_record)

    def writer_for(self, record, sample=None):
        if record.kind.value == 'region':
            return self.writers.get(REGIONS) or self._new_writer(REGIONS, f'{self.prefix}{self.file_part}.regions.vcf',
                                                                     'regions')
        description = record.experiment_description
        if description not in self.calling_descriptions:
            raise ExtractionError(f'{record.accession}: description {description} is not one of the study\'s '
                                  f'calling descriptions ({", ".join(self.calling_descriptions)})')
        several = len(self.calling_descriptions) > 1
        label = f'calls_{description}' if several else 'calls'
        path = f'{self.prefix}_{description}' if several else self.prefix
        extra_meta = [(CALLS_DESCRIPTION_KEY, description)]
        line_builder = None
        if sample is not None:
            label += f'.{file_name_part(sample)}'
            path += f'.{file_name_part(sample)}'
            vcf_sample = self.samples_of[sample]
            extra_meta.append((SAMPLE_HEADER_KEY, sample_header_value(self.study, vcf_sample,
                                                                      self.samplesets.get(vcf_sample.link_id))))
            line_builder = VcfLineBuilder(self.genome, self.builder.key_table, self.builder.alleles, samples=[sample])
        if label not in self.writers:
            self._new_writer(label, f'{path}{self.file_part}.calls.vcf', 'calls', extra_meta, line_builder)
            self.described[label] = {description}
        self.described[label].update(value.split(':', 1)[0] for value in record.info.get('VALIDATION_RESULT', ()))
        return self.writers[label]

    def _new_writer(self, label, path, kind, extra_meta=(), line_builder=None):
        self.writers[label] = StudyVcfWriter(
            path, line_builder or self.builder, reference_name=self.assembly,
            meta_lines=[('DGVa_study', self.study), ('DGVa_assembly', self.assembly), ('DGVa_records', kind),
                        *self.meta_lines, *extra_meta],
            source=self.source, handle_pool=self.pool)
        return self.writers[label]

    def finish(self, placement_method_unknown=False):
        refused = sum(sum(writer.statistics.refused.values()) for writer in self.writers.values())
        if refused:
            logger.error('%s %s failed: %s record(s) refused; no VCF was written. See the statistics.',
                         self.study, self.assembly, refused)
            self.abort()
            return 1
        for label, writer in self.writers.items():
            if writer.statistics.written == 0:
                writer.abort()
                continue
            if label in self.described:
                writer.meta_lines.extend(self.descriptions.header_lines(self.study, self.described[label]))
            if placement_method_unknown:
                writer.meta_lines.append(('DGVa_placement_method', 'unknown'))
            writer.finish()
        return 0

    def abort(self):
        """Remove the temporary files of every writer not finished."""
        for writer in self.writers.values():
            writer.abort()

    def write_reports(self, reader, started):
        """The side list and the statistics file: per VCF, then the reader's counts and the run's figures."""
        write_side_list(self.prefix + '.side_list.tsv', reader.side_list)
        with open(self.prefix + '.stats.tsv', 'w') as handle:
            handle.write('file\tcategory\tvalue\tcount\n')
            for label, writer in sorted(self.writers.items()):
                for category, value, count in writer.statistics.report_rows():
                    handle.write(f'{label}\t{category}\t{value}\t{count}\n')
            for name, count in sorted(reader.counts.items()):
                handle.write(f'all\treader\t{name}\t{count}\n')
            handle.write(f'all\trun\tseconds\t{time.monotonic() - started:.1f}\n')
            handle.write(f'all\trun\tpeak_memory_mb\t{peak_memory_mb():.1f}\n')
            handle.write(f'all\trun\tvcf_files\t{len(self.writers)}\n')
            handle.write(f'all\trun\topen_file_limit\t{self.pool.max_open}\n')
            handle.write(f'all\trun\tfiles_reopened\t{self.pool.reopened}\n')

    def summary(self, reader):
        calls_files = [writer for label, writer in self.writers.items() if label != REGIONS]
        regions = self.writers.get(REGIONS)
        return (f'{self.study} {self.assembly}: {sum(writer.statistics.written for writer in calls_files)} call '
                f'records in {len(calls_files)} VCF(s), {regions.statistics.written if regions else 0} regions; '
                f'{len(reader.side_list)} on the side list. Statistics in {self.prefix}.stats.tsv')
