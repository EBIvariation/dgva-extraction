"""The file layout of one study's extraction, and the field table, without a database."""
import os

import pytest

from dgva_extraction.study_extraction import StudyExtraction
from dgva_extraction.extraction_errors import ExtractionError
from dgva_extraction.info_fields import info_from_row
from dgva_extraction.sample_routing import VcfSample
from factories import call, region


def extraction(tmp_path, genome, descriptions):
    study = StudyExtraction('estd1', 'GCA_TEST.1', str(tmp_path), genome, source='test')
    study.calling_descriptions = descriptions
    study.samples_of = {'S1': VcfSample('S1', 'sample', 1, None, 3)}
    return study


def written_path(writer):
    return os.path.basename(writer.output_path)


def test_one_description_gives_one_calls_vcf_and_one_regions_vcf(tmp_path, genome):
    study = extraction(tmp_path, genome, ('D1',))
    assert written_path(study.writer_for(region())) == 'estd1_GCA_TEST.1.regions.vcf'
    assert written_path(study.writer_for(call(experiment_description='D1'))) == 'estd1_GCA_TEST.1.calls.vcf'


def test_several_descriptions_and_samples_each_get_their_vcf(tmp_path, genome):
    study = extraction(tmp_path, genome, ('D1', 'D2'))
    writer = study.writer_for(call(experiment_description='D2'), sample='S1')
    assert written_path(writer) == 'estd1_GCA_TEST.1_D2.S1.calls.vcf'
    assert ('SAMPLE', '<ID=S1,Type=Sample,Description="DGVa sample S1 of study estd1">') in writer.meta_lines
    assert study.writer_for(call(experiment_description='D2'), sample='S1') is writer
    assert set(study.writers) == {'calls_D2.S1'}


def test_a_call_with_another_description_fails_the_study(tmp_path, genome):
    with pytest.raises(ExtractionError, match='not one of the study\'s calling descriptions'):
        extraction(tmp_path, genome, ('D1',)).writer_for(call(experiment_description='D9'))


def test_field_table_reads_rows_with_fewer_columns():
    # A translocation region's row has only the submitter ID and description of the table's columns.
    row = {'submitter_variant_id': ' t1 ', 'variant_description': 'Balanced', 'variant_description_max': 'Balanced'}
    assert info_from_row('esv1', row, is_call=False) == {'SUBMITTER_VARIANT_ID': 't1', 'DESCRIPTION': 'Balanced'}


def test_field_table_writes_call_only_fields_on_calls():
    row = {'clinical_significance': 'Likely pathogenic', 'variant_origin': 'Somatic'}
    assert info_from_row('esv1', row, is_call=False) == {}
    assert info_from_row('essv1', row, is_call=True) == {'CLNSIG': ['Likely_pathogenic'], 'VARIANT_ORIGIN': 'Somatic'}
