from factories import experiment_row

from dgva_extraction.experiment_descriptions import DESCRIPTION_KEY, Descriptions
from dgva_extraction.vcf_definitions import quote_header_text


def test_descriptions_are_merged_and_ordered_discovery_genotyping_then_validation():
    descriptions = Descriptions.from_rows([
        experiment_row(13, 3, experiment_type='Validation', method='FISH', has_calls=0),
        experiment_row(10, 10, platform='Illumina 1M'),
        experiment_row(11, 1), experiment_row(12, 2),
        experiment_row(14, 4, experiment_type='Genotyping'),
        experiment_row(15, 1, study='estd2'),
    ])
    merged = descriptions.merged('estd1')
    assert [(group.description_id, group.submitter_ids) for group in merged] == [
        ('D1', [1, 2]), ('D2', [10]), ('G1', [4]), ('V1', [3])]
    assert [group.has_calls for group in merged] == [True, True, True, False]


def test_header_line_quotes_free_text_and_leaves_out_empty_parts():
    row = experiment_row(1, platform='ISCA 44K 024614, v2')
    row['detection_method'] = None
    (key, value), = Descriptions.from_rows([row]).header_lines('estd1', {'D1'})
    assert key == DESCRIPTION_KEY
    assert value == ('<ID=D1,Type=Discovery,MethodType="Oligo aCGH",AnalysisType="Probe signal intensity",'
                     'Platform="ISCA 44K 024614, v2",SubmitterExperimentIds="1">')


def test_header_lines_describe_only_the_given_descriptions_in_id_order():
    descriptions = Descriptions.from_rows([
        experiment_row(1), experiment_row(2, platform='Illumina 1M'),
        experiment_row(3, experiment_type='Validation', method='PCR', has_calls=0),
        experiment_row(4, experiment_type='Validation', method='FISH', has_calls=0)])
    lines = descriptions.header_lines('estd1', {'V2', 'D2'})
    assert [value.split(',', 1)[0] for _, value in lines] == ['<ID=D2', '<ID=V2']


def test_several_values_of_a_part_are_joined_with_a_bar():
    rows = [experiment_row(1, platform='Affymetrix 250K Sty'), experiment_row(1, platform='Affymetrix 250K Nsp')]
    group, = Descriptions.from_rows(rows).merged('estd1')
    assert group.parts['platform_name'] == ['Affymetrix 250K Nsp', 'Affymetrix 250K Sty']
    assert 'Platform="Affymetrix 250K Nsp | Affymetrix 250K Sty"' in group.header_value()


def test_quotes_and_backslashes_are_escaped():
    assert quote_header_text('a "b" c\\d') == '"a \\"b\\" c\\\\d"'
