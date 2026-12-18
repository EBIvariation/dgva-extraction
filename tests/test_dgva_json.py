import csv
import datetime
import json
import os

import jsonschema
import pytest
import yaml

from dgva_extraction import cli, dgva_json
from dgva_extraction.dgva_json import DgvaJsonError

from factories import experiment_row

ETC = os.path.join(os.path.dirname(dgva_json.__file__), 'etc')
TARGET_KINDS = ('dgva_json', 'vcf', 'remappings', 'archive', 'none')
# vcf targets that aren't INFO/FORMAT keys
VCF_FIELDS = ('ALT', 'sample column')


def database_rows(**overrides):
    """The rows of every dgva_json_*.sql query for a small study: two experiments sharing a platform, a sampleset,
    a sample taken from a subject with phenotypes, and a few empty values."""
    rows = {name: [] for name in dgva_json.DATABASE_QUERIES}
    rows.update({
        'dgva_json_study': [{'study_accession': 'estd1', 'display_name': 'Smith_2010', 'study_type': 'Control Set',
                             'study_type_description': 'Variants of controls', 'study_description': 'CNVs',
                             'bioproject_accession': None, 'dbgap_id': None, 'ega_id': None, 'study_url': None,
                             'hold_date': datetime.datetime(2010, 5, 1), 'creation_date':
                                 datetime.datetime(2010, 4, 2, 13, 5, 9),
                             'study_complete': 1, 'submitter_version': None, 'is_curated': 0}],
        'dgva_json_study_aliases': [{'parent_id': 'estd1', 'study_alias_name': 'Smith et al. 2010'}],
        'dgva_json_study_organisms': [{'parent_id': 'estd1', 'taxonomy_id': 9606,
                                       'species_latin_name': 'Homo sapiens'},
                                      {'parent_id': 'estd1', 'taxonomy_id': 10090,
                                       'species_latin_name': 'Mus musculus'}],
        'dgva_json_contacts': [{'study_contact_id': 1, 'contact_role': 'Submitter', 'first_name': 'Ann',
                                'last_name': None, 'contact_email': 'ann.example.org', 'contact_phone': None,
                                'affiliation_name': None, 'affiliation_address': None, 'affiliation_url': None}],
        'dgva_json_experiments': [
            {'experiment_id': 11, 'submitter_experiment_id': 1, 'experiment_type': 'Discovery',
             'experiment_site': None, 'experiment_resolution': '50 kb', 'sra_accession': None},
            {'experiment_id': 12, 'submitter_experiment_id': 2, 'experiment_type': 'Discovery',
             'experiment_site': 'Sanger', 'experiment_resolution': None, 'sra_accession': None}],
        'dgva_json_experiment_methods': [{'parent_id': 11, 'method_type': 'Oligo aCGH', 'method_resolution': None,
                                          'method_description': None},
                                         {'parent_id': 12, 'method_type': 'Oligo aCGH', 'method_resolution': None,
                                          'method_description': None}],
        'dgva_json_experiment_platforms': [{'parent_id': 11, 'platform_id': 7, 'platform_name': 'Agilent 244K'},
                                           {'parent_id': 12, 'platform_id': 7, 'platform_name': 'Agilent 244K'}],
        'dgva_json_external_links': [
            {'owner_type': 'platform', 'parent_id': 7, 'external_db_name': 'GEO', 'external_db_id': 'GPL1'},
            {'owner_type': 'sample', 'parent_id': 31, 'external_db_name': 'BioSD', 'external_db_id': 'SAMN1'}],
        'dgva_json_experiment_urls': [{'parent_id': 12, 'url': 'https://example.org/e2'}],
        'dgva_json_samplesets': [{'sampleset_id': 21, 'submitter_sampleset_id': '1', 'sampleset_name': 'controls',
                                  'sampleset_size': 30, 'sampleset_type': None, 'sampleset_sex': None,
                                  'sampleset_population': None, 'sampleset_description': None}],
        'dgva_json_sampleset_organisms': [{'parent_id': 21, 'sampleset_taxonomy_id': 9606.0}],
        'dgva_json_samples': [{'sample_id': 31, 'submitter_sample_id': 'NA12878', 'biosample_accession': None,
                               'sample_cell_type': None, 'sample_cancer': None, 'sample_karyotype': None}],
        'dgva_json_sample_samplesets': [{'parent_id': 31, 'submitter_sampleset_id': '1'}],
        'dgva_json_subjects': [{'subject_id': 41, 'submitter_subject_id': 'S1', 'subject_taxonomy_id': 9606,
                                'subject_sex': 'Female', 'subject_karyotype': None, 'subject_population': 'CEU',
                                'subject_age': '35', 'subject_age_units': 'years'}],
        'dgva_json_subject_samples': [{'parent_id': 41, 'submitter_sample_id': 'NA12878'}],
        'dgva_json_phenotypes': [{'owner_type': 'subject', 'parent_id': 41, 'phenotype_database_name': 'HP',
                                  'phenotype_database_id': 'HP:0001250'}],
        'dgva_json_phenotype_descriptions': [{'owner_type': 'subject', 'parent_id': 41,
                                              'phenotype_description': 'seizures'}],
        'dgva_json_region_assertion_methods': [{'exchange_assertion_method_id': 1.0, 'assertion_method': 'Merging',
                                                'regions': 12}],
        'dgva_json_variant_load_dates': [{'load_date': datetime.datetime(2010, 4, 2), 'region_or_call': 'call',
                                          'variants': 40}],
    })
    rows['experiment_descriptions'] = [{'description_id': 'D1', 'experiment_type': 'Discovery'}]
    rows['experiment_description_method_types'] = [{'parent_id': 'D1', 'method_type': 'Oligo aCGH'}]
    rows['experiment_description_analysis_types'] = [{'parent_id': 'D1', 'analysis_type': 'Probe signal intensity'}]
    rows['experiment_description_detection_methods'] = []
    rows['experiment_description_platform_names'] = [{'parent_id': 'D1', 'platform_name': 'Agilent 244K'},
                                                      {'parent_id': 'D1', 'platform_name': 'Agilent 4x44K, v2'}]
    rows['experiment_description_members'] = [{'parent_id': 'D1', 'submitter_experiment_id': 1},
                                              {'parent_id': 'D1', 'submitter_experiment_id': 2}]
    for row in rows['dgva_json_experiments']:
        row['experiment_description_id'] = 'D1'
    rows.update(overrides)
    return rows


def test_the_document_holds_every_row_and_validates():
    document = dgva_json.build('estd1', database_rows())
    dgva_json.validate(document)
    assert document['schemaVersion'] == dgva_json.SCHEMA_VERSION
    study = document['study']
    assert study['holdDate'] == '2010-05-01T00:00:00' and study['creationDate'] == '2010-04-02T13:05:09'
    assert study['studyComplete'] is True and study['isCurated'] is False
    assert 'bioprojectAccession' not in study  # no value, no key
    assert study['aliases'] == ['Smith et al. 2010']
    assert [organism['taxonomyId'] for organism in study['organisms']] == [9606, 10090]
    # as submitted: an email that isn't an address, no last name
    assert document['contacts'] == [{'role': 'Submitter', 'firstName': 'Ann', 'email': 'ann.example.org'}]
    first, second = document['experiments']
    assert first['experimentDescriptionId'] == 'D1' and first['experimentResolution'] == '50 kb'
    # a platform shared by two experiments: its links under both
    assert first['platforms'] == second['platforms'] == [
        {'platformName': 'Agilent 244K', 'externalLinks': [{'database': 'GEO', 'identifier': 'GPL1'}]}]
    assert 'urls' not in first and second['urls'] == ['https://example.org/e2']
    # the same fields as the calls VCF header; several values as a list, no detection method no key
    assert document['experimentDescriptions'] == [{
        'experimentDescriptionId': 'D1', 'experimentType': 'Discovery', 'methodTypes': ['Oligo aCGH'],
        'analysisTypes': ['Probe signal intensity'], 'platforms': ['Agilent 244K', 'Agilent 4x44K, v2'],
        'submitterExperimentIds': [1, 2]}]
    assert document['samplesets'][0]['taxonomyIds'] == [9606]
    assert document['samples'][0] == {'submitterSampleId': 'NA12878', 'submitterSamplesetIds': ['1'],
                                      'externalLinks': [{'database': 'BioSD', 'identifier': 'SAMN1'}]}
    subject = document['subjects'][0]
    assert subject['phenotypes'] == [{'database': 'HP', 'identifier': 'HP:0001250'}]
    assert subject['phenotypeDescriptions'] == ['seizures'] and subject['submitterSampleIds'] == ['NA12878']
    assert document['regionAssertionMethods'] == [{'exchangeAssertionMethodId': 1, 'assertionMethod': 'Merging',
                                                   'regions': 12}]
    assert document['variantLoadDates'] == [{'loadDate': '2010-04-02', 'recordType': 'call', 'variants': 40}]
    # sections with no rows are left out
    assert 'comments' not in document and 'variantsNotInVcf' not in document


def test_a_row_whose_parent_is_not_in_the_file_fails_the_study():
    rows = database_rows(dgva_json_experiment_methods=[{'parent_id': 99, 'method_type': 'PCR',
                                                        'method_resolution': None, 'method_description': None}])
    with pytest.raises(DgvaJsonError, match=r'1 row\(s\) of dgva_json_experiment_methods .* parent_id 99'):
        dgva_json.build('estd1', rows)


def test_a_flag_that_is_not_0_or_1_fails_the_study():
    rows = database_rows()
    rows['dgva_json_study'][0]['study_complete'] = 2
    with pytest.raises(DgvaJsonError, match='STUDY_COMPLETE'):
        dgva_json.build('estd1', rows)


def test_a_study_not_in_dgva_study_fails():
    with pytest.raises(DgvaJsonError, match='not in DGVA_STUDY'):
        dgva_json.build('estd1', database_rows(dgva_json_study=[]))


def test_section_counts_report_rows_per_section():
    counts = dict(dgva_json.section_counts(database_rows()))
    assert counts['experiments[]'] == 2 and counts['experiments[].platforms[].externalLinks[]'] == 1
    assert counts['samples[].externalLinks[]'] == 1 and counts['comments[]'] == 0


class FakeJsonDatabase:
    def __init__(self, rows, experiments, side_list):
        self.results = dict(rows, study_experiments=experiments, study_side_list=side_list)

    def stream(self, name, binds):
        assert binds == {'study': 'estd214'}
        return iter(self.results[name])


def write_tsv(path, columns, rows):
    with open(path, 'w') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(columns)
        writer.writerows(rows)


def test_extra_rows_read_descriptions_side_lists_pseudo_samples_and_files_not_recovered(tmp_path):
    rows = database_rows()
    rows['dgva_json_study'][0]['study_accession'] = 'estd214'
    for row in rows['dgva_json_study_aliases'] + rows['dgva_json_study_organisms']:
        row['parent_id'] = 'estd214'
    experiments = [experiment_row(11, 1, study='estd214'), experiment_row(12, 2, study='estd214', platform='Other')]
    side_list = [{'accession': 'esv9', 'region_or_call': 'call', 'reason': 'withdrawn', 'withdrawal_reason': 'dup',
                  'withdrawn_by_study': 'estd214', 'n_placements': 1, 'n_remapped': 0, 'n_no_position': 0}]
    write_tsv(tmp_path / 'estd214.samples.tsv', ['name', 'sample_type', 'link_id', 'biosample_accession', 'calls'],
              [['NA12878', 'sample', '31', '', '5'], ['1', 'sampleset', '21', '', '7'],
               ['estd214_unspecified_samples', 'unspecified', '', '', '2']])
    write_tsv(tmp_path / 'estd214_GCA_1.side_list.tsv',
              ['study', 'assembly', 'accession', 'kind', 'reason', 'placement_id', 'detail'],
              [['estd214', 'GCA_1', 'esv3', 'call', 'no_end', '77', '']])
    database = FakeJsonDatabase(rows, experiments, side_list)
    rows.update(dgva_json.extra_rows(database, 'estd214', str(tmp_path), rows))
    document = dgva_json.build('estd214', rows)
    dgva_json.validate(document)
    assert [entry['experimentDescriptionId'] for entry in document['experiments']] == ['D1', 'D2']
    assert [entry['submitterExperimentIds'] for entry in document['experimentDescriptions']] == [[1], [2]]
    assert [entry['platforms'] for entry in document['experimentDescriptions']] == [['Agilent 244K'], ['Other']]
    assert document['pseudoSamples'] == [
        {'vcfSampleName': '1', 'sampleType': 'sampleset', 'submitterSamplesetId': '1', 'calls': 7},
        {'vcfSampleName': 'estd214_unspecified_samples', 'sampleType': 'unspecified', 'calls': 2}]
    assert document['variantsNotInVcf'] == [{'accession': 'esv9', 'recordType': 'call', 'reason': 'withdrawn',
                                             'withdrawalReason': 'dup', 'withdrawnByStudy': 'estd214',
                                             'placements': 1, 'remappedPlacements': 0, 'noPositionPlacements': 0}]
    assert document['placementsNotInVcf'] == [{'accession': 'esv3', 'recordType': 'call', 'assembly': 'GCA_1',
                                               'placementId': 77, 'reason': 'no_end'}]
    assert document['submittedFilesNotRecovered'][0]['path'] == 'submissions/VLOAD_230/ALL.esv.vcf.gz'


def test_dgva_json_command_writes_the_file_and_section_counts(tmp_path, monkeypatch, capsys):
    class Session(FakeJsonDatabase):
        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def stream(self, name, binds):
            return iter(self.results[name])

    session = Session(database_rows(), [experiment_row(11, 1), experiment_row(12, 2)], [])
    monkeypatch.setattr(cli, 'connect', lambda args: session)
    monkeypatch.setattr(cli, 'load_config', lambda path: None)
    assert cli.main(['dgva-json', '--study', 'estd1', '--extraction-dir', str(tmp_path),
                     '--output-dir', str(tmp_path / 'out')]) == 0
    with open(tmp_path / 'out' / 'estd1.dgva.json') as handle:
        document = json.load(handle)
    assert document['studyAccession'] == 'estd1' and len(document['experiments']) == 2
    with open(tmp_path / 'out' / 'estd1.dgva_json_sections.tsv') as handle:
        counts = {row['section']: int(row['rows']) for row in csv.DictReader(handle, delimiter='\t')}
    assert counts['experiments[]'] == 2
    assert 'valid against schema' in capsys.readouterr().out


# --- The schema and the target check ---

def test_the_committed_schema_is_the_one_built_from_the_sections():
    """Change SECTIONS, bump SCHEMA_VERSION and run `python -m dgva_extraction.dgva_json`."""
    with open(dgva_json.SCHEMA_PATH) as handle:
        assert json.load(handle) == dgva_json.build_schema()
    jsonschema.Draft202012Validator.check_schema(dgva_json.build_schema())


def test_every_database_query_of_the_sections_has_a_sql_file():
    sql_dir = os.path.join(os.path.dirname(dgva_json.__file__), 'sql')
    files = sorted(name[:-4] for name in os.listdir(sql_dir) if name.startswith('dgva_json_'))
    assert files == dgva_json.DATABASE_QUERIES


def read_targets():
    with open(os.path.join(ETC, 'metadata_targets.tsv')) as handle:
        return list(csv.DictReader((line for line in handle if not line.startswith('#')), delimiter='\t'))


def test_every_step_1_column_has_exactly_one_target():
    step_1 = [row for row in read_targets() if row['step_1_row'] != '-']
    sources = [row['source'] for row in step_1]
    assert len(sources) == len(set(sources)), 'a step 1 column listed twice'
    for row in step_1:
        kind = row['target'].split(':')[0]
        assert kind in TARGET_KINDS, row
        assert row['target'].split(':', 1)[1].strip(), row


def test_every_target_exists():
    section_paths = {path for path, _ in dgva_json.walk()}
    value_paths = {path for path, _ in dgva_json.value_paths()}
    with open(os.path.join(ETC, 'vcf_keys.yaml')) as handle:
        vcf_keys = {entry['key'] for entry in yaml.safe_load(handle)}
    for row in read_targets():
        kind, target = row['target'].split(':', 1)
        if kind == 'dgva_json':
            assert target in value_paths | section_paths, row
        elif kind == 'vcf':
            assert target.split(' (')[0] in vcf_keys | set(VCF_FIELDS), row
        elif kind == 'remappings':
            assert target.split(' (')[0] in vcf_keys | {'side_list'}, row


def test_every_database_column_of_the_dgva_json_is_in_the_target_table():
    """The reverse check: the file holds no database value the target table doesn't list."""
    listed = {(row['source'], row['target']) for row in read_targets()}
    for path, value in dgva_json.value_paths():
        if value.is_database_column:
            assert (value.source, f'dgva_json:{path}') in listed, (value.source, path)


def test_the_files_not_recovered_have_their_fields():
    with open(dgva_json.FILES_NOT_RECOVERED_PATH) as handle:
        entries = yaml.safe_load(handle)
    for study, files in entries.items():
        for entry in files:
            assert set(entry) == {'path', 'content', 'reason'}, study
