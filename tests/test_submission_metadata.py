import datetime
import json

import pytest

from dgva_extraction.biosample_lookup import BioSampleLookup
from dgva_extraction.experiment_descriptions import Descriptions
from dgva_extraction.sample_routing import VcfSample, sample_header_value
from dgva_extraction.submission_metadata import (CURATION, DATA_ACCESS_STATEMENT, GENOTYPING_BY_ARRAY, GENOTYPING_BY_SEQUENCING,
                                      WHOLE_GENOME_SEQUENCING, Assembly, MetadataBuilder, MetadataError,
                                      StudyMetadataRows, experiment_type, read_vcf, write_reference_subset)

ASSEMBLY = 'GCF_000001405.13'
REPORT_HEADER = """# Assembly name:  GRCh37
# Taxid:          9606
# GenBank assembly accession: GCA_000001405.1
# RefSeq assembly accession: GCF_000001405.13
# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\tRelationship\tRefSeq-Accn
1\tassembled-molecule\t1\tChromosome\tCM000663.1\t=\tNC_000001.10
"""


def vcf(tmp_path, name, records='calls', description='D1', sample=None, sample_type=None, chromosomes=('NC_1',)):
    lines = ['##fileformat=VCFv4.4', '##DGVa_study=estd1', f'##DGVa_assembly={ASSEMBLY}', f'##DGVa_records={records}']
    if records == 'calls':
        lines.append(f'##DGVa_calls_experiment_description={description}')
        # the study's descriptions, as extract writes them: they don't change the file's own description
        lines += [f'##DGVa_experiment_description=<ID={other},Type=Discovery,SubmitterExperimentIds="1">'
                  for other in ('D1', 'D2')]
    if sample:
        lines.append(f'##SAMPLE={sample_header_value("estd1", VcfSample(sample, sample_type, None, None, 1))}')
    header = '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'
    lines.append(header + (f'\tFORMAT\t{sample}' if sample else ''))
    lines += [f'{chromosome}\t1\t.\tA\t<DEL>\t.\t.\t.' for chromosome in chromosomes]
    path = tmp_path / name
    path.write_text('\n'.join(lines) + '\n')
    return read_vcf(str(path))


def assembly(tmp_path):
    report = tmp_path / 'report.txt'
    report.write_text(REPORT_HEADER)
    return Assembly.from_report(ASSEMBLY, str(report), 'genome.fna')


def experiment_rows(*descriptions):
    """(experiment ID, type, method, analysis, platform) -> study_experiments.sql rows."""
    return [{'study_accession': 'estd1', 'experiment_id': experiment_id, 'submitter_experiment_id': experiment_id,
             'experiment_type': kind, 'method_type': method, 'analysis_type': analysis, 'detection_method': None,
             'platform_name': platform, 'has_calls': 1}
            for experiment_id, kind, method, analysis, platform in descriptions]


def contact(role='Submitter', first='Ada', last='Lovelace', email='ada@example.org', affiliation='Lab', **extra):
    return {'study_contact_id': len(role), 'contact_role': role, 'first_name': first, 'last_name': last,
            'contact_email': email, 'contact_phone': None, 'affiliation_name': affiliation,
            'affiliation_address': None, **extra}


def rows(contacts=None, organisms=((9606, 'Homo sapiens'),), samples=(), sample_links=(), samplesets=(),
         experiments=((1, 'Discovery', 'Oligo aCGH', 'Probe signal intensity', 'Agilent 244K'),), **study):
    study_row = {'study_accession': 'estd1', 'display_name': 'Smith_et_al_2010', 'study_type': 'Control Set',
                 'study_type_description': 'Control samples. ', 'bioproject_accession': None, 'dbgap_id': None,
                 'ega_id': None, 'study_url': None, 'hold_date': None, 'study_description': 'A study of CNVs.',
                 **study}
    return StudyMetadataRows(
        study_row, [contact()] if contacts is None else contacts,
        [{'taxonomy_id': taxonomy, 'species_latin_name': name} for taxonomy, name in organisms],
        [{'pubmed_id': 123}], [], list(samples), list(sample_links), list(samplesets), [],
        Descriptions.from_rows(experiment_rows(*experiments)))


def sample_row(sample_id, name, **extra):
    return {'sample_id': sample_id, 'submitter_sample_id': name, 'biosample_accession': None,
            'sample_cell_type': None, 'sample_cancer': None, 'sample_karyotype': None,
            'submitter_subject_id': f'S{sample_id}', 'subject_taxonomy_id': 9606, 'subject_species': 'Homo sapiens',
            'subject_sex': 'Female', 'subject_population': None, 'subject_age': None, 'subject_age_units': None,
            **extra}


def build(tmp_path, files, study_rows=None, sample_links=None, lookup=None):
    builder = MetadataBuilder('estd1', study_rows or rows(), files, {ASSEMBLY: assembly(tmp_path)},
                              sample_links or {}, lookup or BioSampleLookup(enabled=False),
                              {ASSEMBLY: 'estd1_ref.fna'})
    return builder.build(), builder


@pytest.mark.parametrize('methods, analyses, expected', [
    ({'Oligo aCGH'}, {'Probe signal intensity'}, (GENOTYPING_BY_ARRAY, True)),
    ({'Sequencing'}, {'Read depth'}, (WHOLE_GENOME_SEQUENCING, True)),
    ({'Sequencing'}, {'Genotyping'}, (GENOTYPING_BY_SEQUENCING, True)),
    ({'Merging'}, {'Merging'}, (CURATION, True)),
    ({'FISH'}, {'Manual observation'}, (CURATION, False)),
    ({'Sequencing', 'SNP array'}, {'Read depth'}, (CURATION, False)),
])
def test_experiment_type_mapping(methods, analyses, expected):
    assert experiment_type(methods, analyses) == expected


def test_study_without_samples_gets_one_study_level_pseudo_sample(tmp_path):
    files = [vcf(tmp_path, 'estd1_a.regions.vcf', records='regions'), vcf(tmp_path, 'estd1_a.calls.vcf')]
    document, _ = build(tmp_path, files)
    [sample] = document['sample']
    assert 'sampleInVCF' not in sample
    assert sample['analysisAlias'] == [f'estd1_{ASSEMBLY}_regions', f'estd1_{ASSEMBLY}_D1_calls']
    characteristics = sample['bioSampleObject']['characteristics']
    assert 'not an individual' in characteristics['description'][0]['text']
    assert characteristics['collection date'] == [{'text': 'not provided'}]
    assert characteristics['geographic location (country and/or sea)'] == [{'text': 'not provided'}]
    assert {analysis['evidenceType'] for analysis in document['analysis']} == {'allele_frequency'}


def test_analyses_and_files(tmp_path):
    files = [vcf(tmp_path, 'estd1_a.regions.vcf', records='regions'),
             vcf(tmp_path, 'estd1_a.s1.calls.vcf', sample='s1', sample_type='sample')]
    document, _ = build(tmp_path, files, rows(samples=[sample_row(7, 's1')]), {'s1': {'link_id': '7'}})
    regions, calls = document['analysis']
    assert regions['experimentType'] == CURATION and regions['evidenceType'] == 'allele_frequency'
    assert calls['experimentType'] == GENOTYPING_BY_ARRAY and calls['evidenceType'] == 'genotype'
    assert calls['platform'] == 'Agilent 244K'
    assert calls['referenceGenome'] == 'GCA_000001405.1' and calls['referenceFasta'] == 'estd1_ref.fna'
    assert 'method Oligo aCGH; analysis Probe signal intensity' in calls['description']
    assert [entry['fileName'] for entry in document['files']] == ['estd1_a.regions.vcf', 'estd1_a.s1.calls.vcf']
    assert document['statements'] == [{'statement': DATA_ACCESS_STATEMENT, 'acknowledgement': True}]


def test_several_platforms_are_joined_with_a_bar_in_the_analysis_description(tmp_path):
    files = [vcf(tmp_path, 'estd1_a.calls.vcf', description='D1')]
    # one experiment on two platforms, one of them with a comma in its name
    experiments = ((1, 'Discovery', 'SNP array', 'SNP genotyping analysis', 'ISCA 44K 024614, v2'),
                   (1, 'Discovery', 'SNP array', 'SNP genotyping analysis', 'Affymetrix CytoScan HD'))
    document, _ = build(tmp_path, files, rows(experiments=experiments))
    assert files[0].description == 'D1'
    assert 'platform Affymetrix CytoScan HD | ISCA 44K 024614, v2.' in document['analysis'][0]['description']


def test_real_sample_is_listed_in_its_calls_analysis_and_the_regions(tmp_path):
    files = [vcf(tmp_path, 'estd1_a.regions.vcf', records='regions'),
             vcf(tmp_path, 'estd1_a.s1.calls.vcf', sample='s1', sample_type='sample')]
    document, _ = build(tmp_path, files, rows(samples=[sample_row(7, 's1', subject_sex='Unknown',
                                                                  sample_cell_type='Lymphoblastoid')],
                                              sample_links=[{'sample_id': 7, 'external_db_name': 'JAX',
                                                             'external_db_id': '000671'}]),
                        {'s1': {'link_id': '7'}})
    [sample] = document['sample']
    assert sample['sampleInVCF'] == 's1'
    assert sample['analysisAlias'] == [f'estd1_{ASSEMBLY}_regions', f'estd1_{ASSEMBLY}_D1_calls']
    characteristics = sample['bioSampleObject']['characteristics']
    assert characteristics['sex'] == [{'text': 'not provided'}]
    assert characteristics['cell type'] == [{'text': 'Lymphoblastoid'}]
    assert characteristics['JAX ID'] == [{'text': '000671'}]
    assert characteristics['taxId'] == [{'text': '9606'}]


def test_sample_with_a_biosample_is_given_by_accession(tmp_path):
    files = [vcf(tmp_path, 'estd1_a.s1.calls.vcf', sample='s1', sample_type='sample')]
    links = [{'sample_id': 7, 'external_db_name': 'BioSD', 'external_db_id': 'SAMEA2275919'}]
    document, _ = build(tmp_path, files, rows(samples=[sample_row(7, 's1')], sample_links=links),
                        {'s1': {'link_id': '7'}})
    assert document['sample'] == [{'analysisAlias': [f'estd1_{ASSEMBLY}_D1_calls'], 'sampleInVCF': 's1',
                                   'bioSampleAccession': 'SAMEA2275919'}]


def test_sampleset_pseudo_sample_says_it_is_a_pool(tmp_path):
    files = [vcf(tmp_path, 'estd1_a.3.calls.vcf', sample='3', sample_type='sampleset')]
    sampleset = {'sampleset_id': 30, 'submitter_sampleset_id': '3', 'sampleset_name': 'HapMap', 'sampleset_size': 270,
                 'sampleset_type': None, 'sampleset_sex': 'Both', 'sampleset_population': 'CEU',
                 'sampleset_description': None, 'taxonomy_id': 9606, 'taxonomy_count': 1}
    document, _ = build(tmp_path, files, rows(samplesets=[sampleset]), {'3': {'link_id': '30'}})
    characteristics = document['sample'][0]['bioSampleObject']['characteristics']
    assert characteristics['description'][0]['text'].startswith(
        'DGVa sampleset 3 of study estd1: a pool of 270 samples, not an individual.')
    assert characteristics['sampleset size'] == [{'text': '270'}]
    assert characteristics['population'] == [{'text': 'CEU'}]


def test_unspecified_pseudo_sample(tmp_path):
    files = [vcf(tmp_path, 'estd1_a.u.calls.vcf', sample='estd1_unspecified_samples', sample_type='unspecified')]
    document, _ = build(tmp_path, files)
    [sample] = document['sample']
    assert sample['sampleInVCF'] == 'estd1_unspecified_samples'
    assert 'without a sample or a sampleset' in sample['bioSampleObject']['characteristics']['description'][0]['text']


def test_partial_contacts_are_kept_with_empty_values_and_listed(tmp_path):
    contacts = [contact(last=None, affiliation=None), contact('First author', email='not-an-address'),
                contact('Senior author', first='Bob', email=None)]
    document, builder = build(tmp_path, [vcf(tmp_path, 'estd1_a.calls.vcf')], rows(contacts=contacts))
    first, second, third = document['submitterDetails']
    assert (first['lastName'], first['laboratory'], first['centre']) == ('', '', '')
    assert second['email'] == third['email'] == 'noreply@example.com'
    assert document['project']['centre'] == 'Lab'
    details = [loss.detail for loss in builder.losses if loss.section == 'submitterDetails']
    assert any('no last name, affiliation' in detail for detail in details)
    assert any("'not-an-address' is not an address: replaced by noreply@example.com" in detail for detail in details)
    assert any(detail == 'no email: replaced by noreply@example.com' for detail in details)


def test_study_without_contact_fails(tmp_path):
    with pytest.raises(MetadataError, match='no contact'):
        build(tmp_path, [vcf(tmp_path, 'estd1_a.calls.vcf')], rows(contacts=[]))


def test_project(tmp_path):
    document, _ = build(tmp_path, [vcf(tmp_path, 'estd1_a.calls.vcf')],
                        rows(bioproject_accession='PRJNA28889', study_url='http://example.org/s',
                             hold_date=datetime.datetime(2012, 2, 27)))
    project = document['project']
    assert project['title'] == 'Smith_et_al_2010 (DGVa study estd1)'
    assert project['description'] == ('A study of CNVs.\n\nMigrated from DGVa study estd1, study type Control Set '
                                      '(Control samples).')
    assert project['peerProjects'] == ['PRJNA28889']
    assert project['links'] == ['DGVA:estd1', 'http://example.org/s|DGVa study URL']
    assert project['publications'] == ['PubMed:123']
    assert 'holdDate' not in project


def test_project_taxonomy_of_a_study_with_several_organisms(tmp_path):
    document, builder = build(tmp_path, [vcf(tmp_path, 'estd1_a.calls.vcf')],
                              rows(organisms=((9598, 'Pan troglodytes'), (9606, 'Homo sapiens'))))
    assert document['project']['taxId'] == 9606  # the assembly's
    assert any(loss.item == 'taxId' for loss in builder.losses)


def test_short_title_is_still_long_enough(tmp_path):
    document, _ = build(tmp_path, [vcf(tmp_path, 'estd1_a.calls.vcf')], rows(display_name='GoNL'))
    assert len(document['project']['title']) >= 20


def test_platform_placeholder_is_left_out(tmp_path):
    document, _ = build(tmp_path, [vcf(tmp_path, 'estd1_a.calls.vcf')],
                        rows(experiments=((1, 'Discovery', 'Sequencing', 'Read depth', 'Not reported'),)))
    assert 'platform' not in document['analysis'][0]


def test_reference_subset_copies_only_the_used_sequences(tmp_path):
    fasta = tmp_path / 'genome.fna'
    fasta.write_text('>chr1 first\nACGT\nAC\n>chr2\nGGGG\n>chr3\nTT\n')
    output = tmp_path / 'subset.fna'
    missing = write_reference_subset(str(fasta), {'chr1', 'chr3', 'chrX'}, str(output))
    assert output.read_text() == '>chr1\nACGT\nAC\n>chr3\nTT\n'
    assert missing == ['chrX']


def test_json_is_serialisable(tmp_path):
    document, _ = build(tmp_path, [vcf(tmp_path, 'estd1_a.calls.vcf')])
    json.dumps(document)


def test_refseq_only_assembly_is_refused(tmp_path):
    from dgva_extraction.submission_metadata import RefSeqOnlyAssembly
    report = tmp_path / 'report.txt'
    report.write_text('# Assembly name:  NCBI36\n# Taxid:          9606\n'
                      '# RefSeq assembly accession: GCF_000001405.12\n')
    with pytest.raises(RefSeqOnlyAssembly):
        Assembly.from_report('GCF_000001405.12', str(report), 'genome.fna')
