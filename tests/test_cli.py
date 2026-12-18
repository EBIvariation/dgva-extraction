"""Rows from the database to a VCF through the CLI, with a fake database (no Oracle)."""
import filecmp

import pytest

from conftest import vcf_validator_errors
from dgva_extraction import check_queries, cli
from factories import FakeSession, experiment_row, placement_row


def sample_study_rows():
    """A small study on chromosomes 1 and 2, in database order, with the reader's edge cases."""
    return [
        placement_row(1, 'esv1', '1', 11, 60, so_term='copy_number_variation', so_id='SO:0001019',
                      placement_method=None),
        placement_row(2, 'essv2', '1', 11, 30, placement_method=None, parent_accession='esv1', parent_in_study=1),
        placement_row(3, 'essv3', '1', 21, 60, so_term='copy_number_gain', so_id='SO:0001742',
                      placement_method=None, ciposleft=5, ciposright=5, ciendleft=3, ciendright=10,
                      parent_accession='esv1', parent_in_study=1),
        placement_row(4, 'essv4', '1', 62, 70, placement_method=None),  # W1: no region
        placement_row(5, 'essv5', '1', None, None, placement_method=None),  # W3: no start
        placement_row(6, 'esv6', '2', 100, 150, so_term='inversion', so_id='SO:1000036', placement_method=None,
                      outer_start_pos=95, inner_start_pos=103, inner_stop_pos=148, outer_stop_pos=160),
        placement_row(7, 'esv6', '2', 100, 150, so_term='inversion', so_id='SO:1000036', placement_method=None,
                      outer_start_pos=95, inner_start_pos=103, inner_stop_pos=148, outer_stop_pos=160),
    ]


@pytest.fixture
def run_extract(reference_files, tmp_path, monkeypatch):
    fasta, report = reference_files
    config = tmp_path / 'config.yaml'
    config.write_text('DGVA: {host: h, port: 1521, service_name: s, user: u, password: p}\n')

    def run(rows, output_dir, study='estd1', experiments=None, call_samples=(), multi_links=(), samplesets=()):
        options = {'call_samples': call_samples, 'multi_links': multi_links, 'samplesets': samplesets}
        if experiments is not None:
            options['experiments'] = experiments
        session = FakeSession(rows, **options)
        monkeypatch.setattr(cli, 'connect', lambda args: session)
        status = cli.main(['--config', str(config), 'extract', '--study', study, '--assembly', 'GCA_TEST.1',
                           '--fasta', fasta, '--assembly-report', report, '--output-dir', str(output_dir)])
        return status, output_dir / f'{study}_GCA_TEST.1'
    return run


def vcf_ids(path):
    return [line.split('\t')[2] for line in path.read_text().splitlines() if not line.startswith('#')]


def records(path):
    return [line for line in path.read_text().splitlines() if not line.startswith('#')]


def record_info(line):
    return dict(item.partition('=')[::2] for item in line.split('\t')[7].split(';'))


def test_extract_writes_regions_and_calls_apart_and_reconciles_the_counts(run_extract, tmp_path):
    status, prefix = run_extract(sample_study_rows(), tmp_path / 'out')
    assert status == 0
    calls = tmp_path / 'out' / 'estd1_GCA_TEST.1.calls.vcf'
    regions = tmp_path / 'out' / 'estd1_GCA_TEST.1.regions.vcf'
    assert vcf_ids(calls) == ['essv2', 'essv3', 'essv4']
    assert vcf_ids(regions) == ['esv6', 'esv1']
    assert '##DGVa_records=calls' in calls.read_text() and '##DGVa_records=regions' in regions.read_text()
    for vcf in (calls, regions):
        assert '##DGVa_placement_method=unknown' in vcf.read_text()
        assert '##DGVa_study=estd1' in vcf.read_text()
        # No sample columns: AF is on every line, as a missing value.
        assert all(';AF=.' in line or '\tAF=.' in line
                   for line in vcf.read_text().splitlines() if not line.startswith('#'))
    side_list = (tmp_path / 'out' / 'estd1_GCA_TEST.1.side_list.tsv').read_text().splitlines()
    assert [line.split('\t')[2:5] for line in side_list[1:]] == [['essv5', 'call', 'no_start'],
                                                                 ['esv6', 'region', 'duplicate_placement']]
    # Records written = submitted placements - placements on the side list.
    written = len(vcf_ids(calls)) + len(vcf_ids(regions))
    assert written == len({row['placement_id'] for row in sample_study_rows()}) - (len(side_list) - 1)
    stats = (tmp_path / 'out' / 'estd1_GCA_TEST.1.stats.tsv').read_text()
    assert 'all\treader\tcalls_without_region\t1' in stats and 'all\trun\tpeak_memory_mb' in stats
    assert 'calls\tkind\tcall\t3' in stats and 'regions\tkind\tregion\t2' in stats
    for vcf in (calls, regions):
        errors = vcf_validator_errors(str(vcf))
        if errors is None:
            pytest.skip('vcf_validator is not installed')
        assert errors == []


def test_study_with_no_region_writes_no_region_vcf(run_extract, tmp_path):
    rows = [row for row in sample_study_rows() if row['region_or_call'] == 'call']
    status, _ = run_extract(rows, tmp_path / 'out')
    assert status == 0
    assert (tmp_path / 'out' / 'estd1_GCA_TEST.1.calls.vcf').exists()
    assert not (tmp_path / 'out' / 'estd1_GCA_TEST.1.regions.vcf').exists()
    assert not any(path.name.startswith('.dgva_extraction_') for path in (tmp_path / 'out').iterdir())


def test_extract_is_deterministic(run_extract, tmp_path):
    run_extract(sample_study_rows(), tmp_path / 'first')
    run_extract(sample_study_rows(), tmp_path / 'second')
    for name in ('estd1_GCA_TEST.1.calls.vcf', 'estd1_GCA_TEST.1.regions.vcf'):
        assert filecmp.cmp(tmp_path / 'first' / name, tmp_path / 'second' / name, shallow=False)


def test_extract_fails_the_study_on_a_refused_record(run_extract, tmp_path):
    rows = sample_study_rows() + [placement_row(8, 'essv8', '2', 200, 210, so_term='made_up_type',
                                                so_id='SO:0000000', placement_method=None)]
    status, _ = run_extract(rows, tmp_path / 'out')
    assert status == 1
    # Neither file is written, although only a call was refused.
    assert sorted(path.name for path in (tmp_path / 'out').iterdir()) == ['estd1.experiment_descriptions.tsv',
                                                                          'estd1.samples.tsv',
                                                                          'estd1_GCA_TEST.1.side_list.tsv',
                                                                          'estd1_GCA_TEST.1.stats.tsv']
    stats = (tmp_path / 'out' / 'estd1_GCA_TEST.1.stats.tsv').read_text()
    assert 'calls\trefused\tunknown_type\t1' in stats
    assert 'essv8' in stats


def test_calls_are_split_by_experiment_description(run_extract, tmp_path):
    experiments = [experiment_row(1), experiment_row(2, platform='Illumina 1M'),
                   experiment_row(3, experiment_type='Validation', method='PCR', has_calls=0)]
    rows = sample_study_rows()
    for row in rows:
        if row['accession'] == 'essv3':
            row.update(call_experiment_id=2, validation_experiment_id=3, validation_result='Pass')
    status, _ = run_extract(rows, tmp_path / 'out', experiments=experiments)
    assert status == 0
    out = tmp_path / 'out'
    d1, d2 = out / 'estd1_GCA_TEST.1_D1.calls.vcf', out / 'estd1_GCA_TEST.1_D2.calls.vcf'
    assert not (out / 'estd1_GCA_TEST.1.calls.vcf').exists()
    assert vcf_ids(d1) == ['essv2', 'essv4'] and vcf_ids(d2) == ['essv3']
    assert '##DGVa_calls_experiment_description=D2' in d2.read_text()
    # each calls VCF describes its own description and the validations its records name
    d1_line = ('##DGVa_experiment_description=<ID=D1,Type=Discovery,MethodType="Oligo aCGH",'
               'AnalysisType="Probe signal intensity",DetectionMethod="Log2 ratio",Platform="Agilent 244K",'
               'SubmitterExperimentIds="1">')
    d2_line = ('##DGVa_experiment_description=<ID=D2,Type=Discovery,MethodType="Oligo aCGH",'
               'AnalysisType="Probe signal intensity",DetectionMethod="Log2 ratio",Platform="Illumina 1M",'
               'SubmitterExperimentIds="2">')
    v1_line = ('##DGVa_experiment_description=<ID=V1,Type=Validation,MethodType="PCR",'
               'AnalysisType="Probe signal intensity",DetectionMethod="Log2 ratio",Platform="Agilent 244K",'
               'SubmitterExperimentIds="3">')
    for vcf, expected in ((d1, [d1_line]), (d2, [d2_line, v1_line])):
        assert [line for line in vcf.read_text().splitlines()
                if line.startswith('##DGVa_experiment_description=')] == expected
    # every call carries its description, which survives a merge of VCFs
    # Number=.: one value per call, but merged records of one variant can join their IDs
    assert '##INFO=<ID=EXPERIMENT_DESCRIPTION,Number=.,Type=String,' in d1.read_text()
    assert [record_info(line)['EXPERIMENT_DESCRIPTION'] for line in records(d1)] == ['D1', 'D1']
    assert [record_info(line)['EXPERIMENT_DESCRIPTION'] for line in records(d2)] == ['D2']
    assert '##DGVa_experiment_description' not in (out / 'estd1_GCA_TEST.1.regions.vcf').read_text()
    assert '##INFO=<ID=VALIDATION_RESULT' in d2.read_text() and 'VALIDATION_RESULT=V1:Pass' in d2.read_text()
    assert 'VALIDATION_RESULT' not in d1.read_text()
    stats = (out / 'estd1_GCA_TEST.1.stats.tsv').read_text()
    assert 'calls_D1\tkind\tcall\t2' in stats and 'calls_D2\tkind\tcall\t1' in stats
    descriptions = (out / 'estd1.experiment_descriptions.tsv').read_text().splitlines()
    assert [line.split('\t')[2] for line in descriptions[1:]] == ['D1', 'D2', 'V1']
    for vcf in (d1, d2):
        errors = vcf_validator_errors(str(vcf))
        if errors is None:
            pytest.skip('vcf_validator is not installed')
        assert errors == []


def test_single_description_keeps_the_plain_calls_file_name(run_extract, tmp_path):
    status, _ = run_extract(sample_study_rows(), tmp_path / 'out')
    assert status == 0
    calls = tmp_path / 'out' / 'estd1_GCA_TEST.1.calls.vcf'
    assert '##DGVa_calls_experiment_description=D1' in calls.read_text()


def sample_link(link_type, link_id, name, calls):
    return {'link_type': link_type, 'link_id': link_id, 'submitter_id': name, 'biosample_accession': None,
            'calls': calls}


def test_each_sample_column_is_described_by_a_sample_line(run_extract, tmp_path):
    # essv2: sample NA1. essv3: sampleset POOL A only (its pseudo-sample). essv4: neither (the placeholder).
    links = {'essv2': dict(sample_links=1, sample_name='NA1'),
             'essv3': dict(sampleset_links=1, sampleset_name='POOL A')}
    rows = [dict(row, **links.get(row['accession'], {})) for row in sample_study_rows()]
    call_samples = [sample_link('sample', 1, 'NA1', 1), sample_link('sampleset', 9, 'POOL A', 1),
                    {'link_type': 'unspecified', 'link_id': None, 'submitter_id': None,
                     'biosample_accession': None, 'calls': 1}]
    # the pool's population is unknown: left out
    samplesets = [{'sampleset_id': 9, 'submitter_sampleset_id': 'POOL A', 'sampleset_name': 'Controls, Ontario',
                   'sampleset_size': 52, 'sampleset_population': None, 'sampleset_sex': 'Both'}]
    status, _ = run_extract(rows, tmp_path / 'out', call_samples=call_samples, samplesets=samplesets)
    assert status == 0
    out = tmp_path / 'out'
    expected = {
        'NA1': '##SAMPLE=<ID=NA1,Type=Sample,Description="DGVa sample NA1 of study estd1">',
        # vcf_validator allows no space in an ID: the file-name form, and the exact name in SampleName
        'POOL_A': ('##SAMPLE=<ID=POOL_A,Type=Pool,SampleName="POOL A",SamplesetName="Controls, Ontario",'
                   'SamplesetSize=52,Sex="Both",'
                   'Description="DGVa sampleset POOL A of study estd1: a pool of 52 samples, not an individual. Its '
                   'calls were submitted for the sampleset without an individual sample.">'),
        'estd1_unspecified_samples': ('##SAMPLE=<ID=estd1_unspecified_samples,Type=Placeholder,Description="DGVa '
                                      'study estd1: calls submitted without a sample or a sampleset. The samples '
                                      'they come from are not recorded.">'),
    }
    for part, line in expected.items():
        vcf = out / f'estd1_GCA_TEST.1.{part}.calls.vcf'
        header = [item for item in vcf.read_text().splitlines() if item.startswith('##SAMPLE')]
        assert header == [line]
        errors = vcf_validator_errors(str(vcf))
        if errors is None:
            pytest.skip('vcf_validator is not installed')
        assert errors == []


def test_calls_are_written_one_vcf_per_sample_and_pseudo_sample(run_extract, tmp_path):
    # essv2: sample NA1. essv3: samples NA1 and NA2 and sampleset POOL A, written for its samples only.
    links = {'essv2': dict(sample_links=1, sample_name='NA1', zygosity='Heterozygous', zygosity_max='Heterozygous',
                           copy_number=1, copy_number_max=1),
             'essv3': dict(sample_links=2, sampleset_links=1, sampleset_name='POOL A', copy_number=3,
                           copy_number_max=3)}
    rows = [dict(row, **links.get(row['accession'], {})) for row in sample_study_rows()]
    multi_links = [{'accession': 'essv3', 'link_type': 'sample', 'link_id': 1, 'name': 'NA1'},
                   {'accession': 'essv3', 'link_type': 'sample', 'link_id': 2, 'name': 'NA2'}]
    call_samples = [sample_link('sample', 1, 'NA1', 2), sample_link('sample', 2, 'NA2', 1),
                    sample_link('sampleset', 9, 'POOL A', 0),
                    {'link_type': 'unspecified', 'link_id': None, 'submitter_id': None,
                     'biosample_accession': None, 'calls': 1}]
    status, prefix = run_extract(rows, tmp_path / 'out', call_samples=call_samples, multi_links=multi_links)
    assert status == 0
    out = tmp_path / 'out'
    na1, na2 = out / 'estd1_GCA_TEST.1.NA1.calls.vcf', out / 'estd1_GCA_TEST.1.NA2.calls.vcf'
    unspecified = out / 'estd1_GCA_TEST.1.estd1_unspecified_samples.calls.vcf'
    assert not (out / 'estd1_GCA_TEST.1.calls.vcf').exists()
    assert vcf_ids(na1) == ['essv2', 'essv3'] and vcf_ids(na2) == ['essv3'] and vcf_ids(unspecified) == ['essv4']
    na1_lines = [line.split('\t') for line in na1.read_text().splitlines()]
    assert [line for line in na1_lines if line[0] == '#CHROM'][0][-2:] == ['FORMAT', 'NA1']
    assert [line[8:] for line in na1_lines if not line[0].startswith('#')] == [['GT:CN', '0/1:1'],
                                                                               ['GT:CN', '1/.:3']]
    assert [line.split('\t')[8:] for line in unspecified.read_text().splitlines()
            if not line.startswith('#')] == [['GT', '1/.']]
    assert ('##SAMPLE=<ID=estd1_unspecified_samples,Type=Placeholder,Description="DGVa study estd1: calls submitted '
            'without a sample or a sampleset. The samples they come from are not recorded.">'
            in unspecified.read_text())
    assert '##DGVa_sample' not in unspecified.read_text()
    assert 'AF=' not in na1.read_text()
    samples = (out / 'estd1.samples.tsv').read_text().splitlines()
    assert [line.split('\t')[:2] for line in samples[1:]] == [['NA1', 'sample'], ['NA2', 'sample'],
                                                               ['POOL A', 'sampleset'],
                                                               ['estd1_unspecified_samples', 'unspecified']]
    stats = (out / 'estd1_GCA_TEST.1.stats.tsv').read_text()
    assert 'all\trun\tvcf_files\t4' in stats
    for vcf in (na1, na2, unspecified):
        errors = vcf_validator_errors(str(vcf))
        if errors is None:
            pytest.skip('vcf_validator is not installed')
        assert errors == []


def placement(placement_id, rank, chromosome, start, stop, method='Submitted genomic', assembly='GCA_1'):
    return {'placement_id': placement_id, 'variant_type': 'deletion', 'assembly_accession': assembly, 'placement_method': method,
            'has_remap_score': 0, 'placement_rank': rank, 'placements_per_assembly': 'Multiple',
            'assembly_unit': None, 'alt_status': None, 'breakpoint_order': None, 'strand': None, 'chromosome': chromosome, 'start_pos': start,
            'stop_pos': stop, 'outer_start_pos': None, 'outer_stop_pos': None}


def test_duplicate_placements_lists_every_placement_and_how_they_differ(tmp_path, monkeypatch, capsys):
    config = tmp_path / 'config.yaml'
    config.write_text('DGVA: {host: h, port: 1521, service_name: s, user: u, password: p}\n')
    seeds = [{'study_accession': 'estd1', 'variant_study_id': 10, 'accession': 'esv1', 'assembly_accession': 'GCA_1'},
             {'study_accession': 'estd1', 'variant_study_id': 10, 'accession': 'esv1', 'assembly_accession': 'GCA_1'},
             {'study_accession': 'estd1', 'variant_study_id': 11, 'accession': 'esv2', 'assembly_accession': 'GCA_1'},
             {'study_accession': 'estd2', 'variant_study_id': 12, 'accession': 'esv3', 'assembly_accession': 'GCA_1'}]
    placements = [placement(1, 'BestAvailable', '1', 100, 200), placement(2, 'NotBest', '1', 150, 250),
                  placement(3, 'BestAvailable', '1', 10, 20, method='Remapped', assembly='GCA_2')]
    session = FakeSession()
    summary = [{'variant_type': 'deletion', 'placements': 2, 'with_breakpoint_order': 2,
                'lowest_breakpoint_order': '1', 'highest_breakpoint_order': '2', 'with_strand': 2,
                'minus_strand': 1, 'strand_not_reported': 0, 'variants': 7}]
    session.results = {'duplicate_placement_seeds': seeds, 'variant_placements': placements,
                       'duplicate_placement_summary': summary,
                       'breakpoint_order_cv': [{'breakpoint_order': '1', 'description': 'first', 'is_current': 1}]}
    monkeypatch.setattr(cli, 'connect', lambda args: session)
    output = tmp_path / 'duplicates.tsv'
    assert cli.main(['--config', str(config), 'duplicate-placements', '--study', 'estd1', '--per-study', '1',
                     '--output', str(output)]) == 0
    # One variant per study, each seed variant once.
    assert [binds for name, binds in session.calls if name == 'variant_placements'] == [
        {'variant_study_id': 10}, {'variant_study_id': 12}]
    assert len(output.read_text().splitlines()) == 1 + 2 * 3
    printed = capsys.readouterr().out
    assert ('estd1\tesv1\tdeletion\tGCA_1\t2 submitted placements (rank/breakpoint order/strand: '
            'BestAvailable/None/None, NotBest/None/None)\tsame chromosome, overlapping') in printed
    assert 'deletion\t2\t2\t1\t2\t2\t1\t0\t7' in printed
    assert '1 = first' in printed


@pytest.mark.parametrize('places, expected', [
    ([('1', 1, 10), ('1', 1, 10)], 'identical positions'),
    ([('1', 1, 10), ('2', 1, 10)], 'different chromosomes'),
    ([('1', 1, 10), ('1', 5, 20)], 'same chromosome, overlapping'),
    ([('1', 1, 10), ('1', 50, 60)], 'same chromosome, apart'),
])
def test_describe_duplicates(places, expected):
    rows = [placement(i, 'NotBest', chromosome, start, stop) for i, (chromosome, start, stop) in enumerate(places)]
    assert check_queries.describe_duplicates(rows) == expected
