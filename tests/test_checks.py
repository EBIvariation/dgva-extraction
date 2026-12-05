"""The off-hours checks: merged experiment descriptions, calls analyses, validations, and the command (fake database)."""
from dgva_extraction import check_summaries, cli
from factories import FakeSession


def experiment(experiment_id, study, submitter_id, experiment_type='Discovery', method='Oligo aCGH',
               analysis='Probe signal intensity', detection='Log2 ratio', platform='Agilent 244K', has_calls=1):
    return {'experiment_id': experiment_id, 'study_accession': study, 'submitter_experiment_id': submitter_id,
            'experiment_type': experiment_type, 'method_type': method, 'analysis_type': analysis,
            'detection_method': detection, 'platform_name': platform, 'has_calls': has_calls}


EXPERIMENTS = [
    # nstd1: two identical discovery experiments (merged), one on another platform, and two validation methods.
    experiment(10, 'nstd1', 2),
    experiment(11, 'nstd1', 1),
    experiment(12, 'nstd1', 3, platform='Illumina 1M'),
    experiment(13, 'nstd1', 4, 'Validation', method='PCR', analysis='Manual observation', detection=None,
               platform=None, has_calls=0),
    experiment(14, 'nstd1', 5, 'Validation', method='FISH', analysis='Manual observation', detection=None,
               platform=None, has_calls=0),
    # An experiment with two platforms: one row per platform.
    experiment(20, 'estd2', 1, platform='A'),
    experiment(20, 'estd2', 1, platform='B'),
]


def test_identical_descriptions_merge_and_ids_follow_the_submitter_ids():
    descriptions = check_summaries.Descriptions.from_rows(EXPERIMENTS)
    assert [descriptions.description_of[i] for i in (11, 10, 12, 13, 14, 20)] == ['D1', 'D1', 'D2', 'V1', 'V2', 'D1']
    assert descriptions.experiments[20].parts['platform_name'] == {'A', 'B'}
    assert descriptions.studies() == ['estd2', 'nstd1']
    assert descriptions.summary()[0].startswith('- Discovery: 4 experiments (4 with calls) in 2 studies; 3 merged')


def test_calls_analyses_add_up_the_experiments_of_one_description():
    descriptions = check_summaries.Descriptions.from_rows(EXPERIMENTS)
    rows = [{'study_accession': 'nstd1', 'assembly_accession': 'GCA_1', 'experiment_id': 10, 'calls': 5},
            {'study_accession': 'nstd1', 'assembly_accession': 'GCA_1', 'experiment_id': 11, 'calls': 7},
            {'study_accession': 'nstd1', 'assembly_accession': 'GCA_1', 'experiment_id': 12, 'calls': 1},
            {'study_accession': 'nstd1', 'assembly_accession': 'GCA_2', 'experiment_id': 12, 'calls': 2},
            {'study_accession': 'estd2', 'assembly_accession': 'GCA_1', 'experiment_id': 20, 'calls': 3},
            {'study_accession': 'estd2', 'assembly_accession': 'GCA_1', 'experiment_id': 99, 'calls': 1}]
    analyses = check_summaries.calls_analyses(rows, descriptions)
    assert analyses[('nstd1', 'GCA_1', 'D1')] == 12
    assert len([key for key in analyses if key[0] == 'nstd1']) == 3
    lines = check_summaries.calls_analyses_summary(analyses, 2)
    assert '**5 calls analyses**' in lines[2]
    assert 'unknown experiment 99' in lines[-1]


def test_validation_summary_finds_several_methods_and_mixed_results():
    descriptions = check_summaries.Descriptions.from_rows(EXPERIMENTS)
    rows = [{'accession': 'nssv1', 'experiment_id': 13, 'validation_result': 'Pass'},
            {'accession': 'nssv1', 'experiment_id': 14, 'validation_result': 'Fail'},
            {'accession': 'nssv2', 'experiment_id': 13, 'validation_result': 'Pass'},
            {'accession': 'nssv2', 'experiment_id': 13, 'validation_result': 'Inconclusive'},
            {'accession': 'nssv3', 'experiment_id': 13, 'validation_result': 'Pass'},
            {'accession': 'nssv3', 'experiment_id': 13, 'validation_result': 'Pass'}]
    summary = check_summaries.validation_summary(rows, descriptions)
    assert (summary.calls, summary.several_descriptions, summary.mixed_results,
            summary.mixed_within_one_description) == (3, 1, 2, 1)
    assert summary.examples[0] == {'accession': 'nssv1', 'study_accession': 'nstd1',
                                   'validations': 'V1:Pass, V2:Fail', 'several_descriptions': 1, 'mixed_results': 1}


def test_checks_command_runs_every_step_and_reports_a_failed_one(tmp_path, monkeypatch):
    config = tmp_path / 'config.yaml'
    config.write_text('DGVA: {host: h, port: 1521, service_name: s, user: u, password: p}\n')
    session = FakeSession()
    session.results = {
        'study_assembly_list': [{'study_accession': 'nstd1', 'submitted_placements': 3, 'submitted_variants': 3}],
        'so_terms': [{'region_or_call': 'call', 'exchange_type': 'deletion', 'so_term': 'deletion',
                      'so_id': 'SO:0000159', 'variants': 3},
                     {'region_or_call': 'call', 'exchange_type': 'made up', 'so_term': 'made_up', 'so_id': None,
                      'variants': 1},
                     {'region_or_call': 'call', 'exchange_type': 'copy-neutral loss of heterozygosity',
                      'so_term': 'copy-neutral loss of heterozygosity', 'so_id': '-', 'variants': 2}],
        'check_experiment_descriptions': EXPERIMENTS,
        'check_calls_per_experiment': [{'study_accession': 'nstd1', 'assembly_accession': 'GCA_1',
                                        'experiment_id': 10, 'calls': 3, 'placements': 3}],
    }  # No 'check_multiple_validations': that step fails, and is reported.
    monkeypatch.setattr(cli, 'connect', lambda args: session)
    output = tmp_path / 'out'
    assert cli.main(['--config', str(config), 'checks', '--output-dir', str(output)]) == 1
    summary = (output / 'summary.md').read_text()
    for step in cli.CHECK_STEPS:
        assert f'## {step}' in summary
    assert '**differs from** sprint 2' in summary
    assert "call 'made up' (made_up, 1 variants)" in summary
    # DGVa's SO ID is '-': the allele table gives one.
    assert "(W2, the study fails): call 'made up'." in summary
    assert "allele table: call 'copy-neutral loss of heterozygosity' (- → SO:0001786)." in summary
    assert '## validations' in summary and '**Failed:** KeyError' in summary
    assert {path.name for path in output.iterdir()} >= {
        'study_assembly_list.tsv', 'check_types.tsv', 'experiment_descriptions.tsv', 'calls_per_experiment.tsv',
        'calls_analyses.tsv', 'summary.md'}
    # Per-study step over every study with experiments, each queried once.
    assert [binds for name, binds in session.calls if name == 'check_calls_per_experiment'] == [
        {'study': 'estd2'}, {'study': 'nstd1'}]
    assert sum(1 for name, _ in session.calls if name == 'check_experiment_descriptions') == 1


def samples_count(study, **values):
    row = {'study_accession': study, 'calls': 0, 'calls_with_sample': 0, 'calls_with_several_samples': 0,
           'max_samples_per_call': 0, 'calls_with_sampleset_only': 0, 'calls_with_both': 0,
           'calls_with_several_samplesets': 0, 'calls_with_neither': 0, 'calls_with_zygosity': 0,
           'calls_with_several_zygosities': 0, 'calls_with_copy_number': 0, 'calls_with_several_copy_numbers': 0}
    row.update(values)
    return row


def test_samples_step_counts_per_sample_vcfs_and_reports_name_clashes(tmp_path, monkeypatch):
    config = tmp_path / 'config.yaml'
    config.write_text('DGVA: {host: h, port: 1521, service_name: s, user: u, password: p}\n')

    class Session(FakeSession):
        def stream(self, name, binds):
            self.calls.append((name, binds))
            study = binds.get('study')
            if name == 'check_experiment_descriptions':
                return iter(EXPERIMENTS)
            if name == 'check_samples_per_study':
                return iter([samples_count(study, calls=10, calls_with_sample=8, calls_with_neither=2,
                                           calls_with_several_samples=1 if study == 'nstd1' else 0,
                                           max_samples_per_call=2)])
            if name == 'check_copy_number_values':
                return iter([{'study_accession': study, 'copy_number': '2', 'calls': 3},
                             {'study_accession': study, 'copy_number': '5,6', 'calls': 1},
                             {'study_accession': study, 'copy_number': '5-6', 'calls': 2}])
            if name == 'study_call_samples':
                if study == 'estd2':  # two samples with one name: the study would fail
                    return iter([{'link_type': 'sample', 'link_id': 1, 'submitter_id': 'X',
                                  'biosample_accession': None, 'calls': 4},
                                 {'link_type': 'sample', 'link_id': 2, 'submitter_id': 'X',
                                  'biosample_accession': None, 'calls': 4}])
                return iter([{'link_type': 'sample', 'link_id': 1, 'submitter_id': 'A', 'biosample_accession': None,
                              'calls': 8},
                             {'link_type': 'unspecified', 'link_id': None, 'submitter_id': None,
                              'biosample_accession': None, 'calls': 2}])
            raise KeyError(name)

    monkeypatch.setattr(cli, 'connect', lambda args: Session())
    output = tmp_path / 'out'
    assert cli.main(['--config', str(config), 'checks', '--output-dir', str(output), '--step', 'samples']) == 0
    summary = (output / 'summary.md').read_text()
    assert '- 2 studies with calls; 20 calls: 16 with a sample' in summary
    assert '- 1 studies get per-sample VCFs: 2 per-sample VCFs per calls analysis' in summary
    assert '**Calls with several samples:** 1 in 1 studies (at most 2 samples on one call).' in summary
    assert "estd2: sample 1 and sample 2 have the same name, 'X'" in summary
    assert "**Copy numbers that are not a number** (the study fails until decided): 4 calls in 2 studies" in summary
    assert "Allele-specific copy numbers (one value per copy" in summary and "'5,6' (1)" in summary
    rows = (output / 'samples_per_study.tsv').read_text().splitlines()
    assert len(rows) == 3 and rows[0].endswith(
        'sample_problem\tcalls_with_allele_specific_copy_number\tcalls_with_copy_number_not_a_number')


def test_gaps_step_counts_fields_per_study_and_compares_with_the_gap_table(tmp_path, monkeypatch):
    config = tmp_path / 'config.yaml'
    config.write_text('DGVA: {host: h, port: 1521, service_name: s, user: u, password: p}\n')

    class Session(FakeSession):
        def stream(self, name, binds):
            self.calls.append((name, binds))
            study = binds.get('study')
            if name == 'check_experiment_descriptions':
                return iter(EXPERIMENTS)
            if name == 'check_gap_placements_per_study':
                return iter([{'study_accession': study, 'submitted_placements': 10, 'placements_with_hgvs': 10,
                              'placements_with_rank': 10, 'placements_with_cytoband': 4 if study == 'nstd1' else 0,
                              'placements_with_alt_status': 0, 'placements_with_mutation_order': 0}])
            if name == 'check_gap_variants_per_study':
                return iter([{'study_accession': study, 'calls': 6, 'calls_with_sequence': 6,
                              'calls_with_repeat_count': 0, 'calls_with_mutation_order_in_a_region': 0,
                              'regions': 4, 'regions_with_repeat_counts': 0, 'regions_with_repeat_motif': 0,
                              'variants_with_different_submitted_type': 1}])
            if name == 'study_allele_frequencies':
                if study == 'nstd1':  # essv1 has two values: the reader would fail it
                    return iter([{'accession': 'essv1', 'allele_frequency': 0.1},
                                 {'accession': 'essv1', 'allele_frequency': 0.2},
                                 {'accession': 'essv2', 'allele_frequency': 0.3}])
                return iter([])
            raise KeyError(name)

    monkeypatch.setattr(cli, 'connect', lambda args: Session())
    output = tmp_path / 'out'
    assert cli.main(['--config', str(config), 'checks', '--output-dir', str(output), '--step', 'gaps']) == 0
    summary = (output / 'summary.md').read_text()
    assert '- 2 studies; 20 submitted placements, 12 calls, 8 regions' in summary
    assert '| `placements_with_hgvs` | 20 | ' in summary and '| VARIANT_PLACEMENT_HGVS | 50717766 |' in summary
    assert '| `placements_with_cytoband` | 4 | nstd1 (4) | VARIANT_PLACEMENT_CYTOBAND | 1088 |' in summary
    assert '| `calls_with_allele_frequency` | 2 | nstd1 (2) |' in summary
    assert '| `calls_with_disagreeing_allele_frequencies` | 1 | nstd1 (1) |' in summary
    rows = (output / 'gap_fields_per_study.tsv').read_text().splitlines()
    assert len(rows) == 3 and rows[0].startswith('study_accession\tsubmitted_placements\tplacements_with_hgvs')


def test_annotations_step_counts_the_fields_per_study(tmp_path, monkeypatch):
    config = tmp_path / 'config.yaml'
    config.write_text('DGVA: {host: h, port: 1521, service_name: s, user: u, password: p}\n')

    class Session(FakeSession):
        def stream(self, name, binds):
            self.calls.append((name, binds))
            study = binds.get('study')
            if name == 'check_experiment_descriptions':
                return iter(EXPERIMENTS)
            if name == 'check_annotations_per_study':
                return iter([{'study_accession': study, 'calls': 6, 'regions': 4, 'variants_with_submitter_id': 10,
                              'calls_with_clinical_significance': 3 if study == 'nstd1' else 0}])
            if name == 'study_phenotypes':
                return iter([{'accession': 'essv1', 'database_name': 'HP', 'database_id': '1'},
                             {'accession': 'essv1', 'database_name': 'HP', 'database_id': '2'}]
                            if study == 'nstd1' else [])
            if name == 'study_external_links':
                return iter([{'accession': 'essv1', 'database_name': 'ClinVar', 'database_id': 'SCV1', 'invalid': 1}])
            if name == 'study_sequence_links':
                return iter([])
            if name == 'check_breakpoint_orders_per_study':
                return iter([{'calls_with_breakpoint_order': 2 if study == 'estd2' else 0}])
            if name == 'study_allele_counts':  # two AC values for essv1: the reader would fail it
                return iter([{'accession': 'essv1', 'key_name': 'AC', 'value': 1},
                             {'accession': 'essv1', 'key_name': 'AC', 'value': 2},
                             {'accession': 'essv1', 'key_name': 'AN', 'value': 4}] if study == 'nstd1' else [])
            raise KeyError(name)

    monkeypatch.setattr(cli, 'connect', lambda args: Session())
    output = tmp_path / 'out'
    assert cli.main(['--config', str(config), 'checks', '--output-dir', str(output), '--step', 'annotations']) == 0
    summary = (output / 'summary.md').read_text()
    assert '- 2 studies; 12 calls, 8 regions' in summary
    assert '| `calls_with_clinical_significance` | 3 | nstd1 (3) |' in summary
    assert '| `calls_with_phenotype` | 1 | nstd1 (1) |' in summary and '| `phenotype_links` | 2 | nstd1 (2) |' in summary
    assert '| `invalid_external_links` | 2 | ' in summary
    assert '| `calls_with_disagreeing_allele_counts` | 1 | nstd1 (1) |' in summary
    assert '| `calls_with_breakpoint_order` | 2 | estd2 (2) |' in summary
    rows = (output / 'annotations_per_study.tsv').read_text().splitlines()
    assert len(rows) == 3 and rows[0].startswith('study_accession\tcalls\tregions\tvariants_with_submitter_id')
