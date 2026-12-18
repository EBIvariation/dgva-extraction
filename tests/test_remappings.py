"""The remappings files (decision D3): DGVa's remapped placements of a study, split per target assembly as the
submitted VCFs are."""
import pytest

from conftest import vcf_validator_errors
from dgva_extraction import cli
from dgva_extraction.extraction_errors import ExtractionError
from dgva_extraction.remappings import (COPY_COLUMNS, RemappingExtraction, TargetAssembly, find_refseq_copies,
                                        genbank_twins)
from dgva_extraction.study_reader import StudyReader
from factories import FakeDatabase, FakeSession, experiment_row, placement_row

GENBANK, REFSEQ, OTHER = 'GCA_000001405.17', 'GCF_000001405.28', 'GCA_000001405.15'


def remapped_row(placement_id, accession, chromosome='1', start=100, stop=200, **overrides):
    values = {'placement_method': 'Remapped', 'has_remap_score': 1, 'remap_score': 0.98,
              'remap_alignment_pass': 'First Pass', 'placement_rank': 'BestAvailable',
              'remapped_to_different_chromosome': None, 'remap_best_within_cluster': None}
    values.update(overrides)
    return placement_row(placement_id, accession, chromosome, start, stop, **values)


def detail_row(placement_id, accession, **overrides):
    row = {column: None for column in COPY_COLUMNS}
    row.update({'placement_id': placement_id, 'accession': accession, 'placement_method': 'Remapped',
                'chromosome_name': 'NOT_GIVEN', 'contig_id': 'NW_1.1', 'start_pos': 100, 'stop_pos': 200,
                'remap_score': 1.0, 'alignment': 'Second Pass', 'placement_rank': 'NotBest'})
    row.update(overrides)
    return row


def assembly_row(accession, name, remapped, failed=0, withdrawn=0):
    return {'assembly_accession': accession, 'assembly_name': name, 'remapped_placements': remapped,
            'remap_failed_placements': failed, 'withdrawn_placements': withdrawn}


def failed_row(placement_id, accession, assembly, code='LowCov'):
    return {'assembly_accession': assembly, 'placement_id': placement_id, 'accession': accession,
            'region_or_call': 'call' if accession.startswith(('essv', 'nssv')) else 'region',
            'remap_failure_code': code, 'placement_rank': 'NoPlacement'}


class RemappingDatabase(FakeSession):
    """A fake session whose placement queries answer per assembly."""

    def __init__(self, assemblies, records_by_assembly, details_by_assembly=None, failed=(), call_samples=()):
        super().__init__(experiments=[experiment_row(1, study='nstd1')], call_samples=call_samples)
        self.results.update({'remapped_assemblies': assemblies, 'remap_failed_placements': list(failed)})
        self.records_by_assembly = records_by_assembly
        self.details_by_assembly = details_by_assembly or {}

    def stream(self, name, binds):
        self.calls.append((name, binds))
        if name == 'study_records':
            return iter(self.records_by_assembly.get(binds['assembly'], []))
        if name == 'remapped_placement_details':
            return iter(self.details_by_assembly.get(binds['assembly'], []))
        return iter(self.results[name])


def vcf_lines(path):
    return [line.split('\t') for line in path.read_text().splitlines() if not line.startswith('#')]


@pytest.fixture
def run_remappings(reference_files, tmp_path, monkeypatch):
    config = tmp_path / 'config.yaml'
    config.write_text('DGVA: {host: h, port: 1521, service_name: s, user: u, password: p}\n')
    reference_dir = tmp_path / 'references'
    fasta, report = reference_files

    def run(database, assemblies_with_reference):
        for accession in assemblies_with_reference:
            directory = reference_dir / accession
            directory.mkdir(parents=True, exist_ok=True)
            (directory / 'genome.fna').write_text(open(fasta).read())
            (directory / 'test_assembly_report.txt').write_text(open(report).read())
        monkeypatch.setattr(cli, 'connect', lambda args: database)
        output = tmp_path / 'out'
        status = cli.main(['--config', str(config), 'remappings', '--study', 'nstd1', '--reference-dir',
                           str(reference_dir), '--output-dir', str(output)])
        return status, output
    return run


def test_reader_reads_remapped_placements_with_their_remap_values():
    database = FakeDatabase([remapped_row(1, 'nssv1', remapped_to_different_chromosome=1)])
    reader = StudyReader(database, 'nstd1', OTHER, placement_class='remapped')
    records = list(reader.records())
    assert ('study_records', {'study': 'nstd1', 'assembly': OTHER, 'placement_class': 'remapped'}) in database.calls
    assert records[0].placement_method == 'Remapped'
    assert records[0].info['REMAP_SCORE'] == 0.98
    assert records[0].info['REMAP_ALIGNMENT_PASS'] == 'First Pass'
    assert records[0].info['REMAPPED_TO_DIFFERENT_CHROMOSOME'] is True
    assert 'REMAP_BEST_WITHIN_CLUSTER' not in records[0].info


def test_a_submitted_reader_still_refuses_a_remapped_placement():
    with pytest.raises(ExtractionError, match='class remapped'):
        list(StudyReader(FakeDatabase([remapped_row(1, 'nssv1')]), 'nstd1', OTHER).records())


def test_a_remapped_reader_refuses_a_submitted_placement():
    with pytest.raises(ExtractionError, match='class submitted'):
        list(StudyReader(FakeDatabase([placement_row(1, 'nssv1')]), 'nstd1', OTHER,
                         placement_class='remapped').records())


def test_unknown_placement_class_is_refused():
    with pytest.raises(ValueError):
        StudyReader(FakeDatabase(), 'nstd1', OTHER, placement_class='lifted')


def test_left_out_placements_go_on_the_side_list_and_are_counted():
    database = FakeDatabase([remapped_row(1, 'nssv1'), remapped_row(2, 'nssv2', start=300, stop=400)])
    reader = StudyReader(database, 'nstd1', REFSEQ, placement_class='remapped',
                         placements_left_out={2: ('refseq_copy', 'identical to placement 9 on GCA')})
    assert [record.accession for record in reader.records()] == ['nssv1']
    assert reader.counts['placements'] == 2
    assert [(entry.accession, entry.reason, entry.placement_id) for entry in reader.side_list] == \
        [('nssv2', 'refseq_copy', 2)]


def test_given_lookups_are_not_read_again():
    first = StudyReader(FakeDatabase([remapped_row(1, 'nssv1')]), 'nstd1', OTHER, placement_class='remapped')
    list(first.records())
    database = FakeDatabase([remapped_row(1, 'nssv1')])
    second = StudyReader(database, 'nstd1', GENBANK, placement_class='remapped', lookups=first.lookups)
    list(second.records())
    assert [name for name, _ in database.calls] == ['multi_placement_variants', 'study_records',
                                                    'translocation_regions']


def test_genbank_twins_pair_the_two_accessions_of_one_assembly_name():
    assemblies = [TargetAssembly(GENBANK, 'GRCh38.p2', 5, 1, 0), TargetAssembly(REFSEQ, 'GRCh38.p2', 5, 1, 0),
                  TargetAssembly(OTHER, 'GRCh38', 7, 0, 0), TargetAssembly('GCF_000001405.13', 'GRCh37', 3, 0, 0)]
    assert genbank_twins(assemblies) == {REFSEQ: GENBANK}


def test_genbank_twins_refuse_an_ambiguous_assembly_name():
    with pytest.raises(ExtractionError, match='several accessions'):
        genbank_twins([TargetAssembly('GCA_1.1', 'X', 1, 0, 0), TargetAssembly('GCA_1.2', 'X', 1, 0, 0),
                       TargetAssembly('GCF_1.1', 'X', 1, 0, 0)])


def test_a_refseq_placement_is_a_copy_only_when_every_value_matches():
    genbank = [detail_row(10, 'nssv1'), detail_row(11, 'nssv2'), detail_row(12, 'nssv3')]
    refseq = [detail_row(20, 'nssv1'), detail_row(21, 'nssv2', start_pos=101), detail_row(22, 'nssv3'),
              detail_row(23, 'nssv3')]
    # nssv2 differs by its start; nssv3's GenBank placement stands for one RefSeq placement only.
    assert find_refseq_copies(genbank, refseq) == {20: (10, 'Remapped'), 22: (12, 'Remapped')}


def test_remappings_write_labelled_regions_and_calls_vcfs_per_assembly_and_account_for_every_placement(
        run_remappings):
    assemblies = [assembly_row(OTHER, 'GRCh38', 3, withdrawn=3), assembly_row(GENBANK, 'GRCh38.p2', 1, failed=1),
                  assembly_row(REFSEQ, 'GRCh38.p2', 1, failed=1)]
    records = {OTHER: [remapped_row(1, 'nssv1', '1', 11, 60, parent_accession='nsv1', parent_in_study=1),
                       remapped_row(2, 'nsv1', '1', 11, 60), remapped_row(3, 'nssv2', '2', 100, 150)],
               GENBANK: [remapped_row(4, 'nssv1', '1', 11, 60, placement_rank='NotBest')],
               REFSEQ: [remapped_row(5, 'nssv1', '1', 11, 60, placement_rank='NotBest')]}
    details = {GENBANK: [detail_row(4, 'nssv1'), detail_row(6, 'nssv9', placement_method='Remap failed')],
               REFSEQ: [detail_row(5, 'nssv1'), detail_row(7, 'nssv9', placement_method='Remap failed')]}
    failed = [failed_row(6, 'nssv9', GENBANK), failed_row(7, 'nssv9', REFSEQ)]
    status, output = run_remappings(RemappingDatabase(assemblies, records, details, failed), [OTHER, GENBANK])
    assert status == 0
    # A call and its identical region go to separate files, as in the submitted VCFs.
    calls = output / f'nstd1_{OTHER}.remapped.calls.vcf'
    regions = output / f'nstd1_{OTHER}.remapped.regions.vcf'
    assert [line[2] for line in vcf_lines(calls)] == ['nssv2', 'nssv1']  # assembly report order: 2, then 1
    assert [line[2] for line in vcf_lines(regions)] == ['nsv1']
    for vcf, kind in ((calls, 'calls'), (regions, 'regions')):
        text = vcf.read_text()
        assert f'##DGVa_records={kind}' in text and '##DGVa_placements=remapped' in text
        assert 'Not submitted data' in text
        assert all('PLACEMENT_METHOD=Remapped' in line[7] and 'REMAP_SCORE=0.98' in line[7]
                   for line in vcf_lines(vcf))
        errors = vcf_validator_errors(str(vcf))
        if errors is not None:
            assert errors == []
    assert (output / f'nstd1_{GENBANK}.remapped.calls.vcf').exists()
    # The RefSeq accession holds only copies: no VCF, its placements on its side list.
    assert not list(output.glob(f'nstd1_{REFSEQ}*.vcf'))
    refseq_side = (output / f'nstd1_{REFSEQ}.remapped.side_list.tsv').read_text().splitlines()
    assert sorted(line.split('\t')[4] for line in refseq_side[1:]) == ['refseq_copy', 'refseq_copy']
    genbank_side = (output / f'nstd1_{GENBANK}.remapped.side_list.tsv').read_text().splitlines()
    assert [line.split('\t')[4] for line in genbank_side[1:]] == ['remap_failed']
    assert 'failure code LowCov' in genbank_side[1]
    summary = [line.split('\t') for line in (output / 'nstd1.remappings.tsv').read_text().splitlines()]
    assert summary[0] == ['study', 'assembly', 'assembly_name', 'remapped_placements', 'remap_failed_placements',
                          'withdrawn_placements', 'refseq_copies', 'records_written', 'side_list', 'vcfs']
    by_assembly = {row[1]: row for row in summary[1:]}
    assert by_assembly[OTHER][3:] == ['3', '0', '3', '0', '3', '0',
                                      f'nstd1_{OTHER}.remapped.regions.vcf,nstd1_{OTHER}.remapped.calls.vcf']
    assert by_assembly[REFSEQ][3:] == ['1', '1', '0', '2', '0', '2', '']


def test_remapped_calls_are_split_per_sample_as_the_submitted_ones(run_remappings):
    # Two samples' calls at the same position: one file would hold duplicated records.
    sample = dict(sample_links=1, zygosity='Heterozygous', zygosity_max='Heterozygous', copy_number=1,
                  copy_number_max=1)
    records = {OTHER: [remapped_row(1, 'nssv1', '1', 11, 60, sample_name='S1', **sample),
                       remapped_row(2, 'nssv2', '1', 11, 60, sample_name='S2', **sample)]}
    call_samples = [{'link_type': 'sample', 'link_id': number, 'submitter_id': name, 'biosample_accession': None,
                     'calls': 1} for number, name in ((1, 'S1'), (2, 'S2'))]
    database = RemappingDatabase([assembly_row(OTHER, 'GRCh38', 2)], records, call_samples=call_samples)
    status, output = run_remappings(database, [OTHER])
    assert status == 0
    s1, s2 = (output / f'nstd1_{OTHER}.{name}.remapped.calls.vcf' for name in ('S1', 'S2'))
    assert [line[2] for line in vcf_lines(s1)] == ['nssv1'] and [line[2] for line in vcf_lines(s2)] == ['nssv2']
    text = s1.read_text()
    assert '##DGVa_placements=remapped' in text and '##SAMPLE=<ID=S1,Type=Sample,' in text
    assert [line[8:] for line in vcf_lines(s1)] == [['GT:CN', '0/1:1']]
    # The study's samples and descriptions files are extract's: the remappings don't write them.
    assert not (output / 'nstd1.samples.tsv').exists()
    summary = (output / 'nstd1.remappings.tsv').read_text().splitlines()[1].split('\t')
    assert summary[-1] == f'{s1.name},{s2.name}'
    assert 'remapped_calls.S1\tkind\tcall\t1' in (output / f'nstd1_{OTHER}.remapped.stats.tsv').read_text()
    for vcf in (s1, s2):
        errors = vcf_validator_errors(str(vcf))
        if errors is not None:
            assert errors == []


def test_metadata_and_dgva_json_leave_the_remappings_files_out(run_remappings, tmp_path):
    from dgva_extraction import dgva_json
    from dgva_extraction.submission_metadata import MetadataError, read_vcf, study_vcfs
    database = RemappingDatabase([assembly_row(OTHER, 'GRCh38', 1)], {OTHER: [remapped_row(1, 'nssv1', '1', 11, 60)]})
    status, output = run_remappings(database, [OTHER])
    assert status == 0
    with pytest.raises(MetadataError, match='No VCF of nstd1'):
        study_vcfs('nstd1', str(output))
    with pytest.raises(MetadataError, match='remapped placements'):
        read_vcf(str(output / f'nstd1_{OTHER}.remapped.calls.vcf'))
    assert dgva_json.placement_side_list_rows('nstd1', str(output)) == []


def test_remappings_fail_before_writing_when_a_reference_is_missing(run_remappings):
    database = RemappingDatabase([assembly_row(OTHER, 'GRCh38', 1)], {OTHER: [remapped_row(1, 'nssv1')]})
    with pytest.raises(ExtractionError, match=f'no reference for the remapped assemblies {OTHER}'):
        run_remappings(database, [])


def test_remappings_fail_when_the_counts_differ(run_remappings):
    database = RemappingDatabase([assembly_row(OTHER, 'GRCh38', 2)], {OTHER: [remapped_row(1, 'nssv1')]})
    with pytest.raises(ExtractionError, match='1 remapped placements read, 2 counted'):
        run_remappings(database, [OTHER])


def test_remappings_of_a_study_with_none_write_an_empty_summary(run_remappings):
    status, output = run_remappings(RemappingDatabase([], {}), [])
    assert status == 0
    assert (output / 'nstd1.remappings.tsv').read_text().splitlines() == [
        'study\tassembly\tassembly_name\tremapped_placements\tremap_failed_placements\twithdrawn_placements\t'
        'refseq_copies\trecords_written\tside_list\tvcfs']


def test_a_refused_remapped_record_fails_and_writes_no_vcf(run_remappings):
    # Chromosome 3 is not in the reference.
    database = RemappingDatabase([assembly_row(OTHER, 'GRCh38', 1)], {OTHER: [remapped_row(1, 'nssv1', '3')]})
    status, output = run_remappings(database, [OTHER])
    assert status == 1
    assert not list(output.glob('*.vcf'))
    assert (output / f'nstd1_{OTHER}.remapped.stats.tsv').exists()


def test_remappings_is_a_command():
    assert 'remappings' in cli.COMMANDS
    assert RemappingExtraction
