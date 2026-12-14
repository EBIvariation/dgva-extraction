"""The accession the pipeline downloads for an assembly of the database: GenBank (GCA) first."""
from unittest import mock

import pytest

from dgva_extraction import cli
from dgva_extraction.genome_download import download_accession, genbank_counterpart
from dgva_extraction.submission_metadata import Assembly

COLUMNS = ('# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\t'
           'Relationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name\n')
GRCH37_REPORT = ('# Assembly name:  GRCh37\n# GenBank assembly accession: GCA_000001405.1\n'
                 '# RefSeq assembly accession: GCF_000001405.13\n'
                 '# RefSeq assembly and GenBank assemblies identical: yes\n#\n' + COLUMNS +
                 '1\tassembled-molecule\t1\tChromosome\tCM000663.1\t=\tNC_000001.10\tPrimary Assembly\t249250621\tchr1\n')
NCBI36_REPORT = ('# Assembly name:  NCBI36\n# RefSeq assembly accession: GCF_000001405.12\n#\n' + COLUMNS +
                 '1\tassembled-molecule\t1\tChromosome\tna\t<>\tNC_000001.9\tPrimary Assembly\t247249719\tna\n')


@pytest.fixture
def reports(tmp_path):
    grch37, ncbi36 = tmp_path / 'grch37.txt', tmp_path / 'ncbi36.txt'
    grch37.write_text(GRCH37_REPORT)
    ncbi36.write_text(NCBI36_REPORT)
    return str(grch37), str(ncbi36)


def test_a_refseq_assembly_with_a_genbank_counterpart_downloads_the_genbank_one(reports):
    assert genbank_counterpart(reports[0]) == 'GCA_000001405.1'
    assert download_accession('GCF_000001405.13', reports[0]) == 'GCA_000001405.1'


def test_a_refseq_only_assembly_downloads_itself(reports):
    assert genbank_counterpart(reports[1]) is None
    assert download_accession('GCF_000001405.12', reports[1]) == 'GCF_000001405.12'


def test_a_genbank_assembly_downloads_itself_without_a_report():
    assert download_accession('GCA_000001405.14') == 'GCA_000001405.14'


def test_an_unknown_accession_is_refused():
    with pytest.raises(ValueError):
        download_accession('NCBI36')


def test_the_command_fetches_the_report_of_a_refseq_assembly_only(reports, capsys):
    with mock.patch('dgva_extraction.genome_download.fetch_assembly_report', return_value=reports[0]) as fetch:
        assert cli.main(['download-accession', '--assembly', 'GCF_000001405.13', '--species', 'Homo sapiens',
                         '--genomes-dir', 'genomes']) == 0
        fetch.assert_called_once_with('GCF_000001405.13', 'Homo sapiens', 'genomes')
        assert capsys.readouterr().out.strip().endswith('GCA_000001405.1')
        fetch.reset_mock()
        assert cli.main(['download-accession', '--assembly', 'GCA_000001405.14', '--species', 'Homo sapiens',
                         '--genomes-dir', 'genomes']) == 0
        fetch.assert_not_called()


def test_the_metadata_takes_the_genbank_accession_of_the_downloaded_report(reports):
    assembly = Assembly.from_report('GCF_000001405.13', reports[0], 'GCA_000001405.1.fa')
    assert (assembly.accession, assembly.insdc_accession) == ('GCF_000001405.13', 'GCA_000001405.1')
