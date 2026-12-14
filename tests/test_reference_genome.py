"""Genome: database chromosome names resolved to the FASTA sequence, and the CHROM the VCF carries."""
import os

import pytest

from conftest import write_fasta
from dgva_extraction.reference_genome import FastaIndexError, FastaReference, Genome, ReferenceLookupError

# A downloaded FASTA names sequences by accession. Row 3 has no UCSC name; MT is an organelle; EXTRA.1 is not in the
# report.
REPORT = """# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\tRelationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name
1\tassembled-molecule\t1\tChromosome\tCM000001.1\t=\tNC_000001.1\tPrimary Assembly\t40\tchr1
3\tassembled-molecule\t3\tChromosome\tCM000003.1\t=\tNC_000003.1\tPrimary Assembly\t40\tna
HSCHR3_1_CTG1\talt-scaffold\t3\tChromosome\tGL000003.1\t=\tNT_000003.1\tALT_REF_LOCI_1\t20\tna
MT\tassembled-molecule\tMT\tMitochondrion\tJ01415.2\t=\tNC_012920.1\tnon-nuclear\t20\tchrM
"""


@pytest.fixture
def genome(tmp_path):
    fasta_path = tmp_path / 'downloaded.fa'
    write_fasta(fasta_path, [('CM000001.1', 'A' * 40), ('CM000003.1', 'C' * 40), ('GL000003.1', 'G' * 20),
                             ('J01415.2', 'T' * 20), ('EXTRA.1', 'ACGT' * 5)])
    report_path = tmp_path / 'report.txt'
    report_path.write_text(REPORT)
    fasta = FastaReference(str(fasta_path))
    yield Genome(fasta, str(report_path), 'GCA_TEST.1')
    fasta.close()


@pytest.mark.parametrize('name', ['1', 'chr1', 'CM000001.1', 'NC_000001.1'])
def test_a_name_in_the_renamable_report_columns_is_the_chrom(genome, name):
    contig = genome.contig(name)
    assert (contig.vcf_name, contig.fasta_name, contig.length) == (name, 'CM000001.1', 40)
    assert genome.fetch(contig, 1, 3) == 'AAA'


def test_a_name_matched_through_the_chr_prefix_takes_the_sequence_name(genome):
    contig = genome.contig('chr3')
    assert (contig.vcf_name, contig.fasta_name) == ('3', 'CM000003.1')


def test_a_name_matched_through_the_assigned_molecule_takes_the_sequence_name(tmp_path):
    report_path = tmp_path / 'report.txt'
    report_path.write_text(REPORT.replace('\n1\tassembled-molecule\t1\t', '\nChr1\tassembled-molecule\t1\t'))
    write_fasta(tmp_path / 'downloaded.fa', [('CM000001.1', 'A' * 40)])
    fasta = FastaReference(str(tmp_path / 'downloaded.fa'))
    try:
        assert Genome(fasta, str(report_path)).contig('1').vcf_name == 'Chr1'
    finally:
        fasta.close()


def test_a_second_name_for_a_sequence_takes_the_first_ones_chrom(genome):
    assert genome.contig('chr1').vcf_name == 'chr1'
    second = genome.contig('1')
    assert (second.vcf_name, second.fasta_name) == ('chr1', 'CM000001.1')


def test_a_sequence_missing_from_the_report_keeps_its_fasta_name(genome):
    contig = genome.contig('EXTRA.1')
    assert (contig.vcf_name, contig.order) == ('EXTRA.1', 4)


def test_contigs_keep_assembly_report_order(genome):
    assert [genome.contig(name).order for name in ('1', '3', 'HSCHR3_1_CTG1', 'chrM')] == [0, 1, 2, 3]


def test_organelles_are_found_whatever_the_submitted_name(genome):
    assert genome.is_organelle(genome.contig('chrM'))
    assert not genome.is_organelle(genome.contig('1'))


def test_an_unknown_name_is_refused(genome):
    with pytest.raises(ReferenceLookupError):
        genome.contig('NT_999999.1')


def test_an_index_older_than_its_fasta_is_refused(tmp_path):
    fasta_path = tmp_path / 'genome.fa'
    write_fasta(fasta_path, [('CM000001.1', 'A' * 40)])
    FastaReference(str(fasta_path)).close()
    fai_path = tmp_path / 'genome.fa.fai'
    os.utime(fai_path, (1_000_000, 1_000_000))
    with pytest.raises(FastaIndexError, match='older than its FASTA'):
        FastaReference(str(fasta_path))


def test_an_index_pointing_past_the_end_of_its_fasta_is_refused(tmp_path):
    fasta_path = tmp_path / 'genome.fa'
    write_fasta(fasta_path, [('CM000001.1', 'A' * 40), ('GL000003.1', 'G' * 20)])
    FastaReference(str(fasta_path)).close()
    # The FASTA rewritten without its last sequence, and the old index kept, newer than the FASTA.
    write_fasta(fasta_path, [('CM000001.1', 'A' * 40)])
    fai_path = tmp_path / 'genome.fa.fai'
    os.utime(fai_path, (os.path.getmtime(fasta_path) + 10,) * 2)
    with pytest.raises(FastaIndexError, match='past the end of its FASTA .GL000003.1'):
        FastaReference(str(fasta_path))


def test_a_short_read_is_refused(tmp_path):
    fasta_path = tmp_path / 'genome.fa'
    write_fasta(fasta_path, [('CM000001.1', 'A' * 40)])
    fasta = FastaReference(str(fasta_path))
    try:
        with open(fasta_path, 'r+b') as handle:  # truncated once the index is read
            handle.truncate(os.path.getsize(fasta_path) - 15)
        with pytest.raises(FastaIndexError, match='read 2. base.s. of 40'):
            fasta.fetch('CM000001.1', 1, 40)
    finally:
        fasta.close()
