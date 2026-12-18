"""Which per-sample VCFs a call goes to, and its GT and CN there."""
import pytest

from dgva_extraction.genotype import GenotypeError, PloidyMap
from dgva_extraction.sample_routing import (SAMPLE, SAMPLESET, UNSPECIFIED, SampleError, SampleRouter, StudySamples,
                                            VcfSample, file_name_part, sample_header_value, sample_type_of_header,
                                            unspecified_name)
from factories import call


def link(link_type, link_id, name, calls=1, biosample=None):
    return {'link_type': link_type, 'link_id': link_id, 'submitter_id': name, 'biosample_accession': biosample,
            'calls': calls}


def unspecified(calls):
    return {'link_type': 'unspecified', 'link_id': None, 'submitter_id': None, 'biosample_accession': None,
            'calls': calls}


class FakeContig:
    def __init__(self, name):
        self.vcf_name = name


class FakeGenome:
    def __init__(self, organelles=()):
        self.organelles = set(organelles)

    def contig(self, name):
        return FakeContig(name)

    def is_organelle(self, contig):
        return contig.vcf_name in self.organelles


def router(rows, study='estd1', taxonomy=9606, organelles=()):
    return SampleRouter(StudySamples.from_rows(study, rows), PloidyMap.load(), taxonomy, FakeGenome(organelles))


ROWS = [link('sample', 1, 'S1'), link('sample', 2, 'S2'), link('sampleset', 7, 'POOL'), unspecified(3)]


def test_study_without_links_has_no_sample_and_refuses_a_total_copy_number():
    from dgva_extraction.sample_routing import CopyNumberError
    route = router([unspecified(10)])
    assert route.study_samples.samples == [] and not route.study_samples.has_links
    [(name, record)] = route.per_sample_records(call())
    assert name is None and record.samples == {} and 'CN' not in record.info
    with pytest.raises(CopyNumberError, match='INFO CN is for allele-specific copy numbers'):
        route.per_sample_records(call(copy_number=3.0))


def test_allele_copy_numbers_without_samples_become_cnv_alleles():
    [(name, record)] = router([unspecified(10)]).per_sample_records(call(copy_number='3,2'))
    assert name is None and record.allele_copy_numbers == (2, 3)


@pytest.mark.parametrize('samples, samplesets, expected', [
    (('S1',), (), ['S1']),
    (('S2', 'S1'), (), ['S1', 'S2']),  # several samples: one record in each file
    (('S1',), ('POOL',), ['S1']),  # sample and sampleset: the samples only
    ((), ('POOL',), ['POOL']),  # sampleset only: its pseudo-sample
    ((), (), ['estd1_unspecified_samples']),  # neither
])
def test_targets(samples, samplesets, expected):
    assert router(ROWS).targets(call(call_samples=samples, call_samplesets=samplesets)) == expected


def test_per_sample_records_hold_only_their_sample():
    records = router(ROWS).per_sample_records(call(call_samples=('S1', 'S2'), zygosity='Homozygous', copy_number=0))
    assert [(name, record.samples) for name, record in records] == [
        ('S1', {'S1': {'GT': '1/1', 'CN': 0}}), ('S2', {'S2': {'GT': '1/1', 'CN': 0}})]
    assert 'CN' not in records[0][1].info


@pytest.mark.parametrize('zygosity, organelle, expected', [
    ('Heterozygous', False, '0/1'), (None, False, '1/.'), ('Hemizygous', False, '1'), (None, True, '1'),
    ('Homozygous', True, '1'),
])
def test_genotype_uses_ploidy_and_organelles(zygosity, organelle, expected):
    route = router(ROWS, organelles={'MT'} if organelle else ())
    record = call(chromosome='MT' if organelle else '1', call_samples=('S1',), zygosity=zygosity)
    assert route.per_sample_records(record)[0][1].samples['S1']['GT'] == expected


def test_heterozygous_on_an_organelle_and_unknown_species_are_errors():
    with pytest.raises(GenotypeError, match='essv1: Heterozygous call on a haploid'):
        router(ROWS, organelles={'MT'}).genotype(call(chromosome='MT', zygosity='Heterozygous'))
    with pytest.raises(GenotypeError, match='Taxonomy 4932'):
        router(ROWS, taxonomy=4932).genotype(call())


@pytest.mark.parametrize('rows, message', [
    ([link('sample', 1, 'S1'), link('sample', 2, 'S1')], "same name, 'S1'"),
    ([link('sample', 1, 'S1'), link('sampleset', 7, 'S1')], "same name, 'S1'"),
    ([link('sample', 1, 'estd1_unspecified_samples'), unspecified(2)], 'same name'),
    ([link('sample', 1, 'A B'), link('sample', 2, 'A/B')], "same file name, 'a_b'"),
    ([link('sample', 1, None)], 'sample 1 has no submitter ID'),
])
def test_name_clashes_fail_the_study(rows, message):
    with pytest.raises(SampleError, match=message):
        StudySamples.from_rows('estd1', rows)


def test_call_linked_to_a_sample_missing_from_the_list_fails():
    with pytest.raises(SampleError, match='linked to S9'):
        router(ROWS).targets(call(call_samples=('S9',)))


def test_names():
    assert unspecified_name('nstd37') == 'nstd37_unspecified_samples'
    assert file_name_part('NA12878 (rep 1)/x') == 'NA12878__rep_1__x'


@pytest.mark.parametrize('value', ['NA', '', 'nan', '2,x'])
def test_copy_numbers_that_are_not_one_number_are_errors(value):
    from dgva_extraction.sample_routing import CopyNumberError
    with pytest.raises(CopyNumberError, match='is not a number'):
        router(ROWS).per_sample_records(call(call_samples=('S1',), copy_number=value))


def test_copy_number_text_that_is_a_number_is_written_as_a_number():
    [(_, record)] = router(ROWS).per_sample_records(call(call_samples=('S1',), copy_number='2.5'))
    assert record.samples['S1']['CN'] == 2.5


@pytest.mark.parametrize('text, alleles, gt, total', [
    ('2,3', (2, 3), '1/2', 5), ('3,2', (2, 3), '1/2', 5), ('2,2', (2,), '1/1', 4), ('0,1', (0, 1), '1/2', 1),
])
def test_allele_specific_copy_numbers_follow_vcf_section_5_6(text, alleles, gt, total):
    [(_, record)] = router(ROWS).per_sample_records(call(call_samples=('S1',), copy_number=text))
    assert record.allele_copy_numbers == alleles
    assert record.samples == {'S1': {'GT': gt, 'CN': total}}


def test_allele_copy_numbers_must_match_the_ploidy():
    from dgva_extraction.sample_routing import CopyNumberError
    with pytest.raises(CopyNumberError, match='3 allele copy numbers'):
        router(ROWS).per_sample_records(call(call_samples=('S1',), copy_number='1,2,3'))
    with pytest.raises(CopyNumberError, match='ploidy 1'):
        router(ROWS, organelles={'MT'}).per_sample_records(call(chromosome='MT', call_samples=('S1',), copy_number='1,2'))


# --- The ##SAMPLE line ---

def test_sample_line_of_each_type_reads_back_its_type():
    lines = {sample_type: sample_header_value('estd1', VcfSample(name, sample_type, 1, None, 1))
             for name, sample_type in (('NA1', SAMPLE), ('1', SAMPLESET), ('estd1_unspecified_samples', UNSPECIFIED))}
    assert lines[SAMPLE] == '<ID=NA1,Type=Sample,Description="DGVa sample NA1 of study estd1">'
    assert lines[SAMPLESET].startswith('<ID=1,Type=Pool,Description="DGVa sampleset 1 of study estd1: a pool of '
                                       'samples, not an individual.')
    assert lines[UNSPECIFIED].startswith('<ID=estd1_unspecified_samples,Type=Placeholder,Description=')
    assert {sample_type: sample_type_of_header(line) for sample_type, line in lines.items()} == {
        SAMPLE: SAMPLE, SAMPLESET: SAMPLESET, UNSPECIFIED: UNSPECIFIED}


def test_pool_line_carries_the_sampleset_fields_it_has():
    row = {'sampleset_name': 'OPGP "Ontario"', 'sampleset_size': 52.0, 'sampleset_population': '',
           'sampleset_sex': 'Both'}
    line = sample_header_value('nstd101', VcfSample('1', SAMPLESET, 21, None, 7), row)
    assert line.startswith('<ID=1,Type=Pool,SamplesetName="OPGP \\"Ontario\\"",SamplesetSize=52,Sex="Both",'
                           'Description="DGVa sampleset 1 of study nstd101: a pool of 52 samples,')
    assert 'Population' not in line


def test_a_name_vcf_validator_refuses_as_an_id_keeps_its_exact_form_in_sample_name():
    line = sample_header_value('estd1', VcfSample('POOL A/1', SAMPLESET, 9, None, 1))
    assert line.startswith('<ID=POOL_A_1,Type=Pool,SampleName="POOL A/1",')
