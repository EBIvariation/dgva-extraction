import pytest

from dgva_extraction.biosample_lookup import BioSampleLookup, BioSampleMatch


class FakeBioSamples:
    """Answers BioSamples queries from a dict keyed by the filters."""

    def __init__(self, answers):
        self.answers = answers
        self.queries = []

    def __call__(self, filters):
        self.queries.append(tuple(filters))
        return self.answers.get(tuple(filters), [])


def catalogue(accession, cell_line):
    return {'accession': accession, 'name': accession, 'characteristics': {'cell line': [{'text': cell_line}]}}


def thousand_genomes(accession, name):
    return {'accession': accession, 'name': name, 'characteristics': {}}


CATALOGUE_GM12878 = ('attr:cell line:GM12878', 'attr:INSDC center name:Coriell')


def lookup(answers, **kwargs):
    fake = FakeBioSamples(answers)
    return BioSampleLookup(query=fake, **kwargs), fake


def test_biosd_link_is_used_as_it_is():
    finder, fake = lookup({})
    assert finder.for_links([('BioSD', 'SAMEA2275919'), ('EGA', 'EGAN1')]) == BioSampleMatch('SAMEA2275919',
                                                                                            'dgva_link')
    assert fake.queries == []


def test_coriell_catalogue_record_is_found_for_a_dna_id():
    finder, fake = lookup({CATALOGUE_GM12878: [catalogue('SAMN00801888', 'GM12878')]})
    assert finder.for_links([('CORIELL', 'NA12878')]) == BioSampleMatch('SAMN00801888', 'coriell_catalogue')


def test_1000_genomes_original_record_is_preferred():
    filters = ('name:HG00096', 'attr:submission identifier:GSB-264')
    finder, _ = lookup({filters: [thousand_genomes('SAMEA123181024', 'HG00096'),
                                  thousand_genomes('SAME123268', 'HG00096')]})
    assert finder.for_links([('CORIELL', 'HG00096')]) == BioSampleMatch('SAME123268', '1000_genomes')


def test_gm_id_falls_back_to_its_na_name_in_1000_genomes():
    filters = ('name:NA19240', 'attr:submission identifier:GSB-264')
    finder, _ = lookup({filters: [thousand_genomes('SAME123688', 'NA19240')]})
    assert finder.for_links([('CORIELL', 'GM19240')]).accession == 'SAME123688'


@pytest.mark.parametrize('answers, rule', [
    ({}, 'not_found: GM00001'),
    ({('attr:cell line:GM00001', 'attr:INSDC center name:Coriell'): [catalogue('SAMN1', 'GM00001'),
                                                                      catalogue('SAMN2', 'GM00001')]},
     'coriell_catalogue_ambiguous: GM00001'),
])
def test_no_single_record_gives_no_accession(answers, rule):
    finder, _ = lookup(answers)
    assert finder.for_links([('CORIELL', 'GM00001')]) == BioSampleMatch(None, rule)


def test_two_coriell_ids_must_agree():
    finder, _ = lookup({CATALOGUE_GM12878: [catalogue('SAMN00801888', 'GM12878')],
                        ('attr:cell line:GM10847', 'attr:INSDC center name:Coriell'): [
                            catalogue('SAMN00800258', 'GM10847')]})
    match = finder.for_links([('CORIELL', 'GM12878'), ('CORIELL', 'GM10847')])
    assert match.accession is None and match.rule.startswith('coriell_ids_disagree')


def test_answers_are_cached_in_a_file(tmp_path):
    cache = str(tmp_path / 'cache.tsv')
    finder, fake = lookup({CATALOGUE_GM12878: [catalogue('SAMN00801888', 'GM12878')]}, cache_path=cache)
    finder.for_links([('CORIELL', 'GM12878')])
    finder.for_links([('CORIELL', 'GM12878')])
    assert len(fake.queries) == 1
    again, fake_again = lookup({}, cache_path=cache)
    assert again.for_links([('CORIELL', 'GM12878')]).accession == 'SAMN00801888'
    assert fake_again.queries == []


def test_lookup_can_be_turned_off():
    finder, fake = lookup({}, enabled=False)
    assert finder.for_links([('CORIELL', 'GM12878')]) == BioSampleMatch(None, 'lookup_disabled')
    assert fake.queries == []
