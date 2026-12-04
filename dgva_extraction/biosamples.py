"""BioSample accessions for DGVa samples, from their external links (ticket 19, decided 2026-12-04).

No DGVa sample has DGVA_SAMPLE.BIOSAMPLE_ACCESSION. Some link to a BioSample through SAMPLE_EXT_LINK:
- 'BioSD' links (estd215 only) are BioSample accessions, used as they are;
- 'CORIELL' links (16,548 samples in 61 studies) name a cell line or DNA sample. They are looked up in BioSamples:
  1. the Coriell catalogue record: 'cell line' is the GM ID (NA12878 is the DNA of cell line GM12878) and
     'INSDC center name' is Coriell, for example SAMN00801888 for GM12878;
  2. otherwise the 1000 Genomes record: the sample name, in the submission group GSB-264, for example SAME123392 for
     NA12878. Some names have a second, 2026 copy in the group (SAMEA123181024 for HG00096): the original 'SAME<n>'
     record is preferred.
  A lookup that finds no single record gives no accession, and the sample gets a new bioSampleObject.

Answers are kept in a cache file (one line per ID), so that a study is looked up once. Only public cell-line IDs are
sent to BioSamples.
"""
import csv
import os
import re
import time
from dataclasses import dataclass
from typing import Callable, Dict, Iterable, List, Optional, Tuple

from ebi_eva_common_pyutils.logger import logging_config as log_cfg

logger = log_cfg.get_logger(__name__)

BIOSAMPLES_URL = 'https://www.ebi.ac.uk/biosamples/samples'
BIOSAMPLE_ACCESSION = re.compile(r'^SAM(E|D|N)[A-Z]?[0-9]+$')
CORIELL_NUMBERED = re.compile(r'^(GM|NA)([0-9]+[A-Z]?)$')
ORIGINAL_1000_GENOMES = re.compile(r'^SAME[0-9]+$')
THOUSAND_GENOMES_GROUP = 'GSB-264'

# (database name, ID) of a sample's external link.
Link = Tuple[str, str]


@dataclass(frozen=True)
class BioSampleMatch:
    accession: Optional[str]
    # How it was found: 'dgva_link', 'coriell_catalogue', '1000_genomes', or why there is none.
    rule: str


def query_biosamples(filters: List[str], size=20) -> List[dict]:
    """Samples matching every filter (BioSamples' 'filter' syntax), at most size of them."""
    import requests
    params = [('filter', value) for value in filters] + [('size', str(size))]
    for attempt in range(3):
        try:
            response = requests.get(BIOSAMPLES_URL, params=params, headers={'User-Agent': 'dgva-extraction'},
                                    timeout=60)
            response.raise_for_status()
            return response.json().get('_embedded', {}).get('samples', [])
        except Exception as error:
            if attempt == 2:
                raise
            logger.warning('BioSamples query %s failed (%s); retrying', filters, error)
            time.sleep(5 * (attempt + 1))
    return []


class BioSampleLookup:
    """Finds the BioSample accession of a DGVa sample from its links."""

    CACHE_COLUMNS = ('coriell_id', 'accession', 'rule')

    def __init__(self, cache_path: Optional[str] = None, query: Callable[[List[str]], List[dict]] = query_biosamples,
                 enabled: bool = True):
        self.cache_path = cache_path
        self.query = query
        self.enabled = enabled
        self.cache: Dict[str, BioSampleMatch] = {}
        if cache_path and os.path.exists(cache_path):
            with open(cache_path) as handle:
                for row in csv.DictReader(handle, delimiter='\t'):
                    self.cache[row['coriell_id']] = BioSampleMatch(row['accession'] or None, row['rule'])

    def for_links(self, links: Iterable[Link]) -> BioSampleMatch:
        links = list(links)
        biosd = sorted({value for database, value in links if database == 'BioSD'})
        if biosd:
            if len(biosd) > 1 or not BIOSAMPLE_ACCESSION.match(biosd[0]):
                return BioSampleMatch(None, f'unusable BioSD link(s): {", ".join(biosd)}')
            return BioSampleMatch(biosd[0], 'dgva_link')
        coriell = sorted({value for database, value in links if database == 'CORIELL'})
        if not coriell:
            return BioSampleMatch(None, 'no_link')
        if not self.enabled:
            return BioSampleMatch(None, 'lookup_disabled')
        matches = [self.coriell(identifier) for identifier in coriell]
        accessions = {match.accession for match in matches if match.accession}
        if len(accessions) == 1 and all(match.accession for match in matches):
            return BioSampleMatch(accessions.pop(), '+'.join(sorted({match.rule for match in matches})))
        if len(accessions) > 1:
            return BioSampleMatch(None, f'coriell_ids_disagree: {", ".join(coriell)}')
        return BioSampleMatch(None, '; '.join(match.rule for match in matches))

    def coriell(self, identifier: str) -> BioSampleMatch:
        if identifier not in self.cache:
            self.cache[identifier] = self._look_up(identifier)
            self._save(identifier)
        return self.cache[identifier]

    def _look_up(self, identifier):
        numbered = CORIELL_NUMBERED.match(identifier)
        if numbered:
            cell_line = 'GM' + numbered.group(2)
            found = self.query([f'attr:cell line:{cell_line}', 'attr:INSDC center name:Coriell'])
            exact = [sample for sample in found if _text(sample, 'cell line') == cell_line]
            if len(exact) == 1:
                return BioSampleMatch(exact[0]['accession'], 'coriell_catalogue')
            if len(exact) > 1:
                return BioSampleMatch(None, f'coriell_catalogue_ambiguous: {cell_line}')
        names = [identifier]
        if numbered and numbered.group(1) == 'GM':
            names.append('NA' + numbered.group(2))
        for name in names:
            found = [sample for sample in self.query([f'name:{name}',
                                                      f'attr:submission identifier:{THOUSAND_GENOMES_GROUP}'])
                     if sample.get('name') == name]
            originals = [sample for sample in found if ORIGINAL_1000_GENOMES.match(sample['accession'])]
            candidates = originals or found
            if len(candidates) == 1:
                return BioSampleMatch(candidates[0]['accession'], '1000_genomes')
            if len(candidates) > 1:
                return BioSampleMatch(None, f'1000_genomes_ambiguous: {name}')
        return BioSampleMatch(None, f'not_found: {identifier}')

    def _save(self, identifier):
        if not self.cache_path:
            return
        new_file = not os.path.exists(self.cache_path)
        with open(self.cache_path, 'a') as handle:
            if new_file:
                handle.write('\t'.join(self.CACHE_COLUMNS) + '\n')
            match = self.cache[identifier]
            handle.write(f'{identifier}\t{match.accession or ""}\t{match.rule}\n')


def _text(sample, characteristic):
    values = sample.get('characteristics', {}).get(characteristic) or [{}]
    return values[0].get('text')
