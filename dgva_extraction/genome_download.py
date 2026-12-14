"""Which assembly to download for an assembly of the database: GenBank (GCA) first.

DGVa records most submitted assemblies by their RefSeq accession (GCF). The pipeline downloads the GenBank counterpart
named in the GCF's assembly report when there is one, with eva-submission's genome_downloader.py --allow_refseq, and the
GCF itself only when there is none (NCBI34-36, MGSCv34/36, Btau_4.0, P_pygmaeus_2.0.2: docs/edge-cases.md, section 1e).

- A GenBank FASTA holds the INSDC sequences eva-sub-cli checks against.
- The GCA's report lists the RefSeq-only sequences too (the RefSeq mitochondrion, for example); --allow_refseq adds them
  to the FASTA.
- The report lists both accessions of each sequence, so the extraction resolves the database names (RefSeq accessions
  included) whichever FASTA it gets. The VCFs keep the database's assembly accession (##reference, file names).
"""
from ebi_eva_common_pyutils.reference import NCBIAssembly

from dgva_extraction.reference_genome import parse_report_header


def genbank_counterpart(assembly_report_path):
    """The GenBank (GCA) accession an assembly report names, or None."""
    accession = parse_report_header(assembly_report_path).get('GenBank assembly accession', '').split(' ')[0]
    return accession if accession.startswith('GCA_') else None


def download_accession(assembly, assembly_report_path=None):
    """The accession to download for an assembly of the database: itself for a GCA, the GenBank counterpart named in
    a GCF's report, or the GCF when its report names none."""
    if assembly.startswith('GCA_'):
        return assembly
    if not assembly.startswith('GCF_'):
        raise ValueError(f'{assembly} is not an assembly accession (GCA_ or GCF_)')
    return genbank_counterpart(assembly_report_path) or assembly


def fetch_assembly_report(assembly, species, genomes_dir):
    """Download the assembly report alone (if not there yet), in genome_downloader.py's layout:
    <genomes_dir>/<species, lower case with underscores>/<assembly>/<assembly>_assembly_report.txt."""
    ncbi_assembly = NCBIAssembly(assembly, species, genomes_dir, genbank_only=False)
    ncbi_assembly.download_assembly_report()
    return ncbi_assembly.assembly_report_path
