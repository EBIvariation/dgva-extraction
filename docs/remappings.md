# The remappings files

DGVa and NCBI remapped most studies from their submitted assembly to newer ones: 52 M placements of 169 studies,
mostly on GRCh37 and GRCh38. Those placements are not the submitter's data, so they are never in a submitted VCF
(plan decision D3). `dgva-extraction remappings` keeps them, labelled, in VCFs per study and target assembly,
archived with the study and never submitted.

```
dgva-extraction remappings --study nstd37 --reference-dir <dir with <assembly>/ FASTA and report> --output-dir <dir>
```

It writes, for each assembly holding remapped or `Remap failed` placements of the study:
- the remapped placements, in VCFs split and named as the submitted ones (`docs/vcf-representation.md`), with
  `.remapped` before the kind: `<study>_<assembly>.remapped.regions.vcf`, and
  `<study>_<assembly>[_<description>][.<sample>].remapped.calls.vcf` for the calls;
- `<study>_<assembly>.remapped.side_list.tsv`: the placements that aren't in the VCF, with their reason;
- `<study>_<assembly>.remapped.stats.tsv`: the writer's and reader's counts, as `extract` writes them;

and `<study>.remappings.tsv`, one row per assembly: its remapped, `Remap failed` and withdrawn placements, the RefSeq
copies, the records written, the side-list entries and the VCFs. The study's samples and experiment descriptions
are `extract`'s files (`<study>.samples.tsv`, `<study>.experiment_descriptions.tsv`): the remappings don't write them. It is the study's status record for the remappings.

## Which placements

A placement is remapped when its method starts with `Remapped` (the rule of plan step 1.4). A study with no remapped
placement gets an empty summary and no other file.

| Placements | Where they go |
|---|---|
| `Remapped`, `Remapped ad-hoc` | The regions VCF, or the calls VCF of their description and sample, of their assembly |
| `Remap failed` (no position) | The side list of their assembly: reason `remap_failed`, with the failure code and rank |
| A placement stored a second time under the RefSeq accession of an assembly that has a GenBank one (same assembly name, for example `GCF_000001405.28` and `GCA_000001405.17`, GRCh38.p2), identical in every value | Kept once, under the GenBank accession. The RefSeq copy goes on the side list of the RefSeq accession: reason `refseq_copy`, naming the GenBank placement. A RefSeq placement with no identical GenBank one is written under the RefSeq accession |
| Placements of withdrawn variants | In no file, as in the submitted VCFs; counted in `withdrawn_placements` |
| Placements the reader puts on the side list (no start, identical copies of one accession, second breakpoints merged into the first) | The side list, with the same reasons as the submitted VCFs (`docs/edge-cases.md`, section 3) |

**Every remapped placement is accounted for.** The placements the reader reads on an assembly, and the `Remap failed`
placements listed, must equal the database's counts for that assembly (`remapped_assemblies.sql`), or the study
fails. Each placement belongs to one assembly and is a region or a call, so it is in one VCF or one side list.

## The VCF

The records are read and written as in the submitted VCFs (`docs/vcf-representation.md`): the same reader, with
the remapped placement class, and the same writer. So a remapped variant has the same ID, type, INFO values and
annotations as its submitted record, at its remapped position. A variant remapped to several places on one assembly
(`NotBest` placements) is written as linked records (`EVENT`, `<accession>_2`...), as a submitted variant with several
placements is.

What tells the files apart from submitted VCFs:
- their names have `.remapped.` (`<study>_<assembly>.<sample>.remapped.calls.vcf`);
- their header has `##DGVa_placements=remapped` and `##DGVa_remapped_placements=Placements computed by DGVa or NCBI
  remapping from the submitted placements. Not submitted data: never submitted to EVA (decision D3)`, with
  `##DGVa_records=regions` or `calls` as in a submitted VCF;
- every record has `PLACEMENT_METHOD=Remapped`.

They can be written next to the submitted VCFs: `metadata` leaves out every file with `.remapped.` in its name, and
refuses a VCF whose header says `DGVa_placements=remapped`; `dgva-json` leaves their side lists out of
`placementsNotInVcf`.

The keys written only here (`etc/vcf_keys.yaml`):

| Key | Number | Type | Source |
|---|---|---|---|
| `REMAP_SCORE` | 1 | Float | `VARIANT_PLACEMENT_REMAP.REMAP_SCORE` |
| `REMAP_ALIGNMENT_PASS` | 1 | String | `VARIANT_PLACEMENT_ALIGN.ALIGNMENT`: `First Pass` or `Second Pass` of NCBI Remapper |
| `REMAPPED_TO_DIFFERENT_CHROMOSOME` | 0 | Flag | `VAR_PLAC_REMAP_DIFF_CHR` (always 1) |
| `REMAP_BEST_WITHIN_CLUSTER` | 0 | Flag | `VAR_PLAC_REMAP_BEST_CLUST` (always 1) |

`PLACEMENT_RANK` (`BestAvailable`, `NotBest`) is written as on submitted records. The placements per assembly and
the assembly unit follow from `EVENT` and from the contig, as for submitted placements.

The files are split as the submitted VCFs are, by the same code (`study_extraction.py`): regions apart from calls,
and the calls per experiment description and, when they have samples, per sample, with the sample's genotype and
copy number. So each remapped calls VCF matches a submitted one, the `##DGVa_calls_experiment_description`,
`##DGVa_experiment_description` and `##DGVa_sample` lines included. In one file, a call and its identical region (`Identical to variant call`), or the
calls of two samples at one position, would be duplicated records, which vcf_validator refuses for breakends
(`nstd106`, `nstd107`, `nstd133`). A call that can't be split by sample is refused, as in `extract`.

A record the writer refuses (a contig missing from the reference, say) fails the assembly: its VCFs aren't written,
the command exits with 1, and the statistics say why.

## References

`--reference-dir` holds `<assembly>/` with the uncompressed FASTA and the `*_assembly_report.txt` of each target
assembly, as for `metadata`. A remapped placement on a patch or alt contig (GRCh38.p2's `NW_` contigs) needs the
full assembly, patches included (`<accession>_genomic.fna`). Every missing reference is reported at once, before any
file is written. An assembly whose remapped placements are all RefSeq copies needs no reference.

## Queries

- `remapped_assemblies.sql`: the study's target assemblies and their counts;
- `remap_failed_placements.sql`: the `Remap failed` placements;
- `remapped_placement_details.sql`: every value of the placements of the two accessions of one assembly, to find the
  RefSeq copies (a few thousand placements at most);
- `study_records.sql`, `multi_placement_variants.sql` and `translocation_regions.sql`, with `placement_class` set to
  `remapped` (`submitted` for `extract`).
