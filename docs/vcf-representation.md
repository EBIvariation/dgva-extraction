# VCF representation of the DGVa data (sprint 3, ticket 10)

**Status: agreed with the developer (2026-11-19 and 2026-11-20), waiting for the review by a second developer.** The
writer implements these rules and they pass vcf-validator and eva-sub-cli validation. Point 6 (the SO terms in use)
was checked by the off-hours `dgva-extraction checks` run (2026-11-20) and closed on 2026-11-23. Changing a rule after the studies are submitted means
resubmitting them.

The keys themselves are in [`dgva_extraction/etc/vcf_keys.yaml`](../dgva_extraction/etc/vcf_keys.yaml), and the
symbolic allele for each variant type in [`dgva_extraction/etc/symbolic_alleles.yaml`](../dgva_extraction/etc/symbolic_alleles.yaml).
Those two files are the single source: the writer builds the header from them, checks every value against them, and
refuses any value they don't list. Each key has its `Number`, `Type`, `Description`, database source, whether VCF
4.4 reserves it, its status and the sprint whose reader fills it.

The representation is checked with vcf-validator 0.10.2 on VCFs written by the writer (`tests/test_vcf_writer.py`,
`tests/test_cli.py`), and passed **eva-sub-cli validation** on 2026-11-20 (see "eva-sub-cli validation" below).

## eva-sub-cli validation (ticket 10, step 4; 2026-11-20)

eva-sub-cli 0.7.2.dev4 (local clone at `2cd9731`), run natively (Nextflow, vcf-validator, vcf-assembly-checker,
biovalidator), on a test submission written by dgva-extraction's writer on GRCh37 chromosomes 21 and 22:
- a regions VCF with no samples (`AF=.`): `<DEL>` with `SVCLAIM` and confidence intervals, `<DUP:TANDEM>`, `<CNV>`,
  `<INV>`, `<INS:ME>`, the alleles the file defines (`<COMPLEX_CHROMOSOMAL_REARRANGEMENT>`, `<SEQUENCE_ALTERATION>`,
  `<LOSS_OF_HETEROZYGOSITY>`, `<TRA>`), alternative locations linked by `EVENT` with `PLACEMENT_RANK`, a `<TRA>` pair
  linked by `EVENT`, region-to-region `PARENT_REGION_ACCESSION`;
- a sampleset pseudo-sample calls VCF (`GT` 0/1, 1/1, 1/.): `<DEL>`, `<DUP>`, a sequence-resolved insertion, a
  breakend pair with `MATEID`, single breakends with `EVENTTYPE=COMPLEX` and its `##EVENTTYPE` line,
  `VALIDATION_RESULT=V1:Pass,V2:Fail`.

Result: **SUCCESS**. vcf-validator (inside eva-sub-cli): no error in either file; assembly check: 13/13 and 7/7 REF
alleles match; evidence types detected as designed (`allele_frequency` for the regions, `genotype` for the calls);
sample names concordant; FASTA sequences INSDC, compatible with `GCA_000001405.1`.

The first run failed on the **metadata** only, which says what the sprint 4 metadata must do:
- **Every analysis needs at least one sample**, even with `allele_frequency` evidence and no sample column ("No
  sample found for the analysis"). The regions analysis, and the calls analysis of a study with no samples or
  samplesets, must list samples without `sampleInVCF`: the study's samples or pseudo-samples. A study with no sample
  at all needs a study-level pseudo-sample in the metadata (open).
- **A pseudo-sample's `bioSampleObject` needs the ERC000011 fields** `collection date` and `geographic location
  (country and/or sea)`; the missing-value term `not provided` is accepted.
- The Data Access & Sharing statement must be acknowledged (`statements`), as for any submission.
- `fileSize` given in the metadata JSON came out empty after eva-sub-cli's formatting step and failed the schema
  ("must be number"); leaving out `fileSize` and `md5` lets eva-sub-cli compute them. A tool quirk to report. The
  cause, found in ticket 19, is the symlinked VCFs (section "Metadata JSON").

**Every key of the table** (second run, the same day): the test submission was extended with made-up values for the
sprint 4 keys (`CN` in INFO and FORMAT, `RUC`/`RUS` on a `<CNV:TR>`, `HGVS`, `CYTOBAND`, `MUTATION_ORDER`,
`PLACEMENT_ALT_STATUS`, `SUBMITTED_VARIANT_TYPE`, `SUBMITTED_SEQUENCE`, `SUBMITTER_VARIANT_ID`, `DESCRIPTION` with
percent-encoded characters, `PHENOTYPE`, `EXTERNAL_LINKS`, `CLNSIG`, `AC`/`AN`, `SOMATIC`, `PLACEMENT_METHOD`, `GT`
`1` and `GT:CN`). Result: **SUCCESS**, with the same metadata: no VCF error, 15/15 and 9/9 REF alleles match,
evidence types as designed.

Not covered: `experimentType` (a fixed list: the DGVa method types need a mapping) and `platform` (one string per
analysis), which are metadata (sprint 4, ticket 14).

## Keys

Names decided on 2026-11-20 (point 5 below): a VCF 4.4 reserved key first, then a key EVA already writes, then a new
long, descriptive name; no key for a value encoded elsewhere. `etc/vcf_keys.yaml` has every key with its source.

| Key | Field | Number | Type | Reserved (4.4) | Source | Sprint |
|---|---|---|---|---|---|---|
| `END` | INFO | 1 | Integer | yes | stop (or outer/inner stop); `POS` for insertions | 3 |
| `SVLEN` | INFO | A | Integer | yes | stop − start + 1; for insertions, the submitted length (`insertion_length`) where there is one, else `.`; `.` for the alleles the file defines | 3 and 4 |
| `IMPRECISE` | INFO | 0 | Flag | yes | any CI bound not 0 | 3 |
| `CIPOS`, `CIEND` | INFO | 2 | Integer | yes | `CIPOS*`/`CIEND*`, else `CI_START`/`CI_STOP`, else inner/outer | 3 |
| `SVCLAIM` | INFO | A | String | yes | `D` by default, which copy number gain/loss also imply (point 2 below) | 3 |
| `VC` | INFO | 1 | String | no; EVA release key | SO accession of the type, as in the EVA release (`VC=SO:0000159`) | 3 |
| `SUBMITTED_VARIANT_TYPE` | INFO | 1 | String | no | submitter type, where it differs beyond case and separators | 4 |
| `PARENT_REGION_ACCESSION` | INFO | . | String | no | `LINKED_VARIANT`: call → region and region → region | 3 |
| `REGION_ASSERTION_METHOD` | INFO | 1 | String | no | region assertion method; also in the metadata when the same for the whole study | 3 |
| `PLACEMENT_METHOD` | INFO | 1 | String | no | placement method, when not `Submitted genomic`; the study default in the metadata | 3 |
| `EVENT` | INFO | A | String | yes | the accession, on every record of a variant written as several records (point 4) | 3 |
| `EVENTTYPE` | INFO | A | String | yes | `TRA`, or `COMPLEX` (declared in a `##EVENTTYPE` line) (point 4) | 3 |
| `MATEID` | INFO | A | String | yes | the other breakend of a translocation given as two placements (point 4) | 3 |
| `PLACEMENT_RANK` | INFO | 1 | String | no | `VAR_PLAC_PLACEMENT_RANK`; on variants written as several records from sprint 3 | 3 and 4 |
| `CN` | INFO | A | Float | yes | copy number (incl. the `estd214`/`estd219` load tables) | 4 |
| `AF` | INFO | A | Float | yes | allele frequency (incl. the `estd219` load table); `.` on every line of a VCF with no samples | 3 |
| `RUC`, `RUS` | INFO | A, . | Float, String | yes | repeat counts and motifs (`nstd128`) | 4 |
| `REFERENCE_REPEAT_COUNT` | INFO | 1 | Float | no | the region's reference repeat count, left out of its ALT alleles (`nstd128`) | 4 |
| `HGVS`, `CYTOBAND` | INFO | ., 1 | String | no | `VARIANT_PLACEMENT_HGVS`, `VARIANT_PLACEMENT_CYTOBAND` | 4 |
| `MUTATION_ORDER` | INFO | . | Integer | no | `VAR_PLAC_MUTATION_ORDER` (369 rows), `LINKED_VARIANT_MUTATION_ORDER`, and `LINKED_VAR_BREAKPOINT_ORDER` where it carries information (`nstd133`, `estd236`) | 4 |
| `PLACEMENT_ALT_STATUS` | INFO | 1 | String | no | `VARIANT_PLACEMENT_ALT_STATUS` (`nstd19` only); not a repeat of the rank (point 5) | 4 |
| `EXPERIMENT_DESCRIPTION` | INFO | . | String | no | the call's experiment description ID (`D1`, `G1`...), on every call: survives a merge of VCFs (ticket 28). One value as written; `.` lets merged records join their IDs | 5 |
| `VALIDATION_RESULT` | INFO | . | String | no | `<experiment description ID>:<result>` (`Pass`, `Fail`, `Inconclusive`), one per validation; replaces the reserved `VALIDATED` (point 5) | 4 |
| `SUBMITTED_SEQUENCE` | INFO | 1 | String | no | a sequence that is not an allele (gap row 89) | 4 |
| `SUBMITTER_VARIANT_ID`, `DESCRIPTION` | INFO | 1 | String | no | `VARIANT_STUDY.SUBMITTER_VARIANT_ID`, `VARIANT_DESCRIPTION` (calls and regions) | 4 (ticket 20) |
| `CLNSIG` | INFO | . | String | no | `VARIANT_CALL_CLIN_SIGNIF`, ClinVar style (`Likely_pathogenic`); the ClinVar/dbVar name, kept so that tools recognise it | 4 (ticket 20) |
| `VARIANT_ORIGIN` | INFO | 1 | String | no | `VARIANT_CALL_ORIGIN` as submitted (`Germline`, `de novo`, `Tested - inconclusive`…) | 4 (ticket 20) |
| `SOMATIC` | INFO | 0 | Flag | yes | origin `Somatic`, as well as `VARIANT_ORIGIN=Somatic` | 4 (ticket 20) |
| `PHENOTYPE`, `PHENOTYPE_DESCRIPTION` | INFO | ., 1 | String | no | `VARIANT_CALL_PHENOTYPE` → `PHENOTYPE_CV` as `<database>:<ID>` (`HP:0001250`, `MeSH:D002524`, `OMIM:106210`); `VARIANT_CALL_PHENO_DESCRIPTION` | 4 (ticket 20) |
| `EXTERNAL_LINKS` | INFO | . | String | no | `VARIANT_CALL_EXT_LINK` → `EXTERNAL_LINK` as `<database>:<ID>` (`ClinVar:SCV000584789`) | 4 (ticket 20) |
| `EVIDENCE_SEQUENCE_LINKS`, `SUPPORTING_SEQUENCE_LINKS`, `VARIANT_SEQUENCE_LINKS`, `INNER_FLANK_5_PRIME_LINKS`, `INNER_FLANK_3_PRIME_LINKS` | INFO | . | String | no | `VAR_CALL_SUPPORT_EXT_LINK`, one key per sequence type (`evidence_seq`, `support_seq`, `variant_seq`, `5_inner_flank`, `3_inner_flank`) | 4 (ticket 20) |
| `SUBMITTED_VARIANT_LENGTH` | INFO | 1 | Integer | no | `VARIANT_ATTRIBUTE` `insertion_length`: the submitted length of calls of every type, sign kept | 4 (ticket 20) |
| `LOG2_RATIO`, `SUPPORT_COUNT`, `LOW_QUALITY` | INFO | 1, 1, 0 | Float, Integer, Flag | no | `VARIANT_ATTRIBUTE` `log2_value`, `support_count`, `is_low_quality` | 4 (ticket 20) |
| `AC`, `AN` | INFO | A, 1 | Integer | yes | `ALLELE_COUNT`, `ALLELE_NUMBER` (duplicate rows removed) | 4 (ticket 20) |
| `REMAP_SCORE`, `REMAP_ALIGNMENT_PASS`, `REMAPPED_TO_DIFFERENT_CHROMOSOME`, `REMAP_BEST_WITHIN_CLUSTER` | INFO | 1, 1, 0, 0 | Float, String, Flag, Flag | no | remapped placements only: written in the remappings files, never in a submitted VCF (`docs/remappings.md`) | 5 (ticket 22) |
| `GT` | FORMAT | 1 | String | yes | zygosity of the call's sample and the species' ploidy (rule 4) | 4 |
| `CN` | FORMAT | 1 | Float | yes | copy number of the call's sample | 4 |

Dropped: `PLACEMENTS` (encoded by `EVENT` and the record IDs), `SAMPLESET` (encoded by the sample column and the
metadata), the validation experiment (metadata). Old names: `TYPESOID` → `VC`, `ASSERTM` → `REGION_ASSERTION_METHOD`,
`PLACEMETHOD` → `PLACEMENT_METHOD`, `PARENT` → `PARENT_REGION_ACCESSION`, `PLACRANK` → `PLACEMENT_RANK`, `ALTSTATUS` →
`PLACEMENT_ALT_STATUS`, `MUTORDER` → `MUTATION_ORDER`, `SVSEQ` → `SUBMITTED_SEQUENCE`, `SUBMITTED_TYPE` →
`SUBMITTED_VARIANT_TYPE`, `VALIDMETH`/`VALIDRES` → `VALIDATION_RESULT` (the reserved `VALIDATED` flag is not used).

Header lines and INFO keys are written in the order of `vcf_keys.yaml`, and only the keys that a VCF uses are in its
header.

### Variant annotations (sprint 4, ticket 20; decided 2026-12-04)

- **Links flagged `INVALID`** in `EXTERNAL_LINK` are written like the others. They are submitted data, and the flag's
  meaning is undocumented (probably a curator's mark that the link didn't resolve).
  `checks --step annotations` counts them for the DGVa JSON (ticket 21).
- **Supporting sequence links** get one key per sequence type, because the type says what the link proves. They
  should later inform `SVCLAIM`: evidence that spans a junction (traces, clones) points to `J` (`edge-cases.md`,
  section 1b).
- **`insertion_length`** is, in practice, the submitted length of calls of every type: 59% of a 0.1% sample are on
  deletions. Some deletions give it as negative (VCF 4.2 `SVLEN` style). It is written as `SUBMITTED_VARIANT_LENGTH`
  everywhere, sign kept. On insertions, whose length the coordinates can't give, it also fills `SVLEN` with its
  absolute value, as dbVar does.
- **`support_count`** is not `DP`: 16 of its 18 studies are array studies (probes or markers). Only `nstd31` and
  `nstd39` call from read depth, and even there the unit isn't given.
- **`is_low_quality`** is an INFO flag, not a `FILTER`: tools keep the records by default.
- **Origin:** `VARIANT_ORIGIN` always, and the reserved `SOMATIC` flag as well on somatic calls, for tools that read
  it.
- **Clinical significance** is written ClinVar style, spaces as underscores (`Likely pathogenic` →
  `Likely_pathogenic`), so that tools that parse ClinVar's `CLNSIG` read it.
- **Phenotypes:** `<database>:<ID>` in the database's own name (`HP`, `MeSH`, `OMIM`, `MedGen`, `Orphanet`, `MONDO`,
  `DO`); an ID that already carries its prefix is not prefixed again. Terms flagged `INVALID` in `PHENOTYPE_CV` are
  kept.
- **Several values that disagree** fail the study: descriptions, attributes, and `AC`/`AN` beyond their known duplicate
  rows. Clinical significance, origin and phenotype description have one row per call (whole tables, 2026-12-04).
- **No data, so nothing written:** `VARIANT_EVENT` (event ID), `VARIANT_CALL_MODE_OF_INHERIT` and `VARIANT_MATE` are
  empty (exact counts, 2026-12-04); no load ever inserted into them. Translocations given with one placement therefore
  stay `<TRA>`: no mate can be found in the database. The only mates ever submitted are in a 2015 `estd192` file that
  the 2018 reload replaced.
- **Already read:** the strand and the `From`/`To` breakpoint order of placements, which give the breakend pairs
  (point 4). Strand needs no key elsewhere.

## Record rules

1. **One VCF record per DGVa accession and placement**, with the accession (`esv`/`nsv`/`essv`/`nssv`) in the ID
   column. Records at the same position are never merged. A variant with several distinct submitted placements on the
   assembly is the exception (point 4 below): its best placement keeps the accession as ID, the others get
   `<accession>_2`, `_3`..., and all carry `EVENT=<accession>`.
2. **Regions and calls are both written, in separate VCFs for separate EVA analyses** (agreed 2026-11-19). The regions
   are DGVa's calls made on top of the submitted calls, not the raw submitted data, so they get their own analysis.
   A call points at its region(s) with `PARENT_REGION_ACCESSION`, and so does a region nested in another region (`estd1`, `estd20`,
   `estd59`). A call with no region (W1: `estd236`, `estd237`) has no `PARENT`. A withdrawn parent is left out of
   `PARENT`. See "File layout" below.
3. **A value with no target fails the study.** The writer refuses a record whose type isn't in the allele table, or that
   carries a value with no key in the table, or a value that doesn't match its key's `Number` and `Type`. A study with
   a refused record produces no VCF; its statistics list every refusal with its reason.
4. **Genotypes come from the zygosity and the species' ploidy** (agreed 2026-11-19; `dgva_extraction/genotype.py`,
   ploidy map in `dgva_extraction/etc/ploidy.yaml`, keyed by taxonomy ID). DGVa has no genotype table: a call belongs
   to one sample, and `VARIANT_CALL_ZYGOSITY` may give `Heterozygous`, `Homozygous` or `Hemizygous`.

   | Zygosity | Diploid | Haploid sequence (mitochondrion, chloroplast) |
   |---|---|---|
   | `Heterozygous` | `0/1` | refused |
   | `Homozygous` | `1/1` | `1` |
   | `Hemizygous` | `1` | `1` |
   | none recorded | `1/.`: the sample carries the call on one copy, and the other is unknown | `1` |

   A species missing from the ploidy map fails the study when a genotype has to be written. Sex chromosomes aren't in
   the map: their ploidy depends on the sample's sex, which `Hemizygous` gives when the submitter recorded it.
   Sprint 3's files have no sample columns; reading the samples and zygosities is sprint 4.
5. **Placement method.** `PLACEMENT_METHOD` is written on each record whose method is not `Submitted genomic`
   (`Submitted cytogenetic`, `Submitted artifact`). For the 57 studies with no method at all, the header has
   `##DGVa_placement_method=unknown`.
6. **Coordinates.**
   - Start is the first affected base, from start, else outer start, else inner start; end likewise from stop, outer
     stop, inner stop.
   - A symbolic allele is padded with the preceding base: `POS` = start − 1, and `REF` is that base. At start 1, `POS`
     stays 1 and `REF` is the base at 1.
   - An insertion is placed before `start`: `POS` = start − 1, `END` = `POS`, and `SVLEN` = `.` unless the sequence is
     known.
   - A sequence-resolved allele (sprint 4) is padded with the preceding base, or with the following base at position 1.
7. **Confidence intervals.**
   - The sources, in order: `CIPOS*`/`CIEND*` (unsigned distances); then `CI_START`/`CI_STOP` (signed in `estd219`,
     unsigned elsewhere; a value with the wrong sign fails the study); then the inner and outer coordinates.
   - A missing bound is written `.`: a placement with only inner coordinates gets `CIPOS=.,0;CIEND=0,.`, one with
     only outer coordinates `CIPOS=0,.;CIEND=.,0`, both `IMPRECISE` (reviewed 2026-12-18, ticket 29: as dbVar, see
     "Confidence intervals compared with dbVar" below).
   - `IMPRECISE` is set when any bound is not 0.
   - **A `0,0` interval is left out** (decided 2026-12-18, ticket 29). It comes from inner = outer = the position,
     an exact breakpoint, and says nothing the position doesn't. A record whose intervals are all `0,0` is precise.
     One `0,0` beside a real interval is left out alone (`estd1`: `CIPOS=0,0;CIEND=-33175,0` becomes
     `CIEND=-33175,0`). dbVar writes these `CIPOS=0,0;CIEND=0,0;IMPRECISE`.
   - **An outer end one base past the contig (decided 2026-12-11, ticket 23):** when the end is given only as an outer
     bound, exactly one base past the contig, with no inner end past it, `END` is the contig's last base and the
     outer bound stays in `CIEND`: `CIEND=.,1`, `IMPRECISE`, `SVLEN` from the moved `END`. These are breakpoints in the
     gap after an unlocalized scaffold (`nstd2` on NCBI35, whose submitted breakpoint is past the scaffold's end).
     They are counted in the statistics (`adjusted`, `outer_end_past_contig`). Any other position past the contig is
     refused (`outside_contig`).
8. **Reference bases.** `REF` is upper case. An IUPAC code is replaced by the first base it stands for, in alphabetical
   order (as convertGVFtoVCF does).
9. **CHROM (agreed 2026-12-08, ticket 23).** `CHROM` is the submitted name, as convertGVFtoVCF does. The assembly FASTA
   is then renamed to the VCFs' names by eva-submission's `rename_contigs_from_insdc_in_assembly`.
   - A database name is matched to a FASTA sequence as it is, then through the assembly report (sequence name, GenBank
     and RefSeq accessions, UCSC name, assigned molecule, `chr` prefix). `REF` comes from that sequence.
   - `CHROM` is the database name when it is the sequence name, a GenBank or RefSeq accession or the UCSC name on the
     sequence's report row: the names the renaming step can map. A name matched only through the assigned molecule or
     the `chr` prefix gets the row's sequence name. A sequence the report doesn't list keeps its FASTA name.
   - A sequence has one `CHROM` per study-assembly: a second database name for it (`1` and `chr1`) takes the first one's.
     Records come sorted by chromosome name, so the first is the lowest name.
   - Contigs are written in assembly-report order, and only the ones used are in the header.
10. **Determinism.** Lines are sorted by contig in assembly-report order, then position, accession and line text.
   Running the writer twice on the same records gives byte-identical files.

### Confidence intervals compared with dbVar (ticket 29, 2026-12-18)

Our VCFs from the sample-studies run (ticket 23), compared record by record with dbVar's VCFs of the same study and
assembly (`pub/dbVar/data/Homo_sapiens/by_study/vcf/`), calls and regions: `CIPOS`, `CIEND` and `IMPRECISE`.

| Study (assembly) | Pattern | Records compared | Identical |
|---|---|---|---|
| `estd212` (GRCh37) | inner only: `CIPOS=.,0;CIEND=0,.;IMPRECISE` | 87,753 | all |
| `nstd21` (NCBI35) | inner only | 68,028 | all |
| `estd1` (NCBI35) | inner only, explicit intervals, `0,0` | 28,533 | all but the 743 `0,0`/`0,0` |
| `estd3` (NCBI36) | outer only: `CIPOS=0,.;CIEND=.,0;IMPRECISE` | 5,115 | all |
| `nstd106` (GRCh37) | outer only, and precise records | 81,004 | all |
| `nstd84` (GRCh37) | outer only, `0,0` | 21,440 | all but the 10,376 `0,0`/`0,0` |

- dbVar's GVFs, and DGVa's own GVFs on the EBI FTP, say the same: inner only is
  `Start_range=.,<start>;End_range=<end>,.`, the outer side unknown. `0,0` is `Start_range=<start>,<start>`.
- The only difference: dbVar sets `IMPRECISE` on every record with an interval, `0,0` included. Those intervals are
  now left out (point 7).
- DGVa's own VCF export (`dgva-pipeline`, `get_vcf_from_archive.pl`, 2016) wrote a missing coordinate as `0`, so an
  inner-only call read `CIPOS=0,0;CIEND=0,0`, and it never wrote `IMPRECISE` on records. Those VCFs are no longer
  published.
- `nstd37` isn't in dbVar's per-study files.
- Not checked: dbVar's own definition of inner and outer coordinates. Its help pages refuse automated reading.
- The remapped placements (`docs/remappings.md`) go through the same writer and follow the same rule.

## File layout and evidence type (agreed 2026-11-19)

eva-sub-cli (`add-sequence-collections`) needs one evidence type per analysis (`evidence_type_checker.py:30-40`):
- `genotype`: sample columns, with `GT` on every sample of every line;
- `allele_frequency`: no samples, with `AF` (or `AC` and `AN`) on every line.

Only the key's presence is checked (`file_utils.py:91-105`). Its own detection, run on test VCFs, classes a file with
`AF=.` on every line as `allele_frequency`, and files with `GT=.` or `GT=1/.` as `genotype`. vcf-validator 0.10.2
accepts all three.

Per study and submitted assembly. The calls are further split by discovery description (point 5 of the decisions:
one calls analysis per merged experiment description, 2026-11-20); the files below are per calls analysis, with the
description ID in their name (for example `<study>_<assembly>_<description>.calls.vcf`) when the study has several. Each
call carries its description ID, and each calls VCF describes it ("Experiment descriptions in the calls VCF").

| VCF | Records | Evidence type | EVA analysis |
|---|---|---|---|
| `<study>_<assembly>.regions.vcf` | the regions | `allele_frequency` (`AF=.`) | its own analysis |
| `<study>_<assembly>.calls.vcf` | the calls, when the study has neither samples nor samplesets on its calls | `allele_frequency` (`AF`, or `.`) | the calls analysis |
| one VCF per sample (sprint 4) | the calls of that sample, when the study has samples; a call with several samples is in each of their files | `genotype` | the calls analysis |
| one VCF per sampleset pseudo-sample (sprint 4) | the calls linked only to that sampleset, whether or not the study also has individual samples | `genotype` | the calls analysis |
| `<study>_unspecified_samples` pseudo-sample VCF (sprint 4) | the calls with neither a sample nor a sampleset, in a study whose other calls have one | `genotype` | the calls analysis |

- **`AF` is never invented.** A VCF with no sample columns gets `AF=.` on every line where DGVa has no frequency
  (the writer adds it). A mock `AF=1` was rejected: it would state that every copy carries the variant.
- **One VCF per sample** avoids millions of empty sample cells (`estd214`: about 6.9 M calls × 2,500 samples), since
  each call belongs to one sample. `extract` writes the regions and calls files today; the split by sample comes with
  the sample reader (sprint 4).
- A study with no region writes no regions file, and a refused record in either file fails the whole study: neither
  file is written.

Calls with no individual sample, and calls with several samples (agreed 2026-11-19):
- **A call linked only to a sampleset gets a pseudo-sample named after the sampleset.** These are the 7.5 M calls in
  `VARIANT_CALL_SAMPLESET` with no `VARIANT_CALL_SAMPLE` row. The pseudo-sample stands for the sampleset (a pool), so
  its calls go in one per-sample VCF in the calls analysis, with `genotype` evidence. This applies to studies that
  also have individual samples and to sampleset-only studies alike. Only a study whose calls have neither samples nor
  samplesets gets a single calls VCF with `AF`.
  - **Name:** the sampleset's submitter ID (`DGVA_SAMPLESET.SUBMITTER_SAMPLESET_ID`), as `sampleInVCF` and the VCF
    column name. A pseudo-sample name equal to a real sample name in the same study fails the study, rather than
    being renamed silently.
  - **`GT`:** no zygosity is recorded for a pool, so rule 4 gives `1/.` (diploid): at least one copy in the pool
    carries the call.
  - **Only calls with no individual sample** are written for a pseudo-sample. A call linked to samples and to a
    sampleset is written in its samples' files only, and the metadata keeps the link to the sampleset (no INFO key:
    point 5).
  - **The sample metadata must say what it is.** In the eva-sub-cli JSON, each pseudo-sample is a `bioSampleObject`
    (there is no BioSample accession for a sampleset). Its characteristics must say that it is not an individual:
    - a `description` of the form "DGVa sampleset <submitter ID> of study <study>: a pool of <SAMPLESET_SIZE>
      samples, not an individual. Its calls were submitted for the sampleset without an individual sample.";
    - the sampleset's name, size, population, sex and phenotypes, from `DGVA_SAMPLESET` (gap rows 15–21, 57–59).

    The DGVa JSON lists the same pseudo-samples, with their sampleset ID, so that the VCF columns can be traced
    back. This is part of the metadata work in sprint 4 (plan step 4.1).
- **A call with neither a sample nor a sampleset, in a study whose other calls have one, gets a study-level
  pseudo-sample** (agreed 2026-11-19). DGVa's rule that a call has one or the other is not enforced. These calls go in
  the same calls analysis, in one more per-sample VCF with `genotype` evidence, and `GT` follows rule 4 (`1/.` when
  diploid).
  - **Name:** `<study>_unspecified_samples` (for example `estd1_unspecified_samples`). A real sample or sampleset with
    that name fails the study.
  - **Sample metadata:** its `description` says "DGVa study <study>: calls submitted without a sample or a sampleset.
    The samples they come from are not recorded." The DGVa JSON lists it too.
  - A study where no call has a sample or a sampleset keeps the single calls VCF with `AF=.`.
- **A call linked to several samples is written in each sample's VCF**, under the same accession. It can be merged
  later if needed. The writer's one-record-per-accession rule applies within a file.

Implemented in sprint 4, ticket 17 (2026-12-03, `dgva_extraction/samples.py`):
- **File names:** `<study>_<assembly>[_<description>].<sample>.calls.vcf`. The description part is there when the
  study has several calls analyses (ticket 16). In the sample part, characters other than letters, digits, `.`, `-`
  and `_` become `_`. Two samples whose names, or file names, are the same fail the study. Some studies use bare
  numbers as sample IDs (`nstd83`: `1` to `10`), which are valid VCF sample names.
- **Header line (decided 2026-12-18, ticket 33):** one VCF 4.4 `##SAMPLE` line describes the file's sample column. It
  replaced `##DGVa_sample` and `##DGVa_sample_type`.

  ```
  ##SAMPLE=<ID=NA06985,Type=Sample,Description="DGVa sample NA06985 of study estd1">
  ##SAMPLE=<ID=1,Type=Pool,SamplesetName="...",SamplesetSize=52,Population="...",Sex="...",Description="DGVa sampleset 1 of study nstd101: a pool of 52 samples, not an individual. Its calls were submitted for the sampleset without an individual sample.">
  ##SAMPLE=<ID=estd1_unspecified_samples,Type=Placeholder,Description="DGVa study estd1: calls submitted without a sample or a sampleset. The samples they come from are not recorded.">
  ```

  - `Type` says what the column stands for: `Sample` (a DGVa sample; not `Individual`, since a DGVa sample can be a
    cell line or a tissue), `Pool` (a sampleset pseudo-sample) or `Placeholder` (`<study>_unspecified_samples`).
  - A `Pool` line carries the sampleset's name, size, population and sex (`metadata_samplesets.sql`, read only for a
    study with a sampleset column). A field DGVa has no value for is left out; free text is quoted.
  - The descriptions are worded as in the eva-sub-cli metadata JSON, from one place (`sample_routing.py`). A pool
    with no size is "a pool of samples".
  - **The ID:** vcf_validator allows only letters, digits, `.`, `_`, `-` and `+` in an ID, even quoted ("Metadata ID
    contains a character different from alphanumeric, dot, underscore, dash and plus"). A sample column may hold
    other characters (`POOL A` is valid there). So such a name gets its file-name form as `ID` (`POOL_A`), already
    unique within the study, and keeps its exact form in `SampleName="POOL A"`. None in the sample studies.
  - `metadata` takes the sample's name from the `#CHROM` column and its type from `Type`.
  - Tried on per-sample files of the sample studies (2026-12-18): valid for vcf_validator 0.10.2 and read by pysam,
    with `genotype` evidence. A header merge keeps the `##SAMPLE` lines of every sample (by ID), where it kept only
    the first file's plain `##DGVa_sample` line.
- **`<study>.samples.tsv`** lists each VCF sample with its type, DGVa ID, BioSample accession and number of calls
  (over all assemblies). It is input for the metadata (ticket 19).
- **Ploidy:** the assembly's taxonomy ID comes from `GENOME_ASSEMBLY`. Organelle sequences are recognised from the
  assembly report (`Assigned-Molecule-Location/Type` `Mitochondrion`, `Chloroplast`…), not by name, because the VCF
  names contigs by accession.
- **`CN` (VCF 4.4 section 5.6, agreed 2026-12-03):** FORMAT `CN` is the sample's total copy number. INFO `CN` holds
  allele-specific copy numbers only:
  - `VARIANT_CALL_COPY_NUMBER.COPY_NUMBER` is text, and a value of two numbers (`nstd37`: 89 calls, `2,3`, `1,2`…)
    is one copy number per copy. It is written as one `<CNV>` ALT allele per distinct value, with `SVLEN`, `AF`,
    `CIPOS` and `CIEND` repeated per allele, INFO `CN` the values, `GT` from the alleles (`1/2`, or `1/1` for `2,2`)
    and FORMAT `CN` their sum: `<CNV>,<CNV> … CN=1,5 GT:CN 1/2:6`. The exact type stays in `VC`. The number of values
    must match the ploidy;
  - a total copy number in a VCF with no sample column has nowhere to go (INFO `CN` would misstate it), so the
    record is refused (`invalid_copy_number`). None in the sample studies.
- **`CIPOS`, `CIEND`:** `Number=.`, one pair per ALT allele (VCF 4.4), changed from `Number=2` with the `<CNV>,<CNV>`
  records. vcf-validator 0.10.2 enforces the count.
- **vcf-validator 0.10.2 warns** that the two `<CNV>` alleles of one record are a duplicated variant. It is a warning
  only, and the form is the one section 5.6 gives.
- **Open files:** every writer shares one pool of open files, sized from the system's limit (at most 4,096). When
  the limit is reached, parts are closed and reopened in append mode, and the statistics record how many times
  (`files_reopened`).

Still open with this layout:
- **Number of files:** about 2,500 per assembly for `estd214` and 2,750 for `nstd37`. eva-sub-cli validates each file,
  and eva-submission brokers each to ENA. Count the samples per study, and check with the core team (ticket 14).
- **eva-sub-cli's manual fallback parser** (`file_utils.py:128`, used only when pysam fails) tests `find('AF=')` as
  a boolean: true when `AF=` is missing, false when `AF` is the first INFO key. Report it to the eva-sub-cli
  maintainers.

## Metadata JSON (sprint 4, ticket 19; decided 2026-12-04)

`dgva-extraction metadata --study <study> --extraction-dir <extract output> --reference-dir <dir> --output-dir
<submission dir>` writes one eva-sub-cli submission directory per study, all its assemblies together:
- `submission_metadata.json`;
- the study's VCFs, hard-linked;
- each assembly report, symlinked;
- one FASTA per assembly cut down to the sequences the VCFs use (`<study>_<assembly>.reference.fna`);
- `vcf_mapping_file.csv`;
- `<study>.metadata_losses.tsv`: what eva-sub-cli can't hold, input for the DGVa JSON (ticket 21).

It reads the VCFs' `##DGVa_*` header lines and `<study>.samples.tsv` from `extract`, and the database with one query
per table group (`sql/metadata_*.sql`, each under 0.2 s on `estd214`).

**Project:** a new EVA project for every study.
- `title`: `<display name> (DGVa study <study>)`, which keeps the 168 display names shorter than 20 characters
  (`GoNL`) above the schema's minimum.
- `description`: the study description, then "Migrated from DGVa study <study>, study type <type> (<type
  description>)."
- `centre`: the first contact's affiliation.
- `publications`: `PubMed:<id>`.
- `links`: `DGVA:<study>`, the study URL (`<url>|DGVa study URL`), and the dbGaP and EGA IDs.
- The 4 studies with a BioProject (3 `PRJNA`, `PRJEB5829`) keep it as a peer project, not as `projectAccession`:
  ENA only lets a project's owner add analyses to it.
- `taxId`: the study's organism. For the 6 studies with several, it is the taxonomy of their assemblies when they
  share one (`estd118`, `nstd19` → 10090; `nstd8` → 9606). Otherwise it is the taxonomy with the most VCF files
  (`nstd82` → 9606), and the losses file records it.
- No hold date: every DGVa hold date is past.

**submitterDetails: the study's DGVa contacts**, the submitter first, then the first, senior and other authors, each
contact once.
- `laboratory` and `centre` are the affiliation, since DGVa has no laboratory.
- Missing values stay empty ("partial contacts", decided 2026-12-04). This affects 15 studies: in 11, contacts lack
  only the affiliation; `nstd37`, `nstd75` and `nstd102` have no contact with both a last name and an email.
- The schema requires an address in `email`, so a contact with no email, or with one that isn't an address (3:
  `GLESSNER.chop.edu`), gets the placeholder `noreply@example.com` (decided 2026-12-04, after `nstd37` failed on
  empty emails).
- The losses file lists each gap. `estd235` has no contact at all and fails.

**Analyses:** for each submitted assembly, one regions analysis, plus one calls analysis per calling experiment
description (ticket 16).
- Aliases: `<study>_<assembly>_regions` and `<study>_<assembly>_<description>_calls`.
- `referenceGenome`: the assembly report's GenBank accession (`GCA_000001405.1` for `GCF_000001405.13`).
- `evidenceType`: `genotype` when the analysis's VCFs have sample columns, otherwise `allele_frequency`.
- `platform`: the description's platforms, without `Not reported`. `software`: its detection methods.
- `links`: the experiments' external IDs (`GEO:GSE16896`, `SRA:SRP044331`, `ENA:ERP000687`, `AE:E-MTAB-40`,
  `dbGaP:…`) and URLs. None is a run accession, so `runAccessions` stays empty.
- `description`: the DGVa experiment type, description ID, submitter experiment IDs, method, analysis, detection and
  platform, so nothing of the experiment is lost. Several values are joined with ` | ` (ticket 28).
- **`experimentType`**, from eva-sub-cli's fixed list:

  | DGVa method type (calling descriptions) | `experimentType` | Loses |
  |---|---|---|
  | `Sequencing`, analysis `Genotyping` | Genotyping by sequencing | — |
  | `Sequencing`, any other analysis (read depth, paired-end, split read, assembly, alignment) | Whole genome sequencing | whether it was exome or targeted (DGVa doesn't say) |
  | `Oligo aCGH`, `SNP array`, `BAC aCGH`, `ROMA` | Genotyping by array | the array type |
  | `Merging`, `Curated`, `Multiple`, `Not provided` | Curation | — |
  | `qPCR`, `PCR`, `MLPA`, `FISH`, `Microsatellite genotyping`, `Optical mapping` (no fitting term) | Curation | the method (listed in the losses file) |
  | several methods that map to different terms | Curation | listed in the losses file |
  | the regions analysis | Curation | regions aggregate the calls; their experiments are in the calls analyses |

**Samples:** every VCF sample, with `sampleInVCF`. Each is listed in its calls analyses and in every analysis whose
VCFs have no sample column: the regions, and a study's single calls VCF. eva-sub-cli skips the name check for
`allele_frequency` analyses but needs at least one sample in each (2026-11-20).
- **A BioSample accession where one is found** (`dgva_extraction/biosamples.py`). No DGVa sample has
  `BIOSAMPLE_ACCESSION`, so the lookup goes through `SAMPLE_EXT_LINK`:
  - `estd215`'s 767 `BioSD` links are used as they are;
  - Coriell IDs (16,548 samples in 61 studies, about 3,800 IDs: `GM`, `HG`, `NA`…) are looked up in BioSamples. The
    first choice is the Coriell catalogue record (`cell line` = the GM ID, `INSDC center name` = Coriell: GM12878 →
    `SAMN00801888`). The second is the 1000 Genomes record (the name in group `GSB-264`, the original `SAME<n>`
    preferred: HG00096 → `SAME123268`).
  - Answers are cached in a file. Only public cell-line IDs are sent.
  - eva-sub-cli doesn't require a collection date or location on BioSamples created before 2023, which covers both
    sets of records.
- **Otherwise a new `bioSampleObject`** named `<study>_<sample>`, with:
  - the ERC000011 fields `collection date` and `geographic location (country and/or sea)` set to `not provided`;
  - `taxId`, `scientificName` and `species` from the subject, or else from the study;
  - `sex` (Male/Female; Unknown → `not provided`), `population`, `age`, `cell type`, `karyotype` and `subject id`;
  - one `<database> ID` per external link (`CORIELL ID`, `JAX ID`, `GEO ID`).
- **Pseudo-samples** (ticket 17) are `bioSampleObject`s whose `description` says they are not individuals:
  - a sampleset: "DGVa sampleset <id> of study <study>: a pool of <size> samples, not an individual…", with its name,
    size, type, sex, population, description and phenotypes;
  - `<study>_unspecified_samples`: "calls submitted without a sample or a sampleset";
  - a study with no VCF sample at all gets one study-level `<study>_unspecified_samples` with no `sampleInVCF`,
    listed in every analysis.
- Not written, and listed in the losses file: subject phenotypes (`SUBJECT_PHENOTYPE`), and the study's samples that
  are in no VCF.

**eva-sub-cli quirk (found 2026-12-04):** Nextflow records file sizes under the resolved path (`readlink -f`), so a
symlinked VCF is never matched to its metadata entry. `fileSize` and `md5` then come out empty and fail the schema
("must be number"). This was the sprint 3 "fileSize" failure. The VCFs are therefore hard-linked into the
submission directory. Report it to the eva-sub-cli maintainers.

## Experiment descriptions in the calls VCF (ticket 28; decided 2026-12-16)

An experiment description ID alone (`D2`) doesn't say enough. Without the study's
`<study>.experiment_descriptions.tsv`, the metadata JSON or the DGVa JSON, the reader couldn't tell:
- what `D2` is;
- what the `V1` of `VALIDATION_RESULT=V1:Pass` is.

**Every call carries its description ID**, in INFO `EXPERIMENT_DESCRIPTION`. **A calls VCF describes its own
description and the validation descriptions its records name**, one structured line each, in the VCF 4.4
meta-information form. A separate line names the file's own description:

```
##INFO=<ID=EXPERIMENT_DESCRIPTION,Number=.,Type=String,Description="Experiment description of the call (D1, G1...), described by a ##DGVa_experiment_description header line">
##DGVa_calls_experiment_description=D2
##DGVa_experiment_description=<ID=D2,Type=Discovery,MethodType="Oligo aCGH",AnalysisType="Probe signal intensity",Platform="ISCA 44K 024614, v2",SubmitterExperimentIds="3">
##DGVa_experiment_description=<ID=V1,Type=Validation,MethodType="FISH",AnalysisType="Manual observation",Platform="Not reported",SubmitterExperimentIds="62">
#CHROM ...
1  ...  ...;EXPERIMENT_DESCRIPTION=D2;VALIDATION_RESULT=V1:Pass
```

- **Why on the record: merged VCFs keep one header.** htslib's header merge (`bcf_hdr_merge`, used by `bcftools
  merge` and `concat`; tried 2026-12-16) behaves this way:
  - for a plain line, it keeps the first file's value. Merging `nstd37`'s `D1` and `D2` files leaves
    `##DGVa_calls_experiment_description=D1` and `##DGVa_study` of the first file only;
  - for a structured line, it keeps the first one of each ID. Within a study the IDs differ, so the merged header
    describes every description involved. Across studies they clash (each study has a `D1` and a `V1`): the second
    study's lines are dropped without a warning, and its `VALIDATION_RESULT=V1:...` then reads as the first study's
    `V1`.

  So the record carries the ID. A merge within a study keeps each call's description and its definition. A merge
  across studies still needs the study, which the record's accession (`ID` column) gives. The IDs stay unqualified
  (`D2`, not `nstd37_D2`), as `VALIDATION_RESULT` and the metadata use them.
- **`Number=.`, although each call has one description** (`VARIANT_CALL_EXPERIMENT` has one row per call). The same
  variant found by two experiments is two calls, in two files. A user who merges them into one record can join the
  IDs (`bcftools merge --info-rules EXPERIMENT_DESCRIPTION:join` gives `D1,D2`). Under `Number=1` that record would
  break its header; under `Number=.` it is valid, as merged `VALIDATION_RESULT` values are.
- **Only the descriptions the file uses.** The file holds the calls of one description, so it describes that one and
  the validations its records name: 1 to 6 lines in `nstd37`, against 36 for the whole study. The study's other
  descriptions, which explain why it is split, are in the metadata JSON (one analysis each) and the DGVa JSON.
  Describing every description in every file was tried and dropped. So was a "split by" line naming the fields
  that differ: in `nstd37` it is every field, because one of its 30 calling descriptions is a SNP array (`D10`).
- **Fields:**
  - `ID`;
  - `Type` (Discovery, Validation, Genotyping);
  - `MethodType`, `AnalysisType`, `DetectionMethod` and `Platform`, each left out when DGVa has none (462 of the 761
    experiments have no detection method). `Platform="Not reported"` is kept as DGVa has it;
  - `SubmitterExperimentIds`, the experiments merged (up to 47: `nstd102` `D3`).
- **Several values** (several platforms in one description: `estd1` `D2`, `nstd30` `D1`, about 40 Sanger arrays in
  `estd20` `D1`) are joined with ` | `. A comma or a semicolon won't do: 41 experiments' platforms and 49 detection
  methods have commas, and detection methods have semicolons. No value in the database has a `|`.
- **Quoting:** every free-text value is in double quotes, with `"` and `\` escaped by a backslash (VCF 4.4,
  section 1.4). No value has either today. The detection methods also hold `=`, `#`, `<` and `>` (`estd205`'s
  paragraph-long merging protocols); inside quotes these parse. Unquoted, a comma makes the file invalid for
  vcf_validator ("Error in meta-data section"). The longest line is about 3 KB (`estd20` `D1`).
- **Key names:** `##DGVa_experiment_description` is the structured line, the VCF convention for a described type
  (as `##INFO=<ID=...>`). The file's own ID is `##DGVa_calls_experiment_description`, which
  `submission_metadata.read_vcf()` reads; it skips the structured lines.
- **The remappings files** carry the same lines, since they are written by the same code (`docs/remappings.md`).
- **Not `##META`/`##SAMPLE` (VCF 4.4, section 1.4.8).** In the spec, `##META` declares the fields, and their allowed
  values, that the `##SAMPLE` lines use. `##SAMPLE` describes one sample column. Neither fits:
  - an experiment description belongs to a file (an analysis), not to a sample;
  - the single calls VCF of a study without samples has no sample column;
  - a validation description isn't a sample, so `##SAMPLE=<ID=V1,...>` would declare a sample `V1`.

  vcf_validator 0.10.2 also rejects most `##META` lines (tried 2026-12-16). It needs the fields in the order
  `ID,Number,Type,Values` (so it rejects the spec's own example, `Type` before `Number`). It needs a `Values` list.
  And it refuses values with a space (`Values=[FISH, Oligo aCGH]`, any platform name). A `##META` used as the
  description itself (`##META=<ID=D1,Type=Discovery,...>`) is invalid too. It doesn't check `##SAMPLE` values
  against `Values`. The field-order check is worth reporting to the vcf-validator maintainers.
- **The regions VCF** stays as it is: regions have no experiment and no `VALIDATION_RESULT`.
- **File names** stay `<study>_<assembly>_<description>[.<sample>].calls.vcf`: short and stable, and the header
  explains the ID.

**Tried before deciding (2026-12-16)** on copies of the sample-studies outputs, with the lines added by a prototype
script:
- the files: 367 `nstd37` calls VCFs (all of `D6`'s per-sample files, 344 with `VALIDATION_RESULT`), 2 of `nstd101`
  (4 validation descriptions), 2 of `nstd102` (`D3`, `D6`), and `estd1` `D2` (two platforms);
- a copy with `"`, `\`, `<`, `>` and `#` in a value.
- **vcf_validator 0.10.2:** all 373 valid.
- **pysam** (eva-sub-cli reads the VCFs with it): all read, the structured lines parsed with the escapes kept, and
  the evidence type still `genotype`.
- **Not run:** a full eva-sub-cli validation. Its other checks (assembly, samples, metadata) read the records,
  `#CHROM` and the JSON, not the meta lines. It comes with the next sample-studies run.

**The final format tried (2026-12-18)** on copies of every calls VCF of `nstd37`, `nstd101` (validation
descriptions) and `nstd102` from the sample-studies run, and `estd1` `D2` (two platforms): 2,233 files. A script
applied the final format: INFO `EXPERIMENT_DESCRIPTION` (`Number=.`) on every call, the own description and the
validation descriptions the records name.
- **Description lines per file:** in `nstd37`, 1 (1,172 files), 2 (460), 3 (110), 5 (1) and 6 (1); in `nstd101`, 1
  to 3; in `nstd102`, 1.
- **vcf_validator 0.10.2:** all 2,233 valid.
- **pysam:** all read, with `genotype` evidence.
- **A merged record:** `EXPERIMENT_DESCRIPTION=D1,D3` is valid under `Number=.`. Under `Number=1` vcf_validator
  refuses it ("does not match the meta specification Number=1").

**The same fields in the three outputs** (`experiment_descriptions.py` merges them once). They used to join several
values with `, ` or `; `, which can't be split back:

| Output | The description |
|---|---|
| calls VCF | the lines above |
| metadata JSON, analysis `description` | "…method Oligo aCGH; analysis …; detection …; platform A \| B.": several values joined with ` \| ` |
| DGVa JSON, `experimentDescriptions[]` | `methodTypes`, `analysisTypes`, `detectionMethods` and `platforms` arrays, an empty one left out (schema 2.0.0; it replaced a `description` string) |
| `<study>.experiment_descriptions.tsv` | one row per experiment, several values joined with ` \| ` |

## Choices from the gap table (ticket 10, step 2)

Decided with the key names (point 5 below, 2026-11-20).

| Choice | Decision |
|---|---|
| Sequences that are not an allele (row 89) | INFO `SUBMITTED_SEQUENCE` |
| `PLACEMENTS` always, or only when not `Single` (row 116) | **Dropped** (point 5): `EVENT` and the record IDs show the variants with several placements. |
| `SUBMITTED_VARIANT_TYPE` (rows 86, 108) | Only where it differs from the Exchange type beyond case and `_`/`-` |
| Placement method | Per line for non-default methods; the study default in the metadata; a header line for the null-method studies (rule 5) |

### Implemented in sprint 4, ticket 18 (2026-12-04)

Profiled on the whole database on 2026-12-04 before deciding (ad hoc read-only queries; the per-study counts come from
`dgva-extraction checks --step gaps`).

- **Per placement:** `HGVS` (`VARIANT_PLACEMENT_HGVS`), `PLACEMENT_RANK` (now on every record, not only variants
  with several placements), `CYTOBAND` (`nstd40`, `nstd41` only), `PLACEMENT_ALT_STATUS` (`nstd19` only).
  `HGVS` is left out when it is the placeholder `NOT_GIVEN`: 7,880,582 of the table's 50.7 M rows (all of
  `nstd128`'s regions), counted 2026-12-04. The rest are `accession:g.` names (42.8 M) and 28,607 others, such as
  `GPC_` patch accessions and two-allele `[…];[…]` names, written as they are.
- **`MUTATION_ORDER`** (`estd192`; `nstd133` and `estd236` since ticket 20):
  - on a call, its order within each parent region, one value per region in the order of `PARENT_REGION_ACCESSION`,
    `.` where a region gives none. It comes from `LINKED_VARIANT_MUTATION_ORDER` (`estd192`) or
    `LINKED_VAR_BREAKPOINT_ORDER`, the same notion for complex rearrangements: the order of the junction calls in their
    complex chromosomal rearrangement region, 1…n (merged on 2026-12-05). Two different orders for one region fail the
    study. `LINKED_VAR_BREAKPOINT_ORDER` is left out where it carries no information. In `estd212`, `estd216` and
    `estd206` (72,972 calls), every order is the trailing number of the call's submitter ID (`variant_call_97` → 97),
    already in `SUBMITTER_VARIANT_ID`. In single-call regions (`nstd115`, 29,142), it is always 1.
  - It is not related to `MATEID`, which joins the two breakends of one call (from the placements' `From`/`To`).
    `EVENT` on a junction call is the call's own accession, so an `EVENT_ORDER` would read as an order within the
    call;
  - on a region placement, the placement's own order (`VAR_PLAC_MUTATION_ORDER`). That table also names the call
    the placement mirrors; the call accession is not written. Both on one record fails the study.
- **`SUBMITTED_VARIANT_TYPE`:** written when the submitted type differs from DGVa's beyond case, spaces, `_` and
  `-`. Most differences are real: `alu insertion` submitted as `mobile element insertion` (2.2 M calls), a
  `copy number variation` region submitted as `Deletion` (1.2 M).
- **`AF`** (`ALLELE_FREQUENCY`, 5 studies): the table has no primary key and no index, and holds every value 2 or 3
  times (`nstd126`, `nstd134`, `nstd137`, `nstd144`; always the same value). It is read once per study
  (`study_allele_frequencies.sql`), one value per call; two different values fail the study. A per-row lookup scanned
  the table and made `nstd37`'s query 2.5 times slower.
- **Sequences (`VARIANT_CALL_SEQUENCE`, decided 2026-12-04).** What a sequence holds depends on the type and the
  study. In a sample of 300 compared with the reference:
  - deletions hold the deleted bases, placed exactly on start..end (`nstd6`, `nstd90`) or shifted by a base with a
    span that doesn't match (`estd194`, `estd199`);
  - insertions and indels hold the inserted bases, before or after `start`, sometimes with an anchor base
    (`estd214`), which the reference can't confirm;
  - translocations hold junction sequence; tandem repeats the repeat allele; `estd219`'s 1.7 M rows are empty.

  So a sequence becomes an allele only when it can be verified: a deletion type (`<DEL>` and its subtypes), precise,
  with one ALT allele, whose sequence (A, C, G, T, N, any case) equals the reference from start to end. It is written
  `REF` = padding base + deleted bases, `ALT` = padding base (the following base at position 1), with no `END` or
  `SVLEN`. Every other sequence keeps the symbolic allele and goes, as submitted, to `SUBMITTED_SEQUENCE`
  (percent-encoded where VCF needs it). The statistics count each way (`submitted_sequence` rows).
  This settles three refusals of section 1 of `edge-cases.md`: `sequence_not_allele`, `alt_equals_ref` and
  `imprecise_with_sequence` can't occur for a submitted sequence; they stay as guards for `sequence`, an ALT allele
  set in code.
- **Tandem repeats (`nstd128` only, decided 2026-12-04).**
  - Calls (4.4 M): the count carries its unit, `[AAAC]10`, so `RUS=AAAC;RUC=10` on `<CNV:TR>`. A bare number gives
    `RUC` with no unit, which the writer refuses (`missing_repeat_unit`); none in the database.
  - Regions (1.3 M): a motif and a list of counts (`10,11,8,9`, the counts seen in the region's calls), written as
    one `<CNV:TR>` allele per distinct count, sorted: `<CNV:TR>,<CNV:TR>,<CNV:TR>,<CNV:TR>` with `RUC=8,9,10,11`,
    `RUS` the motif once per allele, and `SVLEN`, `AF`, `CIPOS`, `CIEND` per allele.
  - Counts can be partial units (`0.5`, `0.16667`): `RUC` is a Float.
  - **The reference count is not an ALT allele (decided 2026-12-04).** One call per region (1,328,521) is the
    region's reference count, written `[ATT]8 (ref)`. As in the submitter's lobSTR VCFs on dbVar's FTP
    (`by_study/genotype/nstd128/`, where the reference count is INFO `REF=12.0` and only the other counts are ALT
    alleles):
    - the `(ref)` call goes to the side list (`reference_allele_call`);
    - the region leaves the reference count out of its alleles and writes it as `REFERENCE_REPEAT_COUNT`:
      `10,11,8,9` with `[ATT]8 (ref)` gives `RUC=9,10,11;REFERENCE_REPEAT_COUNT=8`;
    - a region whose only count is the reference one has no variant allele: side list (`reference_allele_only`).

    dbVar's GVF writes the `(ref)` calls as ordinary calls, told apart only by the submitter alias
    (`chr11_32049_ref`), and shows no counts.
  - Every `nstd128` call is a `short tandem repeat`, so `repeat_key_without_tandem_repeat` can't occur there.
  - A count that is neither `[unit]count` nor a number, a region count that isn't a number, or a motif with no
    count fails the study.

## Decisions on the representation

[`edge-cases.md`](edge-cases.md) lists every case the extraction does not yet handle, including those that
depend on the decisions below.

These came out of checking the writer's output with vcf-validator, or have no answer in the gap table. Points 1–3 were
decided on 2026-11-20 and are implemented, as are points 4 and 5 and the allele names of point 3, decided the same
day. Point 6 was checked on 2026-11-20 and decided on 2026-11-23.

1. **VCF version: 4.4 (decided).** 4.4 reserves the SV keys the gap table uses (`RUC`, `RUS`, `SVCLAIM`, `CNV:TR`).
   Its rules, which vcf-validator enforces and the writer follows:
   - `SVLEN` on every symbolic allele: `.` for `<INS>` and for the alleles the file defines (point 3);
   - `SVCLAIM` on every `<DEL>` and `<DUP>` (point 2);
   - `RUS` or `RUL` on every `<CNV:TR>`;
   - the repeat keys only on `<CNV:TR>`.
2. **`SVCLAIM` for `<DEL>`/`<DUP>`: abundance (`D`) by default (decided).** The technologies behind most DGVa calls
   (arrays, read depth) measure abundance and rarely resolve an adjacency (`J`). A copy number gain or loss is an
   abundance claim by definition; `deletion`, `duplication`, `tandem duplication` and the mobile element deletions get
   the default. A submitted `SVCLAIM` would be kept.

   A later ticket can refine it from the study metadata, if the gain is worth the cost. For example, from the analysis
   type of the call's experiment (`VARIANT_CALL_EXPERIMENT` → `EXPERIMENT_ANALYSIS` → `DGVA_ANALYSIS.ANALYSIS_TYPE`):
   - `Paired-end mapping`, `Split read mapping`, `Split read and paired-end mapping`, `Sequence alignment` and the
     assembly-based analyses would give `J`;
   - `Read depth and paired-end mapping` would give `DJ`;
   - the others keep `D`. Regions have no experiment of their own; their claim could come from their calls.
3. **Types with no VCF 4.4 symbolic allele: a symbolic allele the file defines (decided).** A record with a sequence
   is written from it, and a type that fits a VCF 4.4 allele uses that allele. Otherwise the type gets an allele defined
   in the `##ALT` header of each VCF that uses it, as VCF 4.4 allows. These can't have colon-separated subtypes (only
   `DEL`, `INS`, `DUP`, `INV` and `CNV` can), and are written with `SVLEN=.`. The exact type stays in `VC`.

   **Names (decided 2026-11-20): the SO term name in upper case, one allele per term**, so that the allele alone says
   the type; except the translocations, which share `<TRA>`, the name VCF 4.4 reserves as an `EVENTTYPE`. The rule
   also avoids short names other tools give a narrower meaning (GATK-SV's `<CPX>`).

   | Types | Allele |
   |---|---|
   | translocation, interchromosomal translocation, intrachromosomal translocation | `<TRA>` |
   | complex structural alteration | `<COMPLEX_STRUCTURAL_ALTERATION>` |
   | complex chromosomal rearrangement | `<COMPLEX_CHROMOSOMAL_REARRANGEMENT>` |
   | complex substitution | `<COMPLEX_SUBSTITUTION>` |
   | sequence alteration (`estd3`: 29 calls, 29 regions) | `<SEQUENCE_ALTERATION>` |
   | `indel`, `delins` without a sequence | `<INDEL>`, `<DELINS>` |
   | copy-neutral loss of heterozygosity (`VC=SO:0001786`: point 6) | `<COPY_NEUTRAL_LOSS_OF_HETEROZYGOSITY>` |
   | loss of heterozygosity | `<LOSS_OF_HETEROZYGOSITY>` |

   Translocations given as two placements are written in breakend notation (point 4); `<TRA>` stays for the others,
   such as the `nstd83` regions that the reader positions from their supporting calls, until `VARIANT_MATE` is read.
4. **Variants with several placements (decided 2026-11-20; option C).** A variant with two submitted placements on one
   assembly gives two records with the same ID. vcf-validator 0.10.2 accepts this, but VCF 4.4 says no identifier
   should be present in more than one data record.

   **What the cases are** (`dgva-extraction duplicate-placements`, 2026-11-20). Variants with a `NotBest` submitted
   placement are in 10 studies only: 71,548 variants. All have exactly 2 submitted placements on the assembly, except
   245 `nstd133` complex chromosomal rearrangements, which have 2 to 114 (one per breakpoint). "Best" and "not best"
   mean different things depending on the case:

   | Case | Studies (variants) | Example | What the two placements are |
   |---|---|---|---|
   | **a. The two breakpoints of one rearrangement** | `nstd115` (58,284), `nstd106` (5,752), `nstd107` (2,766), `nstd99` (2,154), `nstd133` (1,167), `estd210` (2) | `nstd99` `nssv3764364` interchromosomal translocation: chr17:38,378,792 and chr5:79,718,097. `nstd133` `nssv13659711` copy number loss: chr14:31,269,856 and chr14:39,513,878. | Two single-base placements, one per breakpoint: translocations (most), inversions and large CNVs (`nstd133`). Which one is "best" is arbitrary. |
   | **b. Alternative locations of the same sequence** | `nstd116` (1,286), `nstd102` (4) | `nstd116` `nssv8640080` CNV: chr8:7,286,416–7,366,833 or chr8:7,669,242–7,740,180, the 8p23.1 segmental duplications. `nstd102` `nsv1398014` CNV: X:60,814–537,179 or Y:10,814–487,179, in PAR1. | The same variant, which can't be told apart between two copies of a sequence. |
   | **c. One variant in pieces** | `nstd10` (131), `nstd40` (2) | `nstd10` `nsv429273` CNV on CanFam2 (`GCF_000002285.1`): AAEX02001078.1:1,121–11,033 and AAEX02001079.1:1–321, two consecutive WGS contigs. `nstd40` `nsv482237` CNV, cytogenetic: 6:164.5–171.1 Mb and 11:130.8–135.0 Mb. | Parts of one variant: split across contigs, or two segments of one rearrangement. |

   **Case a was written wrong, not just with a repeated ID**, until this decision: each breakpoint became its own
   record of the whole variant (`nstd133`'s 8 Mb deletion `nssv13659711` gave two 1 bp `<DEL>` records, and each
   translocation two unlinked `<TRA>` records).

   **Options considered:** A, one record per placement with the accession as ID in each; B, only the `BestAvailable`
   placement, the others in the DGVa JSON; C, the best placement keeps the accession as its ID and each other
   placement gets an ID of its own, linked by an INFO key. **C was chosen**: nothing is hidden, and for breakpoints it
   is what breakend notation needs anyway (one ID per breakend, linked by `MATEID`). VCF 4.4 also names `EVENT` for
   "variant position ambiguity in segmentally duplicated regions", which is case b.

   **`VAR_PLAC_BREAKPOINT_ORDER` doesn't identify case a** (checked 2026-11-20 with `duplicate-placements`, which now
   prints a summary per study). Its values are `From` and `To` ("Links breakpoints using From and to"), not numbers.
   - It is absent from every placement of cases b and c (`nstd116`, `nstd102`, `nstd10`, `nstd40`).
   - In case a it is on the placements of only 3 of the 6 studies: the inter- and intrachromosomal translocation calls
     of `nstd106` (2,890) and `nstd133` (782), and `estd210` (2). It is absent from all of `nstd115`, `nstd99` and
     `nstd107` (66,105 variants), from the `translocation` regions (except one in `nstd133`), and from `nstd133`'s
     inversions and CNVs.
   - Where present, each pair is one `From` and one `To`.
   - `nstd133`'s 245 complex chromosomal rearrangements have up to 114 single-base placements, each `From` or `To`
     (for example `nsv2781790`: 3 `From` and 3 `To` on chromosomes 1 and 3). `From`/`To` alone doesn't say which
     `From` joins which `To`.

   **The strand (`VARIANT_PLACEMENT_STRAND`) gives the join orientation, given which end is `From`** (checked
   2026-11-20). dbVar publishes VCFs with breakend notation for the same `nstd` studies. For every one of their 5,054
   translocation records in `nstd106`, `nstd133` and `nstd107` (GRCh37), the bracket form follows from the strands of
   the two DGVa placements, with no exception. dbVar writes the record at `From`, with `p` the `To` position:

   | `From` strand | `To` strand | breakend at `From` | meaning |
   |---|---|---|---|
   | + | + | `t[p[` | the sequence left of `From` continues right of `To` |
   | + | − | `t]p]` | left of `From`, then the reverse complement of the sequence left of `To` |
   | − | + | `[p[t` | the reverse complement of the sequence right of `To`, then right of `From` |
   | − | − | `]p]t` | the sequence left of `To` continues right of `From` |

   That is, the pair reads as a path along `From` on its strand into `To` on its strand. The mate record at `To` is
   the reverse of the same junction. Limits:
   - **The rule needs to know which end is `From`.** Swapping the two ends changes the result unless both strands
     are equal. Neither the placement ID nor the rank tells it. `nstd106` always has `From` at the lower genomic
     position, and `nstd133` doesn't (390 lower, 391 higher). For `nstd107`, which has no breakpoint order in DGVa,
     dbVar's record is always at the lower position: dbVar seems to take the lower end as `From` when it isn't given.
     The same applies to `nstd99` and `nstd115` (no breakpoint order either): their orientation would rest on that
     convention.
   - **`not reported` and missing strands.** dbVar writes them as `+`. The intrachromosomal translocations of
     `nstd106` (1,211) and `nstd107` (461) have `not reported` on both ends, and those of `nstd99` (475) have no strand
     at all; a few dozen interchromosomal ones have one end missing. Their orientation is unknown, and breakend
     notation has no way to say so: these would stay `<TRA>`, or be written with an assumed orientation and flagged.
   - The complex chromosomal rearrangements of `nstd133` have a strand on every placement, but which `From` joins
     which `To` is still not given.

   So case a has to be recognised from the type (translocations, complex rearrangements) together with single-base
   placements, or for inversions and CNVs from two single-base placements on one chromosome. The breakpoint order is
   worth writing where it exists.

   **Decision (2026-11-20), implemented in `placement_plans.plan_multi_placements()` from `sql/multi_placement_variants.sql`:**
   - IDs: the `BestAvailable` placement keeps the accession (the lowest placement ID if none is best); the others get
     `<accession>_2`, `_3`... in placement ID order. DGVa accessions never contain `_`.
   - `EVENT=<accession>` on every record of the variant; no `DBVARID`. `PLACEMENT_RANK` on each of them.
   - **Translocation given as two single-base placements with both strands:** a breakend pair (`MATEID` both ways,
     `EVENTTYPE=TRA`), orientation from the strands. With no breakpoint order, `From` is the lower position (natural
     chromosome order, then position), as dbVar does.
   - **Translocation with a strand `not reported` or missing:** two `<TRA>` records linked by `EVENT`,
     `EVENTTYPE=TRA`.
   - **Complex chromosomal rearrangement given as single-base placements, each with `From`/`To` and a strand:** one
     single breakend per breakpoint (`From`: `+` → `T.`, `-` → `.T`; `To`: `+` → `.T`, `-` → `T.`), `EVENTTYPE=COMPLEX`,
     declared in each VCF that uses it, as DRAGEN declares its own:
     `##EVENTTYPE=<ID=COMPLEX,Description="Complex chromosomal rearrangement with several breakpoints, ...">`.
     Without the order or a strand: `<COMPLEX_CHROMOSOMAL_REARRANGEMENT>` records linked by `EVENT`.
   - **Any other type given as two single-base placements on one chromosome** (the `nstd133` inversions and CNVs): one
     record from the first breakpoint to the second; the second placement goes on the side list as
     `merged_breakpoint`.
   - **Everything else** (alternative locations, pieces): one record per placement, linked by `EVENT`.
   - Placements with identical coordinates (`estd208`) count once.

   vcf-validator 0.10.2 accepts the breakend pairs, the single breakends, `EVENT`/`EVENTTYPE`/`MATEID` with
   `Number=A`, and the `##EVENTTYPE` line. It warns on a single breakend joined on its right (`.T`), whose ALT doesn't
   start with REF by design.
5. **Key names (decided 2026-11-20).** The names are in the key table above and in `etc/vcf_keys.yaml`. The rules
   that produced them (developer, 2026-11-20):
   - **convertGVFtoVCF's names don't matter.** Only one of the two converters will be used.
   - **Reuse before inventing:** a VCF 4.4 reserved key first (`EVENT`, `EVENTTYPE`, `MATEID`, `AC`,
     `AN`, `SOMATIC`), then a key EVA already writes: the release's `VC` holds the SO accession of the variant class
     (`VC=SO:0000159`), which replaces `TYPESOID`. The release's other keys (`SID`, `RS_VALIDATED`/`SS_VALIDATED`,
     `REMAPPED`, `ALMM`, `ASMM`, `LOE`) describe clustered variants and have no DGVa equivalent.
   - **Variant or analysis:** a property of the whole analysis goes in the metadata (the default placement method, the
     assertion method when uniform, the validation experiment), and can also stay on the variant.
   - **Long, descriptive names** rather than short, ambiguous ones. Exception: `CLNSIG`, the ClinVar/dbVar name, kept
     so that tools recognise it.
   - **No key for a value encoded elsewhere:** `PLACEMENTS` and `SAMPLESET` are dropped; strand and breakpoint order
     are used to build breakends rather than written.

   **`PLACEMENT_ALT_STATUS` is kept** (checked 2026-11-20): it doesn't repeat the rank. Only `nstd19` has it (mouse
   insertions, 10,048 placements: 5,024 submitted on `GCF_000001635.16`, copied to the remapped ones). Every placement
   with a status is `BestAvailable` and the only placement of its variant on the assembly, whether `Known` (4,420) or
   `Ambiguous` (604). `Ambiguous` doesn't follow the chromosome, type (insertion or mobile element insertion), method,
   or the width of the outer window either. The XSD defines it only as the status of the placement "Recipient", and
   its meaning isn't documented further, so the key's description stays literal.

   **Validation (decided 2026-11-20): `VALIDATION_RESULT` only, not the reserved `VALIDATED` flag.** Oracle's optimizer
   statistics on `VARIANT_CALL_VALIDATION` (a frequency histogram over all 2,992,979 rows, analysed 2026-03-11; read
   without scanning the table) give `Pass` 2,523,234, `Fail` 371,029 and `Inconclusive` 98,716: a flag could only say
   `Pass`. The rows cover 2,138,880 calls, so a call can have several results.

   **Experiments can't be assumed one per analysis** (checked 2026-11-20 on the 761 experiments of `DGVA_EXPERIMENT`,
   with `DGVA_METHOD`, `DGVA_ANALYSIS`, `DGVA_DETECTION` and `DGVA_PLATFORM`). Several experiments of one study can be
   the same kind of experiment, so they were compared on their description, not their IDs:

   | Experiment type | Studies with several | All alike: method type + analysis type | + detection | + platform |
   |---|---|---|---|---|
   | Validation | 28 of 59 | 3 | 3 | 1 |
   | Discovery | 73 of 206 | 26 | 24 | 14 |
   | Genotyping | 2 of 2 | 2 | 1 | 1 |

   So 25 of the validated studies use genuinely different validation methods (for example `nstd37`: aCGH,
   karyotyping, SNP array, MLPA, FISH and PCR), and 47 studies different discovery methods. The analysis type alone
   hides this ("Manual observation" covers PCR, FISH and karyotyping); the method type shows it. Each call has exactly
   one discovery experiment (`VARIANT_CALL_EXPERIMENT` has one row per call: 37,536,419), but can have several
   validation results (2,992,979 results for 2,138,880 calls). The off-hours scan of `VARIANT_CALL_VALIDATION` (2026-11-20,
   `dgva-extraction checks --step validations`) found 730,293 calls with more than one result (1,611,740 results).
   387,617 of them were validated by more than one validation description, and 109,238 have mixed results (for
   example `Pass` and `Fail`), 53,660 of those within one description. So a single verdict per call would lose
   information, which supports one `VALIDATION_RESULT` value per result.

   **Decision (2026-11-20): records reference merged experiment descriptions.**
   - The experiments of a study are merged when their whole description is identical: experiment type, method type,
     analysis type, detection method and platform(s). Each merged description gets an ID, assigned in a fixed order
     (by the lowest submitter experiment ID it covers), and is described once in the metadata, with the submitter
     experiment IDs it merges.
   - **Validation:** `VALIDATION_RESULT=<description ID>:<result>`, one value per result (for example
     `VALIDATION_RESULT=V1:Pass,V2:Fail`).
   - **Discovery (decided 2026-11-20): one EVA calls analysis per discovery description** (the whole description,
     platform included), per submitted assembly. The description lives in the analysis metadata. Genotyping
     experiments are treated the same way. ("The VCF needs no discovery key" was revised on 2026-12-16, ticket 28: each
     call now carries INFO `EXPERIMENT_DESCRIPTION`, which survives a merge of VCFs.)

   **Calls analyses if there is one per discovery description** (counted 2026-11-20). 586 of the 761 experiments have
   calls (584 discovery, 2 genotyping; checked with one index probe per experiment, no scan), in 206 studies. Today
   there is one calls analysis per study and submitted assembly:

   | Merged on | Calls analyses (per study, before assemblies) | Studies split | Largest |
   |---|---|---|---|
   | (today) | 206 | 0 | 1 |
   | method type + analysis type | 267 | 38 | 7 |
   | + detection method | 316 | 41 | 24 |
   | **+ platform (the whole description: decided)** | 363 | 51 | 30 (`nstd37`), then 27 (`estd59`), 14 (`estd188`) |

   155 studies keep a single calls analysis. The large splits come from platforms: `nstd37`'s 33 experiments have 2
   method types, 2 analysis types and 4 detection methods, but 28 platforms (clinical laboratories' arrays). Not
   counted: the 14 studies submitted on several assemblies, where a description's calls can be on several assemblies
   (`nstd102`: 7 descriptions on 3 assemblies give 12 calls analyses, some with a single call). 
   **Exact count (off-hours run, 2026-11-20, `calls_analyses.tsv`): 384 calls analyses** over the 225
   study-assemblies with calls (one each today), with the 14 multi-assembly studies included. 57 studies have more than
   one; the largest are `nstd37` (32), `estd59` (27), `estd188` (14), `nstd102` (12) and `estd118` (6). Every call's
   experiment is a discovery or genotyping experiment. The regions analyses don't change: regions have no experiment.

6. **The SO terms in use (checked 2026-11-20; decided 2026-11-23).** `symbolic_alleles.yaml` is keyed by the
   SO term. The off-hours `dgva-extraction checks` run (`check_types.tsv`) found 38 region and call types in use, of
   80 in the vocabularies. 37 have an SO ID and an entry in the table. The exception:
   - **`copy-neutral loss of heterozygosity`** (34 calls, 26 regions). Its term is spelled that way in the database,
     not `copy-number neutral...` as the table had it, and **its SO ID in `SEQUENCE_ONTOLOGY_CV` is the string `-`**.
     The table entry is now keyed by the database's spelling, with the allele
     `<COPY_NEUTRAL_LOSS_OF_HETEROZYGOSITY>` (renamed from `<COPY_NUMBER_NEUTRAL_LOSS_OF_HETEROZYGOSITY>` to follow
     the term). **Decision (2026-11-23): `VC=SO:0001786`**, the nearest SO term
     (`loss_of_heterozygosity`); the allele keeps the copy-neutral detail. The table entry's `so_id` gives it. The
     reader uses the database's SO ID when it is an SO accession, then the table's `so_id`, and otherwise fails the
     study (W2): `-` counts as no SO ID. `check-types` reports both cases.
