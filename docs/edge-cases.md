# Edge cases not covered by the extraction

The list of DGVa data that dgva-extraction does not yet write to a VCF correctly. Each entry says what happens today
and what it needs.

**Keep it up to date.**
- Add an entry when a run, a check or a review finds a case the code does not handle.
- Remove an entry when the code handles the case and a test covers it, and say so in the commit.
- `tests/test_edge_cases_list.py` fails if a refusal or side-list reason in the code is missing from this file.

Last updated: 2026-11-20, after implementing ticket 10's points 4 (variants with several placements) and 5 (key names).

How the code treats a case today:
- **Refused:** the writer refuses the record, and the whole study fails with no VCF. The statistics list each refusal.
- **Written wrong:** the VCF is valid, but says something DGVa doesn't. **The most urgent group**: nothing flags it.
- **Approximated:** the record is written, but with a default or a less precise allele than DGVa could support.
- **Study fails:** the reader stops the study. None of these has been seen in the data; they are guards.
- **Side list:** the record is not written, and is listed in the study's side list (`*.side_list.tsv`). Sprint 4 turns
  the side list into the DGVa JSON.
- **Not read:** the reader does not read the data, so nothing is written and nothing fails. **These are silent
  losses**, the most important group to close.

## 1. Refused: needs a representation decision (ticket 10)

| Reason code | Case | Where it occurs | What it needs |
|---|---|---|---|
| `no_symbolic_allele` | A type whose allele is `null` in `etc/symbolic_alleles.yaml` | None since 2026-11-20: every type in the table has an allele | A guard, for a type added without a decision |
| `unknown_type` | A type not in `etc/symbolic_alleles.yaml` | `complex chromosomal rearrangement` was missing until 2026-11-20 | Run `dgva-extraction check-types` over the whole database, and add every type in use |
| `missing_repeat_unit` | `<CNV:TR>` (short tandem repeat) with no `RUS` or `RUL` | None since ticket 18 (2026-12-04): `nstd128`'s call counts carry their unit (`[AAAC]10`) and its regions have a motif. A guard for a bare count. | Look at the case |
| `repeat_key_without_tandem_repeat` | A repeat count on a record that isn't `<CNV:TR>` | None: every `nstd128` call is a `short tandem repeat` (checked 2026-12-04) | Look at the case |
| `sequence_not_allele` | An ALT sequence with characters other than A, C, G, T, N | A guard since ticket 18: submitted sequences that aren't bases go to `SUBMITTED_SEQUENCE` (`estd22`'s `-`, `nstd124`'s `(poly:t)n`) | Look at the case |
| `alt_equals_ref` | An ALT sequence equal to the reference | A guard since ticket 18: a submitted sequence equal to the reference is a deletion's deleted bases, written as such (decided 2026-12-04) | Look at the case |
| `imprecise_with_sequence` | A sequence-resolved allele with non-zero confidence intervals | A guard since ticket 18: an imprecise deletion keeps `<DEL>` and its sequence goes to `SUBMITTED_SEQUENCE` (decided 2026-12-04) | Look at the case |
| `unknown_chromosome` | A chromosome or contig name that matches neither the FASTA nor the assembly report | Three groups (examples looked up at NCBI, 2026-12-10). **Unlocalized and alternate-locus scaffolds of NCBI35 and NCBI36:** their assembly reports list them, but the references built from the 24 chromosomes don't hold them (section 5): `nstd2` on NCBI35 (`GCF_000001405.11`: 56 regions, 157 calls, e.g. `NT_077949.1`, `NT_078020.3`; the study fails), and remapped placements of `nstd37` on NCBI36 (20: `NT_113939.1`, unlocalized; `NT_113801.1`, `NT_113802.1`, alternate locus `c5_H2`). **The primary-assembly scaffolds GRCh38's chromosomes are built from,** which its report doesn't list (e.g. `NT_005334.17`, `HSCHR2_CTG1`, at `NC_000002.12:10001-16145119`, + strand, in NCBI's AGP): remapped placements of `nstd35` (GRCh38 522, GRCh38.p2 1,796). **Older versions of two GRCh37.p13 patches:** `NW_003871103.2` and `NW_004070864.1` are GRCh37.p10's; the p13 report has `.3` and `.2`, of other lengths (`nstd35`, 4 remapped records). Includes `Submitted artifact` placements on unplaced contigs (45,964), whose names are untested. | NCBI35/36: the pipeline's download (`genome_downloader.py --allow_refseq`) builds the FASTA from every row of the report, these scaffolds included: they resolve (sample-studies run, 2026-12-11; `nstd2` then meets `outside_contig`). NCBI34 (`nstd40`, 325 records on chromosomes 2 and 9): its report names those chromosomes `GPC_000000200.1` and `GPC_000000201.1`, which NCBI serves under the header `>gpp|GPC_000000200.1|`, so the FASTA name doesn't match the report. GRCh38 scaffolds: place their positions on the chromosome from NCBI's AGP (ticket 30). Patches: leave on the side list. Check contig names on an artifact study |
| `outside_contig` | A position beyond the end of its sequence | `nstd2` on NCBI35 (48 records, found 2026-12-11 once its unlocalized scaffolds resolve): each ends one base past its scaffold, as an outer end with no inner end (e.g. `nssv5280` at `NT_078109.1`:100865-217386 on a 217,385 bp scaffold). They are pieces of inversions that run across several unlocalized scaffolds: `nssv5280` continues at `NT_078110.2`:1-111858 and `NT_079575.1`:1-24361 (24,360 bp), and its submitted breakpoint is `nt_079575.1:24361`, past that scaffold's end. DGVa's GVF keeps these coordinates (`End_range=.,217386`). dbVar's NCBI35 VCFs have none of nstd2's 213 scaffold placements: its 39 regions and 126 calls on scaffolds are missing there, and its counts (7,419 regions, 10,824 calls) are ours on the chromosomes. Possible too with the GRCh37.p9/p13 naming mix-up | Decided 2026-12-11: an outer end exactly one base past the contig, with no inner end past it, is written at the contig's last base with `CIEND=.,1` and counted (`adjusted`, `outer_end_past_contig`; `docs/vcf-representation.md`, "Record rules", point 7). Any other position past the contig is still refused. Check the other NCBI35 studies' scaffold placements |
| `invalid_coordinates` | End before start (not an insertion), or start below 1 | Not seen yet | Look at the case |
| `invalid_confidence_interval` | A confidence interval that does not contain 0 | Not seen yet | Look at the case |
| `invalid_reference_base` | A FASTA character that isn't a base or an IUPAC code | Not seen yet | Look at the FASTA |
| `unmapped_value`, `duplicate_key` | A value with no key in `etc/vcf_keys.yaml`, or a key the writer sets itself | Only when new fields are added | Add the key (ticket 10 naming rules) |
| `invalid_breakend` | A breakend record that spans more than one base, or carries a sequence | A guard: the reader makes breakends only from single-base placements | Look at the case |
| `invalid_genotype` | No GT can be written: a species missing from `etc/ploidy.yaml`, an assembly with no taxonomy ID, or `Heterozygous` on a haploid sequence (ticket 17) | None in the sample studies since 2026-12-03: five diploid species were added (soybean, sorghum, horse, and DGVa's gorilla and dog taxonomy IDs), checked against every taxonomy with submitted placements | Add the species; look at the call |
| `invalid_copy_number` | A copy number that can't be written: not a number, per-allele values that don't match the ploidy, or a total copy number in a VCF with no sample column, where INFO CN only holds allele-specific copy numbers (VCF 4.4 section 5.6) (ticket 17) | None in the sample studies. The whole-database `samples` check lists every copy number that isn't one number | Look at the values; decide where a total copy number without a sample goes |
| `allele_copy_numbers_on_other_type` | Allele-specific copy numbers (`2,3`) on a type whose allele isn't `<CNV>`, `<DEL>` or `<DUP>`, or on a breakend or a sequence (ticket 17) | Not seen | Look at the case |
| `unknown_event_type` | An `EVENTTYPE` that VCF 4.4 doesn't reserve and dgva-extraction doesn't declare | A guard: the reader writes `TRA` and `COMPLEX` only | Declare it in `DECLARED_EVENT_TYPES` (`vcf_writer.py`), which writes its `##EVENTTYPE` line |

## 1b. Approximated: written, with less than DGVa could give

Decided in ticket 10 on 2026-11-20. Each is valid VCF 4.4; the exact type stays in `VC`.

| Case | Written as | Where it occurs | What would make it exact |
|---|---|---|---|
| `SVCLAIM` on `<DEL>`/`<DUP>` from `deletion`, `duplication`, `tandem duplication` or the mobile element deletions, which don't say whether the call claims abundance or adjacency | `SVCLAIM=D` (abundance), the default: most DGVa technologies (arrays, read depth) measure abundance | `nstd83`: 15 deletions; most studies | Derive it from the study metadata, for example the detection method (sequencing calls may be `J` or `DJ`), and from the supporting sequence links (ticket 20): evidence sequences that span the junction (traces, clones) point to `J` (asked for on 2026-12-04). A later ticket, if the gain is worth the cost. |
| Translocations with one placement (the partner breakpoint isn't a placement of the variant) | `<TRA>`, defined in the file, with `SVLEN=.` | `estd236` (74 of its 89 rows), `nstd83` (20 call placements and 10 regions), and other studies | None from the database: `VARIANT_MATE` is empty (ticket 20, 2026-12-04), and the only mates ever submitted are in a 2015 `estd192` file the 2018 reload replaced. Translocations given as two placements are written as breakend pairs since 2026-11-20. |
| Translocations given as two breakpoints with no breakpoint order | A breakend pair, `From` taken as the lower position (natural chromosome order, then position), as dbVar does. The orientation depends on that choice when the two strands differ. | `nstd115` (29,142 variants), `nstd107` (1,383), `nstd99` (1,077), and the `translocation` regions of `nstd106` (2,862) | The real breakpoint order; none is known. Decided 2026-11-20 (ticket 10, point 4). |
| Translocations given as two breakpoints with strand `not reported` or missing | Two `<TRA>` records linked by `EVENT`, `EVENTTYPE=TRA`: breakend notation can't say the orientation is unknown | About 2,150 intrachromosomal translocations: `nstd106` (1,211), `nstd107` (461), `nstd99` (475); a few dozen with one strand missing | The strands; none is known |
| Inversions and CNVs given as two single-base breakpoints on one chromosome | One record from the first breakpoint to the second; the second placement is on the side list (`merged_breakpoint`) | 140 variants in `nstd133` | Nothing, if the breakpoints are the variant's ends, as assumed |
| Complex chromosomal rearrangements given as one placement per breakpoint | One single breakend per breakpoint (`T.` or `.T` from `From`/`To` and the strand), linked by `EVENT`, `EVENTTYPE=COMPLEX` (declared in a `##EVENTTYPE` line). Which breakpoints are joined is not given. | 245 variants in `nstd133`, 2 to 114 breakpoints each | The pairing of the breakpoints; none is known |
| `complex chromosomal rearrangement`, `complex substitution`, `complex structural alteration` | `<COMPLEX_CHROMOSOMAL_REARRANGEMENT>`, `<COMPLEX_SUBSTITUTION>`, `<COMPLEX_STRUCTURAL_ALTERATION>`, defined in the file | `estd236`: 7 regions; others not counted | Nothing, unless a sequence is submitted (then written from it) |
| `sequence alteration` | `<SEQUENCE_ALTERATION>`, defined in the file | `estd3`: 29 calls, 29 regions (an earlier count of 25,193 `estd1` calls was wrong: those are copy number gains and losses) | Nothing, unless a sequence is submitted |
| Insertions placed on a range (stop after start) | `POS` = start − 1 and `END` = `POS`: the stop is dropped, with no side-list entry | `nstd35` on NCBI36: 128 of 191 insertions, stop 2 to 36 bases after start (found 2026-11-24 against dbVar, which writes `END` = stop). None of its 8,820 on NCBI35. Not counted elsewhere | Decide how to write the range (ticket 10): for example `END` = stop, or `CIPOS` over the range. Count the cases off-hours |
| `indel`, `delins` without a sequence | `<INDEL>`, `<DELINS>`, defined in the file | not counted | The sequence, where DGVa has one (sprint 4) |
| `copy-neutral loss of heterozygosity`, `loss of heterozygosity` | `<COPY_NEUTRAL_LOSS_OF_HETEROZYGOSITY>`, `<LOSS_OF_HETEROZYGOSITY>`, defined in the file. Copy-neutral LOH has the SO ID `-` in the database, so its `VC` is `SO:0001786` (`loss_of_heterozygosity`) from the allele table (`vcf-representation.md`, point 6). | Copy-neutral LOH: 34 calls, 26 regions (2026-11-20) | `VC` names loss of heterozygosity without the copy-neutral detail; the allele keeps it |

Their names follow the SO term (ticket 10, decided 2026-11-20).

## 1c. Written wrong: valid VCF that misstates the variant

None known. The variants with several submitted placements on one assembly (71,548 in 10 studies), found on
2026-11-20, were written as several records with the same ID, each a whole variant. Since ticket 10's point 4 they
are written as breakend pairs, single breakends, one spanning record, or records linked by `EVENT`; the remaining
approximations are in section 1b. Checked on the database on 2026-11-23 (`nstd106`, `nstd107`, `nstd133`): every
breakend dbVar writes with a known orientation matches ours (section 5). A whole-file comparison with dbVar,
matched on the accession (`estd208` on GRCh37 and NCBI36, `estd3` and `nstd35` on NCBI36, `estd1` and `nstd35` on
NCBI35, calls and regions), found the same chromosome, END and ALT for every record in both files, except the
`nstd35` insertions placed on a range (section 1b). POS is one lower in ours by design: symbolic alleles carry a
padding base (POS = start − 1), where dbVar writes POS = start; a variant starting at position 1 is at POS 1 in both.
dbVar's VCFs leave out `complex substitution` and `sequence alteration` (249 `estd3` records and 62 `nstd35`
records that ours has). dbVar fills `SVLEN` of insertions from `VARIANT_ATTRIBUTE.insertion_length` (section 4c);
since ticket 20 ours does too.

## 1d. Written, but the VCF fails vcf_validator (found 2026-11-23, ticket 13)

vcf_validator 0.10.2 reports duplicated breakends as an **error** (duplicated symbolic alleles are only a warning), so
these files would not pass EVA validation as they are. eva-sub-cli (2026-11-25) counts them as critical errors, and
`estd236`, `nstd106` and `nstd133` fail validation on them alone (section 1f). On the sample-studies run of
2026-12-16, `estd192`, `nstd106` and `nstd133` failed eva-sub-cli validation on them alone.

| Case | Studies | Fix |
|---|---|---|
| One rearrangement found in several samples: identical breakend records for different calls (one per sample) | `estd236` calls: 11 pairs (samples 1001/1002, 1959/1960, 256/286); `nstd133` calls: 1 pair (DGAP283/ROC6) | The per-sample VCFs agreed under ticket 10 (sprint 4) put each call in its own sample's file |
| The same translocation submitted twice in one sample, once from each side | `nstd106` calls: `nssv4024443` and `nssv4025978` (sample KWS2, region `nsv1158485`, t(5;18)) | None in the writer: a DGVa data duplicate. Decide whether to write one, or report it |
| The same deletion submitted twice in one sample at positions shifted along a repeat (`CAT`>`C` at p, `ATA`>`A` at p + 1). Since ticket 18 (2026-12-04) reference-verified deletions are written with their bases, and vcf_validator normalises them into one variant; as `<DEL>` they were apart | `nstd6` calls (NCBI35): 297, 967 and 110 errors in the three per-sample files. Its remapped calls inherit them: 10 of its 12 remappings calls files (2026-12-08) | Accepted for now (decided 2026-12-04). Option for later: normalise the two calls and merge them into one record, with both accessions in the ID column |
| Two rearrangements of one sample with the same breakpoints: different accessions, regions and submitter IDs, identical breakend records (COSMIC data) | `estd192` calls (GRCh37): 3 breakend pairs, e.g. `essv16607239` (COST16185_2) and `essv16608526` (COST16153) at 8:110142632/8:111680262, sample 749709; also samples 749717 and 1126084 | None in the writer: a DGVa data duplicate, as for `nstd106` above. Decide whether to write one, or report it |
| Two complex-rearrangement regions sharing a breakpoint: identical single breakends from different regions | `estd192` regions (GRCh37): 2 pairs, e.g. `esv3787295` and `esv3793439` (`.C` at 8:90744062); and 12:14905994 | As above |
| Two single breakends on either side of one break (`T.` at p, `.C` at p + 1, complex rearrangements) | `nstd133` regions: 79 pairs | None needed in the VCF, which is valid VCF 4.4: vcf_validator strips the base from both and compares `.` at p + 1 with `.` at p + 1. A vcf-validator fix |

## 1e. Written and valid, but not submittable through eva-sub-cli as it is (found 2026-11-24, ticket 13)

eva-sub-cli runs vcf_assembly_checker with `--require-genbank` and checks that the FASTA's sequences are INSDC
sequences. Seven submitted assemblies have **no GenBank counterpart**: every sequence in their assembly report has
GenBank accession `na`, and the report names no `GCA_` assembly.

| Assemblies | Study-assemblies | Studies | Submitted variants |
|---|---|---|---|
| NCBI34, NCBI35, NCBI36 (`GCF_000001405.10`–`.12`), MGSCv34, MGSCv36 (`GCF_000001635.13`, `.15`), Btau_4.0 (`GCF_000003205.2`), P_pygmaeus_2.0.2 (`GCF_000001545.3`) | 104 of 225 | 101 (90 with no other submitted assembly) | 11,180,454 of 44,156,767 |

With `--require-genbank`, the assembly check of `estd1` (NCBI35), `estd3` (NCBI36) and `nstd60` (Btau_4.0) checks 0
of their records; without it, every REF matches. Two more study-assemblies are on assemblies with no accession at all
(`Sscrofa3`, `Sorbi1`; 64,689 variants). Elsewhere, single sequences without a GenBank accession (usually the RefSeq
mitochondrion) are in 12 assembly reports, and 201 of MGSCv37's 506 sequences; not checked whether any is used.

Needs a migration decision (plan, decision D3 and roadmap item 23 "Non-GCA sequences"): submit these studies on
DGVa's remapped placements, accept non-INSDC sequences (sequence collections), or load them without eva-sub-cli's
INSDC checks.

## 1f. eva-sub-cli on the sample studies (2026-11-25, ticket 13)

eva-sub-cli (commit 2cd9731, native, no telemetry) was run on the GRCh37 and non-human sample VCFs, using the stub
metadata of section 4b: two analyses (calls, regions) and one pseudo-sample. The metadata checks, sample concordance
and assembly check (100% of records match) pass everywhere. Validation fails only on the duplicated breakends of
section 1d. Not run on NCBI35/36: see section 1e.

| Finding | Studies | Effect | Action |
|---|---|---|---|
| The metadata names `GCA_000001405.1` (GRCh37), but the INSDC check finds the FASTA compatible only with `GCA_000001405.6` | All GRCh37 | Warning (❗), doesn't fail validation | The FASTA is identical to `GCA_000001405.1` (92 sequences, all INSDC). Probably what the contig-alias service has loaded. Not checked further; ask the EVA team |
| "Reference and alternate alleles do not share the first nucleotide" on single breakends written as `.C` | `nstd133` regions: 820 | Non-critical warning | None: valid VCF 4.4 (a single breakend at the start of a break has the base after the `.`) |
| Duplicated `<DEL>` at the same position, from different samples' calls | `nstd106` calls: 11,000 (looks like the validator's cap) | Non-critical warning | The per-sample VCFs of ticket 10 (sprint 4) separate them |
| The INSDC check looks up each FASTA sequence one at a time (refget, then contig-alias), with no request timeout | Glycine (1,189 sequences) and Chlorocebus (2,004): still running after 50 min, stopped by our 3,000 s limit; `nstd37`: a connection timeout after 13 of 92 sequences (the report warns that results may be incomplete) | A full-assembly FASTA is slow, or never finishes | Submit a FASTA cut down to the sequences the VCFs use (`samtools faidx -r`): `estd237` (15 sequences) and `nstd114` (29) then pass in 59 s and 118 s, metadata assembly compatible. Report the missing timeout to eva-sub-cli |

## 2. Study fails in the reader (guards; none seen in the data)

| Case | Measured in sprint 2 | Check in the code |
|---|---|---|
| Placement method `conflict` (submitted method with a remap score) or an unknown method | 0 | `study_reader.placement_class()` |
| W2: a type with no SO term, a variant missing from `VARIANT_REGION`/`VARIANT_CALL`, a region with no assertion method, an assembly missing from `GENOME_ASSEMBLY` | 0 | `study_reader.py`, placement check (`_check_placement()`) |
| `CI_START`/`CI_STOP` with the wrong sign for the study (signed in `estd219`, unsigned elsewhere) | 0 | `study_reader.py` and `study_edge_cases.SIGNED_CI_STUDIES` |
| Both CI sets (`CIPOS*`/`CIEND*` and `CI_START`/`CI_STOP`) on one placement | 0 | `study_reader.py`, confidence intervals |
| Duplicated rows that disagree. The CI and allele tables have no primary key. | not counted | `study_reader.py`, one row per placement |
| A parent region in another study | 0 | `study_reader.py`, parent regions |
| A call with no experiment, with several, with one outside its study, or with one that is neither discovery nor genotyping (ticket 16) | not counted per call; the off-hours check found no calls on an unknown experiment | `study_reader.py`, call experiment |
| A validation by an experiment outside the study, or with no result (ticket 16) | not counted | `study_reader.py`, validations |
| Allele frequencies of one call that disagree. `ALLELE_FREQUENCY` has no primary key: 2 or 3 identical rows per call in 4 studies (ticket 18) | 0 (2026-12-04) | `info_fields.only()` |
| A mutation order both in the call's regions and on its placement, or two orders for one region (ticket 18) | not counted; `estd192` only has either | `study_reader.py`, mutation order |
| A repeat count that is neither `[unit]count` nor a number; region counts that aren't numbers; a motif with no count (ticket 18) | 0 on 2026-12-04: all call counts are `[unit]count` (3,066,107) or `[unit]count (ref)` (1,328,521) | `study_edge_cases.repeats()` |
| A region with two reference calls that disagree, a reference count that isn't `[unit]count (ref)`, or one that isn't among the region's counts (ticket 18) | not counted | `study_edge_cases.repeats()` |
| Several descriptions, submitted lengths, log2 values or support counts that disagree for one variant; `AC` or `AN` values that disagree beyond the known duplicate rows; a mutation order and a breakpoint order that differ for one region (ticket 20) | `checks --step annotations` (whole database, 2026-12-04): see section 4c | `info_fields.FIELDS` (MIN/MAX columns), `info_fields.only()`, `study_reader.py` mutation order |
| A submitted length or support count that isn't an integer, a log2 value that isn't a number, `is_low_quality` other than `1` (ticket 20) | 0 in the 0.1% sample of `insertion_length` (2026-12-04); not counted for the others | `info_fields.FIELDS` (parsers) |
| A supporting sequence type other than the five with a key (ticket 20) | 0: the 5 types of the 2026-12-04 profile | `study_lookups.SEQUENCE_LINK_KEYS` |

## 3. Not written; on the side list

| Reason code | Case | Where it occurs | What it needs |
|---|---|---|---|
| `no_start` | W3: submitted placement with no start | `estd236`: `esv4011099`, which has another placement that is written | Nothing: the DGVa JSON lists it (sprint 4) |
| `no_chromosome` | W3: a start but no chromosome or contig name | `estd240`: both variants | Find the chromosome, for example in the Exchange XML. Until then the study has an empty VCF. |
| `no_end` | No stop, outer stop or inner stop, on a type that isn't an insertion | not counted | Look at the cases |
| `duplicate_placement` | Identical placements of one accession, written once | `estd208`: 169 variants × 5 placements: 161 on NCBI36 (805 placements), 8 on GRCh37 (40). Checked 2026-11-23: NCBI36 161 written, 644 listed; GRCh37 8 written, 32 listed; both match dbVar | Nothing: listed so that the dropped copies are visible |
| `positioned_from_calls` | A translocation region with no placement of its own, positioned from its first supporting call. It is listed so that the derived position is visible. | `nstd83`: 10 regions | Written as `<TRA>` (section 1b); `BND` will need both calls' positions |
| `merged_breakpoint` | The second breakpoint of an inversion or CNV given as two single-base placements on one chromosome: written as the end of the record of the first | 140 variants in `nstd133` | Nothing: listed so that the merge is visible |
| `reference_allele_call` | An STR call that is its region's reference allele, `[ATT]8 (ref)`. As in the submitter's lobSTR VCFs, the reference count is not an ALT allele: the region writes it as `REFERENCE_REPEAT_COUNT` and leaves it out of its `<CNV:TR>` alleles (decided 2026-12-04, ticket 18). dbVar's GVF writes these calls as ordinary calls, told apart only by the alias (`chr11_32049_ref`) | `nstd128`: 1,328,521 calls, one per region | Nothing |
| `reference_allele_only` | An STR region whose only repeat count is the reference one: no variant allele | `nstd128`: not counted yet | Nothing |
| (study side list) `withdrawn`, `remapped_only`, `no_position_only`, `no_placement` | Variants in no VCF | 101,575 withdrawn; 976 remapped-only (`nstd35`); 751 with no position only; 112 with no placement (`estd180`, `nstd83`) | Nothing: the DGVa JSON lists them. Their remapped placements are in the remappings files (`docs/remappings.md`). |
| (remappings side list) `remap_failed` | A `Remap failed` placement: a remapping that gave no position, with its failure code (`Expanded`, `LowCov`, `NoAlign`, `IDNotInAssembly`, `Other`) | 179,821 placements in the whole database (plan step 1.4) | Nothing: listed on the side list of the target assembly's remappings file |
| (remappings side list) `refseq_copy` | A remapped (or `Remap failed`) placement stored a second time under the RefSeq accession of an assembly, identical in every value to one under its GenBank accession: kept once, under the GenBank accession | 147,202 placements in 72 study-assemblies (GRCh38.p2, GRCh37.p13; plan step 1.4) | Nothing |

## 4. Not read: silent losses until they are added

### 4a. Gap fields: done (sprint 4, ticket 18, 2026-12-04)

Read since ticket 18, with the rules in `docs/vcf-representation.md`:
- HGVS names (the placeholder `NOT_GIVEN` left out), placement rank on every record, cytobands, alt status;
- mutation order (placement and region link), submitted types where they differ from DGVa's, allele frequencies;
- call sequences (reference-verified deletions as alleles, the rest as `SUBMITTED_SEQUENCE`);
- repeat counts and motifs, with the reference count left out of the ALT alleles.

`dgva-extraction checks --step gaps` counts each field per study. The whole-database run of 2026-12-04 matches the gap
table where the table holds only submitted placements (repeat counts and motifs exactly). The other tables also hold
remapped placements or duplicate rows. A few small differences are unexplained: about 7 cytobands, 10 region mutation
orders and 79 k sequences, maybe withdrawn variants.

Not checked on real data: alt status (`nstd19`, mouse; no local reference). Still not read: `estd214`/`estd219` copy
numbers and allele frequencies from the load tables, which ticket 18 doesn't cover.

### 4b. Samples and genotypes, decided on 2026-11-19 and planned for sprint 4

Reading `VARIANT_CALL_SAMPLE`, `VARIANT_CALL_ZYGOSITY` and `VARIANT_CALL_COPY_NUMBER`, then:
- one VCF per sample;
- sampleset and `<study>_unspecified_samples` pseudo-samples;
- a call with several samples written in each of their files.

See `docs/vcf-representation.md`. `genotype.py` and `etc/ploidy.yaml` exist, but nothing calls them yet.

eva-sub-cli (2026-11-20) requires a sample on every analysis: the regions analysis, and the calls of a study with no
samples or samplesets, must list samples without a VCF column. A study with no sample at all needs a study-level
pseudo-sample in the metadata (done in ticket 19: `<study>_unspecified_samples` with no `sampleInVCF`). Pseudo-samples need `collection date` and `geographic location`
(`not provided` is accepted).

### 4b2. Experiments: done (sprint 4, ticket 16, 2026-12-03)

**Done (branch `sprint4-experiments`).** On the sample studies, the calls VCFs match the 2026-11-20 count of
analyses, each description's call count matches it, and the call totals are unchanged from sprint 3. No study failed
on the new guards. The reader reads each call's
experiment and validations, `extract` writes one calls VCF per discovery or genotyping description, and
`<study>.experiment_descriptions.tsv` lists the descriptions. The cases that fail the study are in section 2.
Decided (ticket 10, point 5):
- experiments with an identical description (type, method type, analysis type, detection method, platforms) are
  merged; each merged description has an ID and is described once in the metadata;
- one calls analysis per discovery (or genotyping) description and submitted assembly: 384 instead of 225 (one per
  study-assembly today), counted off-hours on 2026-11-20; 57 studies split, the largest `nstd37` (32);
- `VALIDATION_RESULT=<description ID>:<result>` for the 2,992,979 validation results. 730,293 calls have more than
  one result; 387,617 of them from several descriptions, and 109,238 with mixed results.

Needs `VARIANT_CALL_EXPERIMENT` (one experiment per call), `VARIANT_CALL_VALIDATION`, and the experiment tables.

### 4b3. Metadata JSON: what eva-sub-cli can't hold (sprint 4, ticket 19, 2026-12-04)

`dgva-extraction metadata` writes `<study>.metadata_losses.tsv` (study, section, item, detail) next to
`submission_metadata.json`. The DGVa JSON (`docs/dgva-json.md`) keeps the values these losses refer to, as
submitted. Rules: `docs/vcf-representation.md`, "Metadata JSON".

| Case | Studies | What the metadata does | DGVa JSON (ticket 21) |
|---|---|---|---|
| No contact at all | `estd235` | `metadata` fails (`MetadataError`) | Still open for eva-sub-cli. The DGVa JSON has no `contacts` (none in the database) |
| Contacts without a last name, email or affiliation | 15 (`nstd37`, `nstd75`, `nstd102` have no contact with both a last name and an email) | Kept, with empty names and affiliations ("partial contacts"); a missing email becomes `noreply@example.com`, which the schema's email format requires; listed | Done: `contacts`, as submitted |
| Email that isn't an address | 3 (`GLESSNER.chop.edu`) | `noreply@example.com`; listed | Done: `contacts[].email`, as submitted |
| Several study organisms | `estd118`, `nstd115`, `nstd144`, `nstd8`, `nstd82`, `nstd19` | One project `taxId`: the assemblies' shared taxonomy, or the one with the most VCF files; listed | Done: `study.organisms` |
| Study type and its description | all | Written in the project description only | Done: `study.studyType`, `study.studyTypeDescription` |
| Hold date | all (all past) | Not written | Done: `study.holdDate` |
| `experimentType` of methods with no fitting term (qPCR, PCR, MLPA, FISH, optical mapping…) and of mixed methods | many | `Curation`; listed. The method is in the analysis description | Done: `experiments[].methods`, `analyses`, `detections` |
| Regions analysis `experimentType` | all | `Curation`; listed | — |
| Subject phenotypes (`SUBJECT_PHENOTYPE`) | studies with phenotypes | Not written; listed | Done: `subjects[].phenotypes`, `phenotypeDescriptions` |
| DGVa samples in no VCF (no calls) | e.g. `nstd133` | Not written; listed | Done: `samples` (every DGVa sample) |
| RefSeq-only assemblies (section 1e) | 101 studies | Their VCFs are left out of the metadata; listed. A study with only such assemblies fails | Decision deferred (eva-sub-cli). The DGVa JSON doesn't depend on the assembly |
| Sample with no BioSample found (no `BioSD` link, Coriell ID not found or ambiguous) | most | A new `bioSampleObject`, ERC000011 `collection date` and `geographic location` set to `not provided` | — |

### 4c. Variant annotations: done (sprint 4, ticket 20, 2026-12-04)

Read since ticket 20. Keys and rules are in `docs/vcf-representation.md` ("Variant annotations").
`dgva-extraction checks --step annotations` counts each field per study. Whole database, 2026-12-04, 1,527 s; withdrawn
variants left out:

| Field | Variants or links | Studies | Key |
|---|---:|---|---|
| Submitter variant ID | 44,158,606 | all 206 | `SUBMITTER_VARIANT_ID` |
| Description | 6,863,763 | 53 (`nstd128` 2.66 M, `estd118` 1.69 M, `nstd82` 1.31 M) | `DESCRIPTION` |
| Submitted length (`insertion_length`) | 7,854,748 | 41 (`nstd112` 3.30 M, `estd59` 2.15 M, `estd22` 780 k) | `SUBMITTED_VARIANT_LENGTH`; `SVLEN` of insertions |
| Log2 value | 14,791 | `nstd84`, `nstd80` | `LOG2_RATIO` |
| Support count | 112,869 | 17 (`nstd21`, `nstd4`, `nstd48`…) | `SUPPORT_COUNT` |
| Low quality | 109,982 | `estd59` (105,631), `estd55` (4,351) | `LOW_QUALITY` |
| Clinical significance | 43,056 calls | 22 (`nstd37` 33,048) | `CLNSIG` |
| Origin | 311,941 calls (69,259 somatic: `estd192`, `nstd94`, `nstd11`, `nstd125`) | 30 (`nstd94` 177 k, `estd192` 68 k) | `VARIANT_ORIGIN`, `SOMATIC` |
| Phenotype links | 53,672 distinct on 35,338 calls (132,782 rows: `VARIANT_CALL_PHENOTYPE` repeats rows) | 28 | `PHENOTYPE` |
| Phenotype description | 56,109 calls | 11 (`estd222` 35,508) | `PHENOTYPE_DESCRIPTION` |
| External links | 539,836 on 528,625 calls, 2,971 flagged `INVALID` (`nstd37` 2,937, `nstd90` 30, `nstd101` 4) | 20 (`nstd6` 415 k dbSNP) | `EXTERNAL_LINKS` |
| Supporting sequence links | 595,916 on 456,135 calls, 2,932 flagged `INVALID` (`nstd6` 1,710, `nstd140` 730, `nstd11` 422, `nstd2` 44, `nstd1` 26) | 15 | one key per sequence type |
| Breakpoint order within a region | 103,054 calls in 6 studies; 947 informative (`nstd133` 921, `estd236` 26). Left out: `estd212`, `estd216`, `estd206` (72,972, the submitter ID's trailing number) and `nstd115` (29,142, single-call regions) | | `MUTATION_ORDER` (merged on 2026-12-05) |
| `AC`, `AN` | 37,561 calls each (duplicate rows removed) | `nstd137`, `nstd134`, `nstd126` | `AC`, `AN` |

No study fails on the new guards: no descriptions, attributes or `AC`/`AN` values disagree, and `VARIANT_ATTRIBUTE`
holds no attribute other than the four that are read.

**Empty, so nothing to write:** `VARIANT_EVENT`, `VARIANT_CALL_MODE_OF_INHERIT`, `VARIANT_MATE` (exact counts). No
load ever inserted into them (reference document, load analysis).

**Already read before ticket 20:** strand, and the `From`/`To` breakpoint order of placements (`VAR_PLAC_BREAKPOINT_ORDER`,
breakend pairs since 2026-11-20). Allele frequencies: ticket 18.

Still not written: the `estd214`/`estd219` copy numbers and allele frequencies from the load tables (section 4a).

## 5. Assumptions not yet checked on real data

| Assumption | Risk if wrong | How to check |
|---|---|---|
| An insertion's sequence goes before `start` (`POS` = start − 1), as convertGVFtoVCF assumes | Insertions off by one | Compare with the Exchange XML for a few insertions. dbVar doesn't settle it: it writes POS = start for every symbolic allele (`nstd35`, 2026-11-24) |
| The database sorts chromosome names like Python does (binary collation) | The translocation regions merged into the stream arrive out of order, and the writer stops (`OrderError`). Nothing is written wrong. | Passed on `nstd83` (translocation regions on 4 chromosomes, 2026-11-23); check again on a study with contig names |
| The reader's ordering keeps memory flat on large studies | Out-of-memory error, or slow runs | `estd214`: run time and peak memory (ticket 13.6). Peak memory was 42–72 MB on the 2026-11-23 runs (up to 89,618 placements). Some runs are slow for no visible reason: `estd236` once took 552 s (8 s otherwise), `nstd107` 314 s (19,646 placements) where `nstd106` took 30 s (89,618), and `estd208` (40 placements) 177 s once, all of it waiting on the database (0.13 s CPU), then 7.5 s. `nstd35` on NCBI36 (444 placements) is slow every time: 628 s, and 32 min before the connection dropped; `nstd35` on NCBI35 (17,640) takes 5 s |
| NCBI36 and NCBI35 studies are placed only on the 24 chromosomes. NCBI hosts no FASTA for these assemblies, so the references are fetched one chromosome at a time (ticket 13); their unlocalized scaffolds (88 and 86) and alternate loci aren't fetched | The study stops with an error naming the missing sequence. Nothing is written wrong | Held for all the sample studies: `estd3`, `estd208`, `nstd35`, `nstd37` (NCBI36) and `estd1`, `nstd35` (NCBI35), 2026-11-23 and 24. Not for `nstd2` (NCBI35) or `nstd37`'s remapped placements (NCBI36), refused on those scaffolds (`unknown_chromosome`, section 1). The pipeline's download builds the FASTA from every row of the report, scaffolds and alternate loci included |
| Sample and sampleset names hold only letters, digits, `.`, `_` and `-` (ticket 33) | A name with other characters (a space...) gets its file-name form as the `##SAMPLE` ID and its exact form in `SampleName`; nothing fails, but the ID differs from the column | All 10,535 names of the sample studies' run (2026-12-16) are plain. Count the others over the whole database (ticket 32) |
| Contig names of `Submitted artifact` placements resolve through the assembly report | `unknown_chromosome` refusals | An artifact study |
| Assembly names and versions: the FTP has GRCh37.p9 where the database has GRCh37.p13 | Wrong FASTA picked | The pipeline takes the assembly accession from the database (plan step 5.1) |
| Withdrawn accessions are dropped whichever study withdrew them, as the exporters do (W4) | A variant withdrawn from one study and valid in another is lost from both | Count accessions withdrawn by a study other than their own |

## 6. Sprint decisions that change what is extracted

| Decision | Status | Effect on the code |
|---|---|---|
| Sprint 3 decision 3: the 32,192 variants only in `VARIANT_STUDY_NEW` (`estd192`'s replaced COSMIC v55 release) | Left out (ticket 24, 2026-12-18) | Not read: every query that returns variants starts from `VARIANT_STUDY`, and `tests/test_sql.py` fails a query that reads `VARIANT_STUDY_NEW` or reads variants without `VARIANT_STUDY`. The same rule makes a renamed study's variants follow their `VARIANT_STUDY` row: the 425,697 calls loaded as `estd238` are read with `estd234` |
| Sprint 3 decision 4: the 2 live `estd214` chrY regions (`esv3818028`, `esv3817941`) | Open; recommended: treat as withdrawn | **Not implemented: the reader writes them today.** Needs an exclusion list if the recommendation is taken. |
| Ticket 10 points 1–3: VCF 4.4; `SVCLAIM` defaults to `D`; types with no VCF allele get one the file defines | Decided 2026-11-20 | Implemented; see section 1b |
| Ticket 10 points 4–5: variants with several placements (best placement keeps the accession, `EVENT` links the records, breakends for breakpoints); key names | Decided 2026-11-20 | Implemented, unit-tested; not yet run on the database (section 5). Allele names decided the same day. |
