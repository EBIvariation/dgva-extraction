-- Ticket 18: the allele frequencies of one study's calls (ALLELE_FREQUENCY), merged into the records by accession.
-- The table has no primary key and no index, and holds duplicate rows (2 or 3 per call in nstd126, nstd134, nstd137 and
-- nstd144, always with the same value, checked on 2026-12-04): one row per call and distinct value is returned, so the
-- reader fails a call whose duplicates disagree. The table is small (137 k rows in 5 studies): one scan per study.
-- Binds: study (a study accession).
SELECT DISTINCT
    af.variant_call_accession AS accession,
    af.allele_frequency
FROM dgva.allele_frequency af
    JOIN dgva.variant_study vs ON vs.variant_accession = af.variant_call_accession
WHERE vs.study_accession = :study
    AND af.allele_frequency IS NOT NULL
