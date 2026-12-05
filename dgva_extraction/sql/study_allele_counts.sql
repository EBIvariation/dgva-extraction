-- Ticket 20: the allele counts and numbers of one study's calls (ALLELE_COUNT, ALLELE_NUMBER), merged into the records
-- by accession. Neither table has a key or an index, and nstd134, nstd137 and nstd126 hold each row twice: one row per
-- call and distinct value is returned, so the reader fails a call whose duplicates disagree. Small tables (75 k rows,
-- 3 studies): one scan each per study.
-- Binds: study (a study accession).
SELECT DISTINCT
    ac.variant_call_accession AS accession,
    'AC' AS key_name,
    ac.allele_count AS value
FROM dgva.allele_count ac
    JOIN dgva.variant_study vs ON vs.variant_accession = ac.variant_call_accession
WHERE vs.study_accession = :study
    AND ac.allele_count IS NOT NULL
UNION
SELECT DISTINCT
    an.variant_call_accession,
    'AN',
    an.allele_number
FROM dgva.allele_number an
    JOIN dgva.variant_study vs ON vs.variant_accession = an.variant_call_accession
WHERE vs.study_accession = :study
    AND an.allele_number IS NOT NULL
