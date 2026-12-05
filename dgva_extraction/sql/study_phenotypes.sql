-- Ticket 20: the phenotype links of one study's calls (VARIANT_CALL_PHENOTYPE -> PHENOTYPE_CV), merged into the records
-- by accession. Up to 77 per call (nstd37), so not a per-row subquery. Terms flagged INVALID in PHENOTYPE_CV are kept:
-- they are what the submitter gave. Probes the index on the call accession; 102 k rows for nstd37.
-- Binds: study (a study accession).
SELECT DISTINCT
    vp.variant_call_accession AS accession,
    p.phenotype_database_name AS database_name,
    p.phenotype_database_id AS database_id
FROM dgva.variant_study vs
    JOIN dgva.variant_call_phenotype vp ON vp.variant_call_accession = vs.variant_accession
    JOIN dgva.phenotype_cv p ON p.phenotype_cv_id = vp.phenotype_cv_id
WHERE vs.study_accession = :study
    AND vs.region_or_call = 'call'
ORDER BY 1, 2, 3
