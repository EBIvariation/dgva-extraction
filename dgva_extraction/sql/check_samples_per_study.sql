-- dgva-extraction checks, step "samples" (ticket 17): for one study, how its calls link to samples and samplesets,
-- which decides how many per-sample VCFs it gets, and whether a call ever has several samples, samplesets,
-- zygosities or copy numbers (the reader expects one zygosity and one copy number per call).
-- One index probe per call and link table. Reads every call of the study: run outside busy hours for the large
-- studies (estd214: 6.9 M calls).
-- Binds: study (a study accession).
SELECT
    calls.study_accession,
    COUNT(*) AS calls,
    SUM(CASE WHEN calls.n_samples > 0 THEN 1 ELSE 0 END) AS calls_with_sample,
    SUM(CASE WHEN calls.n_samples > 1 THEN 1 ELSE 0 END) AS calls_with_several_samples,
    MAX(calls.n_samples) AS max_samples_per_call,
    SUM(CASE WHEN calls.n_samples = 0 AND calls.n_samplesets > 0 THEN 1 ELSE 0 END) AS calls_with_sampleset_only,
    SUM(CASE WHEN calls.n_samples > 0 AND calls.n_samplesets > 0 THEN 1 ELSE 0 END) AS calls_with_both,
    SUM(CASE WHEN calls.n_samplesets > 1 THEN 1 ELSE 0 END) AS calls_with_several_samplesets,
    SUM(CASE WHEN calls.n_samples = 0 AND calls.n_samplesets = 0 THEN 1 ELSE 0 END) AS calls_with_neither,
    SUM(CASE WHEN calls.n_zygosities > 0 THEN 1 ELSE 0 END) AS calls_with_zygosity,
    SUM(CASE WHEN calls.n_zygosities > 1 THEN 1 ELSE 0 END) AS calls_with_several_zygosities,
    SUM(CASE WHEN calls.n_copy_numbers > 0 THEN 1 ELSE 0 END) AS calls_with_copy_number,
    SUM(CASE WHEN calls.n_copy_numbers > 1 THEN 1 ELSE 0 END) AS calls_with_several_copy_numbers
FROM (
    SELECT
        vs.study_accession,
        (SELECT COUNT(*) FROM dgva.variant_call_sample x
         WHERE x.variant_call_accession = vs.variant_accession) AS n_samples,
        (SELECT COUNT(*) FROM dgva.variant_call_sampleset y
         WHERE y.variant_call_accession = vs.variant_accession) AS n_samplesets,
        (SELECT COUNT(*) FROM dgva.variant_call_zygosity z
         WHERE z.variant_call_accession = vs.variant_accession) AS n_zygosities,
        (SELECT COUNT(*) FROM dgva.variant_call_copy_number c
         WHERE c.variant_call_accession = vs.variant_accession) AS n_copy_numbers
    FROM dgva.variant_study vs
    WHERE vs.study_accession = :study
        AND vs.region_or_call = 'call'
        AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
) calls
GROUP BY calls.study_accession
