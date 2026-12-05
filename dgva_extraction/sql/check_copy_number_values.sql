-- dgva-extraction checks, step "samples" (ticket 17): the distinct copy numbers of one study's calls, with their
-- number of calls. COPY_NUMBER is text: values that aren't one number (nstd37: '5,6') can't go in CN as they are.
-- Withdrawn variants left out. Reads every copy number of the study: run outside busy hours for the large studies.
-- Binds: study (a study accession).
SELECT vs.study_accession, cn.copy_number, COUNT(*) AS calls
FROM dgva.variant_study vs
    JOIN dgva.variant_call_copy_number cn ON cn.variant_call_accession = vs.variant_accession
WHERE vs.study_accession = :study
    AND vs.region_or_call = 'call'
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
GROUP BY vs.study_accession, cn.copy_number
ORDER BY cn.copy_number
