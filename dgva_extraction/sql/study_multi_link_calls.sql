-- Ticket 17: every sample and sampleset of the calls of one study that have more than one of either (study_records.sql
-- gives one name per call). A name that is NULL is a link to a missing or unnamed sample: the reader fails the study.
-- Withdrawn variants left out. Driven by the study index, with one index probe per call.
-- Binds: study (a study accession).
SELECT vs.variant_accession AS accession, 'sample' AS link_type, x.sample_id AS link_id,
       CAST(sa.submitter_sample_id AS VARCHAR(4000)) AS name
FROM dgva.variant_study vs
    JOIN dgva.variant_call_sample x ON x.variant_call_accession = vs.variant_accession
    LEFT JOIN dgva.dgva_sample sa ON sa.sample_id = x.sample_id
WHERE vs.study_accession = :study
    AND vs.region_or_call = 'call'
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
    AND (SELECT COUNT(*) FROM dgva.variant_call_sample x2 WHERE x2.variant_call_accession = vs.variant_accession) > 1
UNION ALL
SELECT vs.variant_accession AS accession, 'sampleset' AS link_type, y.sampleset_id AS link_id,
       CAST(ss.submitter_sampleset_id AS VARCHAR(4000)) AS name
FROM dgva.variant_study vs
    JOIN dgva.variant_call_sampleset y ON y.variant_call_accession = vs.variant_accession
    LEFT JOIN dgva.dgva_sampleset ss ON ss.sampleset_id = y.sampleset_id
WHERE vs.study_accession = :study
    AND vs.region_or_call = 'call'
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
    AND (SELECT COUNT(*) FROM dgva.variant_call_sampleset y2 WHERE y2.variant_call_accession = vs.variant_accession) > 1
ORDER BY 1, 2, 4
