-- Ticket 17: who the calls of one study belong to, which decides its per-sample VCFs (docs/vcf-representation.md,
-- "File layout"). One row per sample linked to a call; one per sampleset linked to a call that has no sample (its
-- pseudo-sample); and one 'unspecified' row counting the calls with neither. Withdrawn variants left out. Counts are
-- over every assembly of the study, so the list, and the names, are the same for each assembly.
-- Driven by the study index, but it reads every call link of the study: run outside busy hours for the large studies.
-- The text columns are cast to one type: Oracle refuses a UNION whose branches differ (ORA-01790).
-- Binds: study (a study accession).
SELECT 'sample' AS link_type, s.sample_id AS link_id, CAST(s.submitter_sample_id AS VARCHAR(4000)) AS submitter_id,
       CAST(s.biosample_accession AS VARCHAR(4000)) AS biosample_accession,
       COUNT(DISTINCT x.variant_call_accession) AS calls
FROM dgva.variant_study vs
    JOIN dgva.variant_call_sample x ON x.variant_call_accession = vs.variant_accession
    LEFT JOIN dgva.dgva_sample s ON s.sample_id = x.sample_id
WHERE vs.study_accession = :study
    AND vs.region_or_call = 'call'
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
GROUP BY s.sample_id, s.submitter_sample_id, s.biosample_accession
UNION ALL
SELECT 'sampleset' AS link_type, ss.sampleset_id AS link_id,
       CAST(ss.submitter_sampleset_id AS VARCHAR(4000)) AS submitter_id,
       CAST(NULL AS VARCHAR(4000)) AS biosample_accession, COUNT(DISTINCT y.variant_call_accession) AS calls
FROM dgva.variant_study vs
    JOIN dgva.variant_call_sampleset y ON y.variant_call_accession = vs.variant_accession
    LEFT JOIN dgva.dgva_sampleset ss ON ss.sampleset_id = y.sampleset_id
WHERE vs.study_accession = :study
    AND vs.region_or_call = 'call'
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_call_sample x WHERE x.variant_call_accession = vs.variant_accession)
GROUP BY ss.sampleset_id, ss.submitter_sampleset_id
UNION ALL
SELECT 'unspecified' AS link_type, CAST(NULL AS INTEGER) AS link_id, CAST(NULL AS VARCHAR(4000)) AS submitter_id,
       CAST(NULL AS VARCHAR(4000)) AS biosample_accession, COUNT(*) AS calls
FROM dgva.variant_study vs
WHERE vs.study_accession = :study
    AND vs.region_or_call = 'call'
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_call_sample x WHERE x.variant_call_accession = vs.variant_accession)
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_call_sampleset y WHERE y.variant_call_accession = vs.variant_accession)
ORDER BY 1, 3, 2
