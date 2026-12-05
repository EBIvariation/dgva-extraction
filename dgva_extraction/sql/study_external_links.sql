-- Ticket 20: the external links of one study's calls (VARIANT_CALL_EXT_LINK -> EXTERNAL_LINK), merged into the records
-- by accession. Links flagged INVALID are kept (decided 2026-12-04) and counted by the reader. VARIANT_CALL_EXT_LINK has
-- no index on the call accession: one scan (540 k rows) per study, joined to the study's variants.
-- Binds: study (a study accession).
SELECT DISTINCT
    cl.variant_call_accession AS accession,
    e.external_db_name AS database_name,
    e.external_db_id AS database_id,
    COALESCE(e.invalid, 0) AS invalid
FROM dgva.variant_study vs
    JOIN dgva.variant_call_ext_link cl ON cl.variant_call_accession = vs.variant_accession
    JOIN dgva.external_link e ON e.external_link_id = cl.external_link_id
WHERE vs.study_accession = :study
    AND vs.region_or_call = 'call'
ORDER BY 1, 2, 3
