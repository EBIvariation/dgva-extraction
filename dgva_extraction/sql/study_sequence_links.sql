-- Ticket 20: the supporting sequence links of one study's calls (VAR_CALL_SUPPORT_EXT_LINK -> EXTERNAL_LINK), with
-- their sequence type (evidence_seq, support_seq, variant_seq, 5_inner_flank, 3_inner_flank), merged into the records
-- by accession; one INFO key per type. Links flagged INVALID are kept (decided 2026-12-04). No index on the call
-- accession: one scan (596 k rows) per study.
-- Binds: study (a study accession).
SELECT DISTINCT
    sl.variant_call_accession AS accession,
    sl.sequence_type,
    e.external_db_name AS database_name,
    e.external_db_id AS database_id,
    COALESCE(e.invalid, 0) AS invalid
FROM dgva.variant_study vs
    JOIN dgva.var_call_support_ext_link sl ON sl.variant_call_accession = vs.variant_accession
    JOIN dgva.external_link e ON e.external_link_id = sl.external_link_id
WHERE vs.study_accession = :study
    AND vs.region_or_call = 'call'
ORDER BY 1, 2, 3, 4
