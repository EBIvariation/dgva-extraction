-- dgva-extraction checks, step "annotations" (ticket 20): how many of one study's calls have a breakpoint order within a parent
-- region (LINKED_VAR_BREAKPOINT_ORDER). The table is small (103 k rows): one join per study, 0.07 s for estd212.
-- Binds: study (a study accession).
SELECT
    COUNT(DISTINCT bo.linked_variant_accession) AS calls_with_breakpoint_order
FROM dgva.linked_var_breakpoint_order bo
    JOIN dgva.variant_study vs ON vs.variant_accession = bo.linked_variant_accession
WHERE vs.study_accession = :study
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = bo.linked_variant_accession)
