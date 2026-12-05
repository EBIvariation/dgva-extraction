-- Ticket 20: the order of each of one study's calls within its parent region (LINKED_VAR_BREAKPOINT_ORDER), written in
-- MUTATION_ORDER (decided 2026-12-05). With each row, the call's submitter ID and the number of calls of its region, so
-- that the reader can leave out the orders that carry no information: in estd212, estd216 and estd206 every order is
-- the trailing number of the call's submitter ID ('variant_call_97' -> 97), and in nstd115 each region has one call.
-- The table is small (103 k rows): one join per study, 0.07 s for estd212.
-- Binds: study (a study accession).
SELECT
    bo.linked_variant_accession AS accession,
    bo.variant_region_accession AS parent_accession,
    bo.breakpoint_order,
    vs.submitter_variant_id,
    (SELECT COUNT(*) FROM dgva.linked_var_breakpoint_order other
     WHERE other.variant_region_accession = bo.variant_region_accession) AS calls_in_region
FROM dgva.linked_var_breakpoint_order bo
    JOIN dgva.variant_study vs ON vs.variant_accession = bo.linked_variant_accession
WHERE vs.study_accession = :study
