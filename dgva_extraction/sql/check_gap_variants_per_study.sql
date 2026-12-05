-- dgva-extraction checks, step "gaps" (ticket 18): for one study, how many of its calls and regions carry each
-- variant-level gap field. Allele frequencies are counted from study_allele_frequencies.sql (ALLELE_FREQUENCY has no
-- index, so a per-call probe would scan it).
-- The submitted type differs when it differs from DGVa's type beyond case, spaces, hyphens and underscores, as the
-- reader compares them (normalise_so_term).
-- One index probe per variant and table. Reads every variant of the study: run outside busy hours for the large
-- studies.
-- Binds: study (a study accession).
SELECT
    v.study_accession,
    SUM(CASE WHEN v.region_or_call = 'call' THEN 1 ELSE 0 END) AS calls,
    SUM(v.has_sequence) AS calls_with_sequence,
    SUM(v.has_call_repeat_count) AS calls_with_repeat_count,
    SUM(v.has_region_mutation_order) AS calls_with_mutation_order_in_a_region,
    SUM(CASE WHEN v.region_or_call = 'region' THEN 1 ELSE 0 END) AS regions,
    SUM(v.has_region_repeat_counts) AS regions_with_repeat_counts,
    SUM(v.has_region_repeat_motif) AS regions_with_repeat_motif,
    SUM(CASE WHEN v.submitted_type IS NOT NULL
             AND REPLACE(REPLACE(REPLACE(LOWER(TRIM(v.submitted_type)), ' ', ''), '-', ''), '_', '')
                 <> REPLACE(REPLACE(REPLACE(LOWER(TRIM(v.exchange_type)), ' ', ''), '-', ''), '_', '')
             THEN 1 ELSE 0 END) AS variants_with_different_submitted_type
FROM (
    SELECT
        vs.study_accession,
        vs.region_or_call,
        COALESCE(r.submitter_variant_region_type, c.submitter_variant_call_type) AS submitted_type,
        COALESCE(r.exchange_variant_region_type, c.exchange_variant_call_type) AS exchange_type,
        (SELECT COUNT(*) FROM dgva.variant_call_sequence sq
         WHERE sq.variant_call_accession = vs.variant_accession AND sq.variant_call_seq IS NOT NULL) AS has_sequence,
        (SELECT COUNT(*) FROM dgva.var_call_repeat_count rc
         WHERE rc.variant_call_accession = vs.variant_accession) AS has_call_repeat_count,
        (SELECT COUNT(*) FROM dgva.var_reg_repeat_counts rrc
         WHERE rrc.variant_region_accession = vs.variant_accession) AS has_region_repeat_counts,
        (SELECT COUNT(*) FROM dgva.var_reg_repeat_motif rrm
         WHERE rrm.variant_region_accession = vs.variant_accession) AS has_region_repeat_motif,
        CASE WHEN EXISTS (SELECT 1 FROM dgva.linked_variant lv
                              JOIN dgva.linked_variant_mutation_order lmo ON lmo.linked_variant_id = lv.linked_variant_id
                          WHERE lv.linked_variant_accession = vs.variant_accession) THEN 1 ELSE 0 END
            AS has_region_mutation_order
    FROM dgva.variant_study vs
        LEFT JOIN dgva.variant_region r
            ON vs.region_or_call = 'region' AND r.variant_region_accession = vs.variant_accession
        LEFT JOIN dgva.variant_call c
            ON vs.region_or_call = 'call' AND c.variant_call_accession = vs.variant_accession
    WHERE vs.study_accession = :study
        AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
) v
GROUP BY v.study_accession
