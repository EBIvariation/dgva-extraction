-- dgva-extraction checks, step "annotations" (ticket 20): for one study, how many of its calls and regions carry each
-- variant annotation read through an index on the accession (submitter ID, description, attributes,
-- clinical significance, origin, phenotype description). Variants whose description or attribute values disagree
-- (several rows) are counted: the reader fails them. Phenotype links, external and sequence links, AC and AN are
-- counted from their per-study queries (study_*.sql), and the breakpoint order within a region from
-- check_breakpoint_orders_per_study.sql: as a subquery here, through LINKED_VARIANT, it took 2.9 s for nstd102's 1,452
-- variants instead of 0.05 s (2026-12-04).
-- One index probe per variant and table. Reads every variant of the study: run outside busy hours for the large
-- studies.
-- Binds: study (a study accession).
SELECT
    v.study_accession,
    SUM(CASE WHEN v.region_or_call = 'call' THEN 1 ELSE 0 END) AS calls,
    SUM(CASE WHEN v.region_or_call = 'region' THEN 1 ELSE 0 END) AS regions,
    SUM(CASE WHEN v.submitter_variant_id IS NOT NULL THEN 1 ELSE 0 END) AS variants_with_submitter_id,
    SUM(CASE WHEN v.descriptions > 0 THEN 1 ELSE 0 END) AS variants_with_description,
    SUM(CASE WHEN v.descriptions > 1 THEN 1 ELSE 0 END) AS variants_with_disagreeing_descriptions,
    SUM(CASE WHEN v.submitted_lengths > 0 THEN 1 ELSE 0 END) AS variants_with_submitted_length,
    SUM(CASE WHEN v.log2_values > 0 THEN 1 ELSE 0 END) AS variants_with_log2_ratio,
    SUM(CASE WHEN v.support_counts > 0 THEN 1 ELSE 0 END) AS variants_with_support_count,
    SUM(CASE WHEN v.low_quality > 0 THEN 1 ELSE 0 END) AS variants_with_low_quality,
    SUM(CASE WHEN v.submitted_lengths > 1 OR v.log2_values > 1 OR v.support_counts > 1 THEN 1 ELSE 0 END)
        AS variants_with_disagreeing_attributes,
    SUM(CASE WHEN v.other_attributes > 0 THEN 1 ELSE 0 END) AS variants_with_other_attributes,
    SUM(CASE WHEN v.clinical_significances > 0 THEN 1 ELSE 0 END) AS calls_with_clinical_significance,
    SUM(CASE WHEN v.origins > 0 THEN 1 ELSE 0 END) AS calls_with_origin,
    SUM(CASE WHEN v.origin_somatic > 0 THEN 1 ELSE 0 END) AS calls_somatic,
    SUM(CASE WHEN v.phenotype_descriptions > 0 THEN 1 ELSE 0 END) AS calls_with_phenotype_description
FROM (
    SELECT
        vs.study_accession,
        vs.region_or_call,
        vs.submitter_variant_id,
        (SELECT COUNT(DISTINCT d.variant_description) FROM dgva.variant_description d
         WHERE d.variant_accession = vs.variant_accession) AS descriptions,
        (SELECT COUNT(DISTINCT a.variant_attribute_value) FROM dgva.variant_attribute a
         WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'insertion_length')
            AS submitted_lengths,
        (SELECT COUNT(DISTINCT a.variant_attribute_value) FROM dgva.variant_attribute a
         WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'log2_value') AS log2_values,
        (SELECT COUNT(DISTINCT a.variant_attribute_value) FROM dgva.variant_attribute a
         WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'support_count')
            AS support_counts,
        (SELECT COUNT(*) FROM dgva.variant_attribute a
         WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'is_low_quality')
            AS low_quality,
        (SELECT COUNT(*) FROM dgva.variant_attribute a
         WHERE a.variant_accession = vs.variant_accession
             AND a.variant_attribute_name NOT IN ('insertion_length', 'log2_value', 'support_count', 'is_low_quality'))
            AS other_attributes,
        (SELECT COUNT(*) FROM dgva.variant_call_clin_signif cl
         WHERE cl.variant_call_accession = vs.variant_accession) AS clinical_significances,
        (SELECT COUNT(*) FROM dgva.variant_call_origin o
         WHERE o.variant_call_accession = vs.variant_accession) AS origins,
        (SELECT COUNT(*) FROM dgva.variant_call_origin o
         WHERE o.variant_call_accession = vs.variant_accession AND LOWER(o.variant_call_origin) = 'somatic')
            AS origin_somatic,
        (SELECT COUNT(*) FROM dgva.variant_call_pheno_description pd
         WHERE pd.variant_call_accession = vs.variant_accession) AS phenotype_descriptions
    FROM dgva.variant_study vs
    WHERE vs.study_accession = :study
        AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
) v
GROUP BY v.study_accession
