-- Ticket 13.2: the records of one study on one assembly.
-- Every placement on the assembly that is not remapped and not in the no-position class, of every non-withdrawn
-- variant of the study. That includes the "conflict" and "other method" placements (none expected): the reader fails
-- the study if one appears, instead of converting it. Placements with no start or no chromosome are returned too; the
-- reader puts them on the side list (W3).
-- Types, SO terms, assertion methods and the assembly are left-joined so that a missing one (W2) reaches the reader,
-- which fails the study, instead of the row silently disappearing as in the legacy exporter.
-- One row per placement, parent region (LINKED_VARIANT) and validation (VARIANT_CALL_VALIDATION, ticket 16): a
-- placement with several parents or validations has several rows. The CIPOS*/CIEND* tables have no primary key, so a
-- duplicated CI row also repeats the placement; the reader checks that repeated rows agree. Rows of one placement are
-- consecutive.
-- A call's experiment (VARIANT_CALL_EXPERIMENT, ticket 16) decides its calls analysis. One per call is expected; a
-- call with none or several fails the study in the reader.
-- A call's samples and samplesets (ticket 17) decide its per-sample VCFs; its zygosity and copy number give GT and CN.
-- They are read with per-call subqueries (index probes), not joins: joining the four tables made Oracle choose a plan
-- that took 195 s instead of 15 s for nstd37. Each gives a count and one name (MIN); the calls with several samples
-- or samplesets are listed by study_multi_link_calls.sql. MIN and MAX of the zygosity and of the copy number differ
-- when a call has several values that disagree: the reader fails the study. The submitter IDs are cast to text, as in
-- study_call_samples.sql, so that numeric IDs match the sample list.
-- The gap fields (ticket 18) are per-placement (HGVS, rank, cytoband, alt status, mutation order), per-call (sequence,
-- repeat count) and per-region (repeat counts and motif) lookups, in tables with one row per key (primary key). They
-- are subqueries: as joins, nstd83 took 17 s instead of 1 s. ALLELE_FREQUENCY has no index, so a per-row lookup scans
-- it: study_allele_frequencies.sql reads it once per study. The mutation order of a call within each parent region
-- (LINKED_VARIANT_MUTATION_ORDER) varies with the parent row.
-- The variant annotations (ticket 20) are per-variant (submitter ID, description, attributes) and per-call
-- (clinical significance, origin, phenotype description) lookups through indexes on the accession. Clinical significance,
-- origin and phenotype description have one row per call (checked on 2026-12-04, whole tables): MIN only. The
-- description and the attributes have no key: MIN and MAX differ when a variant has values that disagree, and the
-- reader fails the study. Multi-valued and unindexed fields (phenotype links, external and sequence links, AC, AN, the
-- breakpoint order of a call within its region) are read once per study by their own queries.
-- Ordered in the database by chromosome name, start, accession and placement, so the writer can stream.
-- Binds: study (a study accession), assembly (an assembly accession).
SELECT
    p.variant_placement_id AS placement_id,
    vs.variant_accession AS accession,
    vs.region_or_call,
    COALESCE(rt.sequence_ontology_term, ct_type.sequence_ontology_term) AS so_term,
    so.sequence_ontology_id AS so_id,
    COALESCE(r.exchange_variant_region_type, c.exchange_variant_call_type) AS exchange_type,
    CASE WHEN r.variant_region_accession IS NULL AND c.variant_call_accession IS NULL THEN 0 ELSE 1 END
        AS in_type_table,
    am.assertion_method,
    CASE WHEN ga.assembly_accession IS NULL THEN 0 ELSE 1 END AS assembly_known,
    m.variant_placement_method AS placement_method,
    CASE WHEN rm.variant_placement_id IS NULL THEN 0 ELSE 1 END AS has_remap_score,
    NULLIF(p.chromosome_name, 'NOT_GIVEN') AS chromosome_name,
    ctg.contig_id,
    COALESCE(NULLIF(p.chromosome_name, 'NOT_GIVEN'), ctg.contig_id) AS chromosome,
    st.start_pos,
    sp.stop_pos,
    os.outer_start_pos,
    i_s.inner_start_pos,
    i_p.inner_stop_pos,
    op.outer_stop_pos,
    cs.ci_minus AS ci_start_minus,
    cs.ci_plus AS ci_start_plus,
    ce.ci_minus AS ci_stop_minus,
    ce.ci_plus AS ci_stop_plus,
    pl.ciposleft,
    pr.ciposright,
    el.ciendleft,
    er.ciendright,
    lv.variant_region_accession AS parent_accession,
    CASE WHEN ps.variant_study_id IS NULL THEN 0 ELSE 1 END AS parent_in_study,
    CASE WHEN pw.variant_accession IS NULL THEN 0 ELSE 1 END AS parent_withdrawn,
    vce.experiment_id AS call_experiment_id,
    val.validation_experiment_id,
    val.validation_result,
    (SELECT COUNT(*) FROM dgva.variant_call_sample x
     WHERE x.variant_call_accession = vs.variant_accession) AS sample_links,
    (SELECT MIN(CAST(sa.submitter_sample_id AS VARCHAR(4000))) FROM dgva.variant_call_sample x
         JOIN dgva.dgva_sample sa ON sa.sample_id = x.sample_id
     WHERE x.variant_call_accession = vs.variant_accession) AS sample_name,
    (SELECT COUNT(*) FROM dgva.variant_call_sampleset y
     WHERE y.variant_call_accession = vs.variant_accession) AS sampleset_links,
    (SELECT MIN(CAST(ss.submitter_sampleset_id AS VARCHAR(4000))) FROM dgva.variant_call_sampleset y
         JOIN dgva.dgva_sampleset ss ON ss.sampleset_id = y.sampleset_id
     WHERE y.variant_call_accession = vs.variant_accession) AS sampleset_name,
    (SELECT MIN(z.zygosity) FROM dgva.variant_call_zygosity z
     WHERE z.variant_call_accession = vs.variant_accession) AS zygosity,
    (SELECT MAX(z.zygosity) FROM dgva.variant_call_zygosity z
     WHERE z.variant_call_accession = vs.variant_accession) AS zygosity_max,
    (SELECT MIN(c.copy_number) FROM dgva.variant_call_copy_number c
     WHERE c.variant_call_accession = vs.variant_accession) AS copy_number,
    (SELECT MAX(c.copy_number) FROM dgva.variant_call_copy_number c
     WHERE c.variant_call_accession = vs.variant_accession) AS copy_number_max,
    COALESCE(r.submitter_variant_region_type, c.submitter_variant_call_type) AS submitted_type,
    (SELECT h.hgvs_name FROM dgva.variant_placement_hgvs h
     WHERE h.variant_placement_id = p.variant_placement_id) AS hgvs_name,
    (SELECT rk.placement_rank FROM dgva.var_plac_placement_rank rk
     WHERE rk.variant_placement_id = p.variant_placement_id) AS placement_rank,
    (SELECT cb.cytoband FROM dgva.variant_placement_cytoband cb
     WHERE cb.variant_placement_id = p.variant_placement_id) AS cytoband,
    (SELECT ast.alt_status FROM dgva.variant_placement_alt_status ast
     WHERE ast.variant_placement_id = p.variant_placement_id) AS alt_status,
    (SELECT mo.mutation_order FROM dgva.var_plac_mutation_order mo
     WHERE mo.variant_placement_id = p.variant_placement_id) AS placement_mutation_order,
    (SELECT sq.variant_call_seq FROM dgva.variant_call_sequence sq
     WHERE sq.variant_call_accession = vs.variant_accession) AS call_sequence,
    (SELECT rc.repeat_count FROM dgva.var_call_repeat_count rc
     WHERE rc.variant_call_accession = vs.variant_accession) AS call_repeat_count,
    (SELECT rrc.repeat_counts FROM dgva.var_reg_repeat_counts rrc
     WHERE rrc.variant_region_accession = vs.variant_accession) AS region_repeat_counts,
    (SELECT rrm.repeat_motif FROM dgva.var_reg_repeat_motif rrm
     WHERE rrm.variant_region_accession = vs.variant_accession) AS region_repeat_motif,
    -- nstd128: one call of each region is its reference count, written '[unit]count (ref)'. Two such calls in one
    -- region make MIN and MAX differ, which the reader refuses.
    (SELECT MIN(rrc_ref.repeat_count) FROM dgva.linked_variant lr
         JOIN dgva.var_call_repeat_count rrc_ref ON rrc_ref.variant_call_accession = lr.linked_variant_accession
     WHERE vs.region_or_call = 'region' AND lr.variant_region_accession = vs.variant_accession
         AND rrc_ref.repeat_count LIKE '%(ref)') AS region_reference_repeat_count,
    (SELECT MAX(rrc_ref.repeat_count) FROM dgva.linked_variant lr
         JOIN dgva.var_call_repeat_count rrc_ref ON rrc_ref.variant_call_accession = lr.linked_variant_accession
     WHERE vs.region_or_call = 'region' AND lr.variant_region_accession = vs.variant_accession
         AND rrc_ref.repeat_count LIKE '%(ref)') AS region_reference_repeat_count_max,
    lmo.mutation_order AS parent_mutation_order,
    vs.submitter_variant_id,
    (SELECT MIN(d.variant_description) FROM dgva.variant_description d
     WHERE d.variant_accession = vs.variant_accession) AS variant_description,
    (SELECT MAX(d.variant_description) FROM dgva.variant_description d
     WHERE d.variant_accession = vs.variant_accession) AS variant_description_max,
    (SELECT MIN(cl.clinical_significance) FROM dgva.variant_call_clin_signif cl
     WHERE cl.variant_call_accession = vs.variant_accession) AS clinical_significance,
    (SELECT MIN(o.variant_call_origin) FROM dgva.variant_call_origin o
     WHERE o.variant_call_accession = vs.variant_accession) AS variant_origin,
    (SELECT MIN(pd.variant_call_pheno_description) FROM dgva.variant_call_pheno_description pd
     WHERE pd.variant_call_accession = vs.variant_accession) AS phenotype_description,
    (SELECT MIN(a.variant_attribute_value) FROM dgva.variant_attribute a
     WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'insertion_length')
        AS submitted_length,
    (SELECT MAX(a.variant_attribute_value) FROM dgva.variant_attribute a
     WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'insertion_length')
        AS submitted_length_max,
    (SELECT MIN(a.variant_attribute_value) FROM dgva.variant_attribute a
     WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'log2_value') AS log2_ratio,
    (SELECT MAX(a.variant_attribute_value) FROM dgva.variant_attribute a
     WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'log2_value') AS log2_ratio_max,
    (SELECT MIN(a.variant_attribute_value) FROM dgva.variant_attribute a
     WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'support_count')
        AS support_count,
    (SELECT MAX(a.variant_attribute_value) FROM dgva.variant_attribute a
     WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'support_count')
        AS support_count_max,
    (SELECT MIN(a.variant_attribute_value) FROM dgva.variant_attribute a
     WHERE a.variant_accession = vs.variant_accession AND a.variant_attribute_name = 'is_low_quality')
        AS low_quality
FROM dgva.variant_study vs
    JOIN dgva.variant_placement p ON p.variant_study_id = vs.variant_study_id
    LEFT JOIN dgva.variant_placement_method m ON m.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_remap rm ON rm.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.genome_assembly ga ON ga.assembly_accession = p.assembly_accession
    LEFT JOIN dgva.variant_region r
        ON vs.region_or_call = 'region' AND r.variant_region_accession = vs.variant_accession
    LEFT JOIN dgva.variant_call c
        ON vs.region_or_call = 'call' AND c.variant_call_accession = vs.variant_accession
    LEFT JOIN dgva.variant_region_type_cv rt ON rt.exchange_variant_region_type = r.exchange_variant_region_type
    LEFT JOIN dgva.variant_call_type_cv ct_type ON ct_type.exchange_variant_call_type = c.exchange_variant_call_type
    LEFT JOIN dgva.sequence_ontology_cv so
        ON so.sequence_ontology_term = COALESCE(rt.sequence_ontology_term, ct_type.sequence_ontology_term)
    LEFT JOIN dgva.var_reg_assert_method am ON am.var_reg_assert_method_id = r.var_reg_assert_method_id
    LEFT JOIN dgva.variant_placement_contig ctg ON ctg.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_start st ON st.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_stop sp ON sp.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_outer_start os ON os.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_inner_start i_s ON i_s.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_inner_stop i_p ON i_p.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_outer_stop op ON op.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_ci_start cs ON cs.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_ci_stop ce ON ce.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_ciposleft pl ON pl.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_ciposright pr ON pr.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_ciendleft el ON el.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.variant_placement_ciendright er ON er.variant_placement_id = p.variant_placement_id
    LEFT JOIN dgva.linked_variant lv ON lv.linked_variant_accession = vs.variant_accession
    LEFT JOIN dgva.variant_study ps
        ON ps.variant_accession = lv.variant_region_accession AND ps.study_accession = vs.study_accession
    LEFT JOIN dgva.variant_withdrawn pw ON pw.variant_accession = lv.variant_region_accession
    LEFT JOIN dgva.linked_variant_mutation_order lmo ON lmo.linked_variant_id = lv.linked_variant_id
    LEFT JOIN dgva.variant_call_experiment vce
        ON vs.region_or_call = 'call' AND vce.variant_call_accession = vs.variant_accession
    LEFT JOIN dgva.variant_call_validation val
        ON vs.region_or_call = 'call' AND val.variant_call_accession = vs.variant_accession
WHERE vs.study_accession = :study
    AND p.assembly_accession = :assembly
    AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
    AND (m.variant_placement_method IS NULL
         OR (m.variant_placement_method NOT LIKE 'Remapped%'
             AND m.variant_placement_method NOT IN ('Remap failed', 'Submitted without placement on assembly',
                                                    'Submitted on non-INSDC assembly')))
ORDER BY
    COALESCE(NULLIF(p.chromosome_name, 'NOT_GIVEN'), ctg.contig_id),
    COALESCE(st.start_pos, os.outer_start_pos, i_s.inner_start_pos),
    vs.variant_accession,
    p.variant_placement_id,
    lv.variant_region_accession
