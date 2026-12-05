-- dgva-extraction checks, step "gaps" (ticket 18): for one study, how many of its submitted placements (the ones
-- study_records.sql reads, on every assembly) carry each placement-level gap field.
-- One index probe per placement and table. Reads every placement of the study: run outside busy hours for the large
-- studies (estd214: 7 M placements).
-- Binds: study (a study accession).
SELECT
    pl.study_accession,
    COUNT(*) AS submitted_placements,
    SUM(pl.has_hgvs) AS placements_with_hgvs,
    SUM(pl.has_rank) AS placements_with_rank,
    SUM(pl.has_cytoband) AS placements_with_cytoband,
    SUM(pl.has_alt_status) AS placements_with_alt_status,
    SUM(pl.has_mutation_order) AS placements_with_mutation_order
FROM (
    SELECT
        vs.study_accession,
        (SELECT COUNT(*) FROM dgva.variant_placement_hgvs h
         WHERE h.variant_placement_id = p.variant_placement_id AND h.hgvs_name <> 'NOT_GIVEN') AS has_hgvs,
        (SELECT COUNT(*) FROM dgva.var_plac_placement_rank rk
         WHERE rk.variant_placement_id = p.variant_placement_id) AS has_rank,
        (SELECT COUNT(*) FROM dgva.variant_placement_cytoband cb
         WHERE cb.variant_placement_id = p.variant_placement_id) AS has_cytoband,
        (SELECT COUNT(*) FROM dgva.variant_placement_alt_status ast
         WHERE ast.variant_placement_id = p.variant_placement_id) AS has_alt_status,
        (SELECT COUNT(*) FROM dgva.var_plac_mutation_order mo
         WHERE mo.variant_placement_id = p.variant_placement_id) AS has_mutation_order
    FROM dgva.variant_study vs
        JOIN dgva.variant_placement p ON p.variant_study_id = vs.variant_study_id
        LEFT JOIN dgva.variant_placement_method m ON m.variant_placement_id = p.variant_placement_id
    WHERE vs.study_accession = :study
        AND NOT EXISTS (SELECT 1 FROM dgva.variant_withdrawn w WHERE w.variant_accession = vs.variant_accession)
        AND (m.variant_placement_method IS NULL
             OR (m.variant_placement_method NOT LIKE 'Remapped%'
                 AND m.variant_placement_method NOT IN ('Remap failed', 'Submitted without placement on assembly',
                                                        'Submitted on non-INSDC assembly')))
) pl
GROUP BY pl.study_accession
