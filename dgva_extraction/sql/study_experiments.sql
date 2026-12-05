-- Ticket 16: the experiments of one study with what describes them (type, method type, analysis type, detection
-- method, platform), one row per combination, and whether each has calls. The reader merges the identical ones into
-- descriptions (dgva_extraction.experiments), as the off-hours check does over the whole database
-- (check_experiment_descriptions.sql), so the description IDs are the same. Small tables. Fast.
-- Binds: study (a study accession).
SELECT
    e.study_accession,
    e.experiment_id,
    e.submitter_experiment_id,
    e.experiment_type,
    m.method_type,
    a.analysis_type,
    d.detection_method,
    pl.platform_name,
    CASE WHEN EXISTS (SELECT 1 FROM dgva.variant_call_experiment vce WHERE vce.experiment_id = e.experiment_id)
         THEN 1 ELSE 0 END AS has_calls
FROM dgva.dgva_experiment e
    LEFT JOIN dgva.experiment_method em ON em.experiment_id = e.experiment_id
    LEFT JOIN dgva.dgva_method m ON m.method_id = em.method_id
    LEFT JOIN dgva.experiment_analysis ea ON ea.experiment_id = e.experiment_id
    LEFT JOIN dgva.dgva_analysis a ON a.analysis_id = ea.analysis_id
    LEFT JOIN dgva.experiment_detection ed ON ed.experiment_id = e.experiment_id
    LEFT JOIN dgva.dgva_detection d ON d.detection_id = ed.detection_id
    LEFT JOIN dgva.experiment_platform ep ON ep.experiment_id = e.experiment_id
    LEFT JOIN dgva.dgva_platform pl ON pl.platform_id = ep.platform_id
WHERE e.study_accession = :study
ORDER BY e.experiment_id
