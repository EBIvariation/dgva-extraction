-- Ticket 19: links of the study's experiments: external database IDs (GEO, SRA, ENA, ArrayExpress, dbGaP, PubMed)
-- and URLs. None is a run accession: they are study, series or experiment IDs. Small tables.
-- Binds: study (a study accession).
SELECT e.experiment_id, el.external_db_name, el.external_db_id, CAST(NULL AS VARCHAR(4000)) AS url
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_ext_link x ON x.experiment_id = e.experiment_id
    JOIN dgva.external_link el ON el.external_link_id = x.external_link_id
WHERE e.study_accession = :study
UNION
SELECT e.experiment_id, CAST(NULL AS VARCHAR(4000)), CAST(NULL AS VARCHAR(4000)), elu.url
FROM dgva.dgva_experiment e
    JOIN dgva.experiment_link_url elu ON elu.experiment_id = e.experiment_id
WHERE e.study_accession = :study AND elu.url IS NOT NULL
ORDER BY 1, 2, 3, 4
