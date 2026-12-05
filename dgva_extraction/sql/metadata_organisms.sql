-- Ticket 19: the study's organisms (6 studies have several), with their names. Small tables.
-- Binds: study (a study accession).
SELECT so.taxonomy_id, oc.species_latin_name
FROM dgva.study_organism so
    LEFT JOIN dgva.organism_cv oc ON oc.taxonomy_id = so.taxonomy_id
WHERE so.study_accession = :study
ORDER BY so.taxonomy_id
