-- Ticket 19: the study's samplesets, for their pseudo-samples: name, size, type, sex, population, description, organism.
-- Phenotype descriptions: metadata_sampleset_phenotypes.sql. Small tables.
-- Binds: study (a study accession).
SELECT ss.sampleset_id, CAST(ss.submitter_sampleset_id AS VARCHAR(4000)) AS submitter_sampleset_id, ss.sampleset_name,
       ss.sampleset_size, ss.sampleset_type, ss.sampleset_sex, ss.sampleset_population, ss.sampleset_description,
       (SELECT MIN(so.sampleset_taxonomy_id) FROM dgva.sampleset_organism so
        WHERE so.sampleset_id = ss.sampleset_id) AS taxonomy_id,
       (SELECT COUNT(DISTINCT so.sampleset_taxonomy_id) FROM dgva.sampleset_organism so
        WHERE so.sampleset_id = ss.sampleset_id) AS taxonomy_count
FROM dgva.dgva_sampleset ss
WHERE ss.study_accession = :study
ORDER BY ss.sampleset_id
