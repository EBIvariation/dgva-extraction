-- Ticket 19: phenotype descriptions of the study's samplesets (34 rows in the database), for their pseudo-samples.
-- Small tables.
-- Binds: study (a study accession).
SELECT pd.sampleset_id, pd.sampleset_pheno_description
FROM dgva.dgva_sampleset ss
    JOIN dgva.sampleset_pheno_description pd ON pd.sampleset_id = ss.sampleset_id
WHERE ss.study_accession = :study
ORDER BY pd.sampleset_id, pd.sampleset_pheno_description
