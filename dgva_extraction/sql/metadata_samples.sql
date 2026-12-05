-- Ticket 19: the study's samples with their subject (sex, population, age, organism). DGVA_SAMPLE.BIOSAMPLE_ACCESSION
-- is empty everywhere (2026-12-04); BioSamples come from the sample links (metadata_sample_links.sql). One subject per
-- sample (SUBJECT_SAMPLE has one row per sample). Driven by the study index.
-- Binds: study (a study accession).
SELECT s.sample_id, CAST(s.submitter_sample_id AS VARCHAR(4000)) AS submitter_sample_id, s.biosample_accession,
       s.sample_cell_type, s.sample_cancer, s.sample_karyotype,
       su.submitter_subject_id, su.subject_taxonomy_id, oc.species_latin_name AS subject_species, su.subject_sex,
       su.subject_population, su.subject_age, su.subject_age_units
FROM dgva.dgva_sample s
    LEFT JOIN dgva.subject_sample ssu ON ssu.sample_id = s.sample_id
    LEFT JOIN dgva.dgva_subject su ON su.subject_id = ssu.subject_id
    LEFT JOIN dgva.organism_cv oc ON oc.taxonomy_id = su.subject_taxonomy_id
WHERE s.study_accession = :study
ORDER BY s.sample_id
