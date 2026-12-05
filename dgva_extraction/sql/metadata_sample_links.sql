-- Ticket 19: external links of the study's samples: BioSamples (BioSD, estd215 only), Coriell, EGA, JAX, GEO.
-- Binds: study (a study accession).
SELECT sel.sample_id, el.external_db_name, el.external_db_id
FROM dgva.dgva_sample s
    JOIN dgva.sample_ext_link sel ON sel.sample_id = s.sample_id
    JOIN dgva.external_link el ON el.external_link_id = sel.external_link_id
WHERE s.study_accession = :study
ORDER BY sel.sample_id, el.external_db_name, el.external_db_id
