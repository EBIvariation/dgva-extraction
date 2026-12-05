-- Ticket 19: the study's PubMed IDs. Small table.
-- Binds: study (a study accession).
SELECT spp.pubmed_id
FROM dgva.study_pubmed_publication spp
WHERE spp.study_accession = :study
ORDER BY spp.pubmed_id
