-- Ticket 19: the study's contacts, for submitterDetails: the submitter first, then the first, senior and other
-- authors. Small table.
-- Binds: study (a study accession).
SELECT sc.study_contact_id, sc.contact_role, sc.first_name, sc.last_name, sc.contact_email, sc.contact_phone,
       sc.affiliation_name, sc.affiliation_address
FROM dgva.study_contact sc
WHERE sc.study_accession = :study
ORDER BY CASE sc.contact_role WHEN 'Submitter' THEN 1 WHEN 'First author' THEN 2 WHEN 'Senior author' THEN 3
         ELSE 4 END, sc.study_contact_id
