-- Ticket 17: the taxonomy ID of an assembly, for the ploidy of the genotypes (etc/ploidy.yaml). One row. Fast.
-- Binds: assembly (an assembly accession).
SELECT ga.assembly_taxonomy_id
FROM dgva.genome_assembly ga
WHERE ga.assembly_accession = :assembly
