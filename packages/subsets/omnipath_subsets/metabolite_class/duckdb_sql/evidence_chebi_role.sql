-- The evidence of a `chebi_role_root` exclusion: the chemicals that ChEBI gives the role or
-- a role below it, as `chebi_role_carriers.sql` finds them. For the role "application"
-- (CHEBI:33232) these are drugs, pesticides, dyes, solvents, food additives and the like.
INSERT INTO mc_evidence
SELECT entity_key FROM mc_role_carrier;
