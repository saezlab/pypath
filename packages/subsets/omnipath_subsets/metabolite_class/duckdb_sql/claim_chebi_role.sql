-- Signal 2: the chemicals that ChEBI gives a role, or a role below it, as
-- `chebi_role_carriers.sql` finds them.
INSERT INTO mc_claim
SELECT entity_key, $metabolite_class, $priority, 'chebi'
FROM mc_role_carrier;
