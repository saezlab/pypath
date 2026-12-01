-- The evidence of a `chembl_min_phase` exclusion: the chemicals of ChEMBL whose highest
-- clinical phase (`chembl:max_phase`) reaches the threshold. ChEMBL writes -1 for an
-- unknown phase and 0.5 for early phase 1, so a threshold of 1 leaves both out. A value
-- that is not a number is not evidence.
INSERT INTO mc_evidence
SELECT DISTINCT a.entity_key
FROM release_entity_annotation a
JOIN resource_entity c ON c.resource = a.resource AND c.entity_key = a.entity_key
WHERE a.resource = 'chembl'
  AND a.term = 'chembl:max_phase'
  AND TRY_CAST(a.value AS DOUBLE) >= $min_phase
  AND list_contains($entity_types, c.entity_type);
