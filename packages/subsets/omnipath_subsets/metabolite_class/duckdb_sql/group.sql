-- The structure key of each chemical, as release_entity gives it (the first resource in
-- name order that has one), read from the chemicals' rows only: the merged view would
-- aggregate every entity of the release. The exclusions and the assignment read it.
CREATE TEMP TABLE mc_grouped AS
SELECT entity_key, arg_min(group_connectivity, resource) AS group_key
FROM resource_entity
WHERE group_connectivity IS NOT NULL
  AND list_contains($entity_types, entity_type)
GROUP BY entity_key;
