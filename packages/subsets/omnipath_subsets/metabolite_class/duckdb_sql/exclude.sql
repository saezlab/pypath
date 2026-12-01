-- One exclusion: take the claims of the `from` classes away from the molecules that the
-- evidence in `mc_evidence` marks, unless a claim of an `unless` class protects them.
--
-- Both the evidence and the protection spread across the connectivity group: a molecule is
-- marked when it or another chemical of its group has the evidence, and protected when it
-- or another member of its group holds a claim of an `unless` class. A molecule without a
-- structure key counts on its own. A molecule left without a claim gets no row, as one that
-- no source claims, unless another member of its group keeps a claim of a class in neither
-- list: then `assign.sql` makes it a variant of that class.

CREATE OR REPLACE TEMP TABLE mc_marked AS
WITH marked_group AS (
  SELECT DISTINCT g.group_key
  FROM mc_evidence e
  JOIN mc_grouped g USING (entity_key)
),
protected_group AS (
  SELECT DISTINCT g.group_key
  FROM mc_claim c
  JOIN mc_grouped g USING (entity_key)
  WHERE list_contains($unless, c.metabolite_class)
),
protected AS (
  SELECT entity_key FROM mc_claim WHERE list_contains($unless, metabolite_class)
  UNION
  SELECT g.entity_key FROM mc_grouped g JOIN protected_group USING (group_key)
),
marked AS (
  SELECT entity_key FROM mc_evidence
  UNION
  SELECT g.entity_key FROM mc_grouped g JOIN marked_group USING (group_key)
)
SELECT DISTINCT c.entity_key, c.metabolite_class
FROM mc_claim c
JOIN marked m USING (entity_key)
WHERE list_contains($from, c.metabolite_class)
  AND c.entity_key NOT IN (SELECT entity_key FROM protected);

INSERT INTO mc_excluded
SELECT entity_key, metabolite_class, $rule FROM mc_marked;

DELETE FROM mc_claim c
USING mc_marked m
WHERE m.entity_key = c.entity_key AND m.metabolite_class = c.metabolite_class;

DELETE FROM mc_evidence;
