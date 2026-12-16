"""Entity queries: each runs a step file (omnipath_client/local/sql/queries), the same the
clients run."""

from __future__ import annotations

import json
import time
from typing import Any

from omnipath_api.queries.filters import EntitySearchCursor, normalize_filters


def _public_id(entity: dict[str, Any]) -> str:
    return f"{entity['canonicalIdentifierType']}|{entity['canonicalIdentifier']}"


class EntitiesQueries:
    """Entity search, details, evidence, groups and molecular context."""

    def resolve_entity_keys(
        self,
        tokens: list[str] | None,
        resources: list[str] | None = None,
    ) -> list[str]:
        values = [str(t) for t in (tokens or [])]
        if not any(v.strip() for v in values):
            return []
        return json.loads(self.run_query("resolve_keys", {"tokens": values}, resources))

    def search_entity_groups(self, *, strategy="chemical_connectivity", **kwargs):
        from omnipath_api.queries.services.groups import search_groups

        if strategy not in {"auto", "chemical_connectivity", "gene_reference"}:
            raise ValueError(f"Unknown grouping strategy: {strategy}")
        return search_groups(self, strategy=strategy, **kwargs)

    def search_connectivity_groups(self, **kwargs):
        return self.search_entity_groups(strategy="chemical_connectivity", **kwargs)

    def get_molecular_context(
        self,
        entity_id,
        resources=None,
        *,
        view="reference",
        isoform_identifier=None,
        limit=20,
        offset=0,
    ):
        """An entity's molecular context: the query molecular_context."""
        params = {
            "entity_id": str(entity_id),
            "view": view,
            "isoform_identifier": isoform_identifier,
            "limit": int(limit),
            "offset": int(offset),
        }
        text = self.run_query("molecular_context", params, resources)
        return json.loads(text) if text else None

    def get_entity_examples(self):
        from omnipath_api.queries.examples import get_examples

        return get_examples(self)

    def search_entities_api(
        self,
        query: str = "",
        filters: dict[str, Any] | None = None,
        resources: list[str] | None = None,
        limit: int = 20,
        cursor: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        """A page of matching entities: the query ``entity_search``, which the clients
        run too."""
        started = time.perf_counter()
        filters = normalize_filters(filters)
        phase = offset = key = None
        if cursor:
            cursor = EntitySearchCursor.model_validate(cursor).model_dump()
            phase, offset, key = cursor["phase"], cursor["offset"], cursor["queryKey"]
        tokens = list(filters["entity_ids"]) + list(filters["entity_pks"])
        params = {
            "query": query or "",
            "sources": list(filters["sources"]) or None,
            "entity_types": list(filters["entity_types"]) or None,
            "taxonomy_ids": [str(t) for t in filters["taxonomy_ids"]] or None,
            "reference_entity_keys": list(filters["reference_entity_keys"]) or None,
            "entity_ids": tokens or None,
            "limit": int(limit),
            "cursor_phase": phase,
            "cursor_offset": offset,
            "cursor_key": key,
        }
        result = json.loads(self.run_query("entity_search", params, resources))
        result["elapsed_ms"] = round((time.perf_counter() - started) * 1000, 2)
        return result

    def get_entities_by_pks(
        self,
        pks: list[str],
        resources: list[str] | None = None,
        *,
        slim: bool = False,
    ) -> dict[str, Any]:
        values = [str(v).strip() for v in pks if str(v).strip()]
        if not values:
            return {"entities": []}
        text = self.run_query("entities_by_keys", {"tokens": values, "slim": bool(slim)}, resources)
        return json.loads(text)

    def get_entities_by_public_ids(
        self, public_ids: list[str], resources: list[str] | None = None
    ) -> dict[str, Any]:
        return self.get_entities_by_pks(public_ids, resources)

    def get_entity_core(self, public_id, resources=None):
        text = self.run_query("entity_core", {"entity_key": str(public_id)}, resources)
        return json.loads(text) if text else None

    def get_entity_evidence(self, public_id, resources=None, limit=20, offset=0):
        text = self.run_query(
            "entity_evidence",
            {"entity_key": str(public_id), "limit": int(limit), "offset": int(offset)},
            resources,
        )
        return json.loads(text) if text else None

    def get_entity_relationships(self, public_id, resources=None, limit=50, offset=0):
        keys = public_id if isinstance(public_id, list) else [public_id]
        text = self.run_query(
            "entity_relationships",
            {"entity_keys": [str(k) for k in keys], "limit": int(limit), "offset": int(offset)},
            resources,
        )
        return json.loads(text)

    def get_entity_details(
        self, public_id: str, resources: list[str] | None = None
    ) -> dict[str, Any] | None:
        # Details are addressed solely by the exact entity key. Identifier and
        # alias discovery belongs to search, never to single-entity hydration.
        text = self.run_query("entity_details", {"entity_key": str(public_id)}, resources)
        if not text:
            return None
        details = json.loads(text)
        # The page holds the first page of relationships (entity_relationships with
        # its defaults): a client asking for it next reads nothing again.
        rows, total = details["relationships"], details["relationshipsTotal"]
        first = dict(
            relationships=rows,
            relationshipsTotal=total,
            nextCursor=str(len(rows)) if 0 < len(rows) < total else None,
        )
        self.remember_answer(
            "entity_relationships",
            {"entity_keys": [str(public_id)], "limit": 50, "offset": 0},
            resources,
            json.dumps(first, ensure_ascii=False, separators=(",", ":")),
        )
        return details

    def resolve_identifiers(
        self, identifiers: list[str], resources: list[str] | None = None
    ) -> dict[str, Any]:
        """The entities of identifiers, names or keys, and for each identifier given the
        public ids of the entities it resolved to. The query matches as entities_by_keys
        resolves (exact, case-insensitive); only when nothing resolves do the first
        identifiers fall back to search, each matching its own search results."""
        values = [str(v).strip() for v in identifiers if str(v).strip()]
        if not values:
            return {"matches": [], "entities": []}
        text = self.run_query(
            "entities_by_keys", {"tokens": values, "slim": False, "matches": True}, resources
        )
        resolved = json.loads(text)
        entities = resolved.get("entities") or []
        if entities:
            public_ids = {e["entityPk"]: _public_id(e) for e in entities}
            matches = [
                {
                    "identifier": m["identifier"],
                    # entities of the same canonical identifier share their public id
                    "entityIds": list(
                        dict.fromkeys(public_ids[k] for k in m["entityKeys"] if k in public_ids)
                    ),
                }
                for m in resolved.get("matches") or []
            ]
            return {"matches": matches, "entities": entities}
        unique: dict[str, dict[str, Any]] = {}
        matches = []
        for position, value in enumerate(values):
            hits = []
            if position < 20:
                hits = (
                    self.search_entities_api(query=value, limit=5, resources=resources).get(
                        "entities"
                    )
                    or []
                )
            for entity in hits:
                unique[entity["entityPk"]] = entity
            matches.append(
                {"identifier": value, "entityIds": list(dict.fromkeys(map(_public_id, hits)))}
            )
        return {"matches": matches, "entities": list(unique.values())}
