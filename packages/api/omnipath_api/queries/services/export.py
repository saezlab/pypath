"""Relation exports (the step file relations) and the relation queries' parameters."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import tempfile
from typing import Any


# Chunk size for streaming relation exports so DuckDB and Python memory stay bounded
# regardless of total result size.
RELATION_EXPORT_CHUNK_SIZE = 100_000
# Backwards-compatible alias for older callers and contract consumers.
RELATION_EXPORT_LIMIT = RELATION_EXPORT_CHUNK_SIZE
PARQUET = "application/vnd.apache.parquet"


@dataclass(frozen=True)
class ExportResult:
    """A written Parquet export file and its pagination metadata."""

    path: Path
    content_type: str
    row_count: int
    has_more: bool
    next_cursor: str | None


def relation_params(filters):
    """A request's relation filters (normalized) as the parameters of the relation
    queries."""
    from omnipath_api.queries.filters import normalize_filters

    f = normalize_filters(filters)
    lists = (
        "reference_entity_keys",
        "sources",
        "predicates",
        "relation_categories",
        "taxonomy_ids",
        "interaction_types",
        "entity_types",
        "partner_types",
        "signs",
        "object_aspect_qualifier",
        "object_direction_qualifier",
        "causal_mechanism_qualifier",
        "protein_entity_keys",
        "transcript_entity_keys",
        "isoform_identifiers",
        "scope_entity_ids",
        "metabolite_classes",
    )
    params = {name: (list(f.get(name) or []) or None) for name in lists}
    tokens = list(f.get("entity_ids") or []) + list(f.get("entity_pks") or [])
    params.update(
        entities=tokens or None,
        gene_mode=f.get("gene_mode") or "any",
        scope_endpoint_mode=f.get("scope_endpoint_mode") or "any",
        molecular_endpoint_mode=f.get("molecular_endpoint_mode") or "any",
        is_directed=f.get("is_directed"),
        sign=f.get("sign"),
        min_evidence_count=f.get("min_evidence_count"),
    )
    # Qualifier values as stored (Biolink enumerations); an unknown one is an error.
    from omnipath_core.biolink import annotation_value

    for term in (
        "object_aspect_qualifier",
        "object_direction_qualifier",
        "causal_mechanism_qualifier",
    ):
        if params[term] is not None:
            params[term] = [annotation_value(term, value) for value in params[term]]
    if params["signs"] is not None:
        params["signs"] = [int(s) for s in params["signs"]]
    if params["taxonomy_ids"] is not None:
        params["taxonomy_ids"] = [str(t) for t in params["taxonomy_ids"]]
    return params


class ExportQueries:
    """Relation exports as Parquet."""

    def export_relations_file(
        self,
        params: dict[str, Any],
        resources: list[str] | None = None,
        *,
        limit: int | None = None,
        cursor: str | None = None,
        chunk_size: int = RELATION_EXPORT_CHUNK_SIZE,
    ) -> ExportResult:
        """Write a filtered ``relations`` query as Parquet in bounded chunks, returning
        the temp file path and cursor metadata. The caller owns unlinking ``path``."""
        import pyarrow.parquet as pq

        if limit is not None and limit < 1:
            raise ValueError("limit must be at least 1")
        if chunk_size < 1:
            raise ValueError("chunk_size must be at least 1")

        base_params = {
            k: v for k, v in params.items() if k not in ("max_relations", "after_relation_key")
        }
        tmp = tempfile.NamedTemporaryFile(
            prefix="omnipath_export_", suffix=".parquet", delete=False
        )
        tmp_path = Path(tmp.name)
        tmp.close()

        writer: pq.ParquetWriter | None = None
        total_written = 0
        after_key = cursor
        last_key: str | None = None
        has_more = False

        try:
            while True:
                take = chunk_size if limit is None else min(limit - total_written, chunk_size)
                chunk = self.run_query(
                    "relations",
                    {
                        **base_params,
                        "after_relation_key": after_key,
                        "max_relations": int(take) + 1,
                    },
                    resources,
                    output="table",
                )
                more_in_source = chunk.num_rows > take
                batch = chunk.slice(0, take) if more_in_source else chunk

                if writer is None:
                    writer = pq.ParquetWriter(tmp_path, batch.schema, compression="zstd")
                if batch.num_rows > 0:
                    writer.write_table(batch)
                    total_written += batch.num_rows
                    last_key = batch["relation_key"][batch.num_rows - 1].as_py()
                    after_key = last_key

                if not more_in_source:
                    has_more = False
                    break
                if limit is not None and total_written >= limit:
                    has_more = True
                    break

            if writer is not None:
                writer.close()
                writer = None
        except Exception:
            if writer is not None:
                writer.close()
            tmp_path.unlink(missing_ok=True)
            raise

        return ExportResult(
            path=tmp_path,
            content_type=PARQUET,
            row_count=total_written,
            has_more=has_more,
            next_cursor=last_key if has_more else None,
        )

    def export_slice_file(
        self,
        filters: dict[str, Any] | None = None,
        resources: list[str] | None = None,
        limit: int | None = None,
        *,
        cursor: str | None = None,
        chunk_size: int = RELATION_EXPORT_CHUNK_SIZE,
    ) -> ExportResult:
        """A filtered relation slice written to a temporary Parquet file in chunks."""
        return self.export_relations_file(
            relation_params(filters),
            resources,
            limit=limit,
            cursor=cursor,
            chunk_size=chunk_size,
        )

    def export_slice(
        self,
        filters: dict[str, Any] | None = None,
        resources: list[str] | None = None,
        limit: int | None = None,
        *,
        cursor: str | None = None,
        chunk_size: int = RELATION_EXPORT_CHUNK_SIZE,
    ) -> tuple[bytes, str]:
        """A filtered relation slice as Parquet bytes, with its annotations and evidence:
        the query ``relations``, which the clients run too."""
        result = self.export_slice_file(
            filters=filters,
            resources=resources,
            limit=limit,
            cursor=cursor,
            chunk_size=chunk_size,
        )
        try:
            return result.path.read_bytes(), result.content_type
        finally:
            result.path.unlink(missing_ok=True)
