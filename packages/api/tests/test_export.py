"""Relation exports, as Parquet, of filters and entity or group keys."""

import io

import pyarrow.parquet as pq
from fastapi.testclient import TestClient

from served import served_queries
from omnipath_api.server import create_app
from omnipath_core.fixtures import write_resource


def entity(key, label, kind="protein", reference=None):
    return dict(
        entity_key=key,
        reference_entity_key=reference,
        label=label,
        entity_type=kind,
        namespace="uniprot",
        identifier=key.upper(),
        taxon="9606",
        identifiers=[dict(ns="genesymbol", id=label)],
    )


def client(tmp_path):
    relations = [
        dict(relation_key=f"r{i}", subject_entity_key="p1", object_entity_key="p2",
             subject_label="TP53", object_label="MDM2", predicate="interacts_with",
             category="interaction", sources=["a"], evidence_count=1)
        for i in range(3)
    ]  # fmt: skip
    write_resource(
        tmp_path / "resources/a/1",
        [entity("p1", "TP53", reference="entrez:7157"), entity("p2", "MDM2")],
        relations,
    )
    write_resource(tmp_path / "resources/b/1", [entity("p1", "TP53")])
    return TestClient(create_app(queries=served_queries(tmp_path)))


def rows(response):
    assert response.status_code == 200, response.text
    assert response.headers["content-type"] == "application/vnd.apache.parquet"
    return pq.read_table(io.BytesIO(response.content)).to_pylist()


def test_exports_are_parquet_and_support_unbounded_and_paged_slices(tmp_path):
    api = client(tmp_path)
    all_resp = api.post("/export", json={})
    all_rows = rows(all_resp)
    assert len(all_rows) == 3
    assert all_resp.headers["x-row-count"] == "3"
    assert all_resp.headers["x-has-more"] == "false"
    assert "x-next-cursor" not in all_resp.headers

    # A limit above the old 100k cap is accepted, while invalid limits/formats fail 422.
    over_100k = api.post("/export", json={"limit": 100_001})
    assert len(rows(over_100k)) == 3
    assert over_100k.headers["x-has-more"] == "false"
    assert api.post("/export", json={"limit": 0}).status_code == 422
    assert api.post("/export", json={"format": "csv"}).status_code == 422

    # Keyset paging via limit + X-Next-Cursor walks every row without gaps or duplicates.
    first = api.post("/export", json={"limit": 2})
    first_rows = rows(first)
    assert [r["relation_key"] for r in first_rows] == [r["relation_key"] for r in all_rows[:2]]
    assert first.headers["x-row-count"] == "2"
    assert first.headers["x-has-more"] == "true"
    cursor = first.headers["x-next-cursor"]
    assert cursor == first_rows[-1]["relation_key"]

    second = api.post("/export", json={"limit": 2, "cursor": cursor})
    second_rows = rows(second)
    assert [r["relation_key"] for r in second_rows] == [r["relation_key"] for r in all_rows[2:]]
    assert second.headers["x-row-count"] == "1"
    assert second.headers["x-has-more"] == "false"
    assert "x-next-cursor" not in second.headers

    # Exact-boundary limit reports has_more=false when no further rows exist.
    exact = api.post("/export", json={"limit": 3})
    assert len(rows(exact)) == 3
    assert exact.headers["x-has-more"] == "false"
    assert "x-next-cursor" not in exact.headers


def test_export_and_query_relations_chunk_past_chunk_size(tmp_path, monkeypatch):
    from omnipath_api.queries.services import export as export_service

    api = client(tmp_path)
    # Force chunking every 1 row to exercise multi-chunk ParquetWriter streaming.
    original = export_service.ExportQueries.export_relations_file

    def small_chunks(self, params, resources=None, *, limit=None, cursor=None, chunk_size=1):
        return original(self, params, resources, limit=limit, cursor=cursor, chunk_size=1)

    monkeypatch.setattr(export_service.ExportQueries, "export_relations_file", small_chunks)

    exported = api.post("/export", json={})
    export_rows = rows(exported)
    assert [r["relation_key"] for r in export_rows] == ["r0", "r1", "r2"]
    assert exported.headers["x-row-count"] == "3"
    assert exported.headers["x-has-more"] == "false"

    # Generic /query/relations endpoint also streams across chunks and emits pagination headers.
    queried = api.post("/query/relations", params={"format": "parquet"}, json={})
    assert [r["relation_key"] for r in rows(queried)] == ["r0", "r1", "r2"]
    assert queried.headers["x-row-count"] == "3"
    assert queried.headers["x-has-more"] == "false"

    paged = api.post(
        "/query/relations",
        params={"format": "parquet"},
        json={"max_relations": 2},
    )
    assert [r["relation_key"] for r in rows(paged)] == ["r0", "r1"]
    assert paged.headers["x-has-more"] == "true"
    assert paged.headers["x-next-cursor"] == "r1"

    rest = api.post(
        "/query/relations",
        params={"format": "parquet"},
        json={"after_relation_key": paged.headers["x-next-cursor"]},
    )
    assert [r["relation_key"] for r in rows(rest)] == ["r2"]
    assert rest.headers["x-has-more"] == "false"

    # Non-existent cursor key between existing keys and past the end both behave cleanly.
    mid = api.post("/export", json={"cursor": "r0z"})
    assert [r["relation_key"] for r in rows(mid)] == ["r1", "r2"]
    empty = api.post("/export", json={"cursor": "r9"})
    assert rows(empty) == []
    assert empty.headers["x-row-count"] == "0"
    assert empty.headers["x-has-more"] == "false"


def test_group_keys_select_their_members(tmp_path):
    api = client(tmp_path)
    engine = api.app.state.queries
    assert engine.resolve_entity_keys(["entity:p2"]) == ["p2"]
    assert engine.resolve_entity_keys(["gene:entrez:7157"]) == ["p1"]
    # a group key exports the relations of the group's members, like its entity keys
    by_key = rows(api.post("/export", json={"filters": {"entity_ids": ["entity:p2"]}}))
    assert len(by_key) == 3
