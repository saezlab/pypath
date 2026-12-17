"""The hosted API as a client: ``search``, ``relations`` and ``entity`` without a download.

``connect()`` without a data directory returns an ``ApiClient``. It answers like the
local ``Client`` (the same columns, rows and JSON, from the API serving the same
release database) but runs no SQL of its own: ``sql()`` needs a local installation
(``init()``, then ``connect(data_dir)``).
"""

from __future__ import annotations

from collections.abc import Sequence
from copy import deepcopy
import os
from typing import Any
from urllib.parse import quote

import itertools
import json
from pathlib import Path
import tempfile

import duckdb
import httpx

from . import steps
from .contracts import CONTRACT, validate_catalog, validate_url
from .errors import ClientError

DEFAULT_API_URL = "https://omnipath-metabo-dev.schaul.click/api"
RELATION_EXPORT_CHUNK_SIZE: int = CONTRACT.get(
    "relation_export_chunk_size", CONTRACT["relation_export_limit"]
)
RELATION_EXPORT_LIMIT: int = CONTRACT["relation_export_limit"]
# The local search's columns and their types.
_answers = itertools.count()
_SCALARS = {"gene_mode", "molecular_endpoint_mode", "is_directed", "sign", "min_evidence_count"}


# The filters of GET /sets/metsigdb (and its set listing), which the API validates.
_METSIGDB_SET_FILTERS = (
    "resource",
    "set_type",
    "set_sub_type",
    "organism",
    "set",
    "limit",
    "offset",
    "total",
)
_METSIGDB_FILTERS = (
    *_METSIGDB_SET_FILTERS,
    "entity",
    "metabolite_structure_key",
    "exclude_metabolites",
    "fields",
    "group",
)
# The filters of GET /sets/exclusion-metabolites and of its report.
_EXCLUSION_FILTERS = (
    "exclusion_class",
    "assignment_source",
    "origin",
    "match_kind",
    "entity",
    "fields",
    "limit",
    "offset",
    "total",
)
_EXCLUSION_REPORT_FILTERS = ("kind", "exclusion_class", "limit", "offset", "total")


def _parameters(query: str) -> list[str]:
    """The parameters of one of the shared queries (sql/queries/<name>.sql): the filters
    it takes, in both modes."""
    try:
        return sorted(set(steps.load(query).params) - {"resources"})
    except KeyError:
        raise ClientError(f"No shared query {query}") from None


def _value(name: str, value: Any) -> Any:
    if name in _SCALARS or value is None:
        return value
    if isinstance(value, (str, int)) and not isinstance(value, bool):
        return [value]
    return list(value)


class ApiClient:
    """The hosted API's answers for one release; use as a context manager.

    ``search``, ``relations`` and ``entity`` return what the local client returns, as
    DuckDB relations (search, relations) and a dict (entity). Nothing is downloaded but
    the answers; for SQL, install the resources (``init()``) and ``connect(data_dir)``.
    """

    def __init__(
        self,
        api_url: str | None = None,
        *,
        release: str = "latest",
        timeout: float = 120,
        memory_limit: str = "2GB",
        threads: int | None = None,
        http_client: httpx.Client | None = None,
    ) -> None:
        if not isinstance(release, str) or not release.strip():
            raise ValueError("release must not be empty")
        self.api_url = validate_url(
            api_url or os.environ.get("OMNIPATH_API_URL") or DEFAULT_API_URL
        ).rstrip("/")
        self._release = release
        self._http = http_client or httpx.Client(timeout=timeout, follow_redirects=True)
        self._own_http = http_client is None
        # Answers become relations of an in-memory database, as local ones are.
        self._db = duckdb.connect()
        self._db.execute("SET memory_limit = ?", [memory_limit])
        if threads is not None:
            self._db.execute("SET threads = ?", [threads])
        self._closed = False
        self._filters_of: dict[str, list[str]] = {}

    @property
    def release(self) -> str:
        """The release asked for (``latest``: the newest release the API serves)."""
        return self._release

    @property
    def mode(self) -> str:
        return "api"

    def _ensure_open(self) -> None:
        if self._closed:
            raise ClientError("Client is closed")

    def _request(self, method: str, path: str, **kwargs: Any) -> httpx.Response:
        self._ensure_open()
        params = {**kwargs.pop("params", {}), "release": self._release}
        try:
            response = self._http.request(method, f"{self.api_url}{path}", params=params, **kwargs)
        except httpx.HTTPError as exc:
            raise ClientError(f"The API at {self.api_url} is unreachable: {exc}") from exc
        if response.status_code in (400, 422):
            raise ValueError(_detail(response))
        if response.status_code == 503 and path.startswith("/sets/"):
            raise ClientError(_detail(response))
        if response.status_code == 404 and path.startswith("/entities/"):
            return response
        if response.status_code >= 400:
            raise ClientError(f"{method} {path}: HTTP {response.status_code}: {_detail(response)}")
        return response

    def _filters(self, macro: str, internal: set[str], filters: dict[str, Any]) -> dict[str, Any]:
        if macro not in self._filters_of:
            self._filters_of[macro] = sorted(set(_parameters(macro)) - internal)
        available = self._filters_of[macro]
        unknown = set(filters) - set(available)
        if unknown:
            raise TypeError(f"Unknown filters: {sorted(unknown)}; available: {available}")
        return {name: _value(name, value) for name, value in filters.items() if value is not None}

    def resources(self) -> list[dict[str, Any]]:
        """The release's resources with their catalog metadata."""
        response = self._request("GET", "/resources", params={"shape": "svelte"})
        return deepcopy(list(validate_catalog(response.json().get("resources")).values()))

    @property
    def connection(self) -> duckdb.DuckDBPyConnection:
        raise ClientError(
            "API mode has no database: install resources with init() and connect(data_dir) for SQL"
        )

    def sql(self, query: str, parameters: Sequence[Any] | None = None) -> duckdb.DuckDBPyRelation:
        """Not available in API mode: SQL runs on a local installation."""
        raise ClientError(
            "sql() needs a local installation: run omnipath_client.local.init(), then "
            "connect(data_dir) (or connect(mode='local'))"
        )

    def search(self, query: str, *, limit: int = 20, **filters: Any) -> duckdb.DuckDBPyRelation:
        """Entities matching a name or identifier, merged across resources and ranked
        as in the explorer's search; the filters of the local ``search``."""
        named = self._filters(
            "entity_search",
            {"query", "limit", "cursor_phase", "cursor_offset", "cursor_key"},
            filters,
        )
        return self.query("entity_search", query=query, limit=int(limit), **named)

    def relations(
        self,
        entities: str | Sequence[str] | None = None,
        *,
        limit: int | None = None,
        after: str | None = None,
        page_size: int = RELATION_EXPORT_CHUNK_SIZE,
        **filters: Any,
    ) -> duckdb.DuckDBPyRelation:
        """Relations as the explorer exports them, with their annotations, evidence and
        the product records their evidence names; the filters of the local
        ``relations``. ``limit=None`` pages through all matching relations in bounded
        chunks; pass ``after`` (a ``relation_key``) to resume after a previous slice."""
        if limit is not None and limit < 1:
            raise ValueError("limit must be at least 1")
        if page_size < 1:
            raise ValueError("page_size must be at least 1")
        if "entity_ids" in filters:
            if entities is not None:
                raise TypeError("Give entities once: positionally or as entity_ids")
            entities = filters.pop("entity_ids")
        named = self._filters(
            "relations", {"entities", "max_relations", "after_relation_key"}, filters
        )
        if entities is not None:
            named["entities"] = _value("entities", entities)

        table = f"answer_{next(_answers)}"
        with tempfile.TemporaryDirectory(prefix="omnipath-") as directory:
            paths: list[str] = []
            cursor = None if after is None else str(after)
            fetched = 0
            page_index = 0
            while True:
                take = page_size if limit is None else min(limit - fetched, page_size)
                body = {**named, "max_relations": int(take)}
                if cursor is not None:
                    body["after_relation_key"] = cursor
                response = self._request(
                    "POST",
                    "/query/relations",
                    params={"format": "parquet"},
                    json=body,
                )
                path = Path(directory) / f"part_{page_index}.parquet"
                path.write_bytes(response.content)
                paths.append(str(path))
                page_index += 1

                row_count_header = response.headers.get("x-row-count")
                has_more_header = response.headers.get("x-has-more")
                next_cursor = response.headers.get("x-next-cursor")
                if row_count_header is not None:
                    fetched += int(row_count_header)
                else:
                    fetched += self._db.execute(
                        "SELECT count(*) FROM read_parquet(?)", [str(path)]
                    ).fetchone()[0]
                if has_more_header != "true" or not next_cursor:
                    break
                if limit is not None and fetched >= limit:
                    break
                cursor = next_cursor

            quoted = ", ".join("'" + p.replace("'", "''") + "'" for p in paths)
            self._db.execute(f"CREATE TABLE {table} AS SELECT * FROM read_parquet([{quoted}])")
        return self._db.table(table)

    def metsigdb(self, **filters: Any) -> dict[str, Any]:
        """Metabolite memberships of resource-native sets (MetSigDB), one page: ``count``,
        ``has_more``, ``rows`` and ``total``; with ``group=True``, ``groups`` of sets with
        their members instead of ``rows``, counted in sets.

        The filters are ``/sets/metsigdb``'s: ``resource``, ``set_type``, ``set_sub_type``,
        ``organism``, ``set`` (the set's id), ``entity`` (an entity key, InChIKey, or HMDB,
        ChEBI, KEGG or PubChem identifier), ``metabolite_structure_key``,
        ``exclude_metabolites`` (``"all"`` or classes), ``fields``, ``group``, ``limit``,
        ``offset`` and ``total``. A value may be a list. The API validates them: a name or
        value it does not publish is a ``ValueError``."""
        return self._sets("/sets/metsigdb", _METSIGDB_FILTERS, filters)

    def metsigdb_sets(self, **filters: Any) -> dict[str, Any]:
        """The sets of MetSigDB without their members: ``count``, ``has_more``, ``sets``
        and ``total``. The set filters of ``metsigdb``: ``resource``, ``set_type``,
        ``set_sub_type``, ``organism``, ``set``, ``limit``, ``offset`` and ``total``."""
        return self._sets("/sets/metsigdb/sets", _METSIGDB_SET_FILTERS, filters)

    def exclusion_metabolites(self, **filters: Any) -> dict[str, Any]:
        """The exclusion metabolite table, one page: ``count``, ``has_more``, ``rows`` and
        ``total``. These are the metabolites mass spectrometry does not measure, each in a
        class (``ions``, ``atoms``, ``small_molecules``, ``xenobiotics``, ``cofactors``,
        ``cofactors_extended``) with the assignment that put it there; the table behind
        ``exclude_metabolites`` of ``metsigdb``.

        The filters are ``/sets/exclusion-metabolites``'s: ``exclusion_class``,
        ``assignment_source``, ``origin`` (``curated`` or ``derived``), ``match_kind``
        (``entity`` or ``structure_key``), ``entity`` (an entity key, InChIKey, or HMDB,
        ChEBI, KEGG or PubChem identifier), ``fields`` (``"all"`` for every one), ``limit``,
        ``offset`` and ``total``. A value may be a list. A name or value the API does not
        publish is a ``ValueError``."""
        return self._sets("/sets/exclusion-metabolites", _EXCLUSION_FILTERS, filters)

    def exclusion_metabolite_report(self, **filters: Any) -> dict[str, Any]:
        """What the exclusion build measured, one finding per row (``kind``, class, counts
        and ``detail``): ``count``, ``has_more``, ``rows`` and ``total``. Filters: ``kind``,
        ``exclusion_class``, ``limit``, ``offset`` and ``total``."""
        return self._sets("/sets/exclusion-metabolites/report", _EXCLUSION_REPORT_FILTERS, filters)

    def _sets(
        self, path: str, available: tuple[str, ...], filters: dict[str, Any]
    ) -> dict[str, Any]:
        unknown = set(filters) - set(available)
        if unknown:
            raise TypeError(f"Unknown filters: {sorted(unknown)}; available: {list(available)}")
        params = {}
        for name, value in filters.items():
            if value is None:
                continue
            if isinstance(value, bool):
                params[name] = "true" if value else "false"
            elif isinstance(value, (str, int)):
                params[name] = value
            else:
                params[name] = [str(item) for item in value]
        return self._request("GET", path, params=params).json()

    def entity(self, entity_key: str) -> dict[str, Any] | None:
        """One entity by its exact key, with its identifiers, annotations and
        relationship summary as the explorer's detail page shows them; None when the
        release has no such entity."""
        text = self.query("entity_details", entity_key=str(entity_key), output="json")
        return json.loads(text) if text else None

    def query(self, name: str, *, output: str = "table", **params: Any):
        """A query by name, answered by the API from the same SQL the local client runs:
        a relation for ``output="table"``, JSON text (None for no answer) for ``"json"``."""
        response = self._request(
            "POST",
            f"/query/{quote(name, safe='')}",
            params={"format": "json" if output == "json" else "parquet"},
            json=params,
        )
        if output == "json":
            return None if response.text == "null" else response.text
        table = f"answer_{next(_answers)}"
        with tempfile.TemporaryDirectory(prefix="omnipath-") as directory:
            path = Path(directory) / "answer.parquet"
            path.write_bytes(response.content)
            self._db.execute(
                f"CREATE TABLE {table} AS SELECT * FROM read_parquet('{str(path).replace(chr(39), chr(39) * 2)}')"
            )
        return self._db.table(table)

    def close(self) -> None:
        if not self._closed:
            self._db.close()
            if self._own_http:
                self._http.close()
            self._closed = True

    def __enter__(self) -> ApiClient:
        self._ensure_open()
        return self

    def __exit__(self, *args: Any) -> None:
        self.close()


def _detail(response: httpx.Response) -> str:
    try:
        detail = response.json().get("detail")
    except ValueError:
        detail = None
    return str(detail or response.text[:300])
