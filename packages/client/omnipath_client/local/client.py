"""The installed resources as a DuckDB database, with the explorer's queries as SQL."""

from __future__ import annotations

from collections.abc import Sequence
from copy import deepcopy
import getpass
import hashlib
import json
import os
import tempfile
from pathlib import Path
from typing import Any

import duckdb

from .contracts import CONTRACT, SERVING, ResourceRecord
from .database import DATABASE, DATABASE_FORMAT, QUERY_LAYER, in_sync, synchronize
from .errors import ClientError
from .installation import data_directory, read_installation
from . import metsigdb as metsigdb_contract
from .remote import (
    _EXCLUSION_FILTERS,
    _EXCLUSION_REPORT_FILTERS,
    _METSIGDB_FILTERS,
    _METSIGDB_SET_FILTERS,
    ApiClient,
)
from . import steps
from .steps import apply_settings

RELATION_EXPORT_CHUNK_SIZE: int = CONTRACT.get(
    "relation_export_chunk_size", CONTRACT["relation_export_limit"]
)
RELATION_EXPORT_LIMIT: int = CONTRACT["relation_export_limit"]
# Macro parameters that take one value; every other filter takes a list, and one value
# stands for a list of one.
_SCALARS = {"gene_mode", "molecular_endpoint_mode", "is_directed", "sign", "min_evidence_count"}
# Filters of Biolink names, by the kind op_biolink checks them as.
_BIOLINK = {
    "predicates": "predicate",
    "interaction_types": "class",
    "entity_types": "class",
    "partner_types": "class",
}


def _literal(value: Any) -> str:
    """A SQL literal of a filter value: NULL, a boolean, a number, a string or a list.

    The prebuilt queries pass values as literals, not bound parameters: a relation
    from ``sql()`` with parameters is planned without their values, which made a
    query ten times slower.
    """
    if value is None:
        return "NULL"
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(int(value))
    if isinstance(value, float):
        return repr(value)
    if isinstance(value, str):
        return "'" + value.replace("'", "''") + "'"
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(_literal(item) for item in value) + "]"
    raise TypeError(f"Unsupported filter value: {value!r}")


def _value(name: str, value: Any) -> Any:
    if name in _SCALARS or value is None:
        return value
    if isinstance(value, (str, int)) and not isinstance(value, bool):
        return [value]
    return list(value)


def release_database(database: str | Path, release: str | None = None) -> Path:
    """
    The path of a release database: a ``.duckdb`` file, or a data root's.

    Args:
        database:
            A release database file (``serving/<release>.duckdb``), or the data root
            whose ``serving/`` folder holds it.
        release:
            The release; required with a data root, checked with a file.

    Raises:
        ClientError: A data root without a release, or no such database.
    """

    path = Path(database).expanduser()

    if path.is_dir():
        if not release or release == "latest":
            raise ClientError(
                f"{path} is a data root: name the release, e.g. release = '2026.11.27'",
            )

        path = path / "serving" / f"{release}.duckdb"

    if not path.is_file():
        raise ClientError(f"No release database at {path}")

    return path


def _release_info(
    connection: duckdb.DuckDBPyConnection,
    path: Path,
    release: str | None,
) -> str:
    """
    The release of a release database, after checking that this client reads it.

    Raises:
        ClientError: Another database format or query layer, or another release.
    """

    try:
        ((found, database_format, layer),) = connection.execute(
            "SELECT release, database_format, query_layer FROM database_info",
        ).fetchall()

    except (duckdb.Error, ValueError) as exc:
        raise ClientError(f"{path} is not an OmniPath release database") from exc

    if database_format != DATABASE_FORMAT or layer != QUERY_LAYER:
        raise ClientError(
            f"{path} (release {found}) has database format {database_format} and "
            f"query layer {layer}; this client reads format {DATABASE_FORMAT}, "
            f"query layer {QUERY_LAYER}. Use the client of the commit that built "
            "it, or a database built by this one.",
        )

    if release and release != "latest" and release != found:
        raise ClientError(f"{path} holds release {found}, not {release}")

    return found


def _temp_directory(temp_directory: str | Path | None) -> Path:
    """
    Where DuckDB spills: the caller's choice, else a folder of this user's in the
    system's temporary directory; never next to a release database, which may belong
    to someone else.
    """

    path = Path(
        temp_directory or Path(tempfile.gettempdir()) / f"omnipath-duckdb-{getpass.getuser()}"
    ).expanduser()
    path.mkdir(parents=True, exist_ok=True)

    return path


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()

    with path.open("rb") as stream:
        while chunk := stream.read(1 << 24):
            digest.update(chunk)

    return digest.hexdigest()


def _listed(value: Any) -> list[str]:
    """
    A filter value as a list of strings: one value, comma-separated values or a list.
    """

    if value is None:
        return []

    values = [value] if isinstance(value, str) else list(value)

    return [part.strip() for item in values for part in str(item).split(",") if part.strip()]


class Client:
    """The installed resources of one data directory, or a release database; use as a
    context manager.

    Everything is read from local files: run ``init()`` first, or give ``database``, a
    release database (``serving/<release>.duckdb``, as the API serves it) to open in
    place, read-only, with no download. ``sql`` queries the
    directory's DuckDB database; ``search``, ``relations`` and ``entity`` answer like
    the explorer, through the database's macros ``op_search``, ``op_relations`` and
    ``op_entity``, which any DuckDB client can call too. Returned relations remain
    usable until this client is closed. Instances are intended for one thread. Connect
    again after ``init()`` changed the directory.
    """

    def __init__(
        self,
        data_dir: str | Path | None = None,
        *,
        memory_limit: str | None = None,
        threads: int | None = None,
        database: str | Path | None = None,
        release: str | None = None,
        temp_directory: str | Path | None = None,
    ) -> None:
        self._closed = False
        self._temp_directory = temp_directory
        self._parameters: dict[str, list[str]] = {}

        if database is not None:
            if data_dir is not None:
                raise ValueError("Give data_dir or database, not both")

            self.data_dir = None
            self.path = release_database(database, release)
            self._temp_directory = _temp_directory(temp_directory)
            self._connection = self._open(memory_limit, threads)

            try:
                self._release = _release_info(self._connection, self.path, release)
                self._catalog = {
                    resource_id: {
                        "resource_id": resource_id,
                        "version": version,
                        "has_evidence": has_evidence,
                    }
                    for resource_id, version, has_evidence in self._connection.execute(
                        "SELECT resource_id, version, has_evidence "
                        "FROM resources ORDER BY resource_id",
                    ).fetchall()
                }

            except BaseException:
                self._connection.close()
                raise

            return

        self.data_dir = data_directory(data_dir)
        installation = read_installation(self.data_dir)
        if installation is None or not installation["resources"]:
            raise ClientError(
                f"No OmniPath data in {self.data_dir}; run omnipath_client.local.init() first"
            )
        self._release = installation["release"]
        self._catalog: dict[str, ResourceRecord] = {
            record["resource_id"]: record for record in installation["resources"]
        }
        for record in self._catalog.values():
            for name in (*(f["name"] for f in record["files"]), *(f"{t}.parquet" for t in SERVING)):
                self._check(record, name)
        if not in_sync(self.data_dir, installation):
            # A moved directory, an interrupted init() or another client version: the
            # database (or only its query layer) is written again at once.
            try:
                synchronize(self.data_dir, installation, memory_limit, threads)
            except (OSError, duckdb.Error) as exc:
                raise ClientError(
                    f"The database in {self.data_dir} is out of date; run init() again"
                ) from exc
        self.path = self.data_dir / DATABASE
        self._connection = self._open(memory_limit, threads)

    def _open(
        self,
        memory_limit: str | None,
        threads: int | None,
    ) -> duckdb.DuckDBPyConnection:
        """
        The database at ``self.path``, read-only, with this client's settings.
        """

        config = {}

        if self._temp_directory is not None:
            config["temp_directory"] = str(self._temp_directory)

        connection = duckdb.connect(str(self.path), read_only=True, config=config)

        try:
            connection.execute("SET memory_limit = ?", [memory_limit or "2GB"])

            if threads is not None:
                connection.execute("SET threads = ?", [threads])

            apply_settings(connection)

        except duckdb.Error:
            connection.close()
            raise

        return connection

    @property
    def release(self) -> str:
        """The release of the last ``init()``, or of the release database."""
        return self._release

    def database_info(self, verify: bool = False) -> dict[str, Any]:
        """
        What identifies the database: for a pipeline to record, and to stop when it
        changes.

        Args:
            verify:
                Hash the file (a minute or more for a release database) and compare
                it with the sha256 its build recorded.

        Returns:
            ``path``, ``release``, ``built_at``, ``built_by``, ``database_format``,
            ``query_layer``, the file's ``size_bytes`` and ``modified_at``, and for a
            release database the ``sha256`` and ``code_version`` its build recorded
            (``serving/<release>.json``); with ``verify``, ``sha256_verified``.

        Raises:
            ClientError: With ``verify``, a file whose hash differs from its record.
        """

        self._ensure_open()
        names = [
            "release",
            "built_at",
            "built_by",
            "database_format",
            "query_layer",
        ]
        # built_at as ISO 8601 text in UTC, as R gives it: a TIMESTAMPTZ value needs
        # pytz in Python and would be shown in the session's time zone, and R's DuckDB
        # has no ICU for AT TIME ZONE.
        (row,) = self.connection.execute(
            "SELECT release, strftime(make_timestamp(epoch_us(built_at)), "
            "'%Y-%m-%dT%H:%M:%S.%fZ') AS built_at, "
            "built_by, database_format, query_layer FROM database_info",
        ).fetchall()
        stat = self.path.stat()
        info = {
            "path": str(self.path.resolve()),
            **dict(zip(names, row)),
            "size_bytes": stat.st_size,
            "modified_at": stat.st_mtime,
            "sha256": None,
            "code_version": None,
        }
        record = self.path.with_suffix(".json")

        if self.data_dir is None and record.is_file():
            recorded = json.loads(record.read_text())
            info["sha256"] = recorded.get("sha256")
            info["code_version"] = recorded.get("code_version")

        if verify:
            actual = _sha256(self.path)

            if info["sha256"] and actual != info["sha256"]:
                raise ClientError(
                    f"{self.path} has sha256 {actual}; its build recorded {info['sha256']}",
                )

            info["sha256"] = actual
            info["sha256_verified"] = True

        return info

    @property
    def mode(self) -> str:
        return "local"

    def _ensure_open(self) -> None:
        if self._closed:
            raise ClientError("Client is closed")

    def _check(self, record: dict[str, Any], name: str) -> None:
        """One file of an installed resource; missing or truncated files are errors."""
        path = self.data_dir / "resources" / record["resource_id"] / record["version"] / name
        if not path.resolve().is_relative_to(self.data_dir.resolve()):
            raise ClientError("Installed file escapes the data directory")
        size = next((f["size_bytes"] for f in record["files"] if f["name"] == name), None)
        if not path.is_file() or (size is not None and path.stat().st_size != size):
            raise ClientError(f"Missing or truncated file: {path}; run init() again")

    def resources(self) -> list[dict[str, Any]]:
        """The installed resources with their catalog metadata; an independent copy."""
        self._ensure_open()
        return deepcopy(list(self._catalog.values()))

    @property
    def connection(self) -> duckdb.DuckDBPyConnection:
        """The read-only DuckDB connection to the database, for DuckDB's own interface."""
        self._ensure_open()
        return self._connection

    def sql(self, query: str, parameters: Sequence[Any] | None = None) -> duckdb.DuckDBPyRelation:
        """Run SQL on the database: ``entity``, ``relation`` and the other tables over
        every installed resource (with ``_resource`` and ``_resource_version``), or one
        resource's tables as ``signor.relation``; the macros ``op_search``,
        ``op_relations`` and ``op_entity`` too. Caller-supplied local SQL; not a
        sandbox."""
        return self.connection.sql(
            query, params=list(parameters) if parameters is not None else None
        )

    def _filters(self, macro: str, internal: set[str], filters: dict[str, Any]) -> dict[str, Any]:
        """The filters by name, checked against the query's (or macro's) parameters."""
        if macro not in self._parameters:
            if macro in steps.names():
                names = set(steps.load(macro).params) - {"resources"}
            else:
                row = self.connection.execute(
                    "SELECT parameters FROM duckdb_functions() WHERE function_name = ? LIMIT 1",
                    [macro],
                ).fetchone()
                names = set(row[0]) if row else set()
            self._parameters[macro] = sorted(names - internal)
        available = self._parameters[macro]
        unknown = set(filters) - set(available)
        if unknown:
            raise TypeError(f"Unknown filters: {sorted(unknown)}; available: {available}")
        sources = _value("sources", filters.get("sources")) or []
        missing = sorted(set(sources) - set(self._catalog))
        if missing:
            raise ValueError(
                f"Resources unavailable here: {missing}; installed: {sorted(self._catalog)}"
            )
        values = {name: _value(name, value) for name, value in filters.items()}
        # Biolink names now, not when the rows are read: the macros check them with
        # the same op_biolink, which raises an error naming an unknown one.
        for name, kind in _BIOLINK.items():
            if values.get(name):
                try:
                    self.connection.execute(
                        f"SELECT list(name) FROM op_biolink({_literal(kind)}, {_literal(values[name])})"
                    ).fetchall()
                except duckdb.InvalidInputException as exc:
                    message = str(exc).removeprefix("Invalid Input Error: ")
                    raise ValueError(message.removeprefix("invalid: ")) from None
        return values

    def _call(
        self, macro: str, positional: list[Any], named: dict[str, Any]
    ) -> duckdb.DuckDBPyRelation:
        arguments = [_literal(value) for value in positional] + [
            f"{name} := {_literal(value)}" for name, value in named.items()
        ]
        return self.connection.sql(f"SELECT * FROM {macro}({', '.join(arguments)})")

    def search(self, query: str, *, limit: int = 20, **filters: Any) -> duckdb.DuckDBPyRelation:
        """Entities matching a name or identifier, merged across resources and ranked
        as in the explorer's search. ``filters`` are the explorer's: ``sources``,
        ``entity_types``, ``taxonomy_ids``, ``reference_entity_keys`` and
        ``entity_ids``. The query ``entity_search``."""
        internal = {"query", "limit", "cursor_phase", "cursor_offset", "cursor_key"}
        named = self._filters("entity_search", internal, filters)
        return self.query("entity_search", query=query, limit=int(limit), **named)

    def relations(
        self,
        entities: str | Sequence[str] | None = None,
        *,
        limit: int | None = None,
        after: str | None = None,
        **filters: Any,
    ) -> duckdb.DuckDBPyRelation:
        """Relations as the explorer exports them: one row per relation with its
        annotations, evidence and the product records its evidence names.

        ``entities`` are exact names, identifiers, entity keys or group keys such as
        ``gene:entrez:7157``, at either endpoint. ``filters`` are the explorer's, such
        as ``sources``, ``predicates``, ``taxonomy_ids``, ``signs``,
        ``reference_entity_keys``, ``protein_entity_keys`` and ``isoform_identifiers``.
        Pass ``limit`` to cap the number of relations returned and ``after`` (a
        ``relation_key``) to resume after a previous slice; ``limit=None`` returns all
        matching relations. The query ``relations``."""
        if limit is not None and limit < 1:
            raise ValueError("limit must be at least 1")
        if "entity_ids" in filters:
            if entities is not None:
                raise TypeError("Give entities once: positionally or as entity_ids")
            entities = filters.pop("entity_ids")
        named = self._filters(
            "relations", {"entities", "max_relations", "after_relation_key"}, filters
        )
        if entities is not None:
            named["entities"] = _value("entities", entities)
        if after is not None:
            named["after_relation_key"] = str(after)
        return self.query(
            "relations",
            **named,
            max_relations=None if limit is None else int(limit),
        )

    def entity(self, entity_key: str) -> dict[str, Any] | None:
        """One entity by its exact key (as ``search`` returns it), with its identifiers,
        annotations and relationship summary as the explorer's detail page shows them;
        None when no installed resource has it. The query ``entity_details``."""
        text = self.query("entity_details", entity_key=str(entity_key), output="json")
        return json.loads(text) if text else None

    def metsigdb(self, **filters: Any) -> dict[str, Any]:
        """
        Metabolite memberships of resource-native sets (MetSigDB), one page, as the
        API's ``/sets/metsigdb`` answers: ``count``, ``has_more``, ``rows`` and
        ``total``; with ``group = True``, ``groups`` of sets with their members.

        Needs a release database (``connect(database = ...)``): an ``init()``
        installation holds resources, not the release's subsets. The filters are the
        API's, see ``ApiClient.metsigdb``.

        Raises:
            TypeError: An unknown filter.
            ValueError: A value the contract does not publish.
            ClientError: No MetSigDB subset here.
        """

        values = self._subset_filters(_METSIGDB_FILTERS, filters)
        name, params, also = metsigdb_contract.memberships_query(
            entity=_listed(values.pop("entity", None)),
            metabolite_structure_key=_listed(
                values.pop("metabolite_structure_key", None),
            ),
            exclude_metabolites=_listed(values.pop("exclude_metabolites", None)),
            fields=_listed(values.pop("fields", None)),
            group=bool(values.pop("group", False)),
            **values,
        )

        return self._subset_query("metsigdb", name, params, also)

    def metsigdb_sets(self, **filters: Any) -> dict[str, Any]:
        """
        The sets of MetSigDB without their members, as ``/sets/metsigdb/sets``
        answers: ``count``, ``has_more``, ``sets`` and ``total``. Needs a release
        database, as ``metsigdb``.
        """

        values = self._subset_filters(_METSIGDB_SET_FILTERS, filters)
        name, params = metsigdb_contract.sets_query(**values)

        return self._subset_query("metsigdb", name, params)

    def _subset_filters(
        self,
        available: tuple[str, ...],
        filters: dict[str, Any],
        listed: tuple[str, ...] = ("resource", "set_type", "set_sub_type"),
    ) -> dict[str, Any]:
        """
        The filters as the contract's arguments: lists (the ``listed`` filters and
        ``set``, as ``sets``), an integer organism and the page.
        """

        unknown = set(filters) - set(available)

        if unknown:
            raise TypeError(
                f"Unknown filters: {sorted(unknown)}; available: {list(available)}",
            )

        values = {k: v for k, v in filters.items() if v is not None}

        for name in listed:
            values[name] = _listed(values.get(name))

        if "set" in available:
            values["sets"] = _listed(values.pop("set", None))

        if "organism" in values:
            values["organism"] = int(values["organism"])

        for name in ("limit", "offset"):
            if name in values:
                values[name] = int(values[name])

        if "total" in values:
            values["total"] = bool(values["total"])

        return values

    def _subset_query(
        self,
        product: str,
        name: str,
        params: dict[str, Any],
        also: tuple[str, ...] = (),
        row_contract: int = metsigdb_contract.ROW_CONTRACT,
    ) -> dict[str, Any]:
        """
        The JSON answer of a step file over a subset product of the release database.

        Raises:
            ClientError: The database has no such subset, or one in a row contract
                this client does not read.
        """

        self._ensure_open()
        tables = {
            row[0]
            for row in self.connection.execute(
                "SELECT table_name FROM information_schema.tables",
            ).fetchall()
        }
        status = {}

        if "subset_info" in tables:
            status = dict(
                self.connection.execute(
                    "SELECT product, row_contract FROM subset_info",
                ).fetchall()
            )

        for needed in (product, *also):
            if needed not in status:
                raise ClientError(
                    f"No {needed} subset here: it is part of a release database "
                    "(connect(database = ...)), not of an init() installation, "
                    "or answered by the API (connect(mode = 'api'))",
                )

        if status[product] != row_contract:
            raise ClientError(
                f"The {product} subset here has row contract {status[product]}; "
                f"this client reads {row_contract}",
            )

        text = self.query(name, output="json", **params)

        return json.loads(text) if text else None

    def exclusion_metabolites(self, **filters: Any) -> dict[str, Any]:
        """
        The exclusion metabolite table, one page, as the API's
        ``/sets/exclusion-metabolites`` answers: ``count``, ``has_more``, ``rows`` and
        ``total``. ``total`` counts rows: a metabolite in one class through two sources
        has two.

        Needs a release database (``connect(database = ...)``): an ``init()``
        installation holds resources, not the release's subsets. The filters are the
        API's, see ``ApiClient.exclusion_metabolites``.

        Raises:
            TypeError: An unknown filter.
            ValueError: A value the contract does not publish.
            ClientError: No exclusion metabolite subset here.
        """

        values = self._subset_filters(
            _EXCLUSION_FILTERS,
            filters,
            listed=(
                "exclusion_class",
                "assignment_source",
                "origin",
                "match_kind",
                "entity",
                "fields",
            ),
        )
        name, params = metsigdb_contract.exclusion_query(**values)

        return self._subset_query(
            "exclusion_metabolites",
            name,
            params,
            row_contract=metsigdb_contract.EXCLUSION_ROW_CONTRACT,
        )

    def exclusion_metabolite_report(self, **filters: Any) -> dict[str, Any]:
        """
        What the exclusion build measured, one finding per row, as the API's
        ``/sets/exclusion-metabolites/report`` answers: ``count``, ``has_more``,
        ``rows`` and ``total``. Needs a release database, as
        ``exclusion_metabolites``. Filters: ``kind``, ``exclusion_class``, ``limit``,
        ``offset`` and ``total``.
        """

        values = self._subset_filters(
            _EXCLUSION_REPORT_FILTERS,
            filters,
            listed=("kind", "exclusion_class"),
        )
        name, params = metsigdb_contract.exclusion_report_query(**values)

        return self._subset_query(
            "exclusion_metabolites",
            name,
            params,
            row_contract=metsigdb_contract.EXCLUSION_ROW_CONTRACT,
        )

    def query(self, name: str, *, output: str = "table", **params: Any):
        """A query by name (``omnipath_client.local.steps.names()``): the same queries, with the
        same answers, as the API's; a relation for ``output="table"``, JSON text for
        ``"json"``."""
        try:
            result = steps.run(self.connection, name, params, output=output)
        except steps.QueryError as exc:
            raise ValueError(str(exc)) from None
        return result if output == "json" else self.connection.from_arrow(result)

    def close(self) -> None:
        if not self._closed:
            self._connection.close()
            self._closed = True

    def __enter__(self) -> Client:
        self._ensure_open()
        return self

    def __exit__(self, *args: Any) -> None:
        self.close()


def connect(
    data_dir: str | Path | None = None,
    *,
    mode: str | None = None,
    api_url: str | None = None,
    release: str = "latest",
    memory_limit: str | None = None,
    threads: int | None = None,
    timeout: float = 120,
    http_client: Any = None,
    database: str | Path | None = None,
    temp_directory: str | Path | None = None,
) -> Client | ApiClient:
    """A client in one of two modes, with the same ``search``, ``relations`` and
    ``entity``.

    - ``"api"`` (the default without ``data_dir`` and OMNIPATH_DATA_DIR): the hosted
      API answers, for ``release``; nothing is downloaded.
    - ``"local"`` (the default with ``data_dir`` or OMNIPATH_DATA_DIR): the database of
      a local installation (``init()``): the directory given, else OMNIPATH_DATA_DIR,
      else the per-user default. It also runs ``sql()``.

    With ``database`` (local mode): a release database opened in place, read-only, with
    no download: a ``serving/<release>.duckdb`` file, or the data root holding it with
    ``release`` naming it, e.g. ``connect(database = '/scratch/.../data-2026.11.19',
    release = '2026.11.27')``. ``release`` is checked against the database. Besides
    ``sql()``, ``search`` and ``relations``, it answers ``metsigdb`` and
    ``metsigdb_sets`` from the release's MetSigDB subset, and
    ``exclusion_metabolites`` and ``exclusion_metabolite_report`` from its exclusion
    metabolite subset. ``temp_directory`` is where
    DuckDB spills (by default a folder of the user's in the system's temporary
    directory), and ``database_info()`` identifies the file.
    """
    if database is not None:
        if mode not in (None, "local"):
            raise ValueError("A release database is read in local mode")

        if data_dir is not None:
            raise ValueError("Give data_dir or database, not both")

        return Client(
            database=database,
            release=release,
            memory_limit=memory_limit,
            threads=threads,
            temp_directory=temp_directory,
        )

    if mode is None:
        local = data_dir is not None or os.environ.get("OMNIPATH_DATA_DIR")
        mode = "local" if local else "api"
    if mode == "api":
        if data_dir is not None:
            raise ValueError("API mode reads no data directory; use mode='local'")
        return ApiClient(
            api_url,
            release=release,
            timeout=timeout,
            memory_limit=memory_limit or "2GB",
            threads=threads,
            http_client=http_client,
        )
    if mode != "local":
        raise ValueError("mode must be 'api' or 'local'")
    return Client(
        data_dir,
        memory_limit=memory_limit,
        threads=threads,
        temp_directory=temp_directory,
    )
