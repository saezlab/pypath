"""``/sets/exclusion-metabolites``: the table of metabolites that mass spectrometry does not
measure, as the exclusion subset of the served release holds it.

The same table drives ``exclude_metabolites`` on ``/sets/metsigdb``; this route returns it
itself. Read-only; the queries are the step files ``exclusion_metabolites`` and
``exclusion_metabolites_report``, with the parameters of ``omnipath_client.metsigdb``, so a
client on a release database answers as this route does. A release built without the subset
answers 503.
"""

from __future__ import annotations

from typing import Any

from fastapi import APIRouter, Query, Request, Response

from omnipath_client import metsigdb as contract
from omnipath_api.routers.common import _call
from omnipath_api.routers.metsigdb import _listed, _refuse, _reject_unknown

router = APIRouter(prefix="/sets/exclusion-metabolites", tags=["sets"])

# A parameter the route does not publish would be ignored and answer another question with
# a 200, so naming one fails loudly (as on ``/sets/metsigdb``).
ROW_PARAMS = (
    "exclusion_class",
    "assignment_source",
    "origin",
    "match_kind",
    "entity",
    "fields",
    "limit",
    "offset",
    "total",
    "release",
)
REPORT_PARAMS = ("kind", "exclusion_class", "limit", "offset", "total", "release")

ROWS_DESCRIPTION = """The exclusion metabolite table: metabolites that mass spectrometry does
not measure, each in a class, with the assignment that put it there.

Classes are ``ions``, ``atoms``, ``small_molecules``, ``xenobiotics``, ``cofactors`` and
``cofactors_extended`` (the cofactors ChEBI tags with the cofactor role, beyond the reviewed
``cofactors``). A metabolite in one class through two sources has two rows. ``origin`` is
``curated`` (a seed list) or ``derived`` (a ChEBI closure). ``match_kind`` is ``entity`` for
a listed metabolite and ``structure_key`` for a charge, tautomer or stereo variant that
shares its structure key; ``via_entity`` names the listed one. Variants stay separate
entities.

Every response is paged and the order is stable. ``fields=`` adds any of the other fields to
the default, ``fields=all`` returns every one. ``entity`` accepts an entity key, an InChIKey,
or an HMDB, ChEBI, KEGG or PubChem identifier; a bare integer matches ChEBI or PubChem.

The same table filters ``/sets/metsigdb`` through ``exclude_metabolites``."""

REPORT_DESCRIPTION = """What the exclusion build measured: the size of each class and where its
members came from, how many seeds resolved, and where the curated and derived lists disagree.
One row per finding; ``detail`` is JSON."""


def _answer(request: Request, name: str, params: dict[str, Any]) -> Response:
    text = _call(
        request,
        "run_subset_query",
        "exclusion_metabolites",
        name,
        params,
        row_contract=contract.EXCLUSION_ROW_CONTRACT,
    )
    return Response(content=text if text is not None else "null", media_type="application/json")


@router.get("", description=ROWS_DESCRIPTION, summary="Exclusion metabolite table")
@router.get("/", include_in_schema=False)
def rows(
    request: Request,
    exclusion_class: list[str] | None = Query(default=None),
    assignment_source: list[str] | None = Query(default=None),
    origin: list[str] | None = Query(default=None),
    match_kind: list[str] | None = Query(default=None),
    entity: list[str] | None = Query(default=None),
    fields: list[str] | None = Query(default=None),
    limit: int = Query(default=contract.DEFAULT_LIMIT, ge=1, le=contract.MAX_LIMIT),
    offset: int = Query(default=0, ge=0),
    total: bool = Query(default=False),
) -> Response:
    _reject_unknown(request, ROW_PARAMS)
    try:
        name, params = contract.exclusion_query(
            exclusion_class = _listed(exclusion_class),
            assignment_source = _listed(assignment_source),
            origin = _listed(origin),
            match_kind = _listed(match_kind),
            entity = _listed(entity),
            fields = _listed(fields),
            limit = limit,
            offset = offset,
            total = total,
        )
    except ValueError as exc:
        raise _refuse(exc) from exc
    return _answer(request, name, params)


@router.get("/report", description=REPORT_DESCRIPTION, summary="Exclusion build report")
def report(
    request: Request,
    kind: list[str] | None = Query(default=None),
    exclusion_class: list[str] | None = Query(default=None),
    limit: int = Query(default=contract.DEFAULT_LIMIT, ge=1, le=contract.MAX_LIMIT),
    offset: int = Query(default=0, ge=0),
    total: bool = Query(default=False),
) -> Response:
    _reject_unknown(request, REPORT_PARAMS)
    try:
        name, params = contract.exclusion_report_query(
            kind = _listed(kind),
            exclusion_class = _listed(exclusion_class),
            limit = limit,
            offset = offset,
            total = total,
        )
    except ValueError as exc:
        raise _refuse(exc) from exc
    return _answer(request, name, params)
