from __future__ import annotations

from fastapi import APIRouter, Request
from fastapi.responses import FileResponse
from starlette.background import BackgroundTask

from omnipath_api.models import ExportRequest
from omnipath_api.queries.services.export import ExportResult
from omnipath_api.routers.common import _call, _dump, _unlink

router = APIRouter()

EXPORT_EXPOSED_HEADERS = "X-Row-Count, X-Has-More, X-Next-Cursor, Content-Disposition"


def export_headers(result: ExportResult) -> dict[str, str]:
    headers = {
        "Access-Control-Allow-Origin": "*",
        "Access-Control-Expose-Headers": EXPORT_EXPOSED_HEADERS,
        "X-Row-Count": str(result.row_count),
        "X-Has-More": "true" if result.has_more else "false",
    }
    if result.next_cursor is not None:
        headers["X-Next-Cursor"] = result.next_cursor
    return headers


@router.post("/export", tags=["export"], response_model=None)
def export_slice(request: Request, payload: ExportRequest) -> FileResponse:
    """A filtered relation slice as Parquet, with its annotations and evidence.

    Streams all matching relations by default in bounded chunks. Pass ``limit`` to cap
    the number of rows and ``cursor`` (from ``X-Next-Cursor``) to resume after a previous
    slice. Response headers include ``X-Row-Count``, ``X-Has-More``, and (when more rows
    follow) ``X-Next-Cursor``.
    """
    body = _dump(payload)
    result = _call(
        request,
        "export_slice_file",
        filters=body.get("filters") or {},
        resources=body.get("resources"),
        limit=body.get("limit"),
        cursor=body.get("cursor"),
    )
    return FileResponse(
        result.path,
        media_type=result.content_type,
        filename="omnipath_relations.parquet",
        headers=export_headers(result),
        background=BackgroundTask(_unlink, result.path),
    )
