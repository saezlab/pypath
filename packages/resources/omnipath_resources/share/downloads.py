#!/usr/bin/env python
# -*- coding: utf-8 -*-

#
#  This file is part of the `omnipath_resources` Python module
#
#  Copyright 2014-2023
#  EMBL, EMBL-EBI, Uniklinik RWTH Aachen, Heidelberg University
#
#  Authors: see the file `README.rst`
#  Contact: Dénes Türei (turei.denes@gmail.com)
#
#  Distributed under the GPLv3 License.
#  See accompanying file LICENSE.txt or copy at
#      https://www.gnu.org/licenses/gpl-3.0.html
#
#  Website: https://docs.omnipathdb.org/resources/
#

"""
Shared DownloadManager instance for pypath.
"""

import os
from pathlib import Path
import threading
from typing import Optional, List

from dotenv import load_dotenv

import omnipath_resources.share.settings as settings
from dlmachine import DownloadManager
from cachedir._open import Opener


def _load_env_file() -> None:
    """Load environment variables from the nearest local `.env` file."""

    for base in (Path.cwd(), *Path.cwd().parents):

        env_path = base / '.env'

        if env_path.exists():
            load_dotenv(env_path, override=False)
            break


def _resolve_data_dir() -> Path:
    """Resolve download storage directory for inputs_v2 raw files."""

    _load_env_file()

    configured = (
        os.environ.get(settings.ENV['data_dir']) or
        settings.get('cachedir')
    )
    data_dir = Path(configured)
    data_dir.mkdir(parents=True, exist_ok=True)

    return data_dir


def get_data_dir() -> Path:
    """Return the configured download storage directory for inputs_v2 raw files."""

    return _resolve_data_dir()


# Kept as module-level constant for compatibility with modules importing DATA_DIR
DATA_DIR = get_data_dir()


_thread_local = threading.local()


class _DownloadManagerProxy:
    """Thread-safe compatibility proxy for legacy `from ... import dm` imports."""

    def __getattr__(self, name: str):
        return getattr(get_download_manager(), name)


class _PypathDownloadManager(DownloadManager):
    """Finite connect/read waits for shared downloads, including legacy callers."""

    def download(self, url, *args, **kwargs):
        # Requests interprets timeout as socket inactivity, not total transfer
        # duration: a large download can continue while it is making progress.
        for key, env, default in (
            ('connecttimeout', settings.ENV['connect_timeout'], 30),
            ('timeout', settings.ENV['read_timeout'], 120),
        ):
            value = float(os.environ.get(env, default))
            if not 0 < value < float('inf'):
                raise ValueError(f'{env} must be a finite positive number')
            kwargs.setdefault(key, value)
        kwargs.setdefault('retries', 1)
        return super().download(url, *args, **kwargs)


def get_download_manager() -> DownloadManager:
    """
    Get the shared DownloadManager instance configured with the data folder of omnipath-resources.

    Returns:
        DownloadManager: Configured download manager instance.
    """
    manager = getattr(_thread_local, 'download_manager', None)
    if manager is None:
        manager = _PypathDownloadManager(
            path=str(_resolve_data_dir()),
            config={'backend': 'requests'},
        )
        _thread_local.download_manager = manager
    return manager


# Backwards-compatible proxy used by older modules which import `dm`.
dm = _DownloadManagerProxy()


_HTML_EXTENSIONS = frozenset({'html', 'htm', 'xhtml'})


def _is_error_page(path: Path, ext: Optional[str]) -> bool:
    """An HTML document where the caller expects some other format.

    Compressed and binary files never start with ``<``, and XML declares
    itself with ``<?xml``, so only a page saved in place of the data matches.
    """

    # An extension given as '.html' or 'html' alike.
    suffix = (ext or path.suffix).lstrip('.').lower()
    if suffix in _HTML_EXTENSIONS or not path.is_file():
        return False
    with path.open('rb') as handle:
        head = handle.read(512).lstrip().lower()
    return head.startswith((b'<!doctype html', b'<html'))


def _set_aside(path: Path) -> Path:
    kept = path.with_name(f'{path.name}.error.html')
    path.replace(kept)
    return kept


def download_and_open(
        url: str,
        filename: str,
        subfolder: str,
        large: bool = True,
        encoding: str = 'utf-8',
        default_mode: str = 'r',
        ext: Optional[str] = None,
        needed: Optional[List[str]] = None,
        **download_kwargs,
    ) -> Opener:
    """
    Download a file and open it with curl.Curl-compatible interface.

    This function combines download with automatic extraction/opening,
    returning an Opener instance that mimics curl.Curl behavior.

    Args:
        url: URL to download
        filename: Filename to save as
        subfolder: Subfolder in the data directory
        large: If True, return file handles for streaming (default: True)
        encoding: Text encoding (default: 'utf-8')
        default_mode: File mode 'r' for text, 'rb' for binary (default: 'r')
        ext: File extension for compression detection ('zip', 'gz', 'tar.gz', etc.)
        needed: For archives, list of specific files to extract (default: all)
        **download_kwargs: Additional arguments passed to dm.download() (e.g., query, post)

    Returns:
        Opener instance with a .result attribute containing:
        - For zip/tar files: dict mapping filenames to file handles (if large=True)
        - For gz files: file handle
        - For plain files: file handle

    Example:
        >>> # For zip files - returns dict like curl.Curl
        >>> opener = download_and_open(url, 'data.zip', 'mydata')
        >>> for filename, handle in opener.result.items():
        >>>     # process file

        >>> # For plain files
        >>> opener = download_and_open(url, 'data.txt', 'mydata')
        >>> for line in opener.result:
        >>>     # process line
    """

    data_dir = _resolve_data_dir()

    # Download the file to a deterministic path
    target_dir = data_dir / subfolder
    target_dir.mkdir(parents=True, exist_ok=True)
    file_path = target_dir / filename
    if file_path.exists() and file_path.stat().st_size == 0:
        file_path.unlink()
    dm = get_download_manager()
    dm.download(url, dest=str(file_path), **download_kwargs)
    if _is_error_page(file_path, ext):
        # A server error saved under the data file's name would parse as an
        # empty table. Keep it for inspection and fetch once more.
        _set_aside(file_path)
        dm.download(
            url,
            dest=str(file_path),
            **{**download_kwargs, 'force_download': True},
        )
        if _is_error_page(file_path, ext):
            kept = _set_aside(file_path)
            raise RuntimeError(
                f'{url} returned an HTML page instead of {filename}; '
                f'kept as {kept}'
            )

    # Use Opener to handle extraction/opening
    # Return the opener itself so it stays alive and keeps files open
    opener = Opener(
        path=str(file_path),
        ext=ext,
        needed=needed,
        large=large,
        default_mode=default_mode,
        encoding=encoding,
    )

    return opener


def fetch_text(url: str, **kwargs) -> str:
    """The body of ``url`` as text, read through the shared download manager and not saved.

    Inputs that fetch a page or a small document use this rather than an HTTP client of
    their own, so that they share the manager's CA bundle, timeouts and retries. Keyword
    arguments (``headers``, ``force_download``, ...) go to the manager.
    """
    buffer = get_download_manager().download(url, dest=False, **kwargs)
    if buffer is None:
        raise RuntimeError(f'Download returned no data: {url}')
    return buffer.getvalue().decode('utf-8')
