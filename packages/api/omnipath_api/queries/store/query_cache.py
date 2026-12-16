"""Bounded result cache that shares simultaneous identical read queries."""

from collections import OrderedDict
from concurrent.futures import Future
from copy import deepcopy
import json
import threading


def normalized(value):
    """Facet arrays are sets; omitted and empty fields have the same meaning."""
    if isinstance(value, dict):
        return {
            k: normalized(v)
            for k, v in sorted(value.items())
            if v is not None and v != [] and v != {}
        }
    if isinstance(value, (list, tuple)):
        return sorted({json.dumps(normalized(v), sort_keys=True) for v in value})
    return value


class QueryCache:
    def __init__(self, max_entries=128, max_bytes=32 * 1024**2):
        self.max_entries, self.max_bytes = max_entries, max_bytes
        self.lock = threading.Lock()
        self.entries = OrderedDict()
        self.pending = {}
        self.bytes = 0

    def clear(self):
        with self.lock:
            self.entries.clear()
            self.bytes = 0

    def get(self, key, compute):
        with self.lock:
            if key in self.entries:
                value, _ = self.entries[key]
                self.entries.move_to_end(key)
                return deepcopy(value)
            future = self.pending.get(key)
            owner = future is None
            if owner:
                future = self.pending[key] = Future()
        if not owner:
            return deepcopy(future.result())
        try:
            value = compute()
            # JSON text (the step queries' answers) counts as it is, not escaped again
            size = (
                len(value.encode())
                if isinstance(value, str)
                else len(json.dumps(value, default=str).encode())
            )
            with self.lock:
                if size <= self.max_bytes:
                    self.entries[key] = (deepcopy(value), size)
                    self.bytes += size
                    while len(self.entries) > self.max_entries or self.bytes > self.max_bytes:
                        _, (_, removed) = self.entries.popitem(last=False)
                        self.bytes -= removed
            future.set_result(value)
            return deepcopy(value)
        except BaseException as exc:
            future.set_exception(exc)
            raise
        finally:
            with self.lock:
                self.pending.pop(key, None)


class StepCache:
    """Bounded cache of step results (Arrow tables, lists, values) of the step-file
    queries, by size; results are not copied, they are read only."""

    def __init__(self, max_entries=32, max_bytes=512 * 1024**2):
        self.max_entries, self.max_bytes = max_entries, max_bytes
        self.lock = threading.Lock()
        self.entries = OrderedDict()
        self.bytes = 0

    @staticmethod
    def _size(value):
        nbytes = getattr(value, "nbytes", None)
        return int(nbytes) if nbytes is not None else len(repr(value))

    def clear(self):
        with self.lock:
            self.entries.clear()
            self.bytes = 0

    def get(self, key, compute):
        key = json.dumps(key, default=str)
        with self.lock:
            if key in self.entries:
                self.entries.move_to_end(key)
                return self.entries[key][0]
        value = compute()
        size = self._size(value)
        with self.lock:
            if size <= self.max_bytes and key not in self.entries:
                self.entries[key] = (value, size)
                self.bytes += size
                while len(self.entries) > self.max_entries or self.bytes > self.max_bytes:
                    _, (_, removed) = self.entries.popitem(last=False)
                    self.bytes -= removed
        return value
