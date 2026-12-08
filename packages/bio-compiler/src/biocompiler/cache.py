"""Content-addressed incremental dependency DAG cache.

Generalizes ``physiology-workbench/incremental/replay_cache.py``: each node's cache key
is the SHA-256 of its transform version + its upstream dependency keys. Editing a single
input cell or calibration parameter invalidates only transitive descendants and reuses
all unaffected summaries, with verifiable equivalence against a clean full replay.
"""

from __future__ import annotations

import hashlib
import json
from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any


def _digest(payload: Any) -> str:
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False).encode(
        "utf-8"
    )
    return hashlib.sha256(raw).hexdigest()


@dataclass
class _CacheEntry:
    key: str
    value: Any


@dataclass
class ReplayStats:
    recomputed: list[str] = field(default_factory=list)
    reused: list[str] = field(default_factory=list)


class IncrementalDAG:
    """In-memory (or JSON-serializable) content-addressed computation graph."""

    def __init__(self) -> None:
        self._entries: dict[str, _CacheEntry] = {}
        self._stats = ReplayStats()

    def reset_stats(self) -> ReplayStats:
        prev = self._stats
        self._stats = ReplayStats()
        return prev

    @property
    def stats(self) -> ReplayStats:
        return self._stats

    def leaf(self, name: str, value: Any) -> tuple[str, Any]:
        """Register an immutable input leaf and return ``(content_sha256, value)``."""
        key = _digest({"kind": "leaf", "name": name, "value": value})
        prev = self._entries.get(name)
        if prev is not None and prev.key == key:
            self._stats.reused.append(name)
        else:
            self._entries[name] = _CacheEntry(key=key, value=value)
            self._stats.recomputed.append(name)
        return key, value

    def compute(
        self,
        name: str,
        dep_keys: dict[str, str],
        fn: Callable[[], Any],
        *,
        version: str = "v1",
    ) -> tuple[str, Any]:
        """Compute ``fn()`` only when ``dep_keys`` or ``version`` changed since last run."""
        key = _digest({"kind": "node", "name": name, "version": version, "deps": dep_keys})
        prev = self._entries.get(name)
        if prev is not None and prev.key == key:
            self._stats.reused.append(name)
            return key, prev.value
        val = fn()
        self._entries[name] = _CacheEntry(key=key, value=val)
        self._stats.recomputed.append(name)
        return key, val

    def clear(self) -> None:
        self._entries.clear()
        self._stats = ReplayStats()
