"""Versioned npz / manifest I/O.

Every ``.npz`` written through :func:`save_npz` carries ``schema_version`` so readers can
refuse or migrate old layouts.  Manifests are append-only JSON-lines files, one record per run.
"""
from __future__ import annotations

import json
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

import numpy as np

from .errors import SchemaError

__all__ = ["SCHEMA_VERSION", "save_npz", "load_npz", "append_manifest", "load_manifest", "REQUIRED_MANIFEST_KEYS"]

SCHEMA_VERSION = 1
REQUIRED_MANIFEST_KEYS = ("run_id", "status")


def save_npz(path: str | Path, arrays: Mapping[str, Any], meta: Mapping[str, Any] | None = None) -> Path:
    """Write ``arrays`` compressed, plus ``schema_version`` and optional JSON ``meta``."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {k: np.asarray(v) for k, v in arrays.items()}
    if "schema_version" in payload or "meta_json" in payload:
        raise SchemaError("'schema_version' and 'meta_json' are reserved array names")
    payload["schema_version"] = np.asarray(SCHEMA_VERSION)
    if meta is not None:
        payload["meta_json"] = np.asarray(json.dumps(dict(meta), sort_keys=True))
    np.savez_compressed(path, **payload)
    return path


def load_npz(path: str | Path, max_version: int = SCHEMA_VERSION) -> tuple[dict[str, np.ndarray], dict[str, Any]]:
    """Read an npz written by :func:`save_npz`; returns ``(arrays, meta)``."""
    with np.load(Path(path), allow_pickle=False) as z:
        data = {k: z[k] for k in z.files}
    version = int(data.pop("schema_version", 0))
    if version == 0:
        raise SchemaError(f"{path}: missing schema_version (not written by hemoflow.core.io)")
    if version > max_version:
        raise SchemaError(f"{path}: schema_version {version} is newer than supported {max_version}")
    meta_raw = data.pop("meta_json", None)
    meta = json.loads(str(meta_raw)) if meta_raw is not None else {}
    return data, meta


def append_manifest(path: str | Path, record: Mapping[str, Any]) -> None:
    """Append one record (validated for required keys) to a JSON-lines manifest."""
    missing = [k for k in REQUIRED_MANIFEST_KEYS if k not in record]
    if missing:
        raise SchemaError(f"manifest record missing keys {missing}")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as fh:
        fh.write(json.dumps(dict(record), sort_keys=True, default=str) + "\n")


def load_manifest(path: str | Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    p = Path(path)
    if not p.exists():
        return rows
    for line in p.read_text().splitlines():
        if line.strip():
            rows.append(json.loads(line))
    return rows
