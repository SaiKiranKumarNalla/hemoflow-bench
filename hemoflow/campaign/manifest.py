"""Resume-safe campaign manifest (append-only JSONL), design-file loading, checksums and GCS helpers.

Backend-agnostic: used by :mod:`hemoflow.campaign.runner` and by the legacy OpenFOAM/FEniCSx batch scripts.
"""
from __future__ import annotations

import hashlib
import json
import subprocess
from collections.abc import Mapping
from pathlib import Path
from typing import Any

# Relative change above which a re-run scalar is reported as non-reproducible (T7 Part 1).
REPRODUCIBILITY_REL_TOL = 1e-6


def load_design_jsonl(design_path: Path, ids: set[str] | None = None) -> list[dict[str, Any]]:
    """Read design records from a JSONL file, optionally filtering by ``run_id``."""
    records: list[dict[str, Any]] = []
    with Path(design_path).open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            rec = json.loads(s)
            if ids is None or str(rec["run_id"]) in ids:
                records.append(rec)
    return records


def load_manifest(manifest_path: Path) -> list[dict[str, Any]]:
    """Load JSONL manifest entries from disk (returns empty list if missing)."""
    if not manifest_path.is_file():
        return []
    rows: list[dict[str, Any]] = []
    with manifest_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s:
                rows.append(json.loads(s))
    return rows


def append_manifest_row(manifest_path: Path, row: Mapping[str, Any]) -> None:
    """Append one JSON object line to ``manifest.jsonl``."""
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    with manifest_path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(row, sort_keys=False) + "\n")


def dedupe_manifest_rows(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Collapse append-only manifest rows to one row per ``run_id``, keeping the latest.

    The manifest is append-only (retries add a row), so a ``failed`` row can be followed by an
    ``ok`` row for the same ``run_id``. The last occurrence in file order wins (T7 v2.3).
    """
    latest: dict[str, dict[str, Any]] = {}
    for row in rows:
        latest[str(row.get("run_id"))] = row
    return list(latest.values())


def write_manifest(manifest_path: Path, rows: list[dict[str, Any]]) -> None:
    """Rewrite ``manifest_path`` with exactly ``rows`` (used by ``--dedupe-manifest``)."""
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = manifest_path.with_suffix(manifest_path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as fh:
        for row in rows:
            fh.write(json.dumps(row, sort_keys=False) + "\n")
    tmp.replace(manifest_path)


def scalar_reproducibility_diffs(
    previous: Mapping[str, Any] | None,
    current: Mapping[str, Any] | None,
    rel_tol: float = REPRODUCIBILITY_REL_TOL,
) -> dict[str, dict[str, float]]:
    """Report scalars whose re-run value changed by more than ``rel_tol`` relative.

    Returns ``{scalar_name: {"previous": .., "current": .., "rel_change": ..}}`` for scalars that
    moved (runs must be reproducible), ignoring scalars that are ``None`` on either side.
    """
    diffs: dict[str, dict[str, float]] = {}
    if not previous or not current:
        return diffs
    for key, cur in current.items():
        prev = previous.get(key)
        if cur is None or prev is None:
            continue
        cur_f, prev_f = float(cur), float(prev)
        scale = max(abs(prev_f), abs(cur_f), 1e-30)
        rel = abs(cur_f - prev_f) / scale
        if rel > rel_tol:
            diffs[key] = {"previous": prev_f, "current": cur_f, "rel_change": rel}
    return diffs


def compute_sha256(path: Path) -> str:
    """Compute hex SHA-256 checksum of a file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def gcs_download_if_exists(gcs_uri: str, local_path: Path) -> bool:
    """Download ``gcs_uri`` to ``local_path`` if it exists in the bucket."""
    local_path.parent.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(
        ["gcloud", "storage", "cp", gcs_uri, str(local_path)],
        capture_output=True,
        text=True,
        check=False,
    )
    return proc.returncode == 0


def gcs_upload_file(local_path: Path, gcs_uri: str) -> None:
    """Upload a local file to GCS via ``gcloud storage cp``."""
    proc = subprocess.run(
        ["gcloud", "storage", "cp", str(local_path), gcs_uri],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"gcloud storage cp failed for {gcs_uri}: {proc.stderr.strip()}")


def last_ok_rows(rows: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """Last ``ok`` manifest row per ``run_id`` (append-only manifest: a later failed retry never hides an ok run)."""
    out: dict[str, dict[str, Any]] = {}
    for r in rows:
        if r.get("status") == "ok":
            out[str(r["run_id"])] = r
    return out
