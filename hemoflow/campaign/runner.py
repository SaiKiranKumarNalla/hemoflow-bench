"""Backend-agnostic, resume-safe batch runner.

``run_campaign(backend, cases, workdir)`` runs every case through a registered :class:`Backend`
(``backend.run(case, workdir) -> FlowResult``), appends one row per run to an append-only JSONL manifest and skips
``run_id`` s whose latest manifest row is ``ok`` (resume). Execution modes:

* ``executor="local"`` - in this process (``workers`` threads; each backend call is isolated by its own workdir);
* ``executor="docker"`` - one ``docker run`` per case executing :mod:`hemoflow.campaign.worker` in ``image``.

Case records are plain dicts (the design ``.jsonl`` rows) with at least ``run_id`` and ``family``. Heavy solver
dependencies are imported only by the backend, never here.
"""
from __future__ import annotations

import concurrent.futures
import json
import shutil
import subprocess
import sys
import time
from collections.abc import Callable, Iterable, Mapping
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from hemoflow import registry as _registry
from hemoflow.campaign.manifest import append_manifest_row, compute_sha256, last_ok_rows, load_manifest

DEFAULT_MANIFEST_NAME = "manifest.jsonl"


def resolve_backend(backend: Any) -> Any:
    """Backend instance from a registry name (kind ``"backend"``) or pass an instance through."""
    if isinstance(backend, str):
        try:
            obj = _registry.get_plugin("backend", backend)
        except ValueError as exc:  # registry without a "backend" kind
            raise LookupError(f"backend {backend!r} cannot be resolved: {exc}") from exc
        return obj() if isinstance(obj, type) else obj
    return backend


def case_record(case: Any) -> dict[str, Any]:
    """Normalise a case (mapping or object with attributes) to a dict with ``run_id`` and ``family``."""
    rec = dict(case) if isinstance(case, Mapping) else dict(vars(case))
    if "run_id" not in rec:
        raise KeyError("case record needs a 'run_id'")
    rec.setdefault("family", "NA")
    return rec


def _result_scalars(result: Any) -> dict[str, Any]:
    scalars = getattr(result, "scalars", None)
    if scalars is None and isinstance(result, Mapping):
        scalars = result.get("scalars")
    if scalars is None:
        scalars = (getattr(result, "metadata", None) or {}).get("scalars")
    return dict(scalars or {})


def _save_result(result: Any, npz_path: Path) -> Path | None:
    for meth in ("save", "to_npz"):
        fn = getattr(result, meth, None)
        if callable(fn):
            npz_path.parent.mkdir(parents=True, exist_ok=True)
            fn(npz_path)
            return npz_path
    return None


def execute_case(backend: Any, record: dict[str, Any], workdir: Path, keep_cases: bool = False) -> dict[str, Any]:
    """Run one case in-process and return its manifest row (never raises)."""
    run_id, family = str(record["run_id"]), str(record["family"]).upper()
    case_dir = workdir / "cases" / family / run_id
    npz_path = workdir / "npz" / family / f"{run_id}.npz"
    t0 = time.monotonic()
    row: dict[str, Any] = {
        "run_id": run_id, "family": family, "status": "failed", "reason": None, "scalars": None,
        "sha256": None, "npz_path": None, "params": dict(record),
        "backend": getattr(backend, "name", type(backend).__name__),
        "timestamp": datetime.now(timezone.utc).isoformat(),
    }
    try:
        if case_dir.exists():
            shutil.rmtree(case_dir)
        case_dir.mkdir(parents=True)
        result = backend.run(record, case_dir)
        status = (getattr(result, "metadata", None) or {}).get("status", "ok")
        saved = _save_result(result, npz_path)
        row.update(
            status="ok" if status == "ok" else "failed",
            reason=None if status == "ok" else str(status),
            scalars=_result_scalars(result),
            npz_path=str(saved) if saved else None,
            sha256=compute_sha256(saved) if saved else None,
        )
        if not keep_cases:
            shutil.rmtree(case_dir, ignore_errors=True)
    except Exception as exc:  # noqa: BLE001 - a failed case must not stop the campaign
        row["reason"] = f"{type(exc).__name__}: {exc}"
    row["params"]["wall_seconds"] = round(time.monotonic() - t0, 4)
    return row


def docker_command(image: str, workdir: Path, backend: str, record_path: Path) -> list[str]:
    """``docker run`` command line executing one case via :mod:`hemoflow.campaign.worker`."""
    return [
        "docker", "run", "--rm", "-v", f"{Path(workdir).resolve()}:/work", image,
        "python3", "-m", "hemoflow.campaign.worker", "--backend", backend,
        "--record", f"/work/{record_path.relative_to(workdir).as_posix()}", "--workdir", "/work",
    ]


def _execute_docker(backend_name: str, record: dict[str, Any], workdir: Path, image: str, timeout: float) -> dict[str, Any]:
    job = workdir / "jobs" / str(record["run_id"])
    job.mkdir(parents=True, exist_ok=True)
    rec_path = job / "record.json"
    rec_path.write_text(json.dumps(record), encoding="utf-8")
    proc = subprocess.run(docker_command(image, workdir, backend_name, rec_path), capture_output=True, text=True,
                          timeout=timeout, check=False)
    res = job / "row.json"
    if proc.returncode == 0 and res.is_file():
        return json.loads(res.read_text(encoding="utf-8"))
    tail = " | ".join((proc.stderr or proc.stdout or "").strip().splitlines()[-5:])
    return {"run_id": str(record["run_id"]), "family": str(record["family"]).upper(), "status": "failed",
            "reason": f"docker exit {proc.returncode}: {tail}", "scalars": None, "sha256": None,
            "npz_path": None, "params": dict(record)}


def run_campaign(
    backend: Any,
    cases: Iterable[Any],
    workdir: Path,
    *,
    executor: str = "local",
    workers: int = 1,
    manifest_name: str = DEFAULT_MANIFEST_NAME,
    ids: set[str] | None = None,
    retry_failed: bool = True,
    keep_cases: bool = False,
    image: str = "ghcr.io/fenics/dolfinx/dolfinx:v0.9.0",
    timeout: float = 1800.0,
    on_row: Callable[[dict[str, Any]], None] | None = None,
) -> dict[str, Any]:
    """Run ``cases`` through ``backend`` (registry name or instance); resume-safe. Returns a summary dict."""
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    manifest = workdir / manifest_name
    records = [case_record(c) for c in cases]
    if ids is not None:
        records = [r for r in records if str(r["run_id"]) in ids]
    done = set(last_ok_rows(load_manifest(manifest)))
    latest = {str(r["run_id"]): r for r in load_manifest(manifest)}
    todo = [
        r for r in records
        if str(r["run_id"]) not in done and (retry_failed or str(r["run_id"]) not in latest)
    ]
    skipped = len(records) - len(todo)

    if executor == "local":
        be = resolve_backend(backend)
        work = lambda rec: execute_case(be, rec, workdir, keep_cases)  # noqa: E731
    elif executor == "docker":
        if not isinstance(backend, str):
            raise ValueError("docker executor needs the backend registry name (str)")
        work = lambda rec: _execute_docker(backend, rec, workdir, image, timeout)  # noqa: E731
    else:
        raise ValueError(f"unknown executor {executor!r}; expected 'local' or 'docker'")

    rows: list[dict[str, Any]] = []

    def _record(row: dict[str, Any]) -> None:
        append_manifest_row(manifest, row)
        rows.append(row)
        if on_row is not None:
            on_row(row)

    if workers <= 1:
        for rec in todo:
            _record(work(rec))
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            for fut in concurrent.futures.as_completed([pool.submit(work, r) for r in todo]):
                _record(fut.result())
    n_ok = sum(r["status"] == "ok" for r in rows)
    return {"requested": len(records), "skipped": skipped, "run": len(rows), "ok": n_ok,
            "failed": len(rows) - n_ok, "manifest": str(manifest), "python": sys.version.split()[0]}
