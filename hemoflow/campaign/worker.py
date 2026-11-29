"""Container entry point: ``python -m hemoflow.campaign.worker --backend NAME --record record.json --workdir DIR``.

Runs one case through the named backend and writes ``jobs/<run_id>/row.json`` (the manifest row).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from hemoflow.campaign.runner import execute_case, resolve_backend


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--backend", required=True)
    ap.add_argument("--record", type=Path, required=True)
    ap.add_argument("--workdir", type=Path, required=True)
    args = ap.parse_args(argv)
    record = json.loads(args.record.read_text(encoding="utf-8"))
    row = execute_case(resolve_backend(args.backend), record, args.workdir)
    (args.record.parent / "row.json").write_text(json.dumps(row), encoding="utf-8")
    return 0 if row["status"] == "ok" else 1


if __name__ == "__main__":
    raise SystemExit(main())
