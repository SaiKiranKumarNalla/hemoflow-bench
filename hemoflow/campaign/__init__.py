"""hemoflow.campaign - design sampling (paired, GCI), Roache GCI, resume-safe manifest and backend-agnostic runner.

Design ``.jsonl`` files live in ``recipes/designs``. Import submodules explicitly (some designs need ``cfd.gen``).
"""
from __future__ import annotations

from hemoflow.campaign.manifest import (
    append_manifest_row,
    dedupe_manifest_rows,
    last_ok_rows,
    load_design_jsonl,
    load_manifest,
    write_manifest,
)
from hemoflow.campaign.runner import run_campaign

__all__ = [
    "append_manifest_row", "dedupe_manifest_rows", "last_ok_rows", "load_design_jsonl", "load_manifest",
    "run_campaign", "write_manifest",
]
