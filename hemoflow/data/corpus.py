"""Corpus dataset API: manifest + per-run ``.npz`` files -> arrays, masks, grids, normalisation, splits.

Layout expected under ``root``::

    manifest.jsonl                 append-only rows (run_id, family, status, scalars, params, ...)
    npz/<FAMILY>/<run_id>.npz      grid_x, grid_y, grid_mask, grid_<field> (ny, nx), outlet_*, params (JSON string)

Only the last ``ok`` row per ``run_id`` counts. Host-safe: numpy only.
"""
from __future__ import annotations

import json
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from hemoflow.campaign.manifest import last_ok_rows, load_manifest

DEFAULT_FIELDS: tuple[str, ...] = ("ux", "uy", "p", "phi")


@dataclass
class Sample:
    """One run: manifest row + grid arrays (+ mask) + params."""

    run_id: str
    family: str
    row: dict[str, Any]
    arrays: dict[str, np.ndarray]
    params: dict[str, Any]

    @property
    def mask(self) -> np.ndarray:
        return self.arrays["grid_mask"]

    @property
    def grid(self) -> tuple[np.ndarray, np.ndarray]:
        return self.arrays["grid_x"], self.arrays["grid_y"]

    def field(self, name: str) -> np.ndarray:
        return self.arrays[name if name.startswith("grid_") else f"grid_{name}"]


class Corpus:
    def __init__(self, root: str | Path, manifest_name: str = "manifest.jsonl", npz_dir: str | Path | None = None):
        self.root = Path(root)
        self.manifest_path = self.root / manifest_name
        self.npz_dir = Path(npz_dir) if npz_dir is not None else self.root / "npz"
        self._rows = last_ok_rows(load_manifest(self.manifest_path))

    def __len__(self) -> int:
        return len(self._rows)

    @property
    def rows(self) -> dict[str, dict[str, Any]]:
        return dict(self._rows)

    def families(self) -> list[str]:
        return sorted({str(r["family"]).upper() for r in self._rows.values()})

    def run_ids(self, family: str | None = None) -> list[str]:
        fam = None if family is None else family.upper()
        return sorted(rid for rid, r in self._rows.items() if fam is None or str(r["family"]).upper() == fam)

    def npz_path(self, run_id: str) -> Path:
        row = self._rows[run_id]
        return self.npz_dir / str(row["family"]).upper() / f"{run_id}.npz"

    def load(self, run_id: str, keys: Sequence[str] | None = None) -> Sample:
        row = self._rows[run_id]
        with np.load(self.npz_path(run_id)) as data:
            names = [k for k in data.files if k != "params" and (keys is None or k in keys)]
            arrays = {k: data[k] for k in names}
            params = json.loads(str(data["params"])) if "params" in data.files else dict(row.get("params") or {})
        return Sample(run_id, str(row["family"]).upper(), row, arrays, params)

    def scalar_table(self, keys: Sequence[str], run_ids: Sequence[str] | None = None) -> np.ndarray:
        """(n_runs, len(keys)) manifest scalars (NaN where missing/None)."""
        ids = self.run_ids() if run_ids is None else list(run_ids)
        out = np.full((len(ids), len(keys)), np.nan)
        for i, rid in enumerate(ids):
            sc = self._rows[rid].get("scalars") or {}
            for j, k in enumerate(keys):
                v = sc.get(k)
                if v is not None:
                    out[i, j] = float(v)
        return out

    def stack(self, family: str, fields: Sequence[str] = DEFAULT_FIELDS, run_ids: Sequence[str] | None = None):
        """Stack one family's runs: ``x`` (N, C, ny, nx) float32, ``mask`` (N, ny, nx) bool, ``run_ids``.

        Grids are fixed per family, so a family stacks without resampling. Values outside the mask are zeroed.
        """
        ids = self.run_ids(family) if run_ids is None else list(run_ids)
        xs, ms = [], []
        for rid in ids:
            s = self.load(rid)
            xs.append(np.stack([s.field(f) for f in fields]).astype(np.float32))
            ms.append(s.mask)
        if not ids:
            return {"x": np.zeros((0, len(fields), 0, 0), np.float32), "mask": np.zeros((0, 0, 0), bool), "run_ids": []}
        x, m = np.stack(xs), np.stack(ms)
        return {"x": np.where(m[:, None], x, 0.0).astype(np.float32), "mask": m, "run_ids": ids}

    def norm_stats(self, fields: Sequence[str] = DEFAULT_FIELDS, run_ids: Sequence[str] | None = None) -> dict[str, dict[str, float]]:
        """Per-field mean/std over fluid pixels of ``run_ids`` (pooled across families; pass train ids only)."""
        ids = self.run_ids() if run_ids is None else list(run_ids)
        n = {f: 0 for f in fields}
        s1 = {f: 0.0 for f in fields}
        s2 = {f: 0.0 for f in fields}
        for rid in ids:
            smp = self.load(rid)
            m = smp.mask
            for f in fields:
                v = smp.field(f)[m].astype(np.float64)
                n[f] += v.size
                s1[f] += float(v.sum())
                s2[f] += float((v * v).sum())
        out = {}
        for f in fields:
            mean = s1[f] / max(n[f], 1)
            var = max(s2[f] / max(n[f], 1) - mean * mean, 0.0)
            out[f] = {"mean": mean, "std": float(np.sqrt(var)) or 1.0, "count": n[f]}
        return out

    def split(self, fractions: tuple[float, float, float] = (0.7, 0.15, 0.15), seed: int = 0) -> dict[str, list[str]]:
        """Random train/val/test split stratified by family (each family is split with the same fractions)."""
        if not np.isclose(sum(fractions), 1.0):
            raise ValueError("fractions must sum to 1")
        rng = np.random.default_rng(seed)
        out: dict[str, list[str]] = {"train": [], "val": [], "test": []}
        for fam in self.families():
            ids = self.run_ids(fam)
            perm = rng.permutation(len(ids))
            n_tr, n_va = int(round(fractions[0] * len(ids))), int(round(fractions[1] * len(ids)))
            parts = {"train": perm[:n_tr], "val": perm[n_tr:n_tr + n_va], "test": perm[n_tr + n_va:]}
            for k, idx in parts.items():
                out[k] += [ids[i] for i in sorted(idx)]
        return {k: sorted(v) for k, v in out.items()}

    def leave_one_family_out(self, family: str, val_fraction: float = 0.15, seed: int = 0) -> dict[str, list[str]]:
        """Test = every run of ``family``; train/val = random split of the remaining families."""
        fam = family.upper()
        if fam not in self.families():
            raise KeyError(f"family {family!r} not in corpus: {self.families()}")
        rest = [rid for rid in self.run_ids() if str(self._rows[rid]["family"]).upper() != fam]
        perm = np.random.default_rng(seed).permutation(len(rest))
        n_val = int(round(val_fraction * len(rest)))
        val = sorted(rest[i] for i in perm[:n_val])
        train = sorted(rest[i] for i in perm[n_val:])
        return {"train": train, "val": val, "test": self.run_ids(fam)}
