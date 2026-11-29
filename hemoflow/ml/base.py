"""Surrogate protocol and Dataset for :mod:`hemoflow.ml` (host-safe: NumPy + stdlib only).

A :class:`Dataset` is a collection of ``(inputs, fields, mask)`` triples:

- ``inputs``: ``(n, d)`` design parameters (e.g. Re, phi_in, geometry ratios);
- ``fields``: ``dict[str, ndarray]`` — each field has leading dimension ``n``; scalars are
  ``(n,)`` (e.g. ``dp_star``, window fractions), grid fields are ``(n, ny, nx)``;
- ``mask``: optional boolean array, either ``(n,)`` (per-sample) or broadcastable to each
  field (e.g. ``(n, ny, nx)`` fluid mask); ``None`` means "everything valid".

The :class:`Surrogate` protocol (see ``docs/design/ARCHITECTURE_v0.3.md``) is
``fit(dataset, cfg)`` / ``predict(inputs) -> fields`` / ``save(path)`` / ``load(path)``.
Concrete surrogates live in :mod:`hemoflow.ml.surrogates` (mlp / fno / mgn) and import
torch lazily, so importing this module never pulls torch.
"""
from __future__ import annotations

import pickle
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping, Protocol, runtime_checkable

import numpy as np

__all__ = [
    "Dataset",
    "Surrogate",
    "check_surrogate",
    "save_surrogate",
    "load_surrogate",
]


@dataclass
class Dataset:
    """``(inputs, fields, mask)`` training/evaluation data for a surrogate."""

    inputs: np.ndarray                                   # (n, d)
    fields: dict[str, np.ndarray]                        # name -> (n, ...)
    mask: np.ndarray | None = None                       # (n,) or broadcastable to each field
    grid: tuple[np.ndarray, np.ndarray] | None = None    # optional (x, y) grid of field arrays
    meta: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.inputs = np.asarray(self.inputs, dtype=float)
        if self.inputs.ndim != 2:
            raise ValueError(f"inputs must be (n, d), got shape {self.inputs.shape}")
        self.fields = {k: np.asarray(v) for k, v in self.fields.items()}
        if not self.fields:
            raise ValueError("fields must be a non-empty dict")
        n = self.inputs.shape[0]
        for name, arr in self.fields.items():
            if arr.shape[0] != n:
                raise ValueError(
                    f"field {name!r} has leading dim {arr.shape[0]}, expected n = {n}"
                )
        if self.mask is not None:
            self.mask = np.asarray(self.mask, dtype=bool)
            if self.mask.shape != (n,):
                # grid mask: per-sample (n, ...) or shared (...); must match every
                # grid field (ndim >= 2); scalar fields ignore the mask
                grid = [(k, a) for k, a in self.fields.items() if a.ndim >= 2]
                if not grid:
                    raise ValueError(
                        f"mask shape {self.mask.shape} is not per-sample ({(n,)},) and the "
                        "dataset has no grid fields"
                    )
                for name, arr in grid:
                    if self.mask.shape not in (arr.shape, arr.shape[1:]):
                        raise ValueError(
                            f"mask shape {self.mask.shape} matches neither field {name!r} "
                            f"shape {arr.shape} nor its shared trailing shape {arr.shape[1:]}"
                        )
        if self.grid is not None:
            gx, gy = (np.asarray(g, dtype=float) for g in self.grid)
            self.grid = (gx, gy)

    @property
    def n_samples(self) -> int:
        return int(self.inputs.shape[0])

    @property
    def n_inputs(self) -> int:
        return int(self.inputs.shape[1])

    def scalar_fields(self) -> dict[str, np.ndarray]:
        """Fields with shape ``(n,)`` — the scalar-output targets (Δp*, window fractions)."""
        return {k: v for k, v in self.fields.items() if v.ndim == 1}

    def field_shapes(self) -> dict[str, tuple[int, ...]]:
        return {k: v.shape for k, v in self.fields.items()}

    def to_npz(self, path) -> None:
        """Write the dataset to a single ``.npz`` (inputs/fields/mask/grid/meta)."""
        arrays: dict[str, np.ndarray] = {"inputs": self.inputs}
        for k, v in self.fields.items():
            arrays[f"field::{k}"] = v
        if self.mask is not None:
            arrays["mask"] = self.mask
        if self.grid is not None:
            arrays["grid_x"], arrays["grid_y"] = self.grid
        import json

        arrays["_meta_json"] = np.array(json.dumps(self.meta, default=str))
        np.savez(path, **arrays)

    @classmethod
    def from_npz(cls, path) -> "Dataset":
        import json

        with np.load(path, allow_pickle=False) as z:
            fields = {k[len("field::"):]: z[k] for k in z.files if k.startswith("field::")}
            grid = None
            if "grid_x" in z.files and "grid_y" in z.files:
                grid = (z["grid_x"], z["grid_y"])
            meta = json.loads(str(z["_meta_json"])) if "_meta_json" in z.files else {}
            return cls(
                inputs=z["inputs"],
                fields=fields,
                mask=z["mask"] if "mask" in z.files else None,
                grid=grid,
                meta=meta,
            )


@runtime_checkable
class Surrogate(Protocol):
    """Surrogate protocol (ARCHITECTURE_v0.3): fit / predict / save / load."""

    name: str

    def fit(self, dataset: Dataset, cfg: Mapping[str, Any] | None = None) -> "Surrogate":
        """Fit on a :class:`Dataset` of ``(inputs, fields, mask)``; returns ``self``."""
        ...

    def predict(self, inputs: np.ndarray) -> dict[str, np.ndarray]:
        """Predict fields for ``inputs`` ``(m, d)``; returns ``{field_name: (m, ...)}``."""
        ...

    def save(self, path) -> None:
        """Persist the surrogate (weights + normalisation + config) to ``path``."""
        ...

    @classmethod
    def load(cls, path) -> "Surrogate":
        """Load a surrogate previously written with :meth:`save`."""
        ...


def check_surrogate(obj: Any) -> bool:
    """True when ``obj`` satisfies the :class:`Surrogate` protocol."""
    return isinstance(obj, Surrogate)


def save_surrogate(surrogate: Surrogate, path) -> None:
    """Save via the object's own ``save`` when available, else pickle."""
    if hasattr(surrogate, "save"):
        surrogate.save(path)
        return
    with Path(path).open("wb") as fh:
        pickle.dump(surrogate, fh)


def load_surrogate(path) -> Any:
    """Load a pickled surrogate (for surrogates without their own ``load``)."""
    with Path(path).open("rb") as fh:
        return pickle.load(fh)
