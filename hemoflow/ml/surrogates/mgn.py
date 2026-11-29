"""Mesh Graph Network (MGN) adapter via the optional NVIDIA PhysicsNeMo package.

Dataset contract: node fields of shape ``(n, n_nodes, c)`` (or ``(n, c)`` broadcast to the
mesh), global design parameters in ``inputs`` ``(n, d)``, and the mesh connectivity in
``dataset.meta["edges"]`` — an ``(2, E)`` int array of (src, dst) node indices.

PhysicsNeMo is an **optional** dependency and is imported lazily inside ``fit`` /
``predict`` / ``save`` / ``load``; importing this module never imports torch or
physicsnemo. When physicsnemo is absent, ``fit`` raises :class:`NotImplementedError`
with a clear message (use :mod:`hemoflow.ml.surrogates.fno` for grid data in that case).
"""
from __future__ import annotations

import importlib.util
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from ..base import Dataset

__all__ = ["MGNPhysicsNeMoSurrogate", "physicsnemo_available", "DEFAULT_MGN_CFG"]

DEFAULT_MGN_CFG: dict[str, Any] = {
    "hidden": 128,
    "n_layers": 4,
    "epochs": 500,
    "lr": 1.0e-3,
    "seed": 0,
}


def physicsnemo_available() -> bool:
    """True when the optional ``physicsnemo`` package is importable on this host."""
    return importlib.util.find_spec("physicsnemo") is not None


def _require_physicsnemo():
    try:
        import torch  # noqa: F401
        from physicsnemo.models.meshgraphnet import MeshGraphNet  # noqa: F401
    except ImportError as exc:
        raise NotImplementedError(
            "the MGN adapter requires the optional 'physicsnemo' package "
            "(with torch); it is not installed in this environment. "
            "For grid data use hemoflow.ml.surrogates.fno, for scalars "
            "hemoflow.ml.surrogates.mlp."
        ) from exc


class MGNPhysicsNeMoSurrogate:
    """MGN adapter implementing the :class:`~hemoflow.ml.base.Surrogate` protocol on meshes.

    The wrapped model is ``physicsnemo.models.meshgraphnet.MeshGraphNet`` with node
    features = dataset fields, edge features from ``meta["edges"]`` and global features
    = design parameters. All heavy imports happen lazily; without physicsnemo the
    documented interface raises :class:`NotImplementedError`.
    """

    name = "mgn_physicsnemo"

    def __init__(self, cfg: Mapping[str, Any] | None = None) -> None:
        self.cfg: dict[str, Any] = dict(DEFAULT_MGN_CFG)
        if cfg:
            self.cfg.update(cfg)
        self.field_names: list[str] = []
        self._model = None

    def _check(self) -> None:
        if not physicsnemo_available():
            _require_physicsnemo()  # raises NotImplementedError with the clear message

    def fit(self, dataset: Dataset, cfg: Mapping[str, Any] | None = None) -> "MGNPhysicsNeMoSurrogate":
        self._check()
        if cfg:
            self.cfg.update(cfg)
        raise NotImplementedError(
            "MGNPhysicsNeMoSurrogate.fit: training loop on top of physicsnemo MeshGraphNet "
            "is not implemented yet — the documented interface is "
            "fit(dataset with node fields (n, n_nodes, c) + meta['edges'] (2, E), cfg) "
            "-> self; predict(inputs) -> {field: (m, n_nodes, c)}; save/load via torch.save."
        )

    def predict(self, inputs: np.ndarray) -> dict[str, np.ndarray]:
        self._check()
        if self._model is None:
            raise RuntimeError("MGNPhysicsNeMoSurrogate is not fitted; call fit() or load() first")
        raise NotImplementedError("MGNPhysicsNeMoSurrogate.predict: see fit() for the interface")

    def save(self, path) -> None:
        self._check()
        if self._model is None:
            raise RuntimeError("MGNPhysicsNeMoSurrogate is not fitted; nothing to save")
        raise NotImplementedError("MGNPhysicsNeMoSurrogate.save: torch.save of the MeshGraphNet state_dict + cfg")

    @classmethod
    def load(cls, path) -> "MGNPhysicsNeMoSurrogate":
        obj = cls()
        obj._check()
        raise NotImplementedError(
            "MGNPhysicsNeMoSurrogate.load: rebuild physicsnemo MeshGraphNet from the saved "
            "cfg and load the state_dict from " + str(path)
        )
