"""Surrogate adapters for :mod:`hemoflow.ml` (host-safe import; torch/physicsnemo lazy).

- :class:`~hemoflow.ml.surrogates.mlp.MLPSurrogate` — scalar-output baseline:
  design params -> Δp*, window fractions (lazy torch);
- :class:`~hemoflow.ml.surrogates.fno.FNOSurrogate` — FNO adapter for grid fields
  ``(n, ny, nx)`` (lazy torch);
- :class:`~hemoflow.ml.surrogates.mgn.MGNPhysicsNeMoSurrogate` — Mesh Graph Network
  adapter via the optional physicsnemo package (lazy torch + physicsnemo).
"""
from __future__ import annotations

from .mlp import MLPSurrogate, DEFAULT_MLP_CFG  # noqa: F401
from .fno import FNOSurrogate, DEFAULT_FNO_CFG  # noqa: F401
from .mgn import MGNPhysicsNeMoSurrogate, physicsnemo_available, DEFAULT_MGN_CFG  # noqa: F401

__all__ = [
    "MLPSurrogate",
    "FNOSurrogate",
    "MGNPhysicsNeMoSurrogate",
    "physicsnemo_available",
    "DEFAULT_MLP_CFG",
    "DEFAULT_FNO_CFG",
    "DEFAULT_MGN_CFG",
]
