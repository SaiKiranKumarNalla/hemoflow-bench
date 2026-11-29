"""hemoflow.ml.pinn: PINN package ported from the legacy top-level ``pinn/``.

Submodules (loaded lazily so that ``import hemoflow.ml.pinn`` stays host-safe — torch is
only needed by the modules that use it):

- :mod:`hemoflow.ml.pinn.residuals` — PDE residuals for single-phase Navier–Stokes + Carreau,
  written ONCE (requires torch);
- :mod:`hemoflow.ml.pinn.problem` — physics-only problem from the legacy M1 corpus (NumPy);
- :mod:`hemoflow.ml.pinn.pinn` — corpus PINN ``(x, y) -> (u, v, p)`` (torch);
- :mod:`hemoflow.ml.pinn.evaluate` — PINN vs CFD reference metrics (torch);
- :mod:`hemoflow.ml.pinn.microchannel` — parameterized channel PINN (torch + matplotlib).

The legacy top-level ``pinn/`` package re-exports these modules.
"""
from __future__ import annotations

import importlib

__all__ = ["residuals", "problem", "pinn", "evaluate", "microchannel"]


def __getattr__(name: str):
    if name in __all__:
        return importlib.import_module(f"hemoflow.ml.pinn.{name}")
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
