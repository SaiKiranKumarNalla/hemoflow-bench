"""hemoflow.ml: surrogates, PINNs and optional bridges (ARCHITECTURE_v0.3 ``ml/``).

Subpackages:

- :mod:`hemoflow.ml.base` — :class:`~hemoflow.ml.base.Dataset` ``(inputs, fields, mask)`` and
  the ``Surrogate`` protocol (fit / predict / save / load). Host-safe (NumPy only).
- :mod:`hemoflow.ml.surrogates` — ``mlp`` (scalar-output baseline: design params -> Δp*,
  window fractions), ``fno`` and ``mgn`` adapters. torch / physicsnemo are imported lazily.
- :mod:`hemoflow.ml.pinn` — PINN code ported from the legacy top-level ``pinn/``; the PDE
  residuals for single-phase Navier–Stokes + Carreau live ONCE in
  :mod:`hemoflow.ml.pinn.residuals`.
- :mod:`hemoflow.ml.bridges` — optional adapter stubs (e.g. PhysicsNeMo).

Host-safe import: ``import hemoflow.ml`` never imports torch (or dolfinx); heavy deps are
imported lazily inside the surrogate/PINN entry points that need them.
"""
from __future__ import annotations

from . import base  # noqa: F401  (pure NumPy)
from .base import (  # noqa: F401
    Dataset,
    Surrogate,
    check_surrogate,
    save_surrogate,
    load_surrogate,
)

__all__ = [
    "base",
    "surrogates",
    "pinn",
    "bridges",
    "Dataset",
    "Surrogate",
    "check_surrogate",
    "save_surrogate",
    "load_surrogate",
]


def __getattr__(name: str):
    # Lazy subpackage access keeps `import hemoflow.ml` host-safe even if a subpackage
    # later gains a heavy module-level import.
    if name in ("surrogates", "pinn", "bridges"):
        import importlib

        return importlib.import_module(f"hemoflow.ml.{name}")
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
