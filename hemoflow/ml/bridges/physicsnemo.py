"""Optional bridge to NVIDIA PhysicsNeMo (adapter stub).

Documented interface between :mod:`hemoflow.ml` surrogates/PINNs and PhysicsNeMo
(https://github.com/NVIDIA/physicsnemo). PhysicsNeMo is an **optional** dependency:
nothing here imports it at module load; :func:`physicsnemo_available` probes for it and
the methods that would need it raise :class:`NotImplementedError` with the exact
operation they would perform, so callers can feature-detect.
"""
from __future__ import annotations

import importlib.util
from typing import Any

__all__ = ["PhysicsNeMoBridge", "physicsnemo_available"]


def physicsnemo_available() -> bool:
    """True when the optional ``physicsnemo`` package is importable on this host."""
    return importlib.util.find_spec("physicsnemo") is not None


class PhysicsNeMoBridge:
    """Adapter between hemoflow and PhysicsNeMo.

    Planned operations (each currently raises :class:`NotImplementedError` when
    physicsnemo is absent, and is a stub even when it is present):

    - ``wrap_surrogate(surrogate)`` — wrap a fitted :class:`~hemoflow.ml.base.Surrogate`
      as a PhysicsNeMo ``Module`` so it can be composed in a PhysicsNeMo model;
    - ``train_pino(problem, cfg)`` — PINO-style training of a PhysicsNeMo model against
      a :mod:`hemoflow.ml.pinn` problem (residuals from
      :mod:`hemoflow.ml.pinn.residuals`);
    - ``export_onnx(surrogate, path)`` — export a fitted surrogate to ONNX for
      inference outside torch.
    """

    name = "physicsnemo"

    def __init__(self, checkpoint: str | None = None) -> None:
        self.checkpoint = checkpoint

    def _require(self) -> None:
        if not physicsnemo_available():
            raise NotImplementedError(
                "PhysicsNeMoBridge requires the optional 'physicsnemo' package, which is "
                "not installed in this environment"
            )

    def wrap_surrogate(self, surrogate: Any) -> Any:
        """Wrap a fitted hemoflow surrogate as a PhysicsNeMo module (not implemented)."""
        self._require()
        raise NotImplementedError(
            "PhysicsNeMoBridge.wrap_surrogate: convert surrogate "
            f"{type(surrogate).__name__!r} into a physicsnemo Module exposing "
            "forward(inputs) -> fields"
        )

    def train_pino(self, problem: Any, cfg: dict | None = None) -> Any:
        """PINO training against a hemoflow.ml.pinn problem (not implemented)."""
        self._require()
        raise NotImplementedError(
            "PhysicsNeMoBridge.train_pino: Adam/LBFGS loop on "
            "hemoflow.ml.pinn.residuals losses for the given problem"
        )

    def export_onnx(self, surrogate: Any, path: str) -> None:
        """Export a fitted surrogate to ONNX (not implemented)."""
        self._require()
        raise NotImplementedError(
            f"PhysicsNeMoBridge.export_onnx: torch.onnx.export of {type(surrogate).__name__!r} to {path}"
        )
