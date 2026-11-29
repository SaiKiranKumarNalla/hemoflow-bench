"""Physics Model protocol (host-safe).

A *model* is the set of equations (fields, closures, parameters).  Discretisation lives in a
backend; ``residual`` hands the backend-specific weak form (FEniCSx: a UFL form) back to it.
"""
from __future__ import annotations

from typing import Any, Protocol, runtime_checkable

__all__ = ["Model", "BackendContext"]


class BackendContext(dict):
    """Free-form bag of backend objects passed to :meth:`Model.residual`.

    FEniCSx keys: ``W`` (function space), ``U`` (unknown), ``ds`` (boundary measure),
    ``U_old``, ``dt``, ``pseudo_cfl``, ``psi_wall``.
    """


@runtime_checkable
class Model(Protocol):
    name: str
    fields: tuple[str, ...]
    parameters: Any

    def star_groups(self, case: Any) -> dict[str, float]:
        """Dimensionless groups of the model (Re, d_hat, phi_in, ...)."""
        ...

    def residual(self, backend_ctx: BackendContext) -> Any:
        """Backend-specific residual (FEniCSx: UFL form)."""
        ...
