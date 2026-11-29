"""Shared base for single-phase (mixture) viscosity models."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any


@dataclass
class SinglePhaseParams:
    re_p: float = 1.0
    d_hat: float = 0.05
    phi_in: float = 0.3


class SinglePhaseModel:
    """Single-phase incompressible model: ``u, p`` fields, viscosity closure only.

    The FEniCSx residual is the Euler-Euler residual with the corresponding limit preset
    (no drag/lift/migration), exactly as used by the corpus (V1/V2 limits).
    """
    name = "single_phase"
    fields = ("u", "p")

    def __init__(self, parameters: Any = None):
        self.parameters = parameters if parameters is not None else SinglePhaseParams()

    def euler_config(self):  # pragma: no cover - overridden
        raise NotImplementedError

    def viscosity(self, gdot, phi=None):  # pragma: no cover - overridden
        raise NotImplementedError

    def star_groups(self, case: Any = None) -> dict[str, float]:
        p = self.parameters
        return {"Re": p.re_p, "d_hat": p.d_hat, "phi_in": p.phi_in}

    def residual(self, backend_ctx):
        from hemoflow.backends.fenicsx.formulation import build_residual
        c = backend_ctx
        return build_residual(c["W"], c["U"], self.euler_config(), ds=c.get("ds"), U_old=c.get("U_old"),
                              dt=c.get("dt"), pseudo_cfl=c.get("pseudo_cfl"), psi_wall=c.get("psi_wall"))
