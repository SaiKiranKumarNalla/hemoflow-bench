"""Two-phase Euler-Euler model (V4, Wu 2015 form): plasma + RBC phases, Phillips migration."""
from __future__ import annotations

from typing import Any

from hemoflow.core.registry import register_model
from .config import EulerEulerConfig


@register_model("euler_euler_wu")
class EulerEulerWu:
    name = "euler_euler_wu"
    fields = ("u", "w", "p", "phi")

    def __init__(self, parameters: EulerEulerConfig):
        self.parameters = parameters

    @classmethod
    def v4(cls, re_p: float, d_hat: float, phi_in: float, k_star: float = 0.0) -> "EulerEulerWu":
        return cls(EulerEulerConfig.v4_wu(re_p, d_hat, phi_in, k_star))

    def star_groups(self, case: Any = None) -> dict[str, float]:
        p = self.parameters
        return {"Re": p.re_p, "d_hat": p.d_hat, "phi_in": p.phi_in, "k_star": p.k_star,
                "depth_hat": p.depth_hat}

    def residual(self, backend_ctx):
        """Weak form (UFL) from the FEniCSx formulation; heavy imports happen here only."""
        from hemoflow.backends.fenicsx.formulation import build_residual
        c = backend_ctx
        return build_residual(c["W"], c["U"], self.parameters, ds=c.get("ds"), U_old=c.get("U_old"),
                              dt=c.get("dt"), pseudo_cfl=c.get("pseudo_cfl"), psi_wall=c.get("psi_wall"))
