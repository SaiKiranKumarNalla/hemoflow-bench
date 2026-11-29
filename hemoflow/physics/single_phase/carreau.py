"""Bird-Carreau shear-thinning single-phase model (V2 limit)."""
from __future__ import annotations

from dataclasses import dataclass

from hemoflow.core.registry import register_model
from hemoflow.physics.closures.viscosity import bird_carreau
from hemoflow.physics.two_phase.euler_euler_wu.config import EulerEulerConfig
from ._base import SinglePhaseModel, SinglePhaseParams


@dataclass
class CarreauParams(SinglePhaseParams):
    lam: float = 0.110
    n: float = 0.6
    a: float = 2.0
    mu_0: float = 5.0      # star units (mu_inf = 1)
    mu_inf: float = 1.0


@register_model("carreau")
class Carreau(SinglePhaseModel):
    name = "carreau"

    def __init__(self, parameters: CarreauParams | None = None):
        super().__init__(parameters if parameters is not None else CarreauParams())

    def viscosity(self, gdot, phi=None):
        q = self.parameters
        return bird_carreau(gdot, mu_0=q.mu_0, mu_inf=q.mu_inf, lam=q.lam, n=q.n, a=q.a)

    def euler_config(self) -> EulerEulerConfig:
        q = self.parameters
        return EulerEulerConfig.v2_carreau(q.re_p, q.d_hat, q.phi_in, lam=q.lam, n=q.n, a=q.a)
