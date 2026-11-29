"""Newtonian single-phase model (V1 limit, ``mu_hat = 1``)."""
from __future__ import annotations

from hemoflow.core.registry import register_model
from hemoflow.physics.closures.viscosity import newtonian as newtonian_viscosity
from hemoflow.physics.two_phase.euler_euler_wu.config import EulerEulerConfig
from ._base import SinglePhaseModel, SinglePhaseParams


@register_model("newtonian")
class Newtonian(SinglePhaseModel):
    name = "newtonian"

    def viscosity(self, gdot=None, phi=None):
        return newtonian_viscosity(phi)

    def euler_config(self) -> EulerEulerConfig:
        p = self.parameters
        return EulerEulerConfig.v1_newtonian(p.re_p, p.d_hat, p.phi_in)
