"""Quemada single-phase model: ``mu/mu_p = (1 - k(gdot) phi / 2)^-2`` at fixed haematocrit."""
from __future__ import annotations

from hemoflow.core.registry import register_model
from hemoflow.physics.closures.viscosity import quemada
from hemoflow.physics.two_phase.euler_euler_wu.config import EulerEulerConfig
from ._base import SinglePhaseModel


@register_model("quemada")
class Quemada(SinglePhaseModel):
    name = "quemada"

    def viscosity(self, gdot, phi=None):
        phi = self.parameters.phi_in if phi is None else phi
        return quemada(phi, gdot)

    def euler_config(self) -> EulerEulerConfig:
        p = self.parameters
        return EulerEulerConfig(re_p=p.re_p, d_hat=p.d_hat, phi_in=p.phi_in, viscosity="quemada",
                                drag="none", lift="none", migration="none", form="comsol",
                                closure="wu", supg=False)
