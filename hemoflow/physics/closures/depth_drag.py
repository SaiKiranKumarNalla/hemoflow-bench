"""Depth (Hele-Shaw / Brinkman) drag coefficients for 2.5D cases, dual NumPy+UFL algebra.

These are the out-of-plane friction coefficients used by the Euler-Euler formulation when
``depth_hat > 0`` (star units, depth normalised by ``h1``).  The formulation in
:mod:`hemoflow.backends.fenicsx.formulation` uses the identical expressions inline; these
helpers expose them as named, testable closures.
"""
from __future__ import annotations

__all__ = ["plasma_friction", "rbc_friction", "gdot_depth_term"]


def plasma_friction(phic, depth_hat: float):
    """Plasma-phase Brinkman coefficient ``12 phi_c / depth_hat^2`` (multiplies ``u . v``)."""
    return 12.0 * phic / depth_hat**2


def rbc_friction(mu_eff, depth_hat: float):
    """RBC-phase Brinkman coefficient ``6 mu_eff / depth_hat^2`` (multiplies ``w . z``)."""
    return 6.0 * mu_eff / depth_hat**2


def gdot_depth_term(depth_hat: float) -> float:
    """Coefficient ``12 / depth_hat^2`` of ``|j|^2`` added to the squared shear rate."""
    return 12.0 / depth_hat**2
