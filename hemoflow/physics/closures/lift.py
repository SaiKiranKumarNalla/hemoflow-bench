"""Lift closures (dual NumPy+UFL), verbatim from ``twofluid.py``.

Each lift closure returns an **interphase force vector** (added to the RBC momentum,
reaction on the plasma).  They take primitive fields (already differentiated where
needed) so they are pure algebra and evaluate identically on NumPy arrays and UFL
expressions:

- ``saffman``: needs ``gdot`` and ``D_u`` (symmetric gradient of plasma velocity) and ``slip``.
- ``abkarian_wall`` / ``abkarian_twowall``: need ``gdot``, ``grad_psi`` and ``psi``
  (the Spalding wall-distance potential, ``-lap(psi)=1``, ``psi=0`` on walls).
"""
from __future__ import annotations

from hemoflow.core.registry import register_lift
from . import _dual as D
from .constants import SAFFMAN_C, WALL_LIFT_C
from .wall_lift import (  # noqa: F401  (two-wall closures live in wall_lift.py)
    _WALL_LAWS, _wall_geom, abkarian_wall, abkarian_twowall, wall_law,
)

__all__ = ["none", "saffman", "abkarian_wall", "abkarian_twowall", "saffman_plus_twowall", "wall_law"]

@register_lift("none")
def none(*args, **kwargs):
    """No lift."""
    return 0.0


@register_lift("saffman")
def saffman(phi, re: float, d_hat: float, gdot, D_u, slip):
    """Saffman lift: ``SAFFMAN_C phi sqrt(Re)/d_hat gdot^-0.5 D(u) . slip``."""
    phi_reg = D.minimum(D.maximum(phi, 0.0), 1.0)
    return SAFFMAN_C * phi_reg * D.sqrt(re) / d_hat * gdot**-0.5 * D.matvec(D_u, slip)


@register_lift("saffman_plus_twowall")
def saffman_plus_twowall(phi, re: float, d_hat: float, gdot, D_u, slip, grad_psi, psi,
                         wall_lift_C: float = WALL_LIFT_C, law: str = "abk", farfield: bool = False):
    """Default V4 full lift: Saffman + two-wall Abkarian."""
    return (saffman(phi, re, d_hat, gdot, D_u, slip)
            + abkarian_twowall(phi, gdot, grad_psi, psi, wall_lift_C, d_hat, law, farfield))
