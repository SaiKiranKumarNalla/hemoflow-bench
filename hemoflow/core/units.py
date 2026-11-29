"""Star (nondimensional) unit scaling: physical <-> star.

Star units follow the corpus convention: length scale ``h1`` (or inlet diameter), velocity
scale ``U`` (mean inlet velocity), density ``rho``, reference viscosity ``mu_ref``
(``mu_inf`` of the suspension).  Derived scales::

    time        t_ref   = h / U
    shear rate  g_ref   = U / h
    stress      tau_ref = mu_ref U / h
    pressure    p_ref   = mu_ref U / h        (viscous scaling, p* = p h / (mu U))
    Reynolds    Re      = rho U h / mu_ref
"""
from __future__ import annotations

from dataclasses import dataclass

__all__ = ["StarScales", "reynolds"]


def reynolds(rho: float, U: float, h: float, mu: float) -> float:
    """Reynolds number ``rho U h / mu`` (SI inputs)."""
    return rho * U * h / mu


@dataclass(frozen=True)
class StarScales:
    """Reference scales (SI) defining the star-unit system."""
    h: float            # length scale [m]
    U: float            # velocity scale [m/s]
    mu_ref: float       # reference dynamic viscosity [Pa s]
    rho: float = 1000.0  # density [kg/m^3]

    def __post_init__(self):
        for name in ("h", "U", "mu_ref", "rho"):
            if not getattr(self, name) > 0:
                raise ValueError(f"{name} must be > 0, got {getattr(self, name)}")

    # ---- derived reference scales ----
    @property
    def t_ref(self) -> float:
        return self.h / self.U

    @property
    def gdot_ref(self) -> float:
        return self.U / self.h

    @property
    def tau_ref(self) -> float:
        return self.mu_ref * self.U / self.h

    @property
    def p_ref(self) -> float:
        return self.mu_ref * self.U / self.h

    @property
    def re(self) -> float:
        return reynolds(self.rho, self.U, self.h, self.mu_ref)

    # ---- physical -> star ----
    def length_star(self, x):
        return x / self.h

    def velocity_star(self, u):
        return u / self.U

    def time_star(self, t):
        return t / self.t_ref

    def gdot_star(self, g):
        return g / self.gdot_ref

    def tau_star(self, tau):
        return tau / self.tau_ref

    def pressure_star(self, p):
        return p / self.p_ref

    # ---- star -> physical ----
    def length_phys(self, x):
        return x * self.h

    def velocity_phys(self, u):
        return u * self.U

    def time_phys(self, t):
        return t * self.t_ref

    def gdot_phys(self, g):
        return g * self.gdot_ref

    def tau_phys(self, tau):
        return tau * self.tau_ref

    def pressure_phys(self, p):
        return p * self.p_ref
