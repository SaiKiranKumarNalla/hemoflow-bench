"""FEniCSx backend configuration: boundary conditions and COMSOL-style stationary solver settings."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Union

from hemoflow.physics.closures.constants import PHI_JAM


@dataclass
class BoundaryConfig:
    """Boundary-condition spec.  ``inlet_profile`` is a name ("poiseuille"/"brinkman") or callable(y)."""
    inlet_profile: Union[str, Callable] = "poiseuille"
    inlet_height: float = 1.0
    phi_in_dirichlet: bool = True
    wall_no_slip: bool = True
    outlet_zero_gradient: bool = True
    pin_outlet_p: bool = False
    brinkman_depth_hat: float = 0.0

    def __post_init__(self):
        if isinstance(self.inlet_profile, str) and self.inlet_profile not in ("poiseuille", "brinkman"):
            raise ValueError("inlet_profile must be 'poiseuille', 'brinkman', or a callable")

    def inlet_function(self):
        if callable(self.inlet_profile):
            return self.inlet_profile
        if self.inlet_profile == "brinkman":
            from hemoflow.physics.two_phase.euler_euler_wu.analytic import brinkman_inlet
            return lambda y: brinkman_inlet(y, 0.5, self.brinkman_depth_hat)
        from hemoflow.physics.two_phase.euler_euler_wu.analytic import poiseuille
        return poiseuille


@dataclass
class SolverConfig:
    """COMSOL-style stationary solver settings (see ``comsol_solver.py``)."""
    cfl_const: float = 1.0          # initial pseudo-CFL constant (COMSOL schedule multiplies in)
    cfl_scale: float = 1.0
    lam_min: float = 1.0e-4         # minimum line-search damping
    phi_cap: float = PHI_JAM        # trust-region clip of the phi iterate
    trust_region: float = 0.25      # cap on relative Newton update |dU|/|U|
    max_outer: int = 200            # max nonlinear iterations
    rtol: float = 1.0e-9
    atol: float = 1.0e-11
    tol_E: float = 1.0e-6           # COMSOL scaled-error convergence target
    ksp_type: str = "preonly"
    pc_type: str = "lu"
    mat_solver: str = "mumps"

    def __post_init__(self):
        if self.cfl_scale <= 0:
            raise ValueError("cfl_scale must be > 0")
        if not (0.0 < self.trust_region <= 1.0):
            raise ValueError("trust_region must be in (0, 1]")
