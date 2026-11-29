"""Deprecated: solver subpackage split into :mod:`hemoflow.physics.two_phase.euler_euler_wu`,
:mod:`hemoflow.backends.fenicsx` and :mod:`hemoflow.core.result`."""
import sys
import warnings

from hemoflow.backends.fenicsx import formulation, stationary  # noqa: F401
from hemoflow.backends.fenicsx.config import BoundaryConfig, SolverConfig  # noqa: F401
from hemoflow.backends.fenicsx.stationary import (  # noqa: F401
    cfl_comsol, comsol_scaled_error, ComsolStationary, EulerEulerSolver,
)
from hemoflow.core import result  # noqa: F401
from hemoflow.core.result import FlowResult  # noqa: F401
from hemoflow.physics.two_phase.euler_euler_wu import analytic, config as _ee_config  # noqa: F401
from hemoflow.physics.two_phase.euler_euler_wu.analytic import (  # noqa: F401
    poiseuille, brinkman_inlet, developed_phillips_profile,
)
from hemoflow.physics.two_phase.euler_euler_wu.config import EulerEulerConfig  # noqa: F401

warnings.warn("hemoflow.solver is deprecated; use hemoflow.backends.fenicsx / hemoflow.physics / hemoflow.core",
              DeprecationWarning, stacklevel=2)

for _name, _mod in (("formulation", formulation), ("stationary", stationary),
                    ("result", result), ("analytic", analytic)):
    sys.modules[f"{__name__}.{_name}"] = _mod
