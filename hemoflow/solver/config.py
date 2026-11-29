"""Deprecated: configs moved to ``physics.two_phase.euler_euler_wu.config`` and ``backends.fenicsx.config``."""
from hemoflow.physics.two_phase.euler_euler_wu.config import EulerEulerConfig, Closure, _check_closure, _FORMS  # noqa: F401
from hemoflow.backends.fenicsx.config import BoundaryConfig, SolverConfig  # noqa: F401
