"""hemoflow.physics: Model protocol, single-/two-phase models and closure plug-ins (host-safe)."""
from . import closures  # noqa: F401  (registers built-in closure plug-ins)
from .base import Model, BackendContext  # noqa: F401
from . import single_phase, two_phase  # noqa: F401  (registers built-in models)
from .single_phase import Newtonian, Carreau, Quemada  # noqa: F401
from .two_phase import EulerEulerWu, EulerEulerConfig  # noqa: F401
