"""hemoflow.backends: Backend protocol and the FEniCSx / OpenFOAM implementations (host-safe)."""
from .base import Backend, FlowResult  # noqa: F401
from . import fenicsx, openfoam  # noqa: F401  (registers built-in backends)
