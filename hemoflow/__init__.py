"""hemoflow: plug-in/plug-out 2D Euler-Euler blood-flow library (MIT).

Top-level import is **host-safe**: it never imports dolfinx/ufl/basix/petsc4py/mpi4py.
Those are imported lazily only inside the FEniCSx solve/mesh entry points
(:mod:`hemoflow.backends.fenicsx.formulation`, :mod:`hemoflow.backends.fenicsx.stationary`,
:func:`hemoflow.mesh.dolfinx.build_dolfinx_mesh` / ``from_gmsh``).

Quick start::

    import hemoflow
    hemoflow.list_plugins()                       # all built-in closures + geometries
    cfg = hemoflow.EulerEulerConfig.v4_wu(re_p=10.0, d_hat=0.063, phi_in=0.30, k_star=2092.0)
    # custom closure plug-in:
    @hemoflow.register_viscosity("my_mu")
    def my_mu(phi): return 1.0 + 2.0 * phi
    cfg2 = hemoflow.EulerEulerConfig(re_p=10.0, d_hat=0.063, phi_in=0.3, viscosity="my_mu")
"""
from __future__ import annotations

__version__ = "0.3.0"

from . import core  # noqa: F401
from .core import registry  # noqa: F401
from .core.registry import (  # noqa: F401
    register_plugin, register_viscosity, register_drag, register_lift,
    register_migration, register_geometry, register_bc, register_model, register_backend,
    get_plugin, list_plugins, load_entry_points, geometry_metadata, PluginNotFoundError,
)
from . import physics  # noqa: F401  (registers built-in closures and models)
from .physics import closures  # noqa: F401
from . import geometry, mesh  # noqa: F401  (registers built-in geometry plugins)
from . import backends  # noqa: F401  (registers built-in backends; host-safe)
from .physics.two_phase.euler_euler_wu.config import EulerEulerConfig  # noqa: F401
from .backends.fenicsx.config import BoundaryConfig, SolverConfig  # noqa: F401
from .core.result import FlowResult  # noqa: F401
from .backends.fenicsx.stationary import cfl_comsol, comsol_scaled_error  # noqa: F401


def __getattr__(name):
    # Deprecated attribute access to the pre-0.3 layout (the shims emit a DeprecationWarning).
    if name == "solver":
        import importlib
        return importlib.import_module("hemoflow.solver")
    raise AttributeError(f"module 'hemoflow' has no attribute {name!r}")


__all__ = [
    "__version__",
    "register_plugin", "register_viscosity", "register_drag", "register_lift",
    "register_migration", "register_geometry", "register_bc", "get_plugin", "list_plugins",
    "geometry_metadata", "PluginNotFoundError", "register_model", "register_backend", "load_entry_points",
    "EulerEulerConfig", "BoundaryConfig", "SolverConfig", "FlowResult",
    "cfl_comsol", "comsol_scaled_error",
    "core", "physics", "backends", "registry", "closures", "geometry", "mesh",
]
