"""FEniCSx backend: UFL formulation + COMSOL-style stationary solver.

Importing this package is host-safe; dolfinx/ufl/basix/petsc4py are imported lazily inside
the functions that need them.
"""
from .config import BoundaryConfig, SolverConfig  # noqa: F401
from . import formulation, stationary  # noqa: F401
from .stationary import cfl_comsol, comsol_scaled_error, ComsolStationary, EulerEulerSolver  # noqa: F401
from .backend import FenicsxBackend  # noqa: F401
