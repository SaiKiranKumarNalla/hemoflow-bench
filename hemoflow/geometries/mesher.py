"""Deprecated shim: use :mod:`hemoflow.mesh.graded`, :mod:`hemoflow.mesh.dolfinx`, :mod:`hemoflow.mesh.gmsh`."""
import warnings

warnings.warn("hemoflow.geometries.mesher is deprecated; use hemoflow.mesh (graded / dolfinx / gmsh)",
              DeprecationWarning, stacklevel=2)

from hemoflow.mesh import graded as _g  # noqa: E402
from hemoflow.mesh.dolfinx import build_dolfinx_mesh, build_graded_dolfinx_mesh, custom_mesh  # noqa: E402,F401
from hemoflow.mesh.gmsh import from_gmsh  # noqa: E402,F401

globals().update({k: v for k, v in vars(_g).items() if not k.startswith("__")})
