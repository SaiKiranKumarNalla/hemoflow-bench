"""STL / STEP import interface for general 3D geometries (stub; not implemented yet).

Documented interface (so callers and tests can code against it today)::

    geom = StlGeometry("part.stl", inlet=<selector>, outlet=<selector>, scale=1e-3, h_ref=...)
    geom.build_spec(level)  -> MeshSpec        # surface/volume mesh handed to hemoflow.mesh.gmsh
    geom.boundary_tags()    -> {"inlet": 1, "outlet": 2, "walls": 3}
    geom.metadata()         -> {"domain": ..., "depth_um": None, "source": path, ...}

``inlet`` / ``outlet`` are selectors: a point-and-normal ``(origin, normal, radius)`` plane region or a
list of triangle ids.  ``scale`` converts file units to metres; lengths are then non-dimensionalised
by ``h_ref`` (``h1* = 1``).  Meshing will go through :mod:`hemoflow.mesh.gmsh` (lazy import).
"""
from __future__ import annotations

from typing import Any

from hemoflow.geometry.base import check_domain


class StlGeometry:
    """STL import (stub). Construction validates arguments; building raises ``NotImplementedError``."""

    dim = 3

    def __init__(self, path: str, *, inlet: Any = None, outlet: Any = None, scale: float = 1.0,
                 h_ref: float | None = None, domain: str = "microfluidic", depth_um: float | None = None):
        self.path = str(path)
        self.inlet, self.outlet = inlet, outlet
        self.scale, self.h_ref = float(scale), h_ref
        self.domain = check_domain(domain)
        self.depth_um = depth_um
        self.name = f"stl({self.path})"
        self.params: dict[str, Any] = {"path": self.path, "scale": self.scale, "h_ref": h_ref}

    def build_spec(self, level: int = 1):
        raise NotImplementedError(
            "STL import is not implemented yet (planned: hemoflow.mesh.gmsh surface -> volume mesh). "
            "Use hemoflow.geometry.volumetric.Extrusion for 3D channels today."
        )

    def boundary_tags(self) -> dict[str, int]:
        return {"inlet": 1, "outlet": 2, "walls": 3}

    def metadata(self) -> dict[str, Any]:
        return {"domain": self.domain, "depth_um": self.depth_um, "source": self.path, "dim": 3}
