"""Vascular (artery) geometries: interface stubs, ``domain = "vascular"``.

Planned interface (not implemented)::

    ArteryGeometry.from_centreline(points, radii, inlet="first", outlet="last")
    ArteryGeometry.from_stl(path, inlet=<selector>, outlets=[<selector>, ...], scale=1e-3)

* centreline import: ordered ``(N, 3)`` points + per-point radius (optionally branches as a tree) -> lofted
  tube; inlet = first station, outlets = leaf stations;
* STL import: closed surface; inlet / outlet(s) tagged by plane-and-radius selectors or triangle ids;
* both produce a ``MeshSpec`` via :mod:`hemoflow.mesh.gmsh` and tags ``{"inlet": 1, "outlet": 2, "walls": 3}``;
* ``metadata()`` returns ``{"domain": "vascular", "depth_um": None, ...}``.
"""
from .artery import ArteryGeometry  # noqa: F401
