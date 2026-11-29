"""Geometry plug-in contract (see ``docs/design/ARCHITECTURE_v0.3.md``).

A geometry is a *domain description*: it knows its parameters and how to produce a
:class:`hemoflow.mesh.base.MeshSpec` at a given refinement level.  Physics and solver backends
never import a concrete geometry; they receive anything that satisfies :class:`Geometry`.

Host-safe: stdlib + :mod:`hemoflow.mesh.base` only.
"""
from __future__ import annotations

from typing import Any, Protocol, runtime_checkable

from hemoflow.mesh.base import AXIS, INLET, OUTLET, WALL, MeshSpec

DOMAINS = ("microfluidic", "vascular")

#: Default boundary tags shared by every backend (``inlet=1``, ``outlet=2``, ``walls=3``, ``axis=4``).
DEFAULT_TAGS: dict[str, int] = {"inlet": INLET, "outlet": OUTLET, "walls": WALL, "axis": AXIS}


@runtime_checkable
class Geometry(Protocol):
    """Contract every geometry plug-in satisfies.

    Attributes
    ----------
    name : str
        Registry key, e.g. ``"G2"`` or ``"extrusion(G2)"``.
    dim : int
        Spatial dimension of the produced mesh, 2 (planar / 2.5D) or 3.
    params : dict
        Geometry parameters in star units (``h1* = 1``).
    """

    name: str
    dim: int
    params: dict[str, Any]

    def build_spec(self, level: int = 1) -> MeshSpec:
        """Return the mesh description at refinement ``level`` (r = 1.5 per level)."""
        ...

    def boundary_tags(self) -> dict[str, int]:
        """Map boundary name -> facet tag (see :data:`DEFAULT_TAGS`)."""
        ...

    def metadata(self) -> dict[str, Any]:
        """Descriptive metadata; must contain ``domain`` (``"microfluidic"`` | ``"vascular"``)
        and ``depth_um`` (float for 2.5D/3D channels, ``None`` if not applicable)."""
        ...


def check_domain(domain: str) -> str:
    if domain not in DOMAINS:
        raise ValueError(f"domain must be one of {DOMAINS}, got {domain!r}")
    return domain


def is_geometry(obj: Any) -> bool:
    """True if ``obj`` satisfies the :class:`Geometry` protocol."""
    return isinstance(obj, Geometry)
