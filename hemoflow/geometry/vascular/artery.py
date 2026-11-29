"""Artery geometry interface (stub). See :mod:`hemoflow.geometry.vascular` for the planned interface."""
from __future__ import annotations

from typing import Any


class ArteryGeometry:
    """Vascular geometry (stub): constructors validate nothing yet and raise ``NotImplementedError``."""

    dim = 3
    domain = "vascular"

    def __init__(self, name: str = "artery", params: dict[str, Any] | None = None):
        self.name = name
        self.params: dict[str, Any] = dict(params or {})

    @classmethod
    def from_centreline(cls, points, radii, *, inlet: Any = "first", outlet: Any = "last") -> "ArteryGeometry":
        raise NotImplementedError("centreline import for arteries is not implemented yet")

    @classmethod
    def from_stl(cls, path: str, *, inlet: Any = None, outlets: Any = None, scale: float = 1.0) -> "ArteryGeometry":
        raise NotImplementedError("STL import for arteries is not implemented yet")

    def build_spec(self, level: int = 1):
        raise NotImplementedError("artery meshing is not implemented yet")

    def boundary_tags(self) -> dict[str, int]:
        return {"inlet": 1, "outlet": 2, "walls": 3}

    def metadata(self) -> dict[str, Any]:
        return {"domain": self.domain, "depth_um": None, "dim": 3}
