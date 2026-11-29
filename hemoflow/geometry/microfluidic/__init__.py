"""Microfluidic geometry families G1-G13 + KG (2D, optional ``depth_um`` for 2.5D).

Importing this package registers every family in :mod:`hemoflow.core.registry` (kind ``"geometry"``).
The registered object is the legacy builder ``builder(params, level=1) -> MeshSpec``; use
:func:`get_geometry` / :class:`MicrofluidicGeometry` for the :class:`~hemoflow.geometry.base.Geometry`
protocol object (``builder.geometry(**params)`` is a shortcut).
"""
from __future__ import annotations

from typing import Any

from hemoflow.geometry.base import DEFAULT_TAGS, check_domain
from hemoflow.mesh.base import MeshSpec
from hemoflow.core.registry import register_geometry

from . import builders, families  # noqa: F401
from .builders import build_geometry, build_g1, format_block_mesh_dict  # noqa: F401
from .families import FAMILIES, FLOW_PARAMS, VARIANTS  # noqa: F401


class MicrofluidicGeometry:
    """A G1-G13 / KG family instance implementing the ``Geometry`` protocol.

    Missing parameters take the family defaults from :data:`FAMILIES`.  ``depth_um`` is the
    out-of-plane channel depth for 2.5D (Brinkman/depth-drag) closures; it does not change the mesh.
    """

    dim = 2
    domain = "microfluidic"

    def __init__(self, family: str, params: dict[str, Any] | None = None, *, depth_um: float | None = None):
        key = family.upper()
        if key not in FAMILIES:
            raise ValueError(f"unknown microfluidic family {family!r}; expected one of {sorted(FAMILIES)}")
        if depth_um is not None and not depth_um > 0:
            raise ValueError(f"depth_um must be > 0, got {depth_um}")
        self.family = key
        self.name = key
        self.depth_um = None if depth_um is None else float(depth_um)
        merged = {p["name"]: p["default"] for p in FAMILIES[key]["params"]}
        merged.update(params or {})
        self.params: dict[str, Any] = merged

    def build_spec(self, level: int = 1) -> MeshSpec:
        return build_geometry(self.family, self.params, level=level)

    def boundary_tags(self) -> dict[str, int]:
        tags = {k: v for k, v in DEFAULT_TAGS.items() if k != "axis"}
        if self.family == "KG":
            tags["axis"] = DEFAULT_TAGS["axis"]
        return tags

    def metadata(self) -> dict[str, Any]:
        meta = FAMILIES[self.family]
        return {
            "domain": check_domain(self.domain),
            "depth_um": self.depth_um,
            "family": self.family,
            "title": meta["name"],
            "topology": meta["topology"],
            "description": meta["description"],
        }

    def __repr__(self) -> str:  # pragma: no cover
        return f"MicrofluidicGeometry({self.family!r}, {self.params!r}, depth_um={self.depth_um!r})"


def get_geometry(family: str, params: dict[str, Any] | None = None, *, depth_um: float | None = None) -> MicrofluidicGeometry:
    """Convenience factory: ``get_geometry("G2", {"E": 3.0}, depth_um=50.0)``."""
    return MicrofluidicGeometry(family, params, depth_um=depth_um)


def _make_builder(fam: str):
    def builder(params, level: int = 1):
        return build_geometry(fam, params, level=level)
    builder.__name__ = f"build_{fam.lower()}"
    builder.geometry = lambda params=None, **kw: MicrofluidicGeometry(fam, params, **kw)
    return builder


def register_all_geometries() -> None:
    for fam, meta in FAMILIES.items():
        register_geometry(
            fam,
            name=meta["name"],
            topology=meta["topology"],
            description=meta["description"],
            params=meta["params"],
        )(_make_builder(fam))


register_all_geometries()
