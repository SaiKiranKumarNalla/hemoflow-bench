"""Extrusion of any 2D microfluidic family to a 3D hex ``MeshSpec`` (host-safe).

The 2D microfluidic builders already produce a one-cell-thick extrusion (z in [0, 1], an
``empty`` ``frontAndBack`` patch).  :class:`Extrusion` re-extrudes the *same* 2D multi-block
description to a physical depth ``depth`` (star units, ``h1* = 1``) with ``nz`` cells across,
and replaces the ``empty`` patch by real boundary patches so a full 3D solve is possible.
In-plane vertices, block grading and arcs are unchanged.
"""
from __future__ import annotations

import math
from dataclasses import replace
from typing import Any

from hemoflow.geometry.base import DEFAULT_TAGS, Geometry, check_domain
from hemoflow.mesh.base import PatchSpec, MeshSpec, SampleLine

_FACE_TYPES = {"wall": "wall", "symmetry": "symmetryPlane", "empty": "empty"}


def extrude_spec(
    spec: MeshSpec,
    depth: float,
    nz: int,
    *,
    z_faces: str = "wall",
) -> MeshSpec:
    """Return a new ``MeshSpec`` with the 2D blocks of ``spec`` extruded to ``z in [0, depth]``.

    ``z_faces`` in {"wall", "symmetry", "empty"} selects the type of the front/back patch
    (named ``zWalls`` / ``zSymmetry`` / ``frontAndBack``).
    """
    if not depth > 0:
        raise ValueError(f"depth must be > 0, got {depth}")
    if nz < 1:
        raise ValueError(f"nz must be >= 1, got {nz}")
    if z_faces not in _FACE_TYPES:
        raise ValueError(f"z_faces must be one of {sorted(_FACE_TYPES)}, got {z_faces!r}")
    n = len(spec.vertices_2d)
    vertices = tuple((x, y, 0.0) for x, y in spec.vertices_2d) + tuple((x, y, depth) for x, y in spec.vertices_2d)
    blocks = tuple((hv, (nx, ny, nz), g) for hv, (nx, ny, _), g in spec.blocks)
    arcs = []
    for u, v, (mx, my, _mz) in spec.arcs:
        if u < n and v < n:  # z = 0 copy; its z = depth twin is regenerated below
            arcs.append((u, v, (mx, my, 0.0)))
            arcs.append((u + n, v + n, (mx, my, depth)))
    patches = []
    for p in spec.patches:
        if p.patch_type == "empty":
            name = {"wall": "zWalls", "symmetry": "zSymmetry", "empty": p.name}[z_faces]
            patches.append(PatchSpec(name=name, patch_type=_FACE_TYPES[z_faces], faces=p.faces))
        else:
            patches.append(p)
    sample_lines = tuple(
        SampleLine(s.name, s.axis, (*s.start[:2], 0.5 * depth), (*s.end[:2], 0.5 * depth), s.n_points)
        for s in spec.sample_lines
    )
    return replace(spec, vertices=vertices, blocks=blocks, arcs=tuple(arcs), patches=tuple(patches),
                   sample_lines=sample_lines)


class Extrusion:
    """3D geometry: any 2D family (or any 2D ``Geometry``) extruded to depth ``depth``.

    Parameters
    ----------
    base : Geometry
        A 2D geometry (``dim == 2``), e.g. ``get_geometry("G2")``.
    depth : float, optional
        Depth in star units (units of ``h1``).  Alternatively give ``depth_um`` and ``h_um``.
    depth_um, h_um : float, optional
        Physical depth and inlet height in micrometres; ``depth = depth_um / h_um``.
    cells_per_unit : float
        z resolution; ``nz = max(2, ceil(depth * cells_per_unit * 1.5**(level-1)))``.
    nz : int, optional
        Fixed number of z cells (ignores ``cells_per_unit``/level).
    z_faces : {"wall", "symmetry", "empty"}
        Boundary condition type of the z = 0 / z = depth faces.
    """

    dim = 3
    domain = "microfluidic"

    def __init__(self, base: Geometry, depth: float | None = None, *, depth_um: float | None = None,
                 h_um: float | None = None, cells_per_unit: float = 6.0, nz: int | None = None,
                 z_faces: str = "wall"):
        if getattr(base, "dim", None) != 2:
            raise ValueError("Extrusion needs a 2D base geometry (dim == 2)")
        if depth is None:
            if depth_um is None or h_um is None:
                raise ValueError("give depth (star units) or both depth_um and h_um")
            depth = depth_um / h_um
        elif depth_um is None and h_um is not None:
            depth_um = depth * h_um
        if not depth > 0:
            raise ValueError(f"depth must be > 0, got {depth}")
        self.base = base
        self.depth = float(depth)
        self.depth_um = None if depth_um is None else float(depth_um)
        self.h_um = h_um
        self.cells_per_unit = float(cells_per_unit)
        self.nz = nz
        self.z_faces = z_faces
        self.name = f"extrusion({base.name})"
        self.params: dict[str, Any] = {**base.params, "depth": self.depth}

    def _nz(self, level: int) -> int:
        if self.nz is not None:
            return int(self.nz)
        return max(2, math.ceil(self.depth * self.cells_per_unit * 1.5 ** (level - 1)))

    def build_spec(self, level: int = 1) -> MeshSpec:
        spec = extrude_spec(self.base.build_spec(level), self.depth, self._nz(level), z_faces=self.z_faces)
        return replace(spec, family=self.name, params={**spec.params, "depth": self.depth})

    def boundary_tags(self) -> dict[str, int]:
        tags = dict(self.base.boundary_tags())
        tags.setdefault("walls", DEFAULT_TAGS["walls"])
        # front/back (z) faces: same tag as walls for no-slip, a separate tag otherwise
        z_name, z_tag = {"wall": ("zWalls", DEFAULT_TAGS["walls"]), "symmetry": ("zSymmetry", 5),
                         "empty": ("frontAndBack", 0)}[self.z_faces]
        tags[z_name] = z_tag
        return tags

    def metadata(self) -> dict[str, Any]:
        meta = dict(self.base.metadata())
        meta.update(domain=check_domain(meta.get("domain", self.domain)), depth_um=self.depth_um,
                    depth=self.depth, extruded_from=self.base.name, dim=3)
        return meta
