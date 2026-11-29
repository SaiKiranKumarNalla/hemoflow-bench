"""Mesh data structures shared by geometries, mesh writers and backends (host-safe: stdlib only).

``MeshSpec`` is the complete 3D one-cell-thick extrusion of a 2D multi-block description in
star units (h1* = 1); it is the interchange object between :mod:`hemoflow.geometry` plug-ins
and the writers in :mod:`hemoflow.mesh` (OpenFOAM blockMesh, graded dolfinx quads, gmsh).
Boundary facet tags are shared by every backend.
"""
from __future__ import annotations

from dataclasses import dataclass

INLET = 1
OUTLET = 2   # all outlets share tag 2 (equal natural pressure p = 0)
WALL = 3
AXIS = 4

Point2D = tuple[float, float]
Point3D = tuple[float, float, float]
Edge2D = tuple[int, int]
Face3D = tuple[int, int, int, int]
Hex3D = tuple[int, int, int, int, int, int, int, int]


@dataclass(frozen=True)
class Block2D:
    """A counter-clockwise 2D quad block extruded one cell thick in +z."""

    verts: tuple[int, int, int, int]
    nx: int
    ny: int
    grading: tuple[float, float, float] = (1.0, 1.0, 1.0)


@dataclass(frozen=True)
class ArcEdge:
    """A curved circular arc edge in 2D (extruded to both z=0 and z=1)."""

    u: int
    v: int
    midpoint: Point2D


@dataclass(frozen=True)
class SampleLine:
    """A 1D sampling line in star units (midplane z = 0.5)."""

    name: str
    axis: str  # "x", "y", or "distance"
    start: Point3D
    end: Point3D
    n_points: int = 80


@dataclass(frozen=True)
class PatchSpec:
    """An OpenFOAM boundary patch."""

    name: str
    patch_type: str  # "patch", "wall", or "empty"
    faces: tuple[Face3D, ...]


@dataclass(frozen=True)
class MeshSpec:
    """Complete 3D extruded 2D blockMesh specification in star units."""

    family: str
    level: int
    params: dict[str, float | int]
    vertices_2d: tuple[Point2D, ...]
    blocks_2d: tuple[Block2D, ...]
    vertices: tuple[Point3D, ...]
    blocks: tuple[tuple[Hex3D, tuple[int, int, int], tuple[float, float, float]], ...]
    arcs: tuple[tuple[int, int, Point3D], ...]
    patches: tuple[PatchSpec, ...]
    sample_lines: tuple[SampleLine, ...]
    inlet_height: float
    outlet_heights: tuple[float, ...]
    entry_length: float
    outlet_lengths: tuple[float, ...]
