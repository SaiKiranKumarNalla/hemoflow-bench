"""hemoflow mesh layer: ``MeshSpec`` + writers (OpenFOAM blockMesh, graded dolfinx quads, gmsh import).

Host-safe: ``base``, ``blockmesh`` and ``graded`` need only numpy; ``dolfinx`` and ``gmsh`` import
their heavy dependencies inside the functions.
"""
from .base import (  # noqa: F401
    AXIS, INLET, OUTLET, WALL,
    ArcEdge, Block2D, MeshSpec, PatchSpec, SampleLine,
)
from .blockmesh import format_block_mesh_dict  # noqa: F401
