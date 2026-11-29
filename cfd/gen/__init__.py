"""Nondimensional OpenFOAM case generator for 2D microfluidic families G2–G7."""

from cfd.gen.geometry import (
    ArcEdge,
    Block2D,
    MeshSpec,
    SampleLine,
    build_g2,
    build_g3,
    build_g4,
    build_g5,
    build_g6,
    build_g7,
    build_geometry,
    build_kg,
    format_block_mesh_dict,
)

__all__ = [
    "ArcEdge",
    "Block2D",
    "MeshSpec",
    "SampleLine",
    "build_g2",
    "build_g3",
    "build_g4",
    "build_g5",
    "build_g6",
    "build_g7",
    "build_geometry",
    "build_kg",
    "format_block_mesh_dict",
    "write_case",
]


def __getattr__(name):
    # lazy: the case writer moved to hemoflow.backends.openfoam.case (which imports cfd.gen.geometry)
    if name == "write_case":
        from hemoflow.backends.openfoam.case import write_case
        return write_case
    raise AttributeError(f"module 'cfd.gen' has no attribute {name!r}")
