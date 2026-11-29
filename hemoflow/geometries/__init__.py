"""Deprecated: moved to :mod:`hemoflow.geometry` (geometries) and :mod:`hemoflow.mesh` (meshing).

Kept as a compatibility shim; will be removed after v0.3.
"""
from __future__ import annotations

import warnings

warnings.warn(
    "hemoflow.geometries is deprecated; use hemoflow.geometry (geometries) and hemoflow.mesh (meshing)",
    DeprecationWarning, stacklevel=2,
)

from hemoflow.geometry.microfluidic import register_all_geometries  # noqa: E402,F401
from hemoflow.geometry.microfluidic.builders import (  # noqa: E402,F401
    MeshSpec, Block2D, PatchSpec, SampleLine, Point2D,
    build_geometry, build_g1, format_block_mesh_dict,
)
from hemoflow.geometry.microfluidic.families import FAMILIES, FLOW_PARAMS, VARIANTS  # noqa: E402,F401
from hemoflow.mesh.graded import (  # noqa: E402,F401
    INLET, OUTLET, WALL, AXIS,
    graded_mesh_arrays, graded_mesh_arrays_from_spec, graded_block_schedule,
    cell_signed_areas, edge_use_counts, wall_normal_thicknesses,
    build_mesh_spec, expected_domain_area,
)
from hemoflow.mesh.dolfinx import build_dolfinx_mesh, custom_mesh  # noqa: E402,F401
from hemoflow.mesh.gmsh import from_gmsh  # noqa: E402,F401
from . import builders, families, mesher  # noqa: E402,F401
