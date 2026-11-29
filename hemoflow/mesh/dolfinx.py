"""dolfinx mesh construction from a :class:`MeshSpec` (lazy: dolfinx/ufl/basix/mpi4py imported inside functions).

``import hemoflow.mesh.dolfinx`` is host-safe; only calling the constructors needs the FEniCSx
environment (e.g. the ``dolfinx/dolfinx:v0.9.0`` Docker image).
"""
from __future__ import annotations

import math
from collections.abc import Mapping
from typing import Any

import numpy as np

from hemoflow.mesh.base import WALL
from hemoflow.mesh.graded import build_mesh_spec, graded_mesh_arrays


def build_graded_dolfinx_mesh(
    family: str,
    params: Mapping[str, Any],
    refine: float = 1.0,
    comm=None,
):
    """Build the graded dolfinx quad ``Mesh`` + exterior facet ``MeshTags`` + ``MeshSpec``.

    Returns ``(msh, tags, spec)``.  ``spec`` is always built at ``level=1``; ``refine`` scales
    the graded cell schedules.  Facet tagging matches ``mesh_from_spec.mesh_from_spec``
    exactly (exterior facet midpoint matching against tagged block-boundary sub-edges).
    """
    import basix.ufl
    import ufl
    from dolfinx import mesh
    from mpi4py import MPI

    if comm is None:
        comm = MPI.COMM_WORLD

    spec = build_mesh_spec(family, params, level=1)
    nodes, cells, tagged_midpoints, _min_wall_dy = graded_mesh_arrays(spec, refine=refine)

    domain = ufl.Mesh(basix.ufl.element("Lagrange", "quadrilateral", 1, shape=(2,)))
    msh = mesh.create_mesh(comm, cells, nodes, domain)

    # Tag exterior facets by matching midpoints against the exact block-boundary sub-edges.
    merge_tol = 1e-9
    fdim = 1
    msh.topology.create_connectivity(fdim, 2)
    bfacets = mesh.exterior_facet_indices(msh.topology)
    bmid = mesh.compute_midpoints(msh, fdim, bfacets)

    match_tol = max(1e-7, 100.0 * merge_tol)
    match_tol2 = match_tol * match_tol
    bucket_h = 10.0 * match_tol
    mid_buckets: dict[tuple[int, int], list[tuple[float, float, int]]] = {}
    for mx, my, tag in tagged_midpoints:
        bx = int(math.floor(mx / bucket_h))
        by = int(math.floor(my / bucket_h))
        mid_buckets.setdefault((bx, by), []).append((mx, my, tag))

    facet_tags = np.empty(len(bfacets), dtype=np.int32)
    unmatched = 0
    for idx in range(len(bfacets)):
        fx, fy = float(bmid[idx, 0]), float(bmid[idx, 1])
        bx = int(math.floor(fx / bucket_h))
        by = int(math.floor(fy / bucket_h))
        best_tag = -1
        best_d2 = match_tol2
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for mx, my, tag in mid_buckets.get((bx + dx, by + dy), ()):
                    d2 = (fx - mx) ** 2 + (fy - my) ** 2
                    if d2 <= best_d2:
                        best_d2 = d2
                        best_tag = tag
        if best_tag < 0:
            unmatched += 1
            best_tag = WALL
        facet_tags[idx] = best_tag

    if unmatched > 0:
        raise RuntimeError(
            f"build_graded_dolfinx_mesh({spec.family}, refine={refine}): "
            f"{unmatched}/{len(bfacets)} exterior facets failed boundary-edge tag matching"
        )

    order = np.argsort(bfacets)
    tags = mesh.meshtags(msh, fdim, bfacets[order], facet_tags[order])
    return msh, tags, spec


def build_dolfinx_mesh(family: str, params, refine: float = 1.0, comm=None):
    """Lazy FEniCSx: graded dolfinx quad ``Mesh`` + facet ``MeshTags`` + ``MeshSpec``.

    Requires dolfinx/ufl/basix/mpi4py (e.g. the ``dolfinx/dolfinx:v0.9.0`` Docker image).
    Returns ``(msh, tags, spec)``.
    """
    return build_graded_dolfinx_mesh(family, params, refine=refine, comm=comm)


def custom_mesh(msh, facet_tags):
    """Lazy FEniCSx: wrap a user-supplied dolfinx ``Mesh`` + ``MeshTags`` as a solve target.

    Returns ``(msh, facet_tags)`` unchanged so external users can plug in any custom
    domain; ``EulerEulerSolver.solve`` accepts either a ``(msh, tags)`` tuple, a family
    string, or a ``MeshSpec``.
    """
    return msh, facet_tags
