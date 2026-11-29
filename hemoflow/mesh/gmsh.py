"""Gmsh import (lazy: dolfinx / gmsh / mpi4py are imported inside the functions)."""
from __future__ import annotations


def from_gmsh(path, comm=None):
    """Lazy FEniCSx: read a Gmsh file into ``(msh, facet_tags)`` via ``dolfinx.io.gmshio``.

    Facet tags are read from the Gmsh physical groups; ``INLET/OUTLET/WALL`` are the
    numeric tags 1/2/3.  Requires dolfinx + mpi4py + gmsh.
    """
    from mpi4py import MPI
    from dolfinx.io import gmshio
    if comm is None:
        comm = MPI.COMM_WORLD
    if hasattr(gmshio, "read_from_msh"):
        msh, _cell_tags, facet_tags = gmshio.read_from_msh(str(path), comm, 0)
    else:  # dolfinx >= 0.8 fallback
        import gmsh
        gmsh.initialize()
        gmsh.open(str(path))
        msh, _cell_tags, facet_tags = gmshio.model_to_mesh(gmsh, comm, 0, gdim=2)
        gmsh.finalize()
    return msh, facet_tags
