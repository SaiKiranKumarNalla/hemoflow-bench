from __future__ import annotations

import numpy as np

from hemoflow.geometry import get_geometry
from hemoflow.mesh import INLET, OUTLET, WALL, AXIS, MeshSpec, format_block_mesh_dict
from hemoflow.mesh import graded
from hemoflow.mesh.blockmesh import format_block_mesh_dict as fmt2


def test_tags_and_reexports():
    assert (INLET, OUTLET, WALL, AXIS) == (1, 2, 3, 4)
    assert graded.INLET == 1 and fmt2 is format_block_mesh_dict


def test_blockmesh_text_structure():
    spec = get_geometry("G2").build_spec(1)
    assert isinstance(spec, MeshSpec)
    txt = format_block_mesh_dict(spec)
    for key in ("FoamFile", "vertices", "blocks", "edges", "boundary", "mergePatchPairs", "frontAndBack"):
        assert key in txt


def test_graded_arrays_host_safe_and_positive():
    spec = get_geometry("G4").build_spec(1)
    nodes, cells, tagged, dy = graded.graded_mesh_arrays_from_spec(spec, refine=0.5)
    assert np.all(graded.cell_signed_areas(nodes, cells) > 0) and dy > 0
    assert {t[2] for t in tagged} >= {INLET, OUTLET, WALL}
    n2, c2, _, _ = graded.graded_mesh_arrays("G4", spec.params, refine=0.5)
    assert np.array_equal(nodes, n2) and np.array_equal(cells, c2)


def test_lazy_backends_raise_import_error_without_dolfinx():
    import importlib.util, pytest
    from hemoflow.mesh import dolfinx as dmesh, gmsh as gmesh
    if importlib.util.find_spec("dolfinx") is None:
        with pytest.raises(ImportError):
            dmesh.build_dolfinx_mesh("G2", {"E": 3.0})
        with pytest.raises(ImportError):
            gmesh.from_gmsh("x.msh")
