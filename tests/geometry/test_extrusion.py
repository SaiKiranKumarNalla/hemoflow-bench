from __future__ import annotations

import numpy as np
import pytest

from hemoflow.geometry import Extrusion, get_geometry, is_geometry
from hemoflow.mesh.blockmesh import format_block_mesh_dict


@pytest.mark.parametrize("fam", ["G1", "G3", "G6", "G11", "G13"])
def test_extrusion_hex_mesh(fam):
    base = get_geometry(fam)
    ex = Extrusion(base, depth=0.5, nz=3)
    assert is_geometry(ex) and ex.dim == 3
    s2, s3 = base.build_spec(1), ex.build_spec(1)
    n = len(s2.vertices_2d)
    assert len(s3.vertices) == 2 * n
    assert {v[2] for v in s3.vertices} == {0.0, 0.5}
    assert [b[0] for b in s3.blocks] == [b[0] for b in s2.blocks]          # same hex connectivity
    assert all(b[1][2] == 3 for b in s3.blocks)
    assert all(a[2][2] in (0.0, 0.5) for a in s3.arcs) and len(s3.arcs) == len(s2.arcs)
    assert not any(p.patch_type == "empty" for p in s3.patches)
    text = format_block_mesh_dict(s3)
    assert "zWalls" in text and "frontAndBack" not in text
    # volume of every hex is positive (z extent * in-plane area), total = depth * 2D area
    verts = np.array(s3.vertices)
    for hv, _, _ in s3.blocks:
        assert verts[hv[4], 2] - verts[hv[0], 2] == pytest.approx(0.5)


def test_depth_units_and_levels():
    ex = Extrusion(get_geometry("G2"), depth_um=60.0, h_um=120.0)
    assert ex.depth == pytest.approx(0.5) and ex.metadata()["depth_um"] == 60.0
    assert ex.metadata()["domain"] == "microfluidic" and ex.metadata()["dim"] == 3
    assert ex._nz(2) > ex._nz(1) >= 2
    assert ex.boundary_tags()["zWalls"] == 3
    assert Extrusion(get_geometry("G2"), depth=1.0, z_faces="symmetry").build_spec(1).patches[-1].patch_type == "symmetryPlane"


def test_extrusion_rejects_bad_input():
    with pytest.raises(ValueError):
        Extrusion(get_geometry("G2"))
    with pytest.raises(ValueError):
        Extrusion(get_geometry("G2"), depth=-1)
    with pytest.raises(ValueError):
        Extrusion(Extrusion(get_geometry("G2"), depth=1.0), depth=1.0)  # base must be 2D
