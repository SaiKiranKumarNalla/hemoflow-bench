from __future__ import annotations

import pytest

import hemoflow
from hemoflow.geometry import (ArteryGeometry, Extrusion, FAMILIES, Geometry, MicrofluidicGeometry, StlGeometry,
                               get_geometry, is_geometry)
from hemoflow.mesh.base import MeshSpec


@pytest.mark.parametrize("fam", sorted(FAMILIES))
def test_family_is_geometry_and_registered(fam):
    g = get_geometry(fam)
    assert isinstance(g, Geometry) and is_geometry(g)
    assert g.name == fam and g.dim == 2
    spec = g.build_spec(1)
    assert isinstance(spec, MeshSpec) and spec.family == fam
    md = g.metadata()
    assert md["domain"] == "microfluidic" and md["depth_um"] is None
    tags = g.boundary_tags()
    assert tags["inlet"] == 1 and tags["outlet"] == 2 and tags["walls"] == 3
    builder = hemoflow.get_plugin("geometry", fam)
    assert builder(g.params, level=1).vertices == spec.vertices
    assert builder.geometry().name == fam


def test_depth_um_25d_and_validation():
    g = get_geometry("G2", {"E": 2.5}, depth_um=50.0)
    assert g.metadata()["depth_um"] == 50.0 and g.params["E"] == 2.5
    with pytest.raises(ValueError):
        MicrofluidicGeometry("G2", depth_um=-1)
    with pytest.raises(ValueError):
        MicrofluidicGeometry("G99")
    assert "axis" in get_geometry("KG").boundary_tags()


def test_stubs_raise_with_documented_interface():
    s = StlGeometry("x.stl", domain="vascular")
    assert is_geometry(s) and s.metadata()["domain"] == "vascular"
    with pytest.raises(NotImplementedError):
        s.build_spec()
    a = ArteryGeometry()
    assert is_geometry(a) and a.metadata()["domain"] == "vascular"
    for call in (a.build_spec, lambda: ArteryGeometry.from_stl("a.stl"), lambda: ArteryGeometry.from_centreline([], [])):
        with pytest.raises(NotImplementedError):
            call()
    with pytest.raises(ValueError):
        StlGeometry("x.stl", domain="ocean")


def test_host_safe_imports():
    import subprocess, sys
    code = ("import sys, hemoflow, hemoflow.geometry, hemoflow.mesh, hemoflow.mesh.dolfinx, hemoflow.mesh.gmsh;"
            "bad=[m for m in ('dolfinx','gmsh','ufl','basix','petsc4py','mpi4py','torch') if m in sys.modules];"
            "assert not bad, bad")
    subprocess.run([sys.executable, "-c", code], check=True)
