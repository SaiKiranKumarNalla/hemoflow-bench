"""Golden test: the refactored geometry/mesh layout reproduces the pre-refactor meshes exactly.

``golden_meshes.json`` holds SHA-256 digests (plus shapes) of, for every family G1-G13 + KG at
levels 1 and 2 with the corpus default parameters, the old ``hemoflow.geometries`` /
``cfd.gen.geometry`` outputs: blockMeshDict text, MeshSpec vertices/blocks, graded node
coordinates, cells and tagged boundary midpoints.  Generated from the code before the move.
"""
from __future__ import annotations

import hashlib
import json
import re
import warnings
from pathlib import Path

import numpy as np
import pytest

from hemoflow.geometry.microfluidic import FAMILIES, build_geometry
from hemoflow.mesh.blockmesh import format_block_mesh_dict
from hemoflow.mesh.graded import graded_mesh_arrays_from_spec

GOLDEN = json.loads((Path(__file__).with_name("golden_meshes.json")).read_text())


def _h(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


_NUM = re.compile(r"-?\d+\.\d+(?:[eE][-+]?\d+)?|-?\d+[eE][-+]?\d+")


def _canon(text: str) -> bytes:
    """Round every float literal to 10 significant digits so digests are platform-independent
    (libm sin/cos differ in the last bit between macOS and Linux)."""
    return _NUM.sub(lambda m: f"{float(m.group()):.10g}", text).encode()


def _arr(a) -> bytes:
    a = np.ascontiguousarray(a)
    return (np.round(a, 10) + 0.0).tobytes() if a.dtype.kind == "f" else a.tobytes()


def test_golden_covers_all_families_levels():
    assert set(GOLDEN) == {f"{f}@{lv}" for f in FAMILIES for lv in (1, 2)}


@pytest.mark.parametrize("key", sorted(GOLDEN))
def test_mesh_identical_to_pre_refactor(key):
    fam, lv = key.split("@")
    g = GOLDEN[key]
    spec = build_geometry(fam, g["params"], int(lv))
    assert _h(_canon(format_block_mesh_dict(spec))) == g["blockMeshDict"]
    assert _h(_canon(repr(spec.vertices))) == g["vertices"]
    assert _h(_canon(repr(spec.blocks))) == g["blocks"]
    nodes, cells, tagged, dy = graded_mesh_arrays_from_spec(spec)
    assert list(nodes.shape) == g["nodes_shape"] and list(cells.shape) == g["cells_shape"]
    assert _h(_arr(nodes)) == g["nodes"]
    assert _h(_arr(cells)) == g["cells"]
    assert _h(_canon(repr(tagged))) == g["tagged_midpoints"]
    assert dy == pytest.approx(g["min_wall_dy"], rel=1e-10)


@pytest.mark.parametrize("key", sorted(k for k, v in GOLDEN.items() if "legacy_cfd_gen_blockMeshDict" in v))
def test_legacy_cfd_gen_shim_matches_old_module(key):
    """``cfd.gen.geometry`` (now a shim) still gives the blockMeshDict the old standalone module gave."""
    fam, lv = key.split("@")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        from cfd.gen import geometry as old
    spec = old.build_geometry(fam, GOLDEN[key]["params"], int(lv))
    assert _h(_canon(old.format_block_mesh_dict(spec))) == GOLDEN[key]["legacy_cfd_gen_blockMeshDict"]


def test_old_import_paths_warn_and_work():
    import importlib, sys
    for m in [m for m in sys.modules if m.startswith("hemoflow.geometries") or m == "cfd.gen.geometry"]:
        del sys.modules[m]
    with pytest.warns(DeprecationWarning):
        old = importlib.import_module("hemoflow.geometries")
    assert old.build_geometry is build_geometry
    from hemoflow.geometries import builders, mesher  # noqa: F401
    assert callable(mesher.graded_mesh_arrays) and callable(mesher.build_dolfinx_mesh)
    assert builders.MeshSpec is old.MeshSpec
    with pytest.warns(DeprecationWarning):
        importlib.import_module("cfd.gen.geometry")
