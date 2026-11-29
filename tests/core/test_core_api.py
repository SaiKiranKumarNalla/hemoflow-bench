import json
import sys
import subprocess
import warnings

import numpy as np
import pytest

from hemoflow.core import (
    Case, ConfigError, PluginNotFoundError, SchemaError, StarScales, append_manifest, get_plugin,
    list_plugins, load_manifest, load_npz, register, save_npz, reynolds,
)
from hemoflow.core import registry as reg


def test_register_and_resolve_custom_kind():
    @register("model", "unit_test_model")
    class M:  # noqa: D401
        pass
    assert get_plugin("model", "unit_test_model") is M
    assert "unit_test_model" in list_plugins("model")["model"]
    reg._REGISTRY["model"].pop("unit_test_model")


def test_closure_prefix_alias():
    assert get_plugin("closure.viscosity", "newtonian") is get_plugin("viscosity", "newtonian")
    assert "wu_high_shear" in list_plugins("closure.viscosity")["viscosity"]


def test_unknown_kind_and_name():
    with pytest.raises(ValueError):
        reg.register_plugin("nope", "x", object())
    with pytest.raises(PluginNotFoundError):
        get_plugin("viscosity", "does_not_exist")


def test_entry_point_loading(monkeypatch):
    calls = []

    class EP:
        name = "fake"

        def load(self):
            return lambda: calls.append(1)

    class Bad:
        name = "bad"

        def load(self):
            raise RuntimeError("boom")

    from importlib import metadata
    monkeypatch.setattr(metadata, "entry_points", lambda group=None: [EP(), Bad()])
    with pytest.warns(RuntimeWarning):
        assert reg.load_entry_points(force=True) == ["fake"]
    assert calls == [1]


def test_star_scales_roundtrip_and_re():
    s = StarScales(h=50e-6, U=0.25, mu_ref=3.45e-3, rho=1060.0)
    assert s.re == pytest.approx(reynolds(1060.0, 0.25, 50e-6, 3.45e-3))
    assert s.tau_ref == pytest.approx(17.25)           # corpus baseline (Pa)
    assert s.tau_phys(s.tau_star(30.0)) == pytest.approx(30.0)
    assert s.length_phys(s.length_star(1e-4)) == pytest.approx(1e-4)
    with pytest.raises(ValueError):
        StarScales(h=0, U=1, mu_ref=1)


def test_case_roundtrip_and_errors():
    d = {"geometry": {"name": "G2", "params": {"L_in": 5.0}}, "model": {"name": "newtonian"}}
    c = Case.from_dict(d)
    assert c.backend.name == "fenicsx" and c.run.seed == 0
    assert Case.from_dict(c.to_dict()) == c
    with pytest.raises(ConfigError):
        Case.from_dict({"geometry": {"name": "G2"}})
    with pytest.raises(ConfigError):
        Case.from_dict({**d, "bogus": {}})
    with pytest.raises(ConfigError):
        Case.from_dict({**d, "model": {"nam": "x"}})


def test_case_resolve():
    c = Case.from_dict({"geometry": {"name": "G2"}, "model": {"name": "euler_euler_wu"},
                        "backend": {"name": "openfoam"}})
    r = c.resolve()
    assert r["model"].__name__ == "EulerEulerWu" and r["backend"].name == "openfoam"


def test_npz_schema(tmp_path):
    p = save_npz(tmp_path / "a.npz", {"x": np.arange(3)}, meta={"run_id": "r1"})
    arrays, meta = load_npz(p)
    assert arrays["x"].tolist() == [0, 1, 2] and meta == {"run_id": "r1"}
    np.savez(tmp_path / "old.npz", x=np.ones(2))
    with pytest.raises(SchemaError):
        load_npz(tmp_path / "old.npz")
    with pytest.raises(SchemaError):
        save_npz(tmp_path / "b.npz", {"schema_version": 1})


def test_manifest(tmp_path):
    m = tmp_path / "m.jsonl"
    append_manifest(m, {"run_id": "a", "status": "ok"})
    append_manifest(m, {"run_id": "b", "status": "failed"})
    assert [r["run_id"] for r in load_manifest(m)] == ["a", "b"]
    with pytest.raises(SchemaError):
        append_manifest(m, {"run_id": "c"})
    assert load_manifest(tmp_path / "none.jsonl") == []


def test_import_is_host_safe():
    code = ("import sys, hemoflow; bad=[m for m in ('dolfinx','ufl','basix','petsc4py','mpi4py','torch') "
            "if m in sys.modules]; sys.exit(1 if bad else 0)")
    assert subprocess.run([sys.executable, "-c", code]).returncode == 0


def test_resolve_backend_by_name():
    from hemoflow.core.registry import resolve_backend
    b = resolve_backend("fenicsx")
    assert b.name == "fenicsx" and resolve_backend(b) is b
    assert resolve_backend("openfoam").name == "openfoam"
    for kind in ("post", "backend", "surrogate", "benchmark"):
        assert kind in reg.KINDS
        assert callable(getattr(reg, f"register_{kind}"))
