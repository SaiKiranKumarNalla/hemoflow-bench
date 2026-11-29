"""Tests for hemoflow.validation benchmark plug-ins (pure Python; no torch/dolfinx)."""
from __future__ import annotations

import numpy as np
import pytest

import hemoflow.registry as registry
import hemoflow.validation as hv
from hemoflow.solver.result import FlowResult
from hemoflow.validation.base import (
    AnalyticBackend,
    BenchmarkBackendError,
    channel_outlet_metrics,
    cfl_thickness_metric,
    reattachment_length,
    reattachment_metric,
)

BENCH_NAMES = ["poiseuille", "carreau_channel", "karino_goldsmith", "wu2015_zhao", "gracka2022"]


# ------------------------------------------------------------------ registration


def test_five_benchmarks_registered_as_benchmark_plugins():
    assert sorted(hv.list_benchmarks()) == sorted(BENCH_NAMES)
    plugins = registry.list_plugins()
    assert "benchmark" in plugins
    assert set(plugins["benchmark"]) >= set(BENCH_NAMES)
    for name in BENCH_NAMES:
        bench = registry.get_plugin("benchmark", name)
        assert bench is hv.get_benchmark(name)


@pytest.mark.parametrize("name", BENCH_NAMES)
def test_benchmark_structure(name):
    bench = hv.get_benchmark(name)
    assert isinstance(bench.geometry, str) and bench.geometry
    assert isinstance(bench.model, str) and bench.model
    assert callable(bench.metric)
    assert len(bench.cases) >= 1
    for case in bench.cases:
        assert case.geometry_params and case.model_params
        assert case.references, f"{name}/{case.label}: no references"
        assert case.tolerance > 0.0
        for key, ref in case.references.items():
            assert isinstance(ref.value, float)
            # every reference cites docs/, tests/ or an existing repo file — never invented
            assert any(s in ref.source for s in ("docs/", "tests/", "cfd/")), ref.source


# ------------------------------------------------------------------ reference values


def test_reference_values_match_docs():
    pois = hv.get_benchmark("poiseuille")
    refs = pois.cases[0].references
    assert refs["umax"].value == pytest.approx(1.5)            # u = 6y(1-y), tests/test_hemoflow_library.py
    assert refs["dp_star"].value == pytest.approx(240.0)       # 12 * L_ratio(20)
    assert refs["rel_l2_outlet_u"].value == 0.0

    car = hv.get_benchmark("carreau_channel")
    umax_ref = car.cases[0].references["umax"].value
    assert umax_ref == pytest.approx(1.4972, abs=1e-3)         # 1D ref 0.37431/0.25 m/s

    kg = hv.get_benchmark("karino_goldsmith")
    assert kg.cases[0].references["xr_over_length"].value == pytest.approx(1.5232)   # docs/4-validation.md
    assert kg.cases[0].tolerance == pytest.approx(0.15)         # gate was 15 %

    zhao = hv.get_benchmark("wu2015_zhao")
    assert zhao.cases[0].references["xr_over_length"].value == pytest.approx(3.0667)  # validation_zhao2d.txt

    gracka = hv.get_benchmark("gracka2022")
    cfl_refs = [c.references["cfl_um"].value for c in gracka.cases]
    assert sorted(cfl_refs) == [5.0, 35.0]                      # docs/4-validation.md / docs/2-theory.md


# ------------------------------------------------------------------ run(backend)


def test_poiseuille_and_carreau_pass_on_analytic_backend():
    rec = hv.run_benchmark("poiseuille", "analytic")
    assert rec.status == "passed" and rec.passed is True
    q = rec.cases[0].quantities
    assert q["umax"] == pytest.approx(1.5, abs=1e-12)
    assert q["rel_l2_outlet_u"] == pytest.approx(0.0, abs=1e-12)
    assert q["dp_star"] == pytest.approx(240.0, rel=1e-12)

    rec = hv.run_benchmark("carreau_channel", "analytic")
    assert rec.status == "passed" and rec.passed is True
    assert rec.cases[0].quantities["umax"] == pytest.approx(1.4972, abs=1e-3)


def test_cfd_benchmarks_skip_on_analytic_backend():
    for name in ("karino_goldsmith", "wu2015_zhao", "gracka2022"):
        rec = hv.run_benchmark(name, "analytic")
        assert rec.status == "skipped" and rec.passed is None
        assert all(c.status == "skipped" for c in rec.cases)


def test_unknown_backend_raises():
    with pytest.raises(BenchmarkBackendError):
        hv.run_benchmark("poiseuille", "openfoam-not-registered")


def test_perturbed_backend_fails():
    class Perturbed(AnalyticBackend):
        name = "perturbed"

        def run(self, case):
            res = super().run(case)
            res.grid_ux = res.grid_ux * 1.10  # 10 % too fast
            return res

    rec = hv.get_benchmark("poiseuille").run(Perturbed())
    assert rec.status == "failed" and rec.passed is False
    comp = rec.cases[0].comparisons
    assert comp["umax"]["passed"] is False
    assert comp["umax"]["value"] == pytest.approx(1.65, abs=1e-9)


def test_record_is_json_serializable():
    import json

    rec = hv.run_benchmark("poiseuille", "analytic")
    json.dumps(rec.as_dict())


# ------------------------------------------------------------------ metric functions


def _channel_result(ux_col, dpdx=12.0, L=20.0, nx=41, ny=41):
    gx = np.linspace(0.0, L, nx)
    gy = np.linspace(0.0, 1.0, ny)
    ux = np.tile(np.asarray(ux_col, dtype=float)[None, :], (nx, 1)).T
    uy = np.zeros_like(ux)
    p = dpdx * (L - gx)[None, :] * np.ones((ny, 1))
    mask = np.ones((ny, nx), dtype=bool)
    return FlowResult(grid_x=gx, grid_y=gy, grid_mask=mask, grid_ux=ux, grid_uy=uy, grid_p=p)


def test_channel_outlet_metrics_on_exact_poiseuille():
    from hemoflow.solver.analytic import poiseuille

    gy = np.linspace(0.0, 1.0, 41)
    res = _channel_result(poiseuille(gy))
    case = hv.get_benchmark("poiseuille").cases[0]
    m = channel_outlet_metrics(res, case)
    assert m["umax"] == pytest.approx(1.5, abs=1e-12)
    assert m["rel_l2_outlet_u"] == pytest.approx(0.0, abs=1e-12)
    assert m["dp_star"] == pytest.approx(240.0, rel=1e-12)


def test_reattachment_length_rules():
    x = np.linspace(0.0, 10.0, 101)
    ux = np.where(x > 2.5, 1.0, -1.0)
    assert reattachment_length(x, ux, x_step=0.0) == pytest.approx(2.55, abs=1e-9)
    assert reattachment_length(x, np.ones_like(x), x_step=0.0) == 0.0  # no recirculation
    with pytest.raises(ValueError):
        reattachment_length(x, -np.ones_like(x), x_step=0.0)  # reaches end of line


def test_reattachment_metric_on_synthetic_g2():
    # G2-like grid; near-wall u negative for 0 < x < 2.5, positive after
    L_in, L_out, s = 5.0, 20.0, 0.5
    gx = np.linspace(-L_in, L_out, 251)
    gy = np.linspace(-s, 1.0 + s, 61)
    X, Y = np.meshgrid(gx, gy)
    ux = np.where(X > 2.5, 1.0, np.where(X > 0.0, -1.0, 1.0))
    uy = np.zeros_like(ux)
    p = -X
    mask = np.ones_like(ux, dtype=bool)
    res = FlowResult(grid_x=gx, grid_y=gy, grid_mask=mask, grid_ux=ux, grid_uy=uy, grid_p=p)
    case = hv.get_benchmark("wu2015_zhao").cases[0]
    m = reattachment_metric(res, case)
    assert m["xr_over_length"] == pytest.approx(2.55, abs=0.06)  # grid resolution 0.1


def test_cfl_thickness_metric_on_synthetic_phi():
    # section at x = 5.0; CFL = first 5 wall-adjacent nodes with phi >= 0.02
    um_per_star = 54.0
    gx = np.array([0.0, 2.5, 5.0, 7.5, 10.0])
    gy = np.linspace(0.0, 400.0 / um_per_star, 41)
    phi = np.zeros((gy.size, gx.size))
    phi[:5, 2] = 0.5   # wall at lowest y, section x = 5.0
    mask = np.ones_like(phi, dtype=bool)
    res = FlowResult(grid_x=gx, grid_y=gy, grid_mask=mask,
                     grid_ux=np.ones_like(phi), grid_uy=np.zeros_like(phi),
                     grid_p=np.zeros_like(phi), grid_phi=phi)
    case = hv.get_benchmark("gracka2022").cases[0]
    m = cfl_thickness_metric(res, case)
    dy = (400.0 / um_per_star) / 40.0
    assert m["cfl_um"] == pytest.approx(5 * dy * um_per_star, rel=1e-12)
