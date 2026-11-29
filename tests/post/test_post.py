"""Golden tests: values computed with the pre-refactor code (rbc.postprocess / campaign.run_batch at 5d45526)."""
import importlib
import sys
import warnings

import numpy as np
import pytest

import hemoflow.post as post
from hemoflow.post import cfl
from rbc.physics import Carreau, solve_channel

REL = 1e-12


def test_channel_scalars_golden():
    f = solve_channel(Carreau(), H=50e-6, U_mean=0.25)
    s = post.channel_scalars(f.y, f.u, f.tau, float(f.G), 50e-6, 1e-3)
    gold = {"G": 4189016.6465950115, "dp": 4189.0166465950115, "tau_wall": 104.7254161648753,
            "f_window": 0.3456749617754731, "t_exp_mean": 0.0011400000000000266, "hi_mean": 0.008751135765467573}
    for k, v in gold.items():
        assert s[k] == pytest.approx(v, rel=REL)


def test_small_metrics_golden():
    x = np.linspace(0, 10, 11)
    ux = np.array([1, -1, -.5, -.2, -.1, .1, .2, 1, 1, 1, 1.])
    assert post.reattachment_length(x, ux, 1.0) == pytest.approx(3.5, rel=REL)
    assert float(post.hemolysis_index(45.0, 1.5)) == pytest.approx(0.4910227815561851, rel=REL)
    wf = post.window_fraction(np.array([10, 40, 50, 70.0]), np.array([1, 2, 3, 1.0]), np.ones(4))
    assert wf == pytest.approx(0.7142857142857143, rel=REL)


def _profile():
    s = np.linspace(0, 1, 41)
    return s, 0.3 * np.clip(np.tanh(np.minimum(s, 1 - s) * 6), 0, 1)


def test_cfl_thickness_star_golden():
    s, phi = _profile()
    g1 = post.compute_cfl_thickness_star(s, phi, phi_inlet=0.3, family="G1")
    assert g1["cfl_thickness_star"] == pytest.approx(0.09195627740854898, rel=REL)
    assert g1["cfl_threshold_phi"] == pytest.approx(0.15)
    kg = post.compute_cfl_thickness_star(s, phi, phi_inlet=0.3, family="KG")
    assert kg["cfl_bot_star"] is None
    assert kg["cfl_thickness_star"] == pytest.approx(0.09195627740854895, rel=REL)


def test_cfl_edge_matches_bench_gracka_logic():
    ys = np.linspace(-0.4999, 0.4999, 4001)
    vals = 0.3 * np.clip(np.tanh((0.5 - np.abs(ys)) * 20), 0, 1)
    # reference: verbatim post-sampling logic of bench_gracka.cfl_edge
    above = np.where(vals > 0.02)[0]
    lo = (ys[above[0]] + 0.5) * 400.0
    hi = (0.5 - ys[above[-1]]) * 400.0
    core = np.nanmean(vals[(np.abs(ys) < 0.3)])
    got = post.cfl_edge_from_profile(ys, vals)
    assert (got[0], got[1], got[2]) == (lo, hi, core)
    assert np.isnan(post.cfl_edge_from_profile(ys, vals * 0)[0])


def test_cfl_inflection_synthetic():
    h = 1.0
    ys = np.linspace(0.0, 0.48 * h, 400)
    vals = 1.0 / (1.0 + np.exp(-(ys - 0.3) * 40))  # sigmoid: inflection at y = 0.3
    t = post.cfl_inflection_thickness(ys, vals, h)
    assert t == pytest.approx((0.5 - 0.3) / h, abs=0.01)
    assert np.isnan(post.cfl_inflection_thickness(ys, ys**2, h))


def test_i_encap():
    v, tau, phi = np.array([1.0, 2.0]), np.array([10.0, 20.0]), np.array([0.1, 0.2])
    np.testing.assert_allclose(post.i_encap(v, tau, phi), [0.125, 1.0])
    np.testing.assert_allclose(post.i_encap(v, tau, phi, v_max=4, tau_max=40, phi_max=0.4), [1 / 64, 1 / 8])
    np.testing.assert_allclose(post.i_encap(-v, tau, phi), [0.125, 1.0])
    with pytest.raises(ValueError):
        post.i_encap(v, tau, phi, v_max=0)


def test_registered_as_post_plugins():
    names = post.list_post()
    for n in ("window_fraction", "giersiepen_hi", "cfl_thickness_star", "cfl_edge", "i_encap", "reattachment_length"):
        assert n in names
    assert post.get_post("i_encap") is post.i_encap
    with pytest.raises(KeyError):
        post.get_post("nope")


def test_rbc_shim_warns_and_aliases():
    sys.modules.pop("rbc.postprocess", None)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        mod = importlib.import_module("rbc.postprocess")
    assert any(issubclass(x.category, DeprecationWarning) for x in w)
    assert mod.window_fraction is post.window_fraction
    assert cfl.DEFAULT_CFL_THRESHOLD_FRAC == 0.5


def test_host_safe_import():
    import subprocess
    code = ("import sys, hemoflow.post, hemoflow.campaign, hemoflow.data; "
            "bad=[m for m in ('torch','dolfinx','ufl','petsc4py') if m in sys.modules]; assert not bad, bad")
    assert subprocess.run([sys.executable, "-c", code], check=False).returncode == 0
