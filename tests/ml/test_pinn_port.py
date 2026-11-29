"""Tests for the pinn/ -> hemoflow.ml.pinn port and the shared residuals module.

torch parts skip when torch is absent; the shim-identity parts are pure Python.
"""
from __future__ import annotations

import numpy as np
import pytest


def test_top_level_pinn_shim_reexports_moved_code():
    import pinn.problem as legacy_problem
    import pinn.pinn as legacy_pinn
    import pinn.microchannel as legacy_mc
    import pinn.evaluate as legacy_eval
    import hemoflow.ml.pinn.problem as new_problem
    import hemoflow.ml.pinn.pinn as new_pinn
    import hemoflow.ml.pinn.microchannel as new_mc
    import hemoflow.ml.pinn.evaluate as new_eval

    assert legacy_problem.build_problem is new_problem.build_problem
    assert legacy_problem.Problem is new_problem.Problem
    assert legacy_problem.BC_INLET == new_problem.BC_INLET
    assert legacy_pinn.PINN is new_pinn.PINN
    assert legacy_pinn.pde_residuals is new_pinn.pde_residuals
    assert legacy_pinn.GeometryScale is new_pinn.GeometryScale
    assert legacy_mc.ParamPINN is new_mc.ParamPINN
    assert legacy_mc.pde_residuals is new_mc.pde_residuals
    assert legacy_mc.L == new_mc.L == 10.0
    assert legacy_eval.evaluate_model is new_eval.evaluate_model
    assert legacy_eval.relative_l2 is new_eval.relative_l2


torch = pytest.importorskip("torch", reason="torch not installed; residual tests need it")


def _fields(xy):
    """A smooth divergence-free field (streamfunction psi = x^2 y): u = x^2, v = -2xy."""
    x, y = xy[:, 0:1], xy[:, 1:2]
    return x**2, -2.0 * x * y, x**2 - y**2


def test_ns_residuals_exact_poiseuille_is_zero():
    """u = 6y(1-y), v = 0, p = -12x (star units) has zero residual (same check as tests/test_pinn_problem.py)."""
    from hemoflow.ml.pinn.residuals import navier_stokes_residuals

    xy = torch.tensor([[-3.0, 0.3], [-3.0, 0.7], [2.0, 0.2]], dtype=torch.float32).requires_grad_(True)
    x, y = xy[:, 0:1], xy[:, 1:2]
    u = 6.0 * y * (1.0 - y)
    v = 0.0 * x
    p = -12.0 * x + 0.0 * u
    r_x, r_y, r_c = navier_stokes_residuals(u, v, p, xy, re=2.33)
    assert torch.allclose(r_x, torch.zeros_like(r_x), atol=1e-4)
    assert torch.allclose(r_y, torch.zeros_like(r_y), atol=1e-4)
    assert torch.allclose(r_c, torch.zeros_like(r_c), atol=1e-6)


def test_carreau_residuals_reduce_to_newtonian_when_mu0_equals_mu_inf():
    """With mu_0 = mu_inf the Carreau stress form must equal the Newtonian Laplacian form."""
    from hemoflow.ml.pinn.residuals import (
        carreau_navier_stokes_residuals,
        navier_stokes_residuals,
    )

    xy = torch.tensor([[0.3, -0.2], [1.1, 0.4], [-0.7, 0.9]], dtype=torch.float32).requires_grad_(True)
    u, v, p = _fields(xy)
    re = 5.0
    mu_inf = 0.00345
    r_newt = navier_stokes_residuals(u, v, p, xy, re)
    r_car = carreau_navier_stokes_residuals(
        u, v, p, xy, re, mu_0=mu_inf, mu_inf=mu_inf, lam=3.313, n=0.3568, a=2.0,
        mu_ref=mu_inf, gdot_scale=1000.0,
    )
    for a, b in zip(r_newt, r_car):
        assert torch.allclose(a, b, atol=1e-4), (a.flatten()[:3], b.flatten()[:3])


def test_carreau_residuals_differ_for_real_carreau():
    """Sanity: with mu_0 != mu_inf the Carreau residual is not the Newtonian one."""
    from hemoflow.ml.pinn.residuals import (
        carreau_navier_stokes_residuals,
        navier_stokes_residuals,
    )

    xy = torch.tensor([[0.3, -0.2], [1.1, 0.4]], dtype=torch.float32).requires_grad_(True)
    u, v, p = _fields(xy)
    r_newt = navier_stokes_residuals(u, v, p, xy, 5.0)
    r_car = carreau_navier_stokes_residuals(
        u, v, p, xy, 5.0, mu_0=0.056, mu_inf=0.00345, lam=3.313, n=0.3568, a=2.0,
        mu_ref=0.00345, gdot_scale=1000.0,
    )
    assert not torch.allclose(r_newt[0], r_car[0], atol=1e-6)


def test_pinn_pde_residuals_delegates_to_residuals_module():
    """hemoflow.ml.pinn.pinn.pde_residuals must equal residuals.navier_stokes_residuals."""
    from hemoflow.ml.pinn.pinn import GeometryScale, pde_residuals
    from hemoflow.ml.pinn.residuals import navier_stokes_residuals

    scale = GeometryScale(x_centre=0.0, x_half=10.0, y_centre=0.5, y_half=1.0,
                          pressure=120.0, reynolds=2.33)

    class Model(torch.nn.Module):
        def __init__(self):
            super().__init__()
            self.scale = scale

        def forward(self, xy):
            return _fields(xy)

    model = Model()
    xy = torch.tensor([[0.5, 0.2], [-1.0, 0.8]], dtype=torch.float32)
    _fields_out, r_delegated = pde_residuals(model, xy)
    xy2 = xy.clone().requires_grad_(True)
    u, v, p = model(xy2)
    r_direct = navier_stokes_residuals(u, v, p, xy2, scale.reynolds)
    for a, b in zip(r_delegated, r_direct):
        assert torch.allclose(a, b, atol=1e-5)


def test_microchannel_stokes_residuals_exact_poiseuille_zero():
    """The ansatz with (Nu, Nv, Np) = (0, 0, 1) is exact Poiseuille -> zero residual."""
    from hemoflow.ml.pinn.microchannel import pde_residuals

    xi = torch.linspace(0, 1, 12).unsqueeze(1)
    eta = torch.linspace(0, 1, 12).unsqueeze(1)
    XI, ETA = torch.meshgrid(xi.squeeze(1), eta.squeeze(1), indexing="ij")
    xi, eta = XI.reshape(-1, 1), ETA.reshape(-1, 1)
    hh = torch.full((xi.shape[0], 1), 0.1)

    class Exact:
        def __call__(self, xi, eta, h):
            return xi * 0.0, eta * 0.0, 1.0 + xi * 0.0 + eta * 0.0 + h * 0.0

    _, (r1, r2, r3) = pde_residuals(Exact(), xi, eta, hh)
    assert torch.allclose(r1, torch.zeros_like(r1), atol=1e-6)
    assert torch.allclose(r2, torch.zeros_like(r2), atol=1e-6)
    assert torch.allclose(r3, torch.zeros_like(r3), atol=1e-6)


def test_residuals_shear_rate_of_poiseuille():
    """gamma = |du/dy| = |6 - 12 y| for u = 6y(1-y)."""
    from hemoflow.ml.pinn.residuals import shear_rate

    xy = torch.tensor([[0.0, 0.0], [0.0, 0.25], [0.0, 0.5]], dtype=torch.float32).requires_grad_(True)
    y = xy[:, 1:2]
    u = 6.0 * y * (1.0 - y)
    v = 0.0 * xy[:, 0:1]
    g = shear_rate(u, v, xy)
    np.testing.assert_allclose(g.detach().numpy().ravel(), [6.0, 3.0, 0.0], atol=1e-5)
