"""PDE residuals for single-phase incompressible Navier–Stokes + Carreau, written ONCE.

This module is the single source of the torch PDE residuals used by
:mod:`hemoflow.ml.pinn.pinn` (corpus-style PINN) and :mod:`hemoflow.ml.pinn.microchannel`
(parameterized channel PINN); it requires torch (imported at module level — only import
it from torch-aware entry points).

Conventions (star units: length ``L_ref``, velocity ``U_mean``, viscosity ``mu_ref``):

.. code-block:: none

    r   = (u·∇)u + (1/Re) ∇p* − (1/Re) ∇·[ mu_hat(γ) (∇u + ∇uᵀ) ]
    r_c = ∇·u

with ``p* = p L_ref / (mu_ref U)`` the **viscous-scaled** pressure (the corpus convention,
see :mod:`hemoflow.ml.pinn.problem`): ``1/Re`` sits on the pressure gradient and on the
viscous term alike, none on advection. Newtonian ``mu_hat = 1`` reduces to
``r = (u·∇)u + (1/Re)(∇p − Δu)`` — the form verified against the corpus in
``tests/test_pinn_problem.py``.
"""
from __future__ import annotations

import torch

__all__ = [
    "grad",
    "shear_rate",
    "carreau_mu",
    "carreau_mu_hat",
    "navier_stokes_residuals",
    "carreau_navier_stokes_residuals",
    "channel_stokes_residuals",
]


def grad(output: torch.Tensor, inputs: torch.Tensor) -> torch.Tensor:
    """First derivative of ``output`` w.r.t. ``inputs`` (graph kept for higher derivatives).

    A constant intermediate (e.g. the x-derivative of a ``v = 0`` field, which autograd
    detaches even with ``create_graph=True``) has derivative exactly zero, so return zeros
    instead of raising — this keeps exact-solution checks (Poiseuille) working.
    """
    if not output.requires_grad:
        return torch.zeros_like(inputs)
    return torch.autograd.grad(
        output, inputs, grad_outputs=torch.ones_like(output), create_graph=True
    )[0]


def shear_rate(u: torch.Tensor, v: torch.Tensor, xy: torch.Tensor) -> torch.Tensor:
    """``γ = sqrt(2 D:D)`` of the velocity field ``(u, v)`` at ``xy`` (star units)."""
    g_u, g_v = grad(u, xy), grad(v, xy)
    dxx, dyy = g_u[:, 0:1], g_v[:, 1:2]
    dxy = 0.5 * (g_u[:, 1:2] + g_v[:, 0:1])
    return torch.sqrt(2.0 * (dxx**2 + dyy**2) + 4.0 * dxy**2 + 1e-12)


def carreau_mu(gdot: torch.Tensor, mu_0, mu_inf, lam, n, a: float = 2.0) -> torch.Tensor:
    """Bird–Carreau–Yasuda viscosity ``mu_inf + (mu_0-mu_inf)(1+(lam γ)^a)^((n-1)/a)``."""
    return mu_inf + (mu_0 - mu_inf) * (1.0 + (lam * gdot) ** a) ** ((n - 1.0) / a)


def carreau_mu_hat(mu_0, mu_inf, lam, n, a: float = 2.0, mu_ref: float = 1.0, gdot_scale: float = 1.0):
    """Return a ``mu_hat(gamma_star)`` callable for :func:`navier_stokes_residuals`.

    ``gdot_scale = U_ref / L_ref`` converts the star-unit shear rate to 1/s;
    ``mu_ref`` is the star-unit viscosity reference (``mu_hat = mu/mu_ref``).
    """
    def mu_hat(gamma_star: torch.Tensor) -> torch.Tensor:
        return carreau_mu(gamma_star * gdot_scale, mu_0, mu_inf, lam, n, a) / mu_ref

    return mu_hat


def navier_stokes_residuals(
    u: torch.Tensor,
    v: torch.Tensor,
    p: torch.Tensor,
    xy: torch.Tensor,
    re: float,
    mu_hat=None,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Momentum + continuity residuals at ``xy`` (physical star coordinates).

    ``mu_hat=None`` gives the Newtonian form ``r = (u·∇)u + (1/Re)(∇p − Δu)``;
    pass a callable ``mu_hat(gamma_star) -> tensor`` (e.g. from :func:`carreau_mu_hat`)
    for the generalized Newtonian / Carreau stress divergence.
    """
    g_u, g_v, g_p = grad(u, xy), grad(v, xy), grad(p, xy)
    u_x, u_y = g_u[:, 0:1], g_u[:, 1:2]
    v_x, v_y = g_v[:, 0:1], g_v[:, 1:2]
    p_x, p_y = g_p[:, 0:1], g_p[:, 1:2]
    r_c = u_x + v_y
    if mu_hat is None:
        u_xx = grad(u_x, xy)[:, 0:1]
        u_yy = grad(u_y, xy)[:, 1:2]
        v_xx = grad(v_x, xy)[:, 0:1]
        v_yy = grad(v_y, xy)[:, 1:2]
        r_x = u * u_x + v * u_y + (p_x - (u_xx + u_yy)) / re
        r_y = u * v_x + v * v_y + (p_y - (v_xx + v_yy)) / re
    else:
        dxx, dyy = u_x, v_y
        dxy = 0.5 * (u_y + v_x)
        gamma = torch.sqrt(2.0 * (dxx**2 + dyy**2) + 4.0 * dxy**2 + 1e-12)
        mu = mu_hat(gamma)
        sxx = 2.0 * mu * dxx
        sxy = 2.0 * mu * dxy
        syy = 2.0 * mu * dyy
        div_s_x = grad(sxx, xy)[:, 0:1] + grad(sxy, xy)[:, 1:2]
        div_s_y = grad(sxy, xy)[:, 0:1] + grad(syy, xy)[:, 1:2]
        r_x = u * u_x + v * u_y + (p_x - div_s_x) / re
        r_y = u * v_x + v * v_y + (p_y - div_s_y) / re
    return r_x, r_y, r_c


def carreau_navier_stokes_residuals(
    u: torch.Tensor,
    v: torch.Tensor,
    p: torch.Tensor,
    xy: torch.Tensor,
    re: float,
    mu_0,
    mu_inf,
    lam,
    n,
    a: float = 2.0,
    mu_ref: float = 1.0,
    gdot_scale: float = 1.0,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Navier–Stokes residuals with the Bird–Carreau–Yasuda viscosity law (see module docstring)."""
    return navier_stokes_residuals(
        u, v, p, xy, re, mu_hat=carreau_mu_hat(mu_0, mu_inf, lam, n, a, mu_ref, gdot_scale)
    )


def channel_stokes_residuals(
    u: torch.Tensor,
    v: torch.Tensor,
    p: torch.Tensor,
    xi: torch.Tensor,
    eta: torch.Tensor,
    h: torch.Tensor,
    mu: float,
    length: float,
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """Steady Stokes residuals in a channel in normalized coords ``xi = x/L``, ``eta = y/H``.

    Equations multiplied through so every aspect ratio ``h = H/L`` contributes O(1)
    (parameterized microchannel convention):

    .. code-block:: none

        r1 = -mu (h^2 u_xixi + u_etaeta) + p_xi L h^2
        r2 = -mu (h^2 v_xixi + v_etaeta) + p_eta L h
        r3 =  h u_xi + v_eta
    """
    u_xi, u_eta = grad(u, xi), grad(u, eta)
    v_xi, v_eta = grad(v, xi), grad(v, eta)
    p_xi, p_eta = grad(p, xi), grad(p, eta)
    u_xixi, u_etaeta = grad(u_xi, xi), grad(u_eta, eta)
    v_xixi, v_etaeta = grad(v_xi, xi), grad(v_eta, eta)
    r1 = -mu * (h**2 * u_xixi + u_etaeta) + p_xi * length * h**2
    r2 = -mu * (h**2 * v_xixi + v_etaeta) + p_eta * length * h
    r3 = h * u_xi + v_eta
    return r1, r2, r3
