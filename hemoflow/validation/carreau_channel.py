"""Benchmark plug-in ``carreau_channel``: developed plane Carreau blood flow in a channel.

Geometry ``G1`` (straight channel, ``L_ratio = 20``, h1 = 1 star units); model
``bird_carreau_cho_kensey`` (single-phase Bird–Carreau–Yasuda with the Cho & Kensey 1991
blood constants). Reference: the 1D shooting solution of the fully developed Carreau
channel (ported verbatim from ``cfd/openfoam/carreau_1d.py``), i.e.

    tau(eta) = mu(gamma_dot) * gamma_dot = G * |eta|,  du/deta = -sign(eta) * gamma_dot,
    u(-H/2) = 0,  G shot so that mean(u) = U_mean,

with ``H = 50 µm``, ``U_mean = 0.25 m/s`` and the Cho & Kensey constants
(``docs/4-validation.md`` constants-verification table rows 1–5, `secondary`). The
computed 1D reference agrees with the recorded 2D-vs-1D comparison in
``cfd/openfoam/validation_carreau2d.txt`` (1D ref ``u_max = 0.37431 m/s``,
``G = 4.1890e+06 Pa/m``; legacy 2D run PASS at rel L2 0.0893 %, G err 0.11 %, gate < 2 %).
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq

from .base import Benchmark, Case, Reference, channel_outlet_metrics, register_benchmark

# --- physical parameters (docs/4-validation.md constants table rows 1-5; cfd/openfoam/carreau_1d.py) ---
H = 50e-6          # channel height [m]
U_MEAN = 0.25      # mean inlet velocity [m/s] (decision 2026-11-24)
MU0 = 0.056        # zero-shear viscosity [Pa.s]  (Cho & Kensey 1991, secondary)
MU_INF = 0.00345   # infinite-shear viscosity [Pa.s]
LAM = 3.313        # relaxation time [s]
N = 0.3568         # power-law index [-]
A = 2.0            # Carreau exponent [-]
MU_REF = MU_INF    # star-unit viscosity reference (mu_ref = mu_inf, as in cfd/openfoam/validation_zhao2d.txt)


def mu_carreau(gdot):
    """Cho & Kensey (1991) Carreau viscosity [Pa.s]."""
    return MU_INF + (MU0 - MU_INF) * (1.0 + (LAM * gdot) ** A) ** ((N - 1.0) / A)


def solve_carreau_1d(height: float = H, u_mean: float = U_MEAN, n_pts: int = 401):
    """1D shooting reference for fully developed plane Carreau flow (verbatim port of
    ``cfd/openfoam/carreau_1d.py::solve_carreau_1d``). Returns ``(y, u, tau, gdot, G)``."""
    eta = np.linspace(-height / 2.0, height / 2.0, n_pts)

    def profile(G: float):
        tau = G * np.abs(eta)
        gdot = np.array([
            0.0 if t == 0.0 else brentq(lambda g: mu_carreau(g) * g - t, 0.0, max(t / MU_INF, 1.0) * 2.0)
            for t in tau
        ])
        u = cumulative_trapezoid(-np.sign(eta) * gdot, eta, initial=0.0)
        return u, tau, gdot

    def mean_err(G: float) -> float:
        u, _, _ = profile(G)
        return float(np.trapezoid(u, eta) / height - u_mean)

    G_hi = 12.0 * MU_INF * u_mean / (height ** 2)
    while mean_err(G_hi) < 0.0:
        G_hi *= 2.0
    G = brentq(mean_err, 0.0, G_hi, rtol=1e-10)
    u, tau, gdot = profile(G)
    y = eta + height / 2.0
    return y, u, tau, gdot, G


# --- module-level 1D reference (cheap: 401 brentq calls) -------------------------
_Y, _U, _TAU, _GDOT, _G = solve_carreau_1d()
U_MAX_RATIO = float(_U.max()) / U_MEAN            # u_max / U_mean (star units)
DPDX_STAR = float(_G) * H / (MU_REF * U_MEAN)      # dp*/dx* = G H / (mu_ref U)
L_RATIO = 20.0


def carreau_channel_profile_star(model_params: dict):
    """Developed Carreau profile in star units (mean 1, y in [0, 1]) for the case params."""
    h = float(model_params.get("H", H))
    u_mean = float(model_params.get("U_mean", U_MEAN))
    y, u, _, _, _ = solve_carreau_1d(height=h, u_mean=u_mean)
    return lambda yy: np.interp(yy, y / h, u / u_mean)


def carreau_dpdx_star(model_params: dict) -> float:
    """``dp*/dx*`` for the case params (star units, mu_ref = mu_inf)."""
    h = float(model_params.get("H", H))
    u_mean = float(model_params.get("U_mean", U_MEAN))
    mu_ref = float(model_params.get("mu_ref", MU_REF))
    _, _, _, _, g = solve_carreau_1d(height=h, u_mean=u_mean)
    return float(g) * h / (mu_ref * u_mean)


BENCH = Benchmark(
    name="carreau_channel",
    geometry="G1",
    model="bird_carreau_cho_kensey",
    description=(
        "Fully developed plane Carreau channel flow (G1, h1 = 50 um, U_mean = 0.25 m/s); "
        "reference = 1D shooting solution with the Cho & Kensey 1991 constants."
    ),
    metric=channel_outlet_metrics,
    cases=(
        Case(
            label="G1_carreau_H50um_U0p25",
            geometry_params={"L_ratio": L_RATIO},
            model_params={"H": H, "U_mean": U_MEAN, "mu0": MU0, "mu_inf": MU_INF,
                          "lam": LAM, "n": N, "a": A, "mu_ref": MU_REF},
            references={
                "umax": Reference(
                    U_MAX_RATIO, "u_max/U_mean",
                    "1D shooting, cfd/openfoam/carreau_1d.py with Cho & Kensey 1991 constants "
                    "(docs/4-validation.md constants table rows 1-5); agrees with the recorded "
                    "1D ref u_max = 0.37431 m/s at U_mean = 0.25 m/s in "
                    "cfd/openfoam/validation_carreau2d.txt",
                ),
                "rel_l2_outlet_u": Reference(
                    0.0, "-",
                    "docs/4-validation.md validation gate rel L2 < 2 % (legacy carreau2d run "
                    "PASS 0.0893 % against this 1D reference, cfd/openfoam/validation_carreau2d.txt)",
                ),
            },
            tolerance=0.02,
            extra={"reference_profile": carreau_channel_profile_star(
                {"H": H, "U_mean": U_MEAN})},
        ),
    ),
)

register_benchmark("carreau_channel")(BENCH)
