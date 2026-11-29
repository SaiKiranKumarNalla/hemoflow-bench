"""Benchmark plug-in ``poiseuille``: plane Poiseuille flow in a straight channel.

Geometry ``G1`` (straight channel, ``L_ratio = 20`` star units, h1 = 1); model
``v1_newtonian`` (single-phase Newtonian, the ``EulerEulerConfig.v1_newtonian`` preset).
Reference: the exact developed profile ``u* = 6 y(1-y)`` (mean 1, ``u_max = 1.5``) and the
viscous-scaled pressure drop ``dp*/dx = -12`` — the corpus convention pinned by
``tests/test_pinn_problem.py::test_analytic_poiseuille_has_zero_residual``. The acceptance
gate is rel L2 < 2 % on the outlet profile (``docs/4-validation.md`` reproduced table:
legacy G1 level-2 run PASS at 0.7271 %, centreline u_max 0.9925 vs 1.0 in the run's own
scaling, p(x=9) 7.9602 vs 8.0).
"""
from __future__ import annotations

from hemoflow.physics.two_phase.euler_euler_wu.analytic import poiseuille

from .base import Benchmark, Case, Reference, channel_outlet_metrics, register_benchmark

L_RATIO = 20.0
DPDX_STAR = 12.0  # dp*/dx = -12 in star units (viscous-scaled pressure)

BENCH = Benchmark(
    name="poiseuille",
    geometry="G1",
    model="v1_newtonian",
    description=(
        "Plane Poiseuille channel (G1, L_ratio = 20, star units h1 = 1, U_mean = 1); "
        "reference = analytic u* = 6 y(1-y), dp*/dx = -12."
    ),
    metric=channel_outlet_metrics,
    cases=(
        Case(
            label="G1_newtonian",
            geometry_params={"L_ratio": L_RATIO},
            model_params={"re_p": 10.0, "d_hat": 0.063, "phi_in": 0.01},
            references={
                "umax": Reference(
                    1.5, "u/U_mean",
                    "hemoflow/solver/analytic.py::poiseuille (u = 6y(1-y)); "
                    "tests/test_hemoflow_library.py::test_analytic_profiles (poiseuille(0.5) == 1.5)",
                ),
                "rel_l2_outlet_u": Reference(
                    0.0, "-",
                    "docs/4-validation.md reproduced table: gate rel L2 < 2 % on the outlet "
                    "profile vs analytic u = 6U y(1-y) (legacy run PASS 0.7271 %)",
                ),
                "dp_star": Reference(
                    DPDX_STAR * L_RATIO, "p*",
                    "viscous-scaled pressure convention dp*/dx = -12, pinned by "
                    "tests/test_pinn_problem.py::test_analytic_poiseuille_has_zero_residual "
                    "(p* = -12 x + const)",
                ),
            },
            tolerance=0.02,
            extra={"reference_profile": poiseuille},
        ),
    ),
)

register_benchmark("poiseuille")(BENCH)
