"""Benchmark plug-in ``gracka2022``: cell-free layer in hyperbolic contractions.

Gracka et al. 2022 (Comput Methods Programs Biomed 226:107117, CC BY) — Rodrigues 2016
chips: main channel 400 µm wide, depth 50 µm, hyperbolic contractions with throat
54 µm (device A, e_H = 2) / 20 µm (device B, e_H = 3), Ht 5 %, Q = 10 µL/min,
inlet 0.0025 m/s, Re < 0.1 (``docs/2-theory.md`` §Gracka, `verified`). Experimental CFL
≈ **5 µm (A)** and **35 µm (B)** ~300 µm downstream of the throat, CFL edge = φ > 2 %
(``docs/4-validation.md``; EE Table 1 CFL A: 8/7/5/5 µm, B: 40/40/35/35 µm on refining
meshes). Model ``v4_wu`` (Euler–Euler with Wen–Yu drag as in Gracka). Geometry name
``hyperbolic_contraction`` is the external chip geometry (not a built-in G-family); its
physical params are carried in ``geometry_params``.
"""
from __future__ import annotations

from .base import Benchmark, Case, Reference, cfl_thickness_metric, register_benchmark

WIDTH_UM = 400.0
DEPTH_UM = 50.0
HT = 0.05
Q_UL_MIN = 10.0
U_IN_M_S = 0.0025
X_MEAS_UM = 300.0   # ~300 µm downstream of the throat
PHI_EDGE = 0.02     # CFL edge definition: φ > 2 %

BENCH = Benchmark(
    name="gracka2022",
    geometry="hyperbolic_contraction",
    model="v4_wu",
    description=(
        "Gracka et al. 2022 hyperbolic contractions (Rodrigues 2016 chips): 400 µm wide, "
        "50 µm deep, throat 54 µm (A) / 20 µm (B), Ht 5 %, Q 10 µL/min; metric = CFL "
        "thickness [µm] ~300 µm downstream of the throat (edge φ > 2 %)."
    ),
    metric=cfl_thickness_metric,
    cases=(
        Case(
            label="A_throat54um",
            geometry_params={"width_um": WIDTH_UM, "throat_um": 54.0, "e_H": 2.0,
                             "depth_um": DEPTH_UM},
            model_params={"phi_in": HT, "Q_ul_min": Q_UL_MIN, "u_in_m_s": U_IN_M_S},
            references={
                "cfl_um": Reference(
                    5.0, "µm",
                    "docs/4-validation.md + docs/2-theory.md §Gracka (experimental CFL ≈ 5 µm "
                    "in device A ~300 µm downstream of the throat; EE Table 1: 8/7/5/5 µm)",
                ),
            },
            tolerance=0.60,   # EE Table 1 spread up to 8 µm on the coarsest mesh
            extra={"x_meas": X_MEAS_UM / 54.0, "um_per_star": 54.0, "phi_edge": PHI_EDGE},
        ),
        Case(
            label="B_throat20um",
            geometry_params={"width_um": WIDTH_UM, "throat_um": 20.0, "e_H": 3.0,
                             "depth_um": DEPTH_UM},
            model_params={"phi_in": HT, "Q_ul_min": Q_UL_MIN, "u_in_m_s": U_IN_M_S},
            references={
                "cfl_um": Reference(
                    35.0, "µm",
                    "docs/4-validation.md + docs/2-theory.md §Gracka (experimental CFL ≈ 35 µm "
                    "in device B ~300 µm downstream of the throat; EE Table 1: 40/40/35/35 µm)",
                ),
            },
            tolerance=0.15,   # EE Table 1 spread up to 40 µm on the coarsest mesh
            extra={"x_meas": X_MEAS_UM / 20.0, "um_per_star": 20.0, "phi_edge": PHI_EDGE},
        ),
    ),
)

register_benchmark("gracka2022")(BENCH)
