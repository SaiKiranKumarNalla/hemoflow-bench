"""Benchmark plug-in ``karino_goldsmith``: Karino & Goldsmith tubular sudden expansion.

Geometry ``KG`` (axisymmetric wedge), ``d1 = 151 µm``, ``E = 3.3377`` (D2 = 504 µm),
``L_in = 1 mm``, ``L_out = 2 mm`` (``docs/2-theory.md`` §3.1; Wu et al. 2015 Fig. 2,
PMC4521229). Model ``v4_wu`` (Wu 2015 two-fluid case 3.1: water + 1 % hardened RBCs,
``phi_in = 0.01``, Re = 12.2 diameter-based). Reference: reattachment ``x_r/d1 = 1.5232``
(230 µm, Wu 2015 Fig. 3) at Re 12.2 — ``docs/4-validation.md`` reproduced table (legacy
OpenFOAM run 1.5386, +1.01 %, PASS; the gate was 15 %). The Re 37.8 case of the same table
(``x_r/d1 = 4.7351``, 715 µm; ours 4.6615, −1.55 %) is recorded in ``RE37`` below.
"""
from __future__ import annotations

from .base import Benchmark, Case, Reference, register_benchmark, reattachment_metric

D1_UM = 151.0                       # inlet diameter [µm] (docs/2-theory.md §3.1)
E = 3.3377                          # D2/d1 = 504/151
L_IN_STAR = 1.0e-3 / (D1_UM * 1e-6)   # 1 mm in units of d1 = 6.6225
L_OUT_STAR = 2.0e-3 / (D1_UM * 1e-6)  # 2 mm in units of d1 = 13.245
STEP_S = (E - 1.0) / 2.0            # downstream wall offset in star units
NEAR_WALL_OFFSET = 0.02             # corpus nearWallLower offset (cfd/gen/geometry.py SampleLine)

# Second case of the same reproduced table (docs/4-validation.md): Re 37.8 -> 715 µm.
RE37 = {"re_p": 37.8, "xr_over_d1": Reference(
    4.7351, "x_r/d1",
    "docs/4-validation.md reproduced table (Wu et al. 2015 Fig. 3, PMC4521229: 715 µm at "
    "Re 37.8); legacy run 4.6615, −1.55 %, PASS",
)}

BENCH = Benchmark(
    name="karino_goldsmith",
    geometry="KG",
    model="v4_wu",
    description=(
        "Karino & Goldsmith 1977 tubular sudden expansion as run by Wu et al. 2015 "
        "(case 3.1): KG wedge, d1 = 151 µm, E = 3.3377, 1 mm/2 mm, phi = 0.01, Re = 12.2; "
        "metric = reattachment x_r/d1."
    ),
    metric=reattachment_metric,
    cases=(
        Case(
            label="KG_Re12.2",
            geometry_params={"E": E, "L_in": L_IN_STAR, "L_out": L_OUT_STAR},
            model_params={"re_p": 12.2, "d_hat": 8.0 / D1_UM, "phi_in": 0.01},
            references={
                "xr_over_length": Reference(
                    1.5232, "x_r/d1",
                    "docs/4-validation.md reproduced table (Wu et al. 2015 Fig. 3, PMC4521229: "
                    "230 µm at Re 12.2 → x_r/d1 = 1.523); legacy OpenFOAM run 1.5386, "
                    "+1.01 %, PASS, gate 15 %",
                ),
            },
            tolerance=0.15,
            extra={
                "near_wall_line": (NEAR_WALL_OFFSET, L_OUT_STAR - NEAR_WALL_OFFSET,
                                   -STEP_S + NEAR_WALL_OFFSET, 200),
                "x_step": 0.0,
                "length_scale": 1.0,   # star unit h1 = d1
            },
        ),
    ),
)

register_benchmark("karino_goldsmith")(BENCH)
