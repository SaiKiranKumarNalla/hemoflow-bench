"""Benchmark plug-in ``wu2015_zhao``: Zhao et al. 2008 planar sudden expansion (via Wu 2015).

Zhao et al. 2008 (Ann Biomed Eng 36:1130–1141, PMID 18418710): rectangular sudden
expansion 100 → 200 µm (E = 2), Hct 20 %, Re = 8.3–41.7; Wu et al. 2015 case 3.3 ran it
two-fluid (Hct 0.20, U_in = 0.167 / 0.833 m/s, 125 544 nodes, z-averaged) with qualitative
agreement only — no numeric reattachment length is reported (``docs/4-validation.md``
constants table row 13, `not found`).

The numeric reference kept here is the one the repo's own re-validation used:
``cfd/openfoam/validation_zhao2d.txt`` re-ran G2 at Zhao conditions (star units h1 = 1,
Re = 12.2, E = 2, L_in = 10, L_out = 20) and compared against the "literature"
``x_r/h1 = 3.0667`` (230 µm at h1 = 75 µm; 224 µm gives 2.9867). The repo flags this as
CHECK, not comparable: Zhao 2008 is a 3D rectangular channel with RBC depletion and a
finite depth, which a 2D single-phase model cannot represent (our planar E = 2 Newtonian
run at Re 12.2 gives x_r/h1 = 0.536 — see ``docs/4-validation.md`` Zhao row).
"""
from __future__ import annotations

from .base import Benchmark, Case, Reference, register_benchmark, reattachment_metric

E = 2.0
L_IN = 10.0
L_OUT = 20.0
STEP_S = (E - 1.0) / 2.0
NEAR_WALL_OFFSET = 0.02  # corpus nearWallLower offset (cfd/gen/geometry.py SampleLine)

BENCH = Benchmark(
    name="wu2015_zhao",
    geometry="G2",
    model="v1_newtonian",
    description=(
        "Zhao et al. 2008 planar sudden expansion (100 -> 200 µm, E = 2) re-validated on G2 "
        "at Re = 12.2, h1 = 1 (cfd/openfoam/validation_zhao2d.txt); metric = x_r/h1. "
        "CHECK only: the literature case is a 3D rectangular channel with RBC depletion."
    ),
    metric=reattachment_metric,
    cases=(
        Case(
            label="G2_E2_Re12.2_zhao",
            geometry_params={"E": E, "L_in": L_IN, "L_out_ratio": L_OUT},
            model_params={"re_p": 12.2, "d_hat": 0.063, "phi_in": 0.01},
            references={
                "xr_over_length": Reference(
                    3.0667, "x_r/h1",
                    "cfd/openfoam/validation_zhao2d.txt ('literature' 230 µm at h1 = 75 µm); "
                    "flagged CHECK/not comparable in docs/4-validation.md (Zhao 2008 row: 3D "
                    "rectangular channel, no numeric x_r reported)",
                ),
            },
            tolerance=0.10,
            extra={
                "near_wall_line": (NEAR_WALL_OFFSET, L_OUT - NEAR_WALL_OFFSET,
                                   -STEP_S + NEAR_WALL_OFFSET, 200),
                "x_step": 0.0,
                "length_scale": 1.0,   # star unit h1 = 1
            },
        ),
    ),
)

register_benchmark("wu2015_zhao")(BENCH)
