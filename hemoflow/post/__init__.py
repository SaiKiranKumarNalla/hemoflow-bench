"""hemoflow.post - derived quantities from flow solutions (numpy only; host-safe).

Shear-window fractions, time-aware exposure, Giersiepen hemolysis index, reattachment length, profiles, cell-free-layer
thickness and the encapsulation index. Every metric is registered as a ``post`` plug-in (see :mod:`.registry`).
"""
from __future__ import annotations

from hemoflow.post import cfl, encapsulation, shear
from hemoflow.post.cfl import (
    DEFAULT_CFL_THRESHOLD_FRAC,
    cfl_edge_from_profile,
    cfl_inflection_thickness,
    compute_cfl_thickness_star,
)
from hemoflow.post.encapsulation import i_encap
from hemoflow.post.registry import get_post, list_post, register_post
from hemoflow.post.shear import (
    GIERSIEPEN,
    WINDOW_PA,
    channel_scalars,
    exposure_time,
    flux_weighted_mean,
    hemolysis_index,
    in_window,
    pressure_drop,
    reattachment_length,
    residence_time,
    shear_stress,
    trapezoid_weights,
    window_fraction,
)

_METRICS = {
    "shear_stress": shear_stress,
    "trapezoid_weights": trapezoid_weights,
    "in_window": in_window,
    "flux_weighted_mean": flux_weighted_mean,
    "window_fraction": window_fraction,
    "residence_time": residence_time,
    "exposure_time": exposure_time,
    "hemolysis_index": hemolysis_index,
    "giersiepen_hi": hemolysis_index,
    "pressure_drop": pressure_drop,
    "reattachment_length": reattachment_length,
    "channel_scalars": channel_scalars,
    "cfl_thickness_star": compute_cfl_thickness_star,
    "cfl_edge": cfl_edge_from_profile,
    "cfl_inflection": cfl_inflection_thickness,
    "i_encap": i_encap,
}
for _name, _fn in _METRICS.items():
    register_post(_name, _fn)

__all__ = [
    "DEFAULT_CFL_THRESHOLD_FRAC", "GIERSIEPEN", "WINDOW_PA", "cfl", "cfl_edge_from_profile",
    "cfl_inflection_thickness", "channel_scalars", "compute_cfl_thickness_star", "encapsulation",
    "exposure_time", "flux_weighted_mean", "get_post", "hemolysis_index", "i_encap", "in_window",
    "list_post", "pressure_drop", "reattachment_length", "register_post", "residence_time", "shear",
    "shear_stress", "trapezoid_weights", "window_fraction",
]
