"""Cell-free-layer (CFL) thickness metrics from phi profiles.

* :func:`compute_cfl_thickness_star` - outlet-profile CFL used by the corpus extractor (moved unchanged from
  ``campaign.run_batch``; threshold = ``threshold_frac * phi_inlet``).
* :func:`cfl_edge_from_profile` - phi-threshold edge of the cell-free layer on a sampled cross-section
  (numerical core of ``cfd/fenicsx/bench_gracka.cfl_edge``; the dolfinx point probing stays in the benchmark).
* :func:`cfl_inflection_thickness` - first inflection of phi(y) away from the wall
  (numerical core of ``cfd/fenicsx/bench_zhao.cfl_thickness``, Sezer Eq. 21 as used there).
"""
from __future__ import annotations

import numpy as np

DEFAULT_CFL_THRESHOLD_FRAC = 0.5


def compute_cfl_thickness_star(
    s: np.ndarray,
    phi: np.ndarray,
    *,
    phi_inlet: float,
    family: str,
    threshold_frac: float = DEFAULT_CFL_THRESHOLD_FRAC,
    wall_lo: float | None = None,
    wall_hi: float | None = None,
) -> dict[str, float | None]:
    """Compute dimensionless cell-free layer (CFL) thickness ``delta_CFL*`` from outlet ``phi(s)``.

    Defined as the distance from the solid wall to the first location where ``phi`` reaches
    ``threshold_frac * phi_inlet`` (default 50 % of inlet hematocrit), linearly interpolated
    between adjacent sample points:
    - Planar channels (``G1``, ``G2``): average of lower-wall (``wall_lo``) and upper-wall
      (``wall_hi``) CFL thicknesses.
    - Axisymmetric tube (``KG``): outer-wall (``r = wall_hi``) CFL thickness inward toward ``r = 0``.
    """
    if phi_inlet <= 0.0:
        raise ValueError(f"phi_inlet must be > 0, got {phi_inlet}")
    s_arr = np.asarray(s, dtype=np.float64)
    p_arr = np.asarray(phi, dtype=np.float64)
    if s_arr.size < 2 or s_arr.size != p_arr.size:
        raise ValueError("Outlet profile must have >= 2 matching (s, phi) samples")

    order = np.argsort(s_arr)
    s_arr = s_arr[order]
    p_arr = p_arr[order]
    phi_thresh = float(threshold_frac * phi_inlet)
    fam = family.upper()

    y_lo = float(wall_lo) if wall_lo is not None else float(s_arr[0])
    y_hi = float(wall_hi) if wall_hi is not None else float(s_arr[-1])

    def _walk_from_low() -> float:
        if p_arr[0] >= phi_thresh:
            return 0.0
        for idx in range(1, s_arr.size):
            if p_arr[idx] >= phi_thresh:
                dp = p_arr[idx] - p_arr[idx - 1]
                frac = (phi_thresh - p_arr[idx - 1]) / dp if abs(dp) > 1e-15 else 0.0
                s_cross = s_arr[idx - 1] + frac * (s_arr[idx] - s_arr[idx - 1])
                return float(max(0.0, s_cross - y_lo))
        return float(0.5 * (y_hi - y_lo))

    def _walk_from_high() -> float:
        if p_arr[-1] >= phi_thresh:
            return 0.0
        for idx in range(s_arr.size - 2, -1, -1):
            if p_arr[idx] >= phi_thresh:
                dp = p_arr[idx] - p_arr[idx + 1]
                frac = (phi_thresh - p_arr[idx + 1]) / dp if abs(dp) > 1e-15 else 0.0
                s_cross = s_arr[idx + 1] + frac * (s_arr[idx] - s_arr[idx + 1])
                return float(max(0.0, y_hi - s_cross))
        return float(y_hi - y_lo if fam == "KG" else 0.5 * (y_hi - y_lo))

    if fam == "KG":
        cfl_outer = _walk_from_high()
        return {
            "cfl_thickness_star": cfl_outer,
            "cfl_bot_star": None,
            "cfl_top_star": cfl_outer,
            "cfl_threshold_phi": phi_thresh,
        }

    cfl_bot = _walk_from_low()
    cfl_top = _walk_from_high()
    return {
        "cfl_thickness_star": 0.5 * (cfl_bot + cfl_top),
        "cfl_bot_star": cfl_bot,
        "cfl_top_star": cfl_top,
        "cfl_threshold_phi": phi_thresh,
    }


def cfl_edge_from_profile(
    ys: np.ndarray,
    vals: np.ndarray,
    thr: float = 0.02,
    y_wall_lo: float = -0.5,
    y_wall_hi: float = 0.5,
    scale: float = 400.0,
    core_halfwidth: float = 0.3,
) -> tuple[float, float, float, np.ndarray]:
    """phi-threshold CFL edges ``(lo, hi, core, vals)`` from a phi profile sampled along y.

    ``lo`` / ``hi`` are the distances (times ``scale``) from the lower / upper wall to the first / last sample with
    ``phi > thr``; ``core`` is the mean phi over ``|y| < core_halfwidth``. NaNs when phi never exceeds ``thr``.
    Defaults reproduce ``bench_gracka.cfl_edge`` (channel y in [-0.5, 0.5], scale = 400 um).
    """
    ys = np.asarray(ys, dtype=float)
    vals = np.asarray(vals, dtype=float)
    above = np.where(vals > thr)[0]
    if len(above) == 0:
        return float("nan"), float("nan"), float("nan"), vals
    lo = (ys[above[0]] - y_wall_lo) * scale
    hi = (y_wall_hi - ys[above[-1]]) * scale
    core = np.nanmean(vals[(np.abs(ys) < core_halfwidth)])
    return lo, hi, core, vals


def cfl_inflection_thickness(ys: np.ndarray, vals: np.ndarray, h_local: float) -> float:
    """First inflection of phi(y) moving inward from the wall; thickness in units of ``h_local`` (NaN if none).

    ``ys`` runs from 0 to ``0.48*h_local`` (centre outward); same logic as ``bench_zhao.cfl_thickness``.
    """
    ys = np.asarray(ys, dtype=float)
    vals = np.asarray(vals, dtype=float)
    d2 = np.gradient(np.gradient(vals, ys), ys)
    sign = np.sign(d2)
    for k in range(len(ys) - 2, 0, -1):  # from the wall inward
        if sign[k] != sign[k - 1] and sign[k] != 0:
            return float((0.5 * h_local - ys[k]) / h_local)
    return float("nan")
