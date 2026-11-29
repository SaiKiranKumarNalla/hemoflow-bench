"""Encapsulation index I_encap (Piergiovanni et al. 2020, Eq. 1, as transcribed in docs/2-theory.md section 4.5).

    I_encap = (v * tau * phi) / (v_max * tau_max * phi_max)

Source status: ``secondary`` (transcribed from the 2023 report, p. 3); ``TODO: verify against Piergiovanni 2020``:
(i) whether v = |u| (here: speed |v|), (ii) whether the maxima are per-case or fixed references. Per-case maxima make
I a within-case ranking only; pass fixed ``*_max`` references to compare geometries.
"""
from __future__ import annotations

import numpy as np


def i_encap(
    v: np.ndarray,
    tau: np.ndarray,
    phi: np.ndarray,
    v_max: float | None = None,
    tau_max: float | None = None,
    phi_max: float | None = None,
) -> np.ndarray:
    """Pointwise encapsulation index; maxima default to the per-case maxima of the supplied arrays."""
    v = np.abs(np.asarray(v, dtype=float))
    tau = np.asarray(tau, dtype=float)
    phi = np.asarray(phi, dtype=float)
    vm = float(np.nanmax(v)) if v_max is None else float(v_max)
    tm = float(np.nanmax(tau)) if tau_max is None else float(tau_max)
    pm = float(np.nanmax(phi)) if phi_max is None else float(phi_max)
    denom = vm * tm * pm
    if denom <= 0.0:
        raise ValueError("reference maxima must be positive")
    return v * tau * phi / denom
