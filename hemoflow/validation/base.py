"""Benchmark plug-ins as code: shared dataclasses, records, metrics and the analytic backend.

Each benchmark is a :class:`Benchmark` (geometry name + params, model name, reference
values **with their source**, a metric function, a tolerance, and ``run(backend)`` ->
pass/fail :class:`BenchmarkRecord`). Reference numbers are taken ONLY from ``docs/``,
existing ``tests/`` and existing repo files cited in ``Reference.source`` — never invented.

Benchmarks are registered in :mod:`hemoflow.core.registry` under the ``"benchmark"`` kind
(the kind is added at runtime by :func:`ensure_benchmark_kind`; ``hemoflow/registry.py``
itself is frozen by the workplan).

``run(backend)`` accepts either a registered backend name (``"analytic"`` — the built-in
pure-NumPy 1D channel solver) or any object with ``name`` / ``supports(model, geometry)``
/ ``run(case) -> FlowResult`` (the Backend protocol of ARCHITECTURE_v0.3, e.g. an OpenFOAM
or FEniCSx backend). A backend that does not support the case yields a ``"skipped"``
case record; an unknown name raises :class:`BenchmarkBackendError`.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable

import numpy as np

from hemoflow import registry as _registry
from hemoflow.core.result import FlowResult

__all__ = [
    "Reference",
    "Case",
    "Benchmark",
    "CaseRecord",
    "BenchmarkRecord",
    "BenchmarkBackendError",
    "AnalyticBackend",
    "ensure_benchmark_kind",
    "register_benchmark",
    "get_benchmark",
    "list_benchmarks",
    "resolve_backend",
    "reattachment_length",
    "channel_outlet_metrics",
    "reattachment_metric",
    "cfl_thickness_metric",
]


# ---------------------------------------------------------------------------
# Registry: add the "benchmark" kind at runtime (registry.py itself is frozen)
# ---------------------------------------------------------------------------


def ensure_benchmark_kind() -> None:
    """Make ``"benchmark"`` a valid registry kind without editing ``hemoflow/registry.py``."""
    if "benchmark" not in _registry._REGISTRY:
        _registry._REGISTRY["benchmark"] = {}
    if "benchmark" not in _registry.KINDS:
        _registry.KINDS = tuple(_registry.KINDS) + ("benchmark",)


def register_benchmark(name: str) -> Callable:
    """Decorator registering a :class:`Benchmark` under ``name`` in kind ``"benchmark"``."""
    ensure_benchmark_kind()

    def deco(obj: Benchmark) -> Benchmark:
        _registry.register_plugin("benchmark", name, obj)
        return obj

    return deco


def get_benchmark(name: str) -> "Benchmark":
    ensure_benchmark_kind()
    return _registry.get_plugin("benchmark", name)


def list_benchmarks() -> list[str]:
    ensure_benchmark_kind()
    return _registry.list_plugins("benchmark")["benchmark"]


# ---------------------------------------------------------------------------
# Dataclasses
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Reference:
    """One reference value with its unit and its source (docs/ or tests/ or a cited repo file)."""

    value: float
    unit: str
    source: str

    def as_dict(self) -> dict:
        return {"value": self.value, "unit": self.unit, "source": self.source}


@dataclass
class Case:
    """One runnable case of a benchmark: geometry/model params + references + tolerance."""

    label: str
    geometry_params: dict[str, Any]
    model_params: dict[str, Any]
    references: dict[str, Reference]
    tolerance: float
    extra: dict[str, Any] = field(default_factory=dict)


@dataclass
class CaseRecord:
    """Pass/fail record of one case."""

    label: str
    status: str                       # "passed" | "failed" | "skipped" | "error"
    quantities: dict[str, float] = field(default_factory=dict)
    comparisons: dict[str, dict] = field(default_factory=dict)
    detail: str = ""

    def as_dict(self) -> dict:
        return {
            "label": self.label,
            "status": self.status,
            "quantities": self.quantities,
            "comparisons": self.comparisons,
            "detail": self.detail,
        }


@dataclass
class BenchmarkRecord:
    """Pass/fail record returned by :meth:`Benchmark.run`."""

    name: str
    backend: str
    status: str                       # "passed" | "failed" | "skipped" | "error"
    passed: bool | None
    cases: list[CaseRecord] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "name": self.name,
            "backend": self.backend,
            "status": self.status,
            "passed": self.passed,
            "cases": [c.as_dict() for c in self.cases],
        }


class BenchmarkBackendError(KeyError):
    """Raised when a benchmark is run with an unknown backend name."""


@dataclass
class Benchmark:
    """A validation benchmark as code (registered under kind ``"benchmark"``).

    Fields: geometry name + per-case params, model name + per-case params, reference
    values with sources, a metric function ``metric(result, case) -> {quantity: float}``,
    a (relative) tolerance, and ``run(backend)`` returning a pass/fail record.
    """

    name: str
    geometry: str
    model: str
    metric: Callable[[FlowResult, Case], dict[str, float]]
    cases: tuple[Case, ...]
    description: str = ""

    def run(self, backend) -> BenchmarkRecord:
        be = resolve_backend(backend)
        be_name = getattr(be, "name", str(be))
        case_records: list[CaseRecord] = []
        for case in self.cases:
            if hasattr(be, "supports") and not be.supports(self.model, self.geometry):
                case_records.append(CaseRecord(
                    label=case.label,
                    status="skipped",
                    detail=(f"backend {be_name!r} does not support model {self.model!r} "
                            f"on geometry {self.geometry!r}"),
                ))
                continue
            try:
                case.extra.setdefault("model", self.model)
                result = be.run(case)
            except Exception as exc:
                case_records.append(CaseRecord(
                    label=case.label, status="error", detail=f"{type(exc).__name__}: {exc}"
                ))
                continue
            quantities = {k: float(v) for k, v in self.metric(result, case).items()}
            comparisons: dict[str, dict] = {}
            ok = True
            for key, ref in case.references.items():
                if key not in quantities:
                    comparisons[key] = {"error": "metric did not produce this quantity"}
                    ok = False
                    continue
                q = quantities[key]
                scale = abs(ref.value) if ref.value != 0.0 else 1.0
                err = abs(q - ref.value)
                passed = err <= case.tolerance * scale
                comparisons[key] = {
                    "value": q,
                    "reference": ref.value,
                    "unit": ref.unit,
                    "source": ref.source,
                    "abs_err": err,
                    "tol": case.tolerance * scale,
                    "passed": bool(passed),
                }
                ok = ok and passed
            case_records.append(CaseRecord(
                label=case.label,
                status="passed" if ok else "failed",
                quantities=quantities,
                comparisons=comparisons,
            ))
        statuses = {c.status for c in case_records}
        if statuses == {"skipped"}:
            status, passed = "skipped", None
        elif "error" in statuses:
            status, passed = "error", False
        elif statuses == {"passed"}:
            status, passed = "passed", True
        else:
            status, passed = "failed", False
        return BenchmarkRecord(name=self.name, backend=be_name, status=status, passed=passed,
                               cases=case_records)


# ---------------------------------------------------------------------------
# Backend resolution + the built-in analytic backend
# ---------------------------------------------------------------------------


class AnalyticBackend:
    """Pure-NumPy backend for developed 1D channel flow on a G1 channel (star units).

    ``run(case)`` builds a ``FlowResult`` on ``x in [0, L_ratio], y in [0, 1]`` with the
    exact developed profile (Newtonian Poiseuille, or the 1D Carreau shooting solution
    from :mod:`hemoflow.validation.carreau_channel` when the case asks for it) and the
    linear viscous-scaled pressure drop. Supports only ``G1`` + the single-phase models.
    """

    name = "analytic"
    supported_models = {"v1_newtonian", "newtonian", "bird_carreau_cho_kensey", "carreau_single_phase"}

    def __init__(self, nx: int = 121, ny: int = 51) -> None:
        self.nx, self.ny = nx, ny

    def supports(self, model: str, geometry: str) -> bool:
        return geometry.upper() == "G1" and model in self.supported_models

    def run(self, case: Case) -> FlowResult:
        from hemoflow.physics.two_phase.euler_euler_wu.analytic import poiseuille

        L = float(case.geometry_params.get("L_ratio", 20.0))
        gx = np.linspace(0.0, L, self.nx)
        gy = np.linspace(0.0, 1.0, self.ny)
        model = str(case.extra.get("model", "v1_newtonian"))
        if model in ("bird_carreau_cho_kensey", "carreau_single_phase"):
            from .carreau_channel import carreau_channel_profile_star, carreau_dpdx_star

            prof = carreau_channel_profile_star(case.model_params)
            dpdx = carreau_dpdx_star(case.model_params)
        else:
            prof = poiseuille
            dpdx = 12.0  # star units: dp*/dx = -12 (viscous-scaled pressure)
        u_col = np.asarray(prof(gy), dtype=float)
        ux = np.tile(u_col[None, :], (self.nx, 1)).T          # (ny, nx)
        uy = np.zeros_like(ux)
        p = dpdx * (L - gx)[None, :] * np.ones((self.ny, 1))   # (ny, nx), p(L) = 0
        mask = np.ones((self.ny, self.nx), dtype=bool)
        return FlowResult(
            grid_x=gx, grid_y=gy, grid_mask=mask, grid_ux=ux, grid_uy=uy, grid_p=p,
            params={"L_ratio": L, "model": model, **{k: v for k, v in case.model_params.items()
                                                     if isinstance(v, (int, float, str))}},
            metadata={"family": "G1", "model": model, "backend": self.name, "case": case.label},
        )


_BACKENDS: dict[str, Any] = {"analytic": AnalyticBackend()}


def register_backend(name: str, backend: Any) -> Any:
    """Register an additional validation backend (e.g. an OpenFOAM/FEniCSx wrapper)."""
    _BACKENDS[name] = backend
    return backend


def resolve_backend(backend):
    """Resolve a backend name (``str``) or pass through a backend object."""
    if isinstance(backend, str):
        try:
            return _BACKENDS[backend]
        except KeyError as exc:
            raise BenchmarkBackendError(
                f"unknown validation backend {backend!r}; known: {sorted(_BACKENDS)}"
            ) from exc
    if hasattr(backend, "run"):
        return backend
    raise BenchmarkBackendError(
        f"backend must be a registered name (str) or an object with .run(case); got {type(backend).__name__}"
    )


# ---------------------------------------------------------------------------
# Metric functions (shared)
# ---------------------------------------------------------------------------


def reattachment_length(x: np.ndarray, ux_near_wall: np.ndarray, x_step: float = 0.0) -> float:
    """Distance from the step to where near-wall ux turns from negative back to positive.

    Same zero-crossing rule as ``rbc/postprocess.py::reattachment_length`` (last negative
    sample -> linear interpolation to the next); returns 0.0 when there is no recirculation.
    """
    order = np.argsort(np.asarray(x, dtype=float))
    x = np.asarray(x, dtype=float)[order]
    ux = np.asarray(ux_near_wall, dtype=float)[order]
    neg = np.flatnonzero((ux < 0.0) & (x >= x_step))
    if neg.size == 0:
        return 0.0
    k = int(neg[-1])
    if k == x.size - 1:
        raise ValueError("recirculation reaches the end of the sampled line; extend the domain")
    x_zero = x[k] - ux[k] * (x[k + 1] - x[k]) / (ux[k + 1] - ux[k])
    return float(x_zero - x_step)


def channel_outlet_metrics(result: FlowResult, case: Case) -> dict[str, float]:
    """Outlet-section metrics of a channel ``FlowResult`` (star units, U_mean = 1).

    Returns ``umax`` (max outlet ux), ``rel_l2_outlet_u`` (relative L2 of the outlet
    profile against ``case.extra["reference_profile"]``) and ``dp_star`` (p range).
    """
    gx, gy = result.grid_x, result.grid_y
    i_out = int(np.argmin(np.abs(gx - gx.max())))
    u_col = result.grid_ux[:, i_out]
    mask_col = result.grid_mask[:, i_out]
    y = gy[mask_col]
    u = u_col[mask_col]
    umax = float(u.max()) if u.size else float("nan")
    ref_profile = case.extra.get("reference_profile")
    if ref_profile is not None:
        ref = np.asarray(ref_profile(y), dtype=float)
        denom = float(np.sum(ref**2))
        rel_l2 = float(np.sqrt(np.sum((u - ref) ** 2) / denom)) if denom > 0 else float("nan")
    else:
        rel_l2 = float("nan")
    m = result.grid_mask
    dp_star = float(result.grid_p[m].max() - result.grid_p[m].min()) if m.any() else float("nan")
    return {"umax": umax, "rel_l2_outlet_u": rel_l2, "dp_star": dp_star}


def reattachment_metric(result: FlowResult, case: Case) -> dict[str, float]:
    """Reattachment length over a length scale from a near-wall sample line.

    ``case.extra`` carries ``near_wall_line`` = ``(x0, x1, y, n)`` and ``x_step``; the
    returned quantity is ``xr_over_length`` = ``x_r / case.extra["length_scale"]``.
    """
    x0, x1, y, n = case.extra["near_wall_line"]
    x_step = float(case.extra.get("x_step", 0.0))
    length_scale = float(case.extra.get("length_scale", 1.0))
    x = np.linspace(x0, x1, int(n))
    u = np.array([result.velocity_at(float(xi), float(y))[0] for xi in x])
    xr = reattachment_length(x, u, x_step=x_step)
    return {"xr_over_length": xr / length_scale}


def cfl_thickness_metric(result: FlowResult, case: Case) -> dict[str, float]:
    """Cell-free-layer thickness [µm] at a measurement section (CFL edge = phi > 2 %).

    ``case.extra`` carries ``x_meas`` (star x of the section, ~300 µm downstream of the
    throat in the Gracka chips) and ``um_per_star`` (physical µm per star unit). The
    thickness is the contiguous near-wall run with ``phi >= phi_edge`` (default 0.02).
    """
    x_meas = float(case.extra["x_meas"])
    um_per_star = float(case.extra["um_per_star"])
    phi_edge = float(case.extra.get("phi_edge", 0.02))
    gx, gy = result.grid_x, result.grid_y
    if result.grid_phi is None:
        return {"cfl_um": float("nan")}
    i = int(np.argmin(np.abs(gx - x_meas)))
    order = np.argsort(gy)
    phi_col = result.grid_phi[order, i]
    y_sorted = gy[order]
    dy = float(np.median(np.diff(y_sorted))) if y_sorted.size > 1 else 0.0
    n_edge = 0
    for v in phi_col:  # wall at the first (lowest) y
        if v >= phi_edge:
            n_edge += 1
        else:
            break
    return {"cfl_um": n_edge * dy * um_per_star}
