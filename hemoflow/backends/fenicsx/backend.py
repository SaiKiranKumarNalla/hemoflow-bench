"""FEniCSx :class:`~hemoflow.backends.base.Backend` implementation."""
from __future__ import annotations

from pathlib import Path
from typing import Any

from hemoflow.core.errors import BackendUnavailableError
from hemoflow.core.registry import register_backend


@register_backend("fenicsx")
class FenicsxBackend:
    name = "fenicsx"

    def supports(self, model: Any, geometry: Any) -> bool:
        return getattr(model, "name", None) in ("euler_euler_wu", "newtonian", "carreau", "quemada")

    def run(self, case, workdir: str | Path):
        """Solve a :class:`hemoflow.core.config.Case` and return its ``FlowResult``.

        ``case.model.params`` are the :class:`EulerEulerConfig` keyword arguments (model
        ``euler_euler_wu`` uses the V4 preset; single-phase models use their limit presets);
        ``case.backend.options`` may hold ``bc`` / ``solver`` dicts.
        """
        try:
            import dolfinx  # noqa: F401
        except ImportError as exc:
            raise BackendUnavailableError("the fenicsx backend requires dolfinx") from exc
        from hemoflow.physics.two_phase.euler_euler_wu.config import EulerEulerConfig
        from hemoflow.physics.single_phase import Newtonian, Carreau, Quemada, CarreauParams, SinglePhaseParams
        from .config import BoundaryConfig, SolverConfig
        from .stationary import EulerEulerSolver

        p = dict(case.model.params)
        if case.model.name == "euler_euler_wu":
            cfg = EulerEulerConfig.v4_wu(**p) if set(p) <= {"re_p", "d_hat", "phi_in", "k_star"} else EulerEulerConfig(**p)
        elif case.model.name == "carreau":
            cfg = Carreau(CarreauParams(**p)).euler_config()
        else:
            cfg = {"newtonian": Newtonian, "quemada": Quemada}[case.model.name](SinglePhaseParams(**p)).euler_config()
        opts = case.backend.options
        solver = EulerEulerSolver(cfg, BoundaryConfig(**opts.get("bc", {})), SolverConfig(**opts.get("solver", {})))
        return solver.solve(case.geometry.name, geometry_params=case.geometry.params or None)
